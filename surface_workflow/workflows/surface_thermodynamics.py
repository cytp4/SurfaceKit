from __future__ import annotations

import csv
import json
import math
import os
import re
from collections import Counter
from dataclasses import asdict
from datetime import datetime
from functools import reduce
from math import gcd
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

from ..project import Project
from ..summary import write_workflow_json
from .results import (
    EV_A2_TO_J_M2,
    ChemicalPotentialRange,
    ReservoirReference,
    SurfaceReferencePolicy,
    inspect_vasp_result,
)


def _safe_label(value: str) -> str:
    text = re.sub(r"[^A-Za-z0-9_.+-]+", "_", value.strip()).strip("_.")
    return text or "surface"


def _reduced_composition(composition: Mapping[str, int]) -> tuple[dict[str, int], int]:
    values = [abs(int(value)) for value in composition.values() if int(value)]
    if not values:
        raise ValueError("A reservoir structure has an empty composition.")
    divisor = reduce(gcd, values)
    return ({key: int(value) // divisor for key, value in sorted(composition.items()) if int(value)}, divisor)


def _composition_vector(composition: Mapping[str, int | float], elements: Sequence[str]) -> np.ndarray:
    return np.asarray([float(composition.get(element, 0.0)) for element in elements], dtype=float)


def _inspect_required(path: str | Path, role: str, accepted: set[str], inspector=inspect_vasp_result) -> dict[str, Any]:
    record = inspector(path, role)
    record["accepted_unconverged"] = bool(not record["converged"] and record["workdir"] in accepted)
    record["included"] = bool(record["usable"] and (record["converged"] or record["accepted_unconverged"]))
    if not record["included"]:
        state = "unconverged" if record["usable"] else "missing structure or E0"
        raise ValueError(f"Required {role} reference is not usable ({state}): {record['workdir']}")
    return record


def _integer_surface_transform(clean: Mapping[str, Any], candidate: Mapping[str, Any]) -> tuple[np.ndarray, int, float]:
    """Return candidate = M @ clean for row-vector a/b surface bases."""
    clean_basis = np.asarray([clean["lattice_a"], clean["lattice_b"]], dtype=float)
    candidate_basis = np.asarray([candidate["lattice_a"], candidate["lattice_b"]], dtype=float)
    gram_inverse = np.linalg.pinv(clean_basis @ clean_basis.T)
    transform = candidate_basis @ clean_basis.T @ gram_inverse
    integer_transform = np.rint(transform).astype(int)
    reconstructed = integer_transform @ clean_basis
    residual = float(np.max(np.linalg.norm(candidate_basis - reconstructed, axis=1)))
    scale = int(round(abs(float(np.linalg.det(integer_transform)))))
    area_ratio = float(candidate["surface_area_a2"]) / float(clean["surface_area_a2"])
    if scale < 1 or residual > 1.0e-4 or not math.isclose(area_ratio, scale, rel_tol=2.0e-5, abs_tol=2.0e-5):
        raise ValueError(
            "candidate surface lattice is not an integer 2D supercell of the clean slab "
            f"(best M={integer_transform.tolist()}, residual={residual:.3e} A, area ratio={area_ratio:.8f})"
        )
    return integer_transform, scale, residual


def _solve_unique_basis(matrix: np.ndarray, vector: np.ndarray, label: str) -> np.ndarray:
    rank = int(np.linalg.matrix_rank(matrix, tol=1.0e-10))
    if rank < matrix.shape[1]:
        raise ValueError(
            "Reservoir reactions are not unique because the selected reservoir formula vectors are linearly dependent. "
            "Remove a redundant reservoir or replace it with an independent one."
        )
    coefficients, _, _, _ = np.linalg.lstsq(matrix, vector, rcond=None)
    residual = float(np.max(np.abs(matrix @ coefficients - vector))) if vector.size else 0.0
    if residual > 1.0e-7:
        raise ValueError(
            f"The selected reservoirs cannot represent the composition of {label}; maximum stoichiometric residual={residual:.3e}."
        )
    rounded = np.where(np.abs(coefficients - np.rint(coefficients)) < 1.0e-9, np.rint(coefficients), coefficients)
    return rounded.astype(float)


def _reaction_text(coefficients: Sequence[float], labels: Sequence[str]) -> str:
    terms: list[str] = []
    for coefficient, label in zip(coefficients, labels):
        if abs(float(coefficient)) < 1.0e-10:
            continue
        terms.append(f"{float(coefficient):+.8g} {label}")
    return "candidate - scaled_clean = " + (" ".join(terms) if terms else "0")


def _write_csv(path: Path, rows: Sequence[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            encoded = {
                key: json.dumps(value, ensure_ascii=False, sort_keys=True) if isinstance(value, (dict, list, tuple)) else value
                for key, value in row.items()
            }
            writer.writerow(encoded)


def _plot_fixed(outdir: Path, rows: Sequence[Mapping[str, Any]], reference_summary: str) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    files: list[str] = []
    labels = [str(row["label"]) for row in rows]
    x = np.arange(len(rows))
    for stem, key, ylabel in (
        ("formation_energy_comparison", "delta_omega_ev", "Formation / adsorption grand potential (eV)"),
    ):
        values = [float(row[key]) if row.get(key) is not None else np.nan for row in rows]
        if not any(np.isfinite(values)):
            continue
        fig, ax = plt.subplots(figsize=(max(7.0, 0.55 * len(rows) + 3.0), 5.0))
        ax.bar(x, values, color="#2878b5")
        ax.axhline(0.0, color="black", linewidth=0.8)
        ax.set_xticks(x, labels, rotation=35, ha="right")
        ax.set_ylabel(ylabel)
        ax.set_title(reference_summary)
        ax.grid(axis="y", alpha=0.25)
        fig.tight_layout()
        for suffix in ("png", "pdf"):
            path = outdir / f"{stem}.{suffix}"
            fig.savefig(path, dpi=220 if suffix == "png" else None)
            files.append(str(path))
        plt.close(fig)

    average = [float(row["gamma_average_ev_per_a2"]) if row.get("gamma_average_ev_per_a2") is not None else np.nan for row in rows]
    target = [float(row["gamma_target_ev_per_a2"]) if row.get("gamma_target_ev_per_a2") is not None else np.nan for row in rows]
    if any(np.isfinite(average)):
        fig, ax = plt.subplots(figsize=(max(7.0, 0.65 * len(rows) + 3.0), 5.0))
        width = 0.38
        ax.bar(x - width / 2, average, width, label="slab-average gamma", color="#2878b5")
        if any(np.isfinite(target)):
            ax.bar(x + width / 2, target, width, label="target-face gamma", color="#f28e2b")
        ax.set_xticks(x, labels, rotation=35, ha="right")
        ax.set_ylabel("Surface excess energy (eV/A$^2$)")
        ax.set_title(reference_summary)
        ax.grid(axis="y", alpha=0.25)
        ax.legend()
        fig.tight_layout()
        for suffix in ("png", "pdf"):
            path = outdir / f"surface_energy_comparison.{suffix}"
            fig.savefig(path, dpi=220 if suffix == "png" else None)
            files.append(str(path))
        plt.close(fig)

    coverage = [row for row in rows if row.get("exchange_unit_count") is not None and row.get("exchange_kind") == "adsorption"]
    if len(coverage) >= 2:
        fig, ax = plt.subplots(figsize=(7.0, 5.0))
        for row in coverage:
            density = float(row["exchange_unit_count"]) / float(row["surface_area_a2"])
            ax.scatter(density, float(row["energy_per_exchange_unit_ev"]), s=45)
            ax.annotate(str(row["label"]), (density, float(row["energy_per_exchange_unit_ev"])), xytext=(4, 4), textcoords="offset points")
        ax.set_xlabel("Adsorbate density (exchange units/A$^2$)")
        ax.set_ylabel("Adsorption grand potential per exchange unit (eV)")
        ax.grid(alpha=0.25)
        fig.tight_layout()
        for suffix in ("png", "pdf"):
            path = outdir / f"adsorption_energy_vs_coverage.{suffix}"
            fig.savefig(path, dpi=220 if suffix == "png" else None)
            files.append(str(path))
        plt.close(fig)
    return files


def _plot_1d(
    outdir: Path,
    label: str,
    values: np.ndarray,
    candidate_labels: Sequence[str],
    energies: np.ndarray,
    valid: np.ndarray,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.0, 5.5))
    masked = np.where(valid[:, None], energies, np.nan)
    for index, candidate in enumerate(candidate_labels):
        ax.plot(values, masked[:, index], linewidth=1.1, alpha=0.75, label=candidate)
    envelope = np.full(len(values), np.nan)
    envelope[valid] = np.min(energies[valid], axis=1)
    ax.plot(values, envelope, color="black", linewidth=2.8, label="stable envelope")
    ax.set_xlabel(f"Delta mu({label}) (eV per reservoir formula)")
    ax.set_ylabel("Relative target-face grand potential / area (eV/A$^2$)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    files: list[str] = []
    for suffix in ("png", "pdf"):
        path = outdir / f"surface_phase_diagram_1d.{suffix}"
        fig.savefig(path, dpi=220 if suffix == "png" else None)
        files.append(str(path))
    plt.close(fig)
    return files


def _plot_2d(
    outdir: Path,
    x_label: str,
    y_label: str,
    x_values: np.ndarray,
    y_values: np.ndarray,
    candidate_labels: Sequence[str],
    energies: np.ndarray,
    valid: np.ndarray,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    ny, nx, _ = energies.shape
    masked = np.where(valid[:, :, None], energies, np.nan)
    stable = np.full((ny, nx), -1, dtype=int)
    usable = np.any(np.isfinite(masked), axis=2)
    stable[usable] = np.nanargmin(masked[usable], axis=1)
    minimum = np.full((ny, nx), np.nan)
    minimum[usable] = np.nanmin(masked[usable], axis=1)
    xx, yy = np.meshgrid(x_values, y_values)
    files: list[str] = []

    fig, ax = plt.subplots(figsize=(8.0, 6.0))
    colors = plt.cm.tab20(np.linspace(0, 1, max(1, len(candidate_labels))))
    image = ax.pcolormesh(xx, yy, np.ma.masked_where(stable < 0, stable), shading="auto", cmap=ListedColormap(colors))
    colorbar = fig.colorbar(image, ax=ax, ticks=np.arange(len(candidate_labels)))
    colorbar.ax.set_yticklabels(candidate_labels)
    ax.set_xlabel(f"Delta mu({x_label}) (eV)")
    ax.set_ylabel(f"Delta mu({y_label}) (eV)")
    ax.set_title("Lowest-grand-potential surface phase")
    fig.tight_layout()
    for suffix in ("png", "pdf"):
        path = outdir / f"surface_phase_diagram.{suffix}"
        fig.savefig(path, dpi=220 if suffix == "png" else None)
        files.append(str(path))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.0, 6.0))
    contour = ax.contourf(xx, yy, minimum, levels=24, cmap="viridis")
    fig.colorbar(contour, ax=ax, label="Minimum relative grand potential / area (eV/A$^2$)")
    ax.set_xlabel(f"Delta mu({x_label}) (eV)")
    ax.set_ylabel(f"Delta mu({y_label}) (eV)")
    ax.set_title("Minimum surface grand potential")
    fig.tight_layout()
    for suffix in ("png", "pdf"):
        path = outdir / f"minimum_surface_energy.{suffix}"
        fig.savefig(path, dpi=220 if suffix == "png" else None)
        files.append(str(path))
    plt.close(fig)
    return files


def analyze_surface_thermodynamics(
    project: Project,
    substrate_bulk: str | Path,
    clean_surface: str | Path,
    candidate_workdirs: Iterable[str | Path],
    reservoirs: Iterable[ReservoirReference | Mapping[str, Any]] = (),
    surface_policy: SurfaceReferencePolicy | Mapping[str, Any] = SurfaceReferencePolicy(),
    chemical_potential_mode: str = "fixed",
    chemical_potential_ranges: Iterable[ChemicalPotentialRange | Mapping[str, Any]] = (),
    fixed_delta_mu: Mapping[str, float] | None = None,
    fixed_mu: Mapping[str, float] | None = None,
    competing_phases: Iterable[str | Path] = (),
    accepted_unconverged: Iterable[str | Path] | None = None,
    charge: int = 0,
    output_label: str | None = None,
    _result_inspector=None,
    _compact_plots: bool = False,
) -> dict[str, Any]:
    """Analyze neutral surface/adsorption/defect thermodynamics with explicit reservoirs.

    Reservoir chemical potentials are expressed per reduced formula unit.  Pure-element
    molecular references such as O2 therefore become an O reservoir in eV/O, while a
    multielement molecule such as CO remains an independent eV/CO reservoir.
    """
    if int(charge) != 0:
        raise ValueError("Charged defects require Fermi-level, VBM and electrostatic finite-size corrections and are not supported.")
    mode = chemical_potential_mode.strip().lower()
    if mode not in {"fixed", "scan_1d", "scan_2d"}:
        raise ValueError("chemical_potential_mode must be fixed, scan_1d or scan_2d.")
    if isinstance(surface_policy, Mapping):
        surface_policy = SurfaceReferencePolicy(**dict(surface_policy))
    if surface_policy.mode not in {"equivalent_symmetric", "asymmetric_unknown"}:
        raise ValueError("surface policy mode must be equivalent_symmetric or asymmetric_unknown.")
    if surface_policy.slab_surface_count <= 0 or surface_policy.affected_face_count <= 0:
        raise ValueError("Surface counts must be positive integers.")

    accepted = {str(Path(path).resolve()) for path in (accepted_unconverged or [])}
    inspector = _result_inspector or inspect_vasp_result
    substrate = _inspect_required(substrate_bulk, "substrate_bulk", accepted, inspector)
    clean = _inspect_required(clean_surface, "clean_surface", accepted, inspector)
    candidate_records: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for path in candidate_workdirs:
        record = inspector(path, "candidate")
        record["accepted_unconverged"] = bool(not record["converged"] and record["workdir"] in accepted)
        record["included"] = bool(record["usable"] and (record["converged"] or record["accepted_unconverged"]))
        if record["included"]:
            candidate_records.append(record)
        else:
            skipped.append({"workdir": record["workdir"], "reason": "unusable or unconverged result was not accepted"})
    if not candidate_records:
        raise ValueError("No candidate remains after structure, E0 and convergence checks.")

    reservoir_specs: list[ReservoirReference] = [ReservoirReference("substrate_bulk", substrate["workdir"], 0.0)]
    for value in reservoirs:
        spec = value if isinstance(value, ReservoirReference) else ReservoirReference(**dict(value))
        if not spec.label.strip():
            raise ValueError("Reservoir labels cannot be empty.")
        reservoir_specs.append(spec)
    labels = [spec.label for spec in reservoir_specs]
    if len(labels) != len(set(labels)):
        raise ValueError("Reservoir labels must be unique.")

    reservoir_records: list[dict[str, Any]] = []
    for index, spec in enumerate(reservoir_specs):
        record = substrate if index == 0 else _inspect_required(spec.workdir, f"reservoir:{spec.label}", accepted, inspector)
        formula, formula_units = _reduced_composition(record["composition"])
        reservoir_records.append(
            {
                "label": spec.label,
                "workdir": record["workdir"],
                "formula": formula,
                "formula_units_in_cell": formula_units,
                "energy_cell_ev": float(record["energy"]),
                "mu0_ev_per_formula": float(record["energy"]) / formula_units,
                "default_delta_mu_ev": float(spec.delta_mu_ev),
                "converged": record["converged"],
                "accepted_unconverged": record["accepted_unconverged"],
            }
        )

    all_compositions = [clean["composition"], substrate["composition"]]
    all_compositions.extend(record["composition"] for record in candidate_records)
    all_compositions.extend(record["formula"] for record in reservoir_records)
    elements = sorted({element for composition in all_compositions for element in composition})
    basis = np.column_stack([_composition_vector(record["formula"], elements) for record in reservoir_records])
    if int(np.linalg.matrix_rank(basis, tol=1.0e-10)) < basis.shape[1]:
        raise ValueError("Selected reservoir formula vectors are linearly dependent; reaction coefficients would not be unique.")
    mu0 = np.asarray([record["mu0_ev_per_formula"] for record in reservoir_records], dtype=float)
    delta_fixed = np.asarray([record["default_delta_mu_ev"] for record in reservoir_records], dtype=float)
    supplied_fixed = dict(fixed_delta_mu or {})
    supplied_absolute = dict(fixed_mu or {})
    overlap = sorted(set(supplied_fixed) & set(supplied_absolute))
    if overlap:
        raise ValueError(f"Specify either mu or Delta mu, not both, for: {overlap}")
    unknown_fixed = sorted((set(supplied_fixed) | set(supplied_absolute)) - set(labels))
    if unknown_fixed:
        raise ValueError(f"Unknown fixed chemical-potential labels: {unknown_fixed}")
    for index, label in enumerate(labels):
        if label in supplied_fixed:
            delta_fixed[index] = float(supplied_fixed[label])
        elif label in supplied_absolute:
            delta_fixed[index] = float(supplied_absolute[label]) - float(mu0[index])
    delta_fixed[0] = 0.0  # the selected substrate bulk defines its own equilibrium reference

    range_specs: list[ChemicalPotentialRange] = []
    for value in chemical_potential_ranges:
        spec = value if isinstance(value, ChemicalPotentialRange) else ChemicalPotentialRange(**dict(value))
        if spec.label not in labels:
            raise ValueError(f"Chemical-potential range refers to unknown reservoir {spec.label!r}.")
        if spec.label == "substrate_bulk":
            raise ValueError("The substrate bulk reservoir is fixed at Delta mu=0.")
        if spec.minimum_ev > spec.maximum_ev or int(spec.points) < 2:
            raise ValueError(f"Invalid range for {spec.label}: minimum<=maximum and at least two points are required.")
        range_specs.append(spec)
    expected_ranges = {"fixed": 0, "scan_1d": 1, "scan_2d": 2}[mode]
    if len(range_specs) != expected_ranges or len({spec.label for spec in range_specs}) != len(range_specs):
        raise ValueError(f"{mode} requires exactly {expected_ranges} distinct varying chemical-potential range(s).")

    # inequalities are stored as a.delta_mu <= b
    inequalities: list[dict[str, Any]] = []
    for index, record in enumerate(reservoir_records):
        if len(record["formula"]) == 1:
            vector = np.zeros(len(labels), dtype=float)
            vector[index] = 1.0
            inequalities.append({"label": f"no precipitation above {record['label']}", "a": vector, "b": 0.0})
    competing_records: list[dict[str, Any]] = []
    for path in competing_phases:
        phase = _inspect_required(path, "competing_phase", accepted, inspector)
        phase_formula, phase_units = _reduced_composition(phase["composition"])
        coefficient = _solve_unique_basis(basis, _composition_vector(phase_formula, elements), f"competing phase {phase['workdir']}")
        phase_mu = float(phase["energy"]) / phase_units
        bound = phase_mu - float(coefficient @ mu0)
        item = {
            "workdir": phase["workdir"],
            "formula": phase_formula,
            "energy_ev_per_formula": phase_mu,
            "reservoir_coefficients": {label: float(value) for label, value in zip(labels, coefficient)},
            "inequality_rhs_ev": bound,
        }
        competing_records.append(item)
        inequalities.append({"label": f"competing phase {phase['formula']}", "a": coefficient, "b": bound})

    variable_labels = [spec.label for spec in range_specs]
    variable_indices = [labels.index(label) for label in variable_labels]
    bounds: list[tuple[float, float]] = []
    for spec in range_specs:
        bounds.append((float(spec.minimum_ev), float(spec.maximum_ev)))
    if range_specs:
        from scipy.optimize import linprog

        a_rows: list[list[float]] = []
        b_rows: list[float] = []
        fixed_indices = [index for index in range(len(labels)) if index not in variable_indices]
        for constraint in inequalities:
            vector = np.asarray(constraint["a"], dtype=float)
            a_rows.append([float(vector[index]) for index in variable_indices])
            b_rows.append(float(constraint["b"]) - float(vector[fixed_indices] @ delta_fixed[fixed_indices]))
        feasibility = linprog(
            np.zeros(len(variable_indices)),
            A_ub=np.asarray(a_rows) if a_rows else None,
            b_ub=np.asarray(b_rows) if b_rows else None,
            bounds=bounds,
            method="highs",
        )
        if not feasibility.success:
            raise ValueError("The requested chemical-potential ranges have no feasible region under elemental/competing-phase constraints.")
    else:
        violated = [constraint["label"] for constraint in inequalities if float(np.asarray(constraint["a"]) @ delta_fixed) > float(constraint["b"]) + 1.0e-9]
        if violated:
            raise ValueError("Fixed chemical potentials violate: " + "; ".join(violated))

    clean_coefficients = _solve_unique_basis(basis, _composition_vector(clean["composition"], elements), "clean slab")
    clean_area = float(clean["surface_area_a2"])
    rows: list[dict[str, Any]] = []
    for record in candidate_records:
        try:
            transform, scale, transform_residual = _integer_surface_transform(clean, record)
            delta_composition = {
                element: int(record["composition"].get(element, 0)) - scale * int(clean["composition"].get(element, 0))
                for element in elements
            }
            reaction = _solve_unique_basis(basis, _composition_vector(delta_composition, elements), record["workdir"])
            candidate_coefficients = _solve_unique_basis(basis, _composition_vector(record["composition"], elements), record["workdir"])
        except ValueError as exc:
            skipped.append({"workdir": record["workdir"], "reason": str(exc)})
            continue
        area = float(record["surface_area_a2"])
        base_energy_difference = float(record["energy"]) - scale * float(clean["energy"])
        nonzero = [index for index, value in enumerate(reaction) if abs(float(value)) > 1.0e-9]
        exchange_count = None
        exchange_kind = None
        if len(nonzero) == 1:
            exchange_count = abs(float(reaction[nonzero[0]]))
            exchange_kind = "adsorption" if reaction[nonzero[0]] > 0 else "vacancy"
        rows.append(
            {
                "label": _safe_label(Path(record["workdir"]).name),
                "workdir": record["workdir"],
                "converged": record["converged"],
                "accepted_unconverged": record["accepted_unconverged"],
                "energy_ev": float(record["energy"]),
                "formula": record["formula"],
                "composition": record["composition"],
                "surface_area_a2": area,
                "surface_supercell_matrix": transform.tolist(),
                "surface_supercell_scale": scale,
                "commensurability_residual_a": transform_residual,
                "delta_composition": {key: value for key, value in delta_composition.items() if value},
                "reservoir_reaction_coefficients": {label: float(value) for label, value in zip(labels, reaction) if abs(float(value)) > 1.0e-10},
                "reaction": _reaction_text(reaction, labels),
                "base_energy_difference_ev": base_energy_difference,
                "candidate_reservoir_coefficients": {label: float(value) for label, value in zip(labels, candidate_coefficients)},
                "exchange_unit_count": exchange_count,
                "exchange_kind": exchange_kind,
            }
        )
    if not rows:
        raise ValueError("No candidate is compositionally representable and 2D-commensurate with the clean slab.")
    label_counts: Counter[str] = Counter()
    for row in rows:
        base_label = str(row["label"])
        label_counts[base_label] += 1
        if label_counts[base_label] > 1:
            row["label"] = f"{base_label}_{label_counts[base_label]}"
    if _compact_plots:
        for index, row in enumerate(rows, 1):
            row["structure_id"] = index

    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    run_label = _safe_label(output_label or Path(clean["workdir"]).name)
    outdir = project.path("analysis", "adsorption_surface_energies", f"{run_label}_{timestamp}")
    outdir.mkdir(parents=True, exist_ok=False)
    # Keep Matplotlib's machine-specific cache with other local project state.
    mpl_cache = project.path(".swf", "matplotlib")
    mpl_cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

    def point_valid(delta: np.ndarray) -> tuple[bool, list[str]]:
        failed = [constraint["label"] for constraint in inequalities if float(np.asarray(constraint["a"]) @ delta) > float(constraint["b"]) + 1.0e-9]
        return not failed, failed

    grid_rows: list[dict[str, Any]] = []
    stable_regions: list[dict[str, Any]] = []
    plot_files: list[str] = []
    reference_delta = delta_fixed.copy()
    mu_reference = mu0 + reference_delta
    clean_omega = float(clean["energy"]) - float(clean_coefficients @ mu_reference)
    gamma_clean = clean_omega / (surface_policy.slab_surface_count * clean_area)

    def evaluate(delta: np.ndarray) -> np.ndarray:
        mu = mu0 + delta
        values = []
        for row in rows:
            reaction = np.asarray([row["reservoir_reaction_coefficients"].get(label, 0.0) for label in labels])
            delta_omega = float(row["base_energy_difference_ev"]) - float(reaction @ mu)
            values.append(delta_omega / (surface_policy.affected_face_count * float(row["surface_area_a2"])))
        return np.asarray(values, dtype=float)

    reference_relative = evaluate(reference_delta)
    for index, row in enumerate(rows):
        reaction = np.asarray([row["reservoir_reaction_coefficients"].get(label, 0.0) for label in labels])
        candidate_coeff = np.asarray([row["candidate_reservoir_coefficients"].get(label, 0.0) for label in labels])
        reference_delta_omega = float(row["base_energy_difference_ev"]) - float(reaction @ mu_reference)
        reference_omega = float(row["energy_ev"]) - float(candidate_coeff @ mu_reference)
        row["delta_omega_ev_at_reference"] = reference_delta_omega
        row["delta_gamma_ev_per_a2_at_reference"] = float(reference_relative[index])
        row["delta_gamma_j_per_m2_at_reference"] = float(reference_relative[index]) * EV_A2_TO_J_M2
        row["gamma_average_ev_per_a2_at_reference"] = reference_omega / (
            surface_policy.slab_surface_count * float(row["surface_area_a2"])
        )
        row["energy_per_exchange_unit_ev_at_reference"] = (
            reference_delta_omega / row["exchange_unit_count"] if row["exchange_unit_count"] else None
        )

    if mode == "fixed":
        valid, failed = point_valid(reference_delta)
        if not valid:
            raise ValueError("Fixed chemical potentials violate: " + "; ".join(failed))
        relative = evaluate(reference_delta)
        for index, row in enumerate(rows):
            reaction = np.asarray([row["reservoir_reaction_coefficients"].get(label, 0.0) for label in labels])
            candidate_coeff = np.asarray([row["candidate_reservoir_coefficients"].get(label, 0.0) for label in labels])
            delta_omega = float(row["base_energy_difference_ev"]) - float(reaction @ mu_reference)
            omega = float(row["energy_ev"]) - float(candidate_coeff @ mu_reference)
            row["delta_omega_ev"] = delta_omega
            row["delta_gamma_ev_per_a2"] = float(relative[index])
            row["delta_gamma_j_per_m2"] = float(relative[index]) * EV_A2_TO_J_M2
            row["gamma_average_ev_per_a2"] = omega / (surface_policy.slab_surface_count * float(row["surface_area_a2"]))
            row["gamma_average_j_per_m2"] = row["gamma_average_ev_per_a2"] * EV_A2_TO_J_M2
            row["gamma_clean_ev_per_a2"] = gamma_clean
            row["gamma_target_ev_per_a2"] = gamma_clean + float(relative[index]) if surface_policy.mode == "equivalent_symmetric" else None
            row["gamma_target_j_per_m2"] = row["gamma_target_ev_per_a2"] * EV_A2_TO_J_M2 if row["gamma_target_ev_per_a2"] is not None else None
            row["target_surface_energy_defined"] = surface_policy.mode == "equivalent_symmetric"
            row["energy_per_exchange_unit_ev"] = delta_omega / row["exchange_unit_count"] if row["exchange_unit_count"] else None
        if not _compact_plots:
            plot_files.extend(_plot_fixed(outdir, rows, "0 K neutral surface thermodynamics"))
    elif mode == "scan_1d":
        spec = range_specs[0]
        values = np.linspace(spec.minimum_ev, spec.maximum_ev, int(spec.points))
        energy_grid = np.full((len(values), len(rows)), np.nan)
        valid_grid = np.zeros(len(values), dtype=bool)
        stable_indices = np.full(len(values), -1, dtype=int)
        for i, value in enumerate(values):
            delta = delta_fixed.copy()
            delta[labels.index(spec.label)] = value
            valid, failed = point_valid(delta)
            valid_grid[i] = valid
            if valid:
                energy_grid[i] = evaluate(delta)
                stable_indices[i] = int(np.argmin(energy_grid[i]))
            grid_rows.append({"point": i, f"delta_mu_{spec.label}_ev": float(value), "valid": valid, "violated_constraints": failed, "candidate_delta_gamma_ev_per_a2": {row["label"]: float(energy_grid[i, j]) for j, row in enumerate(rows)} if valid else {}, "stable_candidate": rows[stable_indices[i]]["label"] if valid else "", "minimum_delta_gamma_ev_per_a2": float(np.min(energy_grid[i])) if valid else None})
        start = 0
        while start < len(values):
            phase = stable_indices[start]
            stop = start
            while stop + 1 < len(values) and stable_indices[stop + 1] == phase:
                stop += 1
            if phase >= 0:
                stable_regions.append({"candidate": rows[phase]["label"], "delta_mu_min_ev": float(values[start]), "delta_mu_max_ev": float(values[stop])})
            start = stop + 1
        if _compact_plots:
            from .surface_energy_reporting import plot_phase_1d
            plot_files.extend(plot_phase_1d(outdir, spec.label, values, rows, energy_grid, valid_grid))
        else:
            plot_files.extend(_plot_1d(outdir, spec.label, values, [row["label"] for row in rows], energy_grid, valid_grid))
    else:
        x_spec, y_spec = range_specs
        x_values = np.linspace(x_spec.minimum_ev, x_spec.maximum_ev, int(x_spec.points))
        y_values = np.linspace(y_spec.minimum_ev, y_spec.maximum_ev, int(y_spec.points))
        energy_grid = np.full((len(y_values), len(x_values), len(rows)), np.nan)
        valid_grid = np.zeros((len(y_values), len(x_values)), dtype=bool)
        stable_counts: Counter[int] = Counter()
        for iy, y_value in enumerate(y_values):
            for ix, x_value in enumerate(x_values):
                delta = delta_fixed.copy()
                delta[labels.index(x_spec.label)] = x_value
                delta[labels.index(y_spec.label)] = y_value
                valid, failed = point_valid(delta)
                valid_grid[iy, ix] = valid
                stable_index = -1
                minimum = None
                if valid:
                    energy_grid[iy, ix] = evaluate(delta)
                    stable_index = int(np.argmin(energy_grid[iy, ix]))
                    stable_counts[stable_index] += 1
                    minimum = float(np.min(energy_grid[iy, ix]))
                grid_rows.append({"x_index": ix, "y_index": iy, f"delta_mu_{x_spec.label}_ev": float(x_value), f"delta_mu_{y_spec.label}_ev": float(y_value), "valid": valid, "violated_constraints": failed, "candidate_delta_gamma_ev_per_a2": {row["label"]: float(energy_grid[iy, ix, j]) for j, row in enumerate(rows)} if valid else {}, "stable_candidate": rows[stable_index]["label"] if stable_index >= 0 else "", "minimum_delta_gamma_ev_per_a2": minimum})
        stable_regions = [{"candidate": rows[index]["label"], "grid_point_count": count} for index, count in sorted(stable_counts.items())]
        plot_files.extend(_plot_2d(outdir, x_spec.label, y_spec.label, x_values, y_values, [row["label"] for row in rows], energy_grid, valid_grid))

    files = {
        "input_audit": str(outdir / "input_audit.json"),
        "chemical_potential_model": str(outdir / "chemical_potential_model.json"),
        "results_csv": str(outdir / "energy_results.csv"),
        "results_json": str(outdir / "energy_results.json"),
        "grid_csv": str(outdir / "chemical_potential_grid.csv"),
        "stable_regions_csv": str(outdir / "stable_phase_regions.csv"),
        "skipped_csv": str(outdir / "skipped_results.csv"),
        "plots": plot_files,
    }
    audit = {
        "substrate_bulk": substrate,
        "clean_surface": clean,
        "candidates": candidate_records,
        "accepted_unconverged": sorted(accepted),
        "surface_policy": asdict(surface_policy),
        "neutral_charge": int(charge),
    }
    chemical_model = {
        "mode": mode,
        "elements": elements,
        "reservoirs": reservoir_records,
        "basis_matrix_elements_by_reservoir": basis.tolist(),
        "fixed_delta_mu_ev": {label: float(value) for label, value in zip(labels, delta_fixed)},
        "ranges": [asdict(spec) for spec in range_specs],
        "constraints": [{"label": item["label"], "coefficients": {label: float(value) for label, value in zip(labels, item["a"])}, "rhs_ev": float(item["b"])} for item in inequalities],
        "competing_phases": competing_records,
        "external_thermochemical_corrections": bool(np.any(np.abs(delta_fixed) > 1.0e-12)),
    }
    payload = {
        "task_type": "results.surface_thermodynamics",
        "theory": {
            "surface_excess": "Omega = E_slab - sum_i N_i mu_i",
            "relative": "DeltaOmega = E_candidate - s E_clean - sum_r xi_r mu_r",
            "gamma_average": "Omega / (N_surface A)",
            "temperature_model": "0 K VASP E0 plus user-supplied Delta mu corrections",
        },
        "output_directory": str(outdir),
        "surface_policy": asdict(surface_policy),
        "reservoirs": reservoir_records,
        "chemical_potential_mode": mode,
        "gamma_clean_ev_per_a2_at_fixed_reference": gamma_clean,
        "gamma_clean_j_per_m2_at_fixed_reference": gamma_clean * EV_A2_TO_J_M2,
        "results": rows,
        "skipped": skipped,
        "stable_phase_regions": stable_regions,
        "files": files,
    }
    write_workflow_json(Path(files["input_audit"]), audit)
    write_workflow_json(Path(files["chemical_potential_model"]), chemical_model)
    write_workflow_json(Path(files["results_json"]), payload)
    _write_csv(Path(files["results_csv"]), rows)
    _write_csv(Path(files["grid_csv"]), grid_rows)
    _write_csv(Path(files["stable_regions_csv"]), stable_regions)
    _write_csv(Path(files["skipped_csv"]), skipped)
    latest = project.path("analysis", "adsorption_surface_energies", "latest.json")
    write_workflow_json(latest, {"output_directory": str(outdir), "results_json": files["results_json"], "created_at": timestamp})
    payload["files"]["latest"] = str(latest)
    write_workflow_json(Path(files["results_json"]), payload)
    return payload
