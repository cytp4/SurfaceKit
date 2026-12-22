from __future__ import annotations

import csv
import math
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from ..project import Project
from ..summary import append_summary_csv, write_workflow_json


ENERGY_RE = re.compile(r"free\s+energy\s+TOTEN\s+=\s+([-+]?\d+(?:\.\d+)?)", re.IGNORECASE)
OSZICAR_E0_RE = re.compile(r"E0=\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)")
OUTCAR_E0_RE = re.compile(
    r"energy\s*\(sigma->0\)\s*=\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)",
    re.IGNORECASE,
)
EV_A2_TO_J_M2 = 16.02176634


@dataclass(frozen=True)
class ReservoirReference:
    """One independent atom/molecule/compound reservoir used in reactions."""

    label: str
    workdir: str | Path
    delta_mu_ev: float = 0.0


@dataclass(frozen=True)
class ChemicalPotentialRange:
    label: str
    minimum_ev: float
    maximum_ev: float
    points: int = 201


@dataclass(frozen=True)
class SurfaceReferencePolicy:
    mode: str = "equivalent_symmetric"
    slab_surface_count: int = 2
    affected_face_count: int = 1


def extract_outcar_energy(outcar: str | Path) -> float | None:
    text = Path(outcar).read_text(encoding="utf-8", errors="ignore")
    matches = ENERGY_RE.findall(text)
    return float(matches[-1]) if matches else None


def extract_vasp_e0(workdir: str | Path) -> tuple[float | None, str | None]:
    """Return one consistent zero-temperature VASP energy and its source."""
    directory = Path(workdir)
    oszicar = directory / "OSZICAR"
    if oszicar.is_file():
        matches = OSZICAR_E0_RE.findall(oszicar.read_text(encoding="utf-8", errors="ignore"))
        if matches:
            return float(matches[-1]), "OSZICAR:E0"
    outcar = directory / "OUTCAR"
    if outcar.is_file():
        matches = OUTCAR_E0_RE.findall(outcar.read_text(encoding="utf-8", errors="ignore"))
        if matches:
            return float(matches[-1]), "OUTCAR:energy(sigma->0)"
    return None, None


def _read_structure_with_fallback(workdir: Path) -> tuple[Any | None, str | None, list[str]]:
    from pymatgen.core import Structure

    warnings: list[str] = []
    contcar = workdir / "CONTCAR"
    if contcar.is_file() and contcar.stat().st_size:
        try:
            return Structure.from_file(str(contcar)), "CONTCAR", warnings
        except Exception as exc:
            warnings.append(f"Could not read CONTCAR; used POSCAR instead: {exc}")
    else:
        warnings.append("CONTCAR not found; used POSCAR instead.")
    poscar = workdir / "POSCAR"
    if poscar.is_file() and poscar.stat().st_size:
        try:
            return Structure.from_file(str(poscar)), "POSCAR", warnings
        except Exception as exc:
            warnings.append(f"Could not read POSCAR: {exc}")
    return None, None, warnings


def _structure_composition(structure: Any) -> dict[str, int]:
    return dict(sorted(Counter(site.specie.symbol for site in structure).items()))


def _surface_area(structure: Any) -> float:
    a = [float(value) for value in structure.lattice.matrix[0]]
    b = [float(value) for value in structure.lattice.matrix[1]]
    cross = (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )
    return math.sqrt(sum(value * value for value in cross))


def _vasprun_convergence(workdir: Path) -> tuple[bool | None, str | None]:
    path = workdir / "vasprun.xml"
    if not path.is_file():
        return None, None
    try:
        from pymatgen.io.vasp.outputs import Vasprun

        run = Vasprun(
            str(path),
            parse_dos=False,
            parse_eigen=False,
            parse_projected_eigen=False,
            exception_on_bad_xml=False,
        )
        return bool(run.converged), "vasprun.xml"
    except Exception:
        return None, None


def inspect_vasp_result(workdir: str | Path, role: str = "result") -> dict[str, Any]:
    """Inspect one result without deciding whether an unconverged value is acceptable."""
    directory = Path(workdir).resolve()
    structure, structure_source, warnings = _read_structure_with_fallback(directory)
    energy, energy_source = extract_vasp_e0(directory)
    converged, convergence_source = _vasprun_convergence(directory)
    if converged is None:
        outcar = directory / "OUTCAR"
        text = outcar.read_text(encoding="utf-8", errors="ignore").lower() if outcar.is_file() else ""
        converged = "reached required accuracy" in text
        convergence_source = "OUTCAR:reached required accuracy" if outcar.is_file() else "missing OUTCAR"
        reason = "reached required accuracy" if converged else "convergence was not confirmed"
    else:
        reason = "vasprun.xml reports converged" if converged else "vasprun.xml reports unconverged"

    composition = _structure_composition(structure) if structure is not None else {}
    area = _surface_area(structure) if structure is not None else None
    usable = structure is not None and energy is not None
    if structure is None:
        warnings.append("No readable CONTCAR or POSCAR was found.")
    if energy is None:
        warnings.append("No E0 was found in OSZICAR or OUTCAR.")
    return {
        "role": role,
        "workdir": str(directory),
        "converged": bool(converged),
        "convergence_source": convergence_source,
        "convergence_reason": reason,
        "usable": usable,
        "energy": energy,
        "energy_source": energy_source,
        "structure_source": structure_source,
        "composition": composition,
        "formula": structure.composition.reduced_formula if structure is not None else "",
        "atom_count": len(structure) if structure is not None else 0,
        "surface_area_a2": area,
        "lattice_a": [float(value) for value in structure.lattice.matrix[0]] if structure is not None else None,
        "lattice_b": [float(value) for value in structure.lattice.matrix[1]] if structure is not None else None,
        "warnings": warnings,
    }


def inspect_adsorption_energy_inputs(
    substrate_bulk: str | Path,
    clean_surface: str | Path,
    adsorbate_bulk: str | Path,
    adsorption_workdirs: Iterable[str | Path],
) -> list[dict[str, Any]]:
    records = [
        inspect_vasp_result(substrate_bulk, "substrate_bulk"),
        inspect_vasp_result(clean_surface, "clean_surface"),
        inspect_vasp_result(adsorbate_bulk, "adsorbate_bulk"),
    ]
    records.extend(inspect_vasp_result(path, "adsorption") for path in adsorption_workdirs)
    return records


def _same_inplane_cell(reference: dict[str, Any], candidate: dict[str, Any]) -> bool:
    for key in ("lattice_a", "lattice_b"):
        left = reference.get(key)
        right = candidate.get(key)
        if not isinstance(left, list) or not isinstance(right, list) or len(left) != len(right):
            return False
        for a, b in zip(left, right):
            if not math.isclose(float(a), float(b), rel_tol=1e-5, abs_tol=1e-6):
                return False
    return math.isclose(
        float(reference.get("surface_area_a2") or 0.0),
        float(candidate.get("surface_area_a2") or 0.0),
        rel_tol=1e-5,
        abs_tol=1e-6,
    )


def _bulk_scale_for_surface(bulk: dict[str, int], surface: dict[str, int]) -> tuple[float | None, str]:
    if not bulk or set(bulk) != set(surface):
        return None, "clean-surface elements do not match the substrate bulk"
    scales = [surface[element] / bulk[element] for element in sorted(bulk) if bulk[element] > 0]
    if not scales or any(not math.isclose(value, scales[0], rel_tol=1e-10, abs_tol=1e-10) for value in scales[1:]):
        return None, "clean-surface composition is not proportional to the substrate bulk"
    return scales[0], ""


def _write_adsorption_energy_csv(path: Path, rows: list[dict[str, Any]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "workdir", "status", "reason", "converged", "accepted_unconverged", "energy_ev", "energy_source",
        "structure_source", "formula", "composition", "adsorbate_element", "adsorbate_count", "adsorbate_mu_ev",
        "delta_e_ads_ev", "adsorption_energy_ev_per_adsorbate", "adsorption_energy_ev_per_a2",
        "surface_area_a2", "adsorbed_face_count", "slab_surface_count", "gamma_clean_ev_per_a2",
        "gamma_adsorbed_ev_per_a2", "surface_energy_available", "surface_energy_reason", "warnings",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            output = dict(row)
            output["composition"] = ";".join(f"{key}:{value}" for key, value in row.get("composition", {}).items())
            output["warnings"] = " | ".join(str(item) for item in row.get("warnings", []))
            writer.writerow(output)
    return path


def analyze_adsorption_energies(
    project: Project,
    substrate_bulk: str | Path,
    clean_surface: str | Path,
    adsorbate_bulk: str | Path,
    adsorption_workdirs: Iterable[str | Path],
    adsorbate_element: str,
    adsorbed_face_count: int = 1,
    slab_surface_count: int = 2,
    accepted_unconverged: Iterable[str | Path] | None = None,
) -> dict[str, Any]:
    """Calculate adsorption energies and, when defined, stoichiometric surface energies."""
    element = adsorbate_element.strip()
    if not element:
        raise ValueError("Adsorbate element cannot be empty.")
    if int(adsorbed_face_count) <= 0 or int(slab_surface_count) <= 0:
        raise ValueError("Adsorbed-face and slab-surface counts must be positive integers.")
    accepted = {str(Path(path).resolve()) for path in (accepted_unconverged or [])}
    records = inspect_adsorption_energy_inputs(substrate_bulk, clean_surface, adsorbate_bulk, adsorption_workdirs)
    for record in records:
        record["accepted_unconverged"] = bool(not record["converged"] and record["workdir"] in accepted)
        record["included"] = bool(record["usable"] and (record["converged"] or record["accepted_unconverged"]))

    references = {record["role"]: record for record in records[:3]}
    missing = [role for role, record in references.items() if not record["included"]]
    if missing:
        raise ValueError("Insufficient usable reference data: " + ", ".join(missing))
    substrate = references["substrate_bulk"]
    clean = references["clean_surface"]
    ads_bulk = references["adsorbate_bulk"]
    ads_composition = dict(ads_bulk["composition"])
    if set(ads_composition) != {element}:
        raise ValueError(f"Adsorbate bulk must contain only {element}; found {ads_composition}.")
    ads_bulk_count = int(ads_composition[element])
    if ads_bulk_count <= 0:
        raise ValueError("Adsorbate bulk contains no adsorbate atoms.")
    adsorbate_mu = float(ads_bulk["energy"]) / ads_bulk_count
    clean_composition = dict(clean["composition"])
    clean_area = float(clean["surface_area_a2"])
    scale, surface_energy_reason = _bulk_scale_for_surface(dict(substrate["composition"]), clean_composition)
    surface_energy_available = scale is not None
    gamma_clean = None
    if scale is not None:
        gamma_clean = (
            float(clean["energy"]) - float(scale) * float(substrate["energy"])
        ) / (int(slab_surface_count) * clean_area)

    result_rows: list[dict[str, Any]] = []
    skipped_rows: list[dict[str, Any]] = []
    for record in records[3:]:
        base = {
            "workdir": record["workdir"],
            "converged": record["converged"],
            "accepted_unconverged": record["accepted_unconverged"],
            "energy_ev": record["energy"],
            "energy_source": record["energy_source"],
            "structure_source": record["structure_source"],
            "formula": record["formula"],
            "composition": record["composition"],
            "adsorbate_element": element,
            "surface_area_a2": clean_area,
            "adsorbed_face_count": int(adsorbed_face_count),
            "slab_surface_count": int(slab_surface_count),
            "warnings": record["warnings"],
        }
        if not record["included"]:
            skipped_rows.append({**base, "status": "skipped", "reason": "unusable or unconverged result was not accepted"})
            continue
        composition = dict(record["composition"])
        delta = {key: composition.get(key, 0) - clean_composition.get(key, 0) for key in set(composition) | set(clean_composition)}
        adsorbate_count = int(delta.pop(element, 0))
        other_changes = {key: value for key, value in delta.items() if value != 0}
        if adsorbate_count <= 0 or other_changes:
            skipped_rows.append(
                {
                    **base,
                    "status": "skipped",
                    "reason": f"composition must equal clean surface plus a positive number of {element}; other changes={other_changes}",
                    "adsorbate_count": adsorbate_count,
                }
            )
            continue
        if not _same_inplane_cell(clean, record):
            skipped_rows.append({**base, "status": "skipped", "reason": "in-plane lattice differs from the clean surface", "adsorbate_count": adsorbate_count})
            continue
        delta_e = float(record["energy"]) - float(clean["energy"]) - adsorbate_count * adsorbate_mu
        gamma_adsorbed = None
        if scale is not None:
            gamma_adsorbed = (
                float(record["energy"]) - float(scale) * float(substrate["energy"]) - adsorbate_count * adsorbate_mu
            ) / (int(slab_surface_count) * clean_area)
        result_rows.append(
            {
                **base,
                "status": "calculated",
                "reason": "",
                "adsorbate_count": adsorbate_count,
                "adsorbate_mu_ev": adsorbate_mu,
                "delta_e_ads_ev": delta_e,
                "adsorption_energy_ev_per_adsorbate": delta_e / adsorbate_count,
                "adsorption_energy_ev_per_a2": delta_e / (int(adsorbed_face_count) * clean_area),
                "gamma_clean_ev_per_a2": gamma_clean,
                "gamma_adsorbed_ev_per_a2": gamma_adsorbed,
                "surface_energy_available": surface_energy_available,
                "surface_energy_reason": surface_energy_reason,
            }
        )
    if not result_rows:
        reasons = "; ".join(f"{row['workdir']}: {row['reason']}" for row in skipped_rows)
        detail = f" Details: {reasons}" if reasons else ""
        raise ValueError("No adsorption workdir remains calculable after convergence and compatibility checks." + detail)

    outdir = project.path("analysis", "adsorption_energies")
    json_path = outdir / "adsorption_energy_results.json"
    csv_path = outdir / "adsorption_energy_results.csv"
    payload = {
        "task_type": "results.adsorption_energies",
        "adsorbate_element": element,
        "adsorbed_face_count": int(adsorbed_face_count),
        "slab_surface_count": int(slab_surface_count),
        "substrate_bulk": substrate,
        "clean_surface": clean,
        "adsorbate_bulk": ads_bulk,
        "adsorbate_mu_ev": adsorbate_mu,
        "surface_area_a2": clean_area,
        "substrate_bulk_scale": scale,
        "surface_energy_available": surface_energy_available,
        "surface_energy_reason": surface_energy_reason,
        "gamma_clean_ev_per_a2": gamma_clean,
        "accepted_unconverged": sorted(accepted),
        "results": result_rows,
        "skipped": skipped_rows,
        "files": {"json": str(json_path), "csv": str(csv_path)},
    }
    _write_adsorption_energy_csv(csv_path, result_rows + skipped_rows)
    write_workflow_json(json_path, payload)
    return payload


def analyze_surface_thermodynamics(*args: Any, **kwargs: Any) -> dict[str, Any]:
    """Lazy public entry point for the general neutral-surface thermodynamics analyzer."""
    from .surface_thermodynamics import analyze_surface_thermodynamics as implementation

    return implementation(*args, **kwargs)


def summarize_results(project: Project, root: str | Path | None = None) -> dict[str, object]:
    project.ensure_layout()
    scan_root = Path(root).resolve() if root else project.root
    rows: list[dict[str, object]] = []
    for outcar in scan_root.rglob("OUTCAR"):
        energy = extract_outcar_energy(outcar)
        rows.append({"outcar": str(outcar), "workdir": str(outcar.parent), "energy": energy})
    out_json = project.path("analysis", "results_summary.json")
    out_csv = project.path("analysis", "results_summary.csv")
    payload = {"task_type": "results.summarize", "root": scan_root, "count": len(rows), "results": rows}
    write_workflow_json(out_json, payload)
    for row in rows:
        append_summary_csv(out_csv, row)
    db = project.db()
    db.record_task("results.summarize", "results_summary", "analyzed", input_path=scan_root, output_path=out_json, metrics={"count": len(rows)})
    db.close()
    return payload
