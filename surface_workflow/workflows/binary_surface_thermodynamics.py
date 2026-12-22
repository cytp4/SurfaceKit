"""Element-guided references for menu 09->05; the general thermodynamic API is unchanged."""
from __future__ import annotations

import json
import csv
import math
import os
from functools import reduce
from math import gcd
from pathlib import Path

from ase.data import atomic_numbers
from ase.formula import Formula

from ..summary import write_workflow_json
from .bulk_archive import calculation_encut
from .results import (
    EV_A2_TO_J_M2, ChemicalPotentialRange, ReservoirReference, SurfaceReferencePolicy,
    analyze_surface_thermodynamics,
)
from .surface_thermodynamics import _write_csv
from .surface_energy_reporting import (
    inspect_analysis_result as inspect_vasp_result, adsorption_average, plot_fixed as _plot_fixed, plot_phase_1d,
)


def element_symbols(text: str) -> tuple[str, ...]:
    """Accept symbols separated by spaces/commas, or a chemical formula."""
    try:
        symbols = tuple(sorted(Formula(text.replace(",", "").replace(" ", "")).count()))
    except (ValueError, TypeError) as exc:
        raise ValueError("Enter element symbols or a chemical formula, for example Au or Cu2Te.") from exc
    if not symbols or any(symbol not in atomic_numbers for symbol in symbols):
        raise ValueError("Unknown or empty element selection.")
    return symbols


def discover_energy_references(root: str | Path, elements, *, exact=True, recursive=True) -> list[dict]:
    """Find calculated POSCAR/CONTCAR workdirs, including root; never infer composition from names."""
    root = Path(root).expanduser().resolve()
    if root.is_file():
        root = root.parent
    if not root.is_dir():
        return []
    wanted = set(elements)
    records = []
    for folder, dirs, files in os.walk(root):
        dirs[:] = sorted(d for d in dirs if d not in {".git", ".venv", "__pycache__"})
        if not recursive:
            dirs[:] = []
        if not ({"POSCAR", "CONTCAR"} & set(files)) or not ({"OUTCAR", "OSZICAR"} & set(files)):
            continue
        record = inspect_vasp_result(folder, "discovered")
        present = set(record["composition"])
        if not record["usable"] or not (present == wanted if exact else present <= wanted):
            continue
        try:
            record["encut"] = calculation_encut(folder)
        except ValueError as exc:
            record["encut"] = {"value_eV": None, "warnings": [str(exc)]}
        records.append(record)
    return sorted(records, key=lambda r: (not r["converged"], float(r["energy"]) / r["atom_count"], r["workdir"]))


def matching_encut(record, value) -> bool:
    actual = record.get("encut", {}).get("value_eV")
    return actual is not None and value is not None and math.isclose(actual, value, rel_tol=0, abs_tol=1e-6)


def common_encuts(pools: list[list[dict]]) -> list[float]:
    if not pools:
        return []
    values = {row["encut"]["value_eV"] for row in pools[0] if row["encut"]["value_eV"] is not None}
    return sorted(v for v in values if all(any(matching_encut(row, v) for row in pool) for pool in pools[1:]))


def encut_audit(paths) -> dict:
    records = []
    for path in dict.fromkeys(str(Path(p).resolve()) for p in paths):
        try:
            encut = calculation_encut(path)
        except ValueError as exc:
            encut = {"value_eV": None, "warnings": [str(exc)]}
        records.append({"workdir": path, "encut": encut})
    reference = records[0]["encut"]["value_eV"] if records else None
    return {"consistent": bool(records) and all(matching_encut(r, reference) for r in records),
            "reference_encut_ev": reference, "records": records}


def binary_limits(a: dict, b: dict, compound: dict, adsorbate: str) -> dict:
    if set(b["composition"]) != {adsorbate} or len(a["composition"]) != 1:
        raise ValueError("Rich/poor bounds require two pure-element references.")
    substrate = next(iter(a["composition"]))
    if substrate == adsorbate or set(compound["composition"]) != {substrate, adsorbate}:
        raise ValueError("Select a binary compound containing exactly the substrate and adsorbate elements.")
    units = reduce(gcd, compound["composition"].values())
    x, y = (compound["composition"][s] // units for s in (substrate, adsorbate))
    mu_a = float(a["energy"]) / a["atom_count"]
    mu_b = float(b["energy"]) / b["atom_count"]
    g = float(compound["energy"]) / units
    formation = g - x * mu_a - y * mu_b
    if formation > 1e-8:
        raise ValueError(f"Selected compound is unstable against the elemental references: Delta Hf={formation:.8g} eV/formula > 0; no rich/poor interval exists.")
    formation = min(formation, 0.0)
    return {"substrate_element": substrate, "adsorbate_element": adsorbate,
            "formula": {substrate: x, adsorbate: y}, "formula_units_in_cell": units,
            "compound_energy_ev_per_formula": g, "mu_a_bulk_ev_per_atom": mu_a,
            "mu_b_bulk_ev_per_atom": mu_b, "formation_energy_ev_per_formula": formation,
            "delta_mu_b_poor_ev": formation / y, "delta_mu_b_rich_ev": 0.0,
            "mu_b_poor_ev_per_atom": mu_b + formation / y, "mu_b_rich_ev_per_atom": mu_b,
            "equilibrium": "x*mu_A + y*mu_B = g(A_x B_y); Delta mu_A = (Delta Hf-y*Delta mu_B)/x",
            "scope": "Selected compound equilibrium and elemental precipitation bounds; additional competing phases can narrow this interval."}


def analyze_element_guided_surface(project, *, elemental_a, elemental_b, adsorbate_element,
                                   clean_surface, candidate_workdirs, compound=None,
                                   mode="rich", surface_policy=SurfaceReferencePolicy(),
                                   points=201, accepted_unconverged=(), allow_encut_mismatch=False):
    """Fixed elemental-rich reference, or binary-compound equilibrium (rich/poor/scan).

    The compound + elemental B are an independent reservoir basis. Elemental A
    is a precipitation constraint, NOT a third independent reservoir.
    """
    if mode not in {"rich", "poor", "scan_1d"}:
        raise ValueError("This guided workflow supports rich, poor and binary scan_1d only.")
    paths = [elemental_a, elemental_b] + ([compound] if compound else [])
    candidates = list(candidate_workdirs)
    ignored=[]
    good=[]
    for p in candidates:
        r=inspect_vasp_result(p,"candidate")
        if r["usable"] and r["converged"]:
            good.append(p)
        else:
            ignored.append({"workdir":str(Path(p).resolve()),"reason":"unusable or unconverged/unconfirmed: automatically excluded"})
    candidates=good
    # Include the bare surface in the stability envelope, not just adsorbed phases.
    if str(Path(clean_surface).resolve()) not in {str(Path(p).resolve()) for p in candidates}:
        candidates.insert(0, clean_surface)
    audit = encut_audit(paths + [clean_surface] + candidates)
    if not audit["consistent"] and not allow_encut_mismatch:
        raise ValueError("ENCUT mismatch or missing ENCUT; explicit approval is required before analysis.")
    audit["mismatch_explicitly_accepted"] = bool(not audit["consistent"] and allow_encut_mismatch)
    accepted = set()  # Guided analysis never includes unconfirmed results, even via legacy keyword.
    refs = [inspect_vasp_result(p, "bulk_reference") for p in paths]
    for r in refs:
        if not r["usable"] or not r["converged"]:
            raise ValueError(f"Bulk reference has no usable converged E0: {r['workdir']}")
    if len(refs[0]["composition"]) != 1 or set(refs[1]["composition"]) != {adsorbate_element}:
        raise ValueError("Select pure substrate and pure adsorbate elemental references.")
    allowed = set(refs[0]["composition"]) | {adsorbate_element}
    if len(allowed) != 2:
        raise ValueError("This guided workflow currently requires two distinct elements.")
    for p in [clean_surface] + candidates:
        if not set(inspect_vasp_result(p, "surface")["composition"]) <= allowed:
            raise ValueError(f"More than the selected two elements in {p}; multicomponent guidance is deferred.")
    model = binary_limits(*refs, adsorbate_element) if compound else {
        "adsorbate_element": adsorbate_element, "delta_mu_b_rich_ev": 0.0,
        "mu_b_rich_ev_per_atom": float(refs[1]["energy"]) / refs[1]["atom_count"],
        "scope": "Independent pure-element reservoirs; not a binary-compound equilibrium scan."}
    if mode != "rich" and compound is None:
        raise ValueError("A compound reference is required to derive the poor endpoint.")
    if mode == "scan_1d" and model["delta_mu_b_poor_ev"] >= -1e-12:
        raise ValueError("Zero-width rich/poor interval; use fixed rich mode instead.")
    ranges = [ChemicalPotentialRange(adsorbate_element, model["delta_mu_b_poor_ev"], 0.0, points)] if mode == "scan_1d" else []
    payload = analyze_surface_thermodynamics(
        project, substrate_bulk=compound or elemental_a, clean_surface=clean_surface,
        candidate_workdirs=candidates, reservoirs=[ReservoirReference(adsorbate_element, elemental_b)],
        surface_policy=surface_policy, chemical_potential_mode="scan_1d" if mode == "scan_1d" else "fixed",
        chemical_potential_ranges=ranges,
        fixed_delta_mu={adsorbate_element: model["delta_mu_b_poor_ev"] if mode == "poor" else 0.0},
        competing_phases=[elemental_a] if compound else [], accepted_unconverged=accepted,
        _result_inspector=inspect_vasp_result, _compact_plots=True,
    )
    payload["skipped"].extend(ignored)
    _write_csv(Path(payload["files"]["skipped_csv"]),payload["skipped"])
    a_element=next(iter(refs[0]["composition"]))
    mu_a_bulk=float(refs[0]["energy"])/refs[0]["atom_count"]
    def corrected_average(row, delta):
        return adsorption_average(row,adsorbate_element,0.,substrate_element=a_element,
                                  substrate_mu=mu_a_bulk,adsorbate_mu=model["mu_b_rich_ev_per_atom"]+delta)
    for row in payload["results"]:
        row.update(corrected_average(row,model["delta_mu_b_poor_ev"] if mode=="poor" else 0.))
        row["adsorption_energy_reference"] = "poor" if mode == "poor" else "rich"
    _write_csv(Path(payload["files"]["results_csv"]), payload["results"])
    if mode != "scan_1d":
        payload["files"]["plots"].extend(_plot_fixed(Path(payload["output_directory"]),payload["results"],"0 K neutral surface thermodynamics"))
    # Endpoint tables/plots are produced from exactly the same reservoir basis,
    # without rerunning discovery, re-fitting energies, or changing the clean reference.
    endpoints = {}
    for name, delta in ([('poor', model['delta_mu_b_poor_ev']), ('rich', 0.0)] if compound else [('rich', 0.0)]):
        mu = {r["label"]: r["mu0_ev_per_formula"] + (delta if r["label"] == adsorbate_element else 0.0) for r in payload["reservoirs"]}
        clean = inspect_vasp_result(clean_surface, "clean")
        mu_b = model["mu_b_rich_ev_per_atom"] + delta
        if compound:
            a = model["substrate_element"]
            mu_a = (model["compound_energy_ev_per_formula"] - model["formula"][adsorbate_element] * mu_b) / model["formula"][a]
        else:
            a = next(iter(refs[0]["composition"]))
            mu_a = float(refs[0]["energy"]) / refs[0]["atom_count"]
        gamma_clean = (clean["energy"] - clean["composition"].get(a, 0)*mu_a - clean["composition"].get(adsorbate_element, 0)*mu_b) / (surface_policy.slab_surface_count*clean["surface_area_a2"])
        rows = []
        for source in payload["results"]:
            row = dict(source)
            omega = row["base_energy_difference_ev"] - sum(v*mu[k] for k,v in row["reservoir_reaction_coefficients"].items())
            average = (row["energy_ev"] - sum(v*mu[k] for k,v in row["candidate_reservoir_coefficients"].items())) / (surface_policy.slab_surface_count*row["surface_area_a2"])
            relative = omega / (surface_policy.affected_face_count*row["surface_area_a2"])
            exchange = row["delta_composition"]
            count = abs(next(iter(exchange.values()))) if len(exchange) == 1 else None
            row.update(delta_mu_b_ev=delta, mu_a_ev_per_atom=mu_a, mu_b_ev_per_atom=mu_b,
                       delta_omega_ev=omega, delta_gamma_ev_per_a2=relative,
                       delta_gamma_j_per_m2=relative*EV_A2_TO_J_M2,
                       gamma_average_ev_per_a2=average, gamma_clean_ev_per_a2=gamma_clean,
                       gamma_average_j_per_m2=average*EV_A2_TO_J_M2,
                       gamma_target_ev_per_a2=gamma_clean+relative if surface_policy.mode == "equivalent_symmetric" else None,
                       exchange_unit_count=count, energy_per_exchange_unit_ev=omega/count if count else None,
                       exchange_kind=("adsorption" if next(iter(exchange.values())) > 0 else "vacancy") if count else None)
            row["gamma_target_j_per_m2"] = row["gamma_target_ev_per_a2"]*EV_A2_TO_J_M2 if row["gamma_target_ev_per_a2"] is not None else None
            row.update(corrected_average(row,delta))
            row["adsorption_energy_reference"] = name
            # Do not inherit reference-point fields into a different endpoint table.
            row = {k:v for k,v in row.items() if not k.endswith("_at_reference")}
            rows.append(row)
        folder = Path(payload["output_directory"]) / name
        folder.mkdir()
        _write_csv(folder / "energy_results.csv", rows)
        write_workflow_json(folder / "energy_results.json", rows)
        warning = " | ENCUT mismatch ACCEPTED" if audit["mismatch_explicitly_accepted"] else ""
        payload["files"]["plots"].extend(_plot_fixed(folder, rows, f"{adsorbate_element}-{name}: Delta mu={delta:.6g} eV/atom{warning}"))
        minimum = min(r["delta_gamma_ev_per_a2"] for r in rows)
        endpoints[name] = {"delta_mu_b_ev": delta, "results": rows, "directory": str(folder),
                           "stable_candidates": [r["label"] for r in rows if abs(r["delta_gamma_ev_per_a2"]-minimum)<1e-10]}
    payload.update(binary_reference_model=model, encut_audit=audit, endpoints=endpoints,
                   reference_warning="Matching ENCUT is necessary, not sufficient: also check XC, POTCAR, magnetic state and convergence.")
    if mode == "scan_1d":
        grid_path = Path(payload["files"]["grid_csv"])
        with grid_path.open(encoding="utf-8", newline="") as handle:
            grid = list(csv.DictReader(handle))
        for point in grid:
            gamma = json.loads(point["candidate_delta_gamma_ev_per_a2"])
            point["candidate_adsorption_energy_ev_per_adsorbate"] = {
                str(r["structure_id"]): corrected_average(r,float(point[f"delta_mu_{adsorbate_element}_ev"]))["adsorption_energy_ev_per_adsorbate"]
                for r in payload["results"] if r["label"] in gamma}
        _write_csv(grid_path, grid)
        import numpy as np
        ads_rows=[r for r in payload["results"] if r["adsorbate_count"]>0]
        if ads_rows:
            values=np.array([float(p[f"delta_mu_{adsorbate_element}_ev"]) for p in grid])
            valid=np.array([str(p["valid"]).lower()=="true" for p in grid])
            energies=np.array([[corrected_average(r,v)["adsorption_energy_ev_per_adsorbate"] for r in ads_rows] for v in values])
            payload["files"]["plots"].extend(plot_phase_1d(Path(payload["output_directory"]),adsorbate_element,values,ads_rows,energies,valid,average=True))
    payload["adsorption_energy_convention"]="Elemental substrate bulk compensation is used for per-adsorbate energies; compound-equilibrium surface grand potentials are separate quantities."
    envelope_path=Path(payload["output_directory"])/"minimum_envelope_structures.json"
    if envelope_path.is_file():
        payload["minimum_envelope_regions"]=json.loads(envelope_path.read_text(encoding="utf-8"))
        payload["files"]["minimum_envelope_json"]=str(envelope_path)
        payload["files"]["minimum_envelope_csv"]=str(envelope_path.with_suffix(".csv"))
    payload["parser_diagnostics"] = [
        {"workdir":str(p),"diagnostics":record["parser_diagnostics"]}
        for p in dict.fromkeys(map(str,paths+[clean_surface]+candidates+[r["workdir"] for r in ignored]))
        if (record := inspect_vasp_result(p,"audit"))["parser_diagnostics"]]
    for key in ("input_audit", "chemical_potential_model"):
        path = Path(payload["files"][key])
        document = json.loads(path.read_text(encoding="utf-8"))
        document.update(binary_reference_model=model, encut_audit=audit, parser_diagnostics=payload["parser_diagnostics"])
        write_workflow_json(path, document)
    write_workflow_json(Path(payload["files"]["results_json"]), payload)
    return payload
