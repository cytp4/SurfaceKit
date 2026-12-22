from __future__ import annotations

import csv
import hashlib
import heapq
import importlib.util
import json
import math
import re
import sqlite3
import sys
import time
from dataclasses import asdict, dataclass, is_dataclass, replace
from pathlib import Path
from typing import Any, Callable, Iterator, Sequence
from itertools import combinations, product

import numpy as np

from ..parsing import parse_elements, parse_miller_index
from ..project import Project
from ..summary import write_workflow_json
from .adsorption import resolve_slab_supercell_info
from .surface import (
    apply_surface_supercell_2d_matrix,
    assert_supercell_matches_preview,
    format_supercell_dir_label,
    generate_surface_slabs,
    resolve_project_path,
)
from ..legacy import runtime_resource_root


ProgressCallback = Callable[[dict[str, Any]], None]


@dataclass(frozen=True)
class CountSpec:
    """Normalised finite count request used by ASU occupancy searches.

    Text forms accepted by :meth:`parse` are ``9``, ``3,6,9``, ``3..12``,
    ``3..12:3`` and ``all``.  Keeping this small value object public lets menu,
    CLI and Python callers share exactly the same count semantics.
    """

    values: tuple[int, ...]
    source: str = "values"

    @classmethod
    def parse(cls, value: "CountSpec | Sequence[int] | str | int", *, maximum: int,
              minimum: int = 1) -> "CountSpec":
        if isinstance(value, cls):
            raw_values = list(value.values); source = value.source
        elif isinstance(value, int):
            raw_values = [value]; source = "single"
        elif isinstance(value, str):
            text = value.strip().lower()
            if text == "all":
                raw_values = list(range(minimum, maximum + 1)); source = "all"
            else:
                raw_values = []; source = "expression"
                for token in re.split(r"[\s,]+", text):
                    if not token:
                        continue
                    match = re.fullmatch(r"(-?\d+)\.\.(-?\d+)(?::(\d+))?", token)
                    if match:
                        lower, upper = int(match.group(1)), int(match.group(2))
                        step = int(match.group(3) or 1)
                        if upper < lower or step < 1:
                            raise ValueError(f"Invalid count interval: {token}.")
                        raw_values.extend(range(lower, upper + 1, step))
                    else:
                        raw_values.append(int(token))
        else:
            raw_values = [int(item) for item in value]; source = "values"
        values = tuple(sorted(set(raw_values)))
        if not values or values[0] < minimum or values[-1] > maximum:
            raise ValueError(f"Count request must contain values within {minimum}..{maximum}.")
        return cls(values=values, source=source)


@dataclass(frozen=True)
class ReferenceFragmentSpec:
    """A connected rigid decorator cut from a periodic reference POSCAR."""

    reference_poscar: str | Path
    label: str | None = None
    atom_count: int | None = None
    composition: dict[str, int] | None = None
    bond_scale: float = 1.35
    max_fragments: int = 100
    anchor_index: int | None = None
    orientation_policy: str = "auto_principal_plane"
    in_plane_angles_deg: tuple[float, ...] = (0.0,)
    allow_normal_flip: bool = False


def _notify(progress: ProgressCallback | None, stage: str, **details: Any) -> None:
    if progress is not None:
        progress({"stage": stage, **details})


def _record_task_or_warning(project: Project, task_type: str, name: str, status: str, **kwargs: Any) -> str:
    try:
        db = project.db()
        try:
            db.record_task(task_type, name, status, **kwargs)
        finally:
            db.close()
        return ""
    except Exception as exc:
        return f"Workflow task record was not written: {exc}"


def _repo_root() -> Path:
    return runtime_resource_root()


def _load_legacy_module(filename: str, module_name: str) -> Any:
    if module_name in sys.modules:
        return sys.modules[module_name]
    path = _repo_root() / filename
    if not path.is_file():
        raise RuntimeError(f"Legacy symmetry implementation not found: {path}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load legacy symmetry implementation: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def _legacy_base() -> Any:
    return _load_legacy_module("surface_symmetry_workflow_special4_fixed_v4.py", "surface_symmetry_base_v4")


def _legacy_ads() -> Any:
    return _load_legacy_module("surface_symmetry_adsorption_v15.py", "surface_symmetry_adsorption_v15")


def _require_structure() -> Any:
    try:
        from pymatgen.core import Structure
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is required for Surface Symmetry / Wallpaper Group. Install it with: python -m pip install pymatgen") from exc
    return Structure


def _to_jsonable(value: Any) -> Any:
    if is_dataclass(value):
        return _to_jsonable(asdict(value))
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _to_jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_to_jsonable(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_to_jsonable(payload), ensure_ascii=False, indent=2), encoding="utf-8")


def _sanitize_token(text: str) -> str:
    token = re.sub(r"[^A-Za-z0-9_.+-]+", "_", str(text).strip())
    return token.strip("_") or "surface"


def _load_slab(project: Project, source: str | Path = "POSCAR", slab_name: str | None = None) -> tuple[Path, Any]:
    Structure = _require_structure()
    base = resolve_project_path(project, source)
    if base.is_dir():
        if slab_name:
            candidates = [base / slab_name, base / f"POSCAR{slab_name}", base / f"POSCAR_{slab_name}"]
            for candidate in candidates:
                if candidate.is_file():
                    return candidate, Structure.from_file(str(candidate))
        poscars = sorted([p for p in base.glob("POSCAR*") if p.is_file()])
        if not poscars:
            raise FileNotFoundError(f"No POSCAR* files found in {base}")
        return poscars[0], Structure.from_file(str(poscars[0]))
    if not base.is_file():
        raise FileNotFoundError(f"POSCAR not found: {base}")
    return base, Structure.from_file(str(base))


def _default_outdir(project: Project, source: Path, output_root: str | Path | None = None) -> Path:
    if output_root:
        return resolve_project_path(project, output_root)
    label = source.stem
    if source.name.upper().startswith("POSCAR"):
        try:
            rel_parent = source.parent.relative_to(project.root)
            if rel_parent.parts:
                label = "__".join(rel_parent.parts[-4:]) or source.stem
        except ValueError:
            if source.parent.name:
                label = source.parent.name
    return project.path("analysis", "surface_symmetry", _sanitize_token(label))


def _prepare_bulk_slab(
    project: Project,
    bulk_poscar: str | Path,
    miller: str = "111",
    layers: str = "6",
    terminations: str = "all",
    symprec: float = 0.01,
    output_root: str | Path | None = None,
) -> Path:
    out_root = resolve_project_path(project, output_root, default=project.path("analysis", "surface_symmetry", "generated_from_bulk")) if output_root else project.path("analysis", "surface_symmetry", "generated_from_bulk")
    hkl = parse_miller_index(miller)
    payload = generate_surface_slabs(
        project,
        poscar=bulk_poscar,
        max_miller=max(1, max(abs(x) for x in hkl)),
        surfaces=miller,
        layers=layers,
        terminations=terminations,
        symprec=symprec,
        prepare_potcar=False,
        output_root=out_root,
    )
    for row in payload.get("rows", []):
        poscar = Path(str(row.get("workdir", ""))) / "POSCAR"
        if poscar.is_file():
            return poscar
    raise RuntimeError("Bulk-mode slab generation did not produce a POSCAR.")


def _write_poscar(path: Path, structure: Any) -> None:
    try:
        from pymatgen.io.vasp import Poscar
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError("pymatgen is required to write POSCAR files.") from exc
    path.parent.mkdir(parents=True, exist_ok=True)
    Poscar(structure).write_file(str(path))


def _prepare_optional_surface_supercell(
    project: Project,
    slab_path: Path,
    slab: Any,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None,
    output_root: str | Path | None = None,
) -> tuple[Path, Any, dict[str, Any]]:
    info = supercell_info or resolve_slab_supercell_info(
        slab,
        mode=supercell_mode,
        diagonal=diagonal,
        matrix2d=matrix2d,
        named_choice=named_choice,
    )
    if not info.get("enabled"):
        return slab_path, slab, info
    assert_supercell_matches_preview(slab, info["matrix2d"], info.get("preview"))
    super_slab = apply_surface_supercell_2d_matrix(slab, info["matrix2d"])
    base_out = _default_outdir(project, slab_path, output_root)
    super_dir = base_out / "supercells" / format_supercell_dir_label(info)
    super_path = super_dir / "POSCAR"
    _write_poscar(super_path, super_slab)
    _write_json(super_dir / "supercell_info.json", {"source_poscar": str(slab_path), "supercell": info})
    return super_path, super_slab, info


def analyze_surface_wallpaper(
    project: Project,
    source: str | Path = "POSCAR",
    slab_name: str | None = None,
    source_mode: str = "slab",
    bulk_miller: str = "111",
    bulk_layers: str = "6",
    bulk_terminations: str = "all",
    symprec: float = 0.01,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None,
    output_root: str | Path | None = None,
) -> dict[str, Any]:
    project.ensure_layout()
    if source_mode.lower().replace("-", "_") in {"bulk", "bulk_mode"}:
        source_path = _prepare_bulk_slab(project, source, miller=bulk_miller, layers=bulk_layers, terminations=bulk_terminations, symprec=symprec, output_root=output_root)
        slab_path, slab = _load_slab(project, source_path)
    else:
        slab_path, slab = _load_slab(project, source, slab_name=slab_name)
    slab_path, slab, supercell_payload = _prepare_optional_surface_supercell(
        project,
        slab_path,
        slab,
        supercell_mode=supercell_mode,
        diagonal=diagonal,
        matrix2d=matrix2d,
        named_choice=named_choice,
        supercell_info=supercell_info,
        output_root=output_root,
    )
    B = _legacy_base()
    surface_info = B.get_surface_2d_info(slab)
    candidates = list(surface_info.wallpaper_candidates)
    metric_candidates = []
    for group in candidates:
        try:
            metric_ok, reports = B.group_metric_compatible(group, slab, surface_info.angle_tag)
            build_ok = False
            error = ""
            try:
                B.build_group_record_for_slab(slab, group)
                build_ok = True
            except Exception as exc:
                error = str(exc)
            metric_candidates.append({"group": group, "metric_ok": bool(metric_ok), "build_ok": build_ok, "metric_reports": reports, "error": error})
        except Exception as exc:
            metric_candidates.append({"group": group, "metric_ok": False, "build_ok": False, "metric_reports": [], "error": str(exc)})
    recommended = next((item["group"] for item in reversed(metric_candidates) if item.get("build_ok")), candidates[-1] if candidates else "p1")
    outdir = _default_outdir(project, slab_path, output_root)
    payload = {
        "task_type": "surface_symmetry.analyze",
        "source_poscar": str(slab_path),
        "output_dir": str(outdir),
        "surface_info": asdict(surface_info),
        "wallpaper_candidates": candidates,
        "metric_candidates": metric_candidates,
        "recommended_parent_group": recommended,
        "source_mode": source_mode,
        "supercell": supercell_payload,
    }
    _write_json(outdir / "wallpaper_analysis.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.analyze", slab_path.name, "created", input_path=slab_path, output_path=outdir / "wallpaper_analysis.json", parameters=_to_jsonable(payload))
    if warning:
        payload["task_record_warning"] = warning
    return _to_jsonable(payload)


def build_asymmetric_unit_bundle(
    project: Project,
    source: str | Path = "POSCAR",
    parent_group: str | None = None,
    slab_name: str | None = None,
    include_subgroups: bool = True,
    output_root: str | Path | None = None,
) -> dict[str, Any]:
    project.ensure_layout()
    slab_path, slab = _load_slab(project, source, slab_name=slab_name)
    B = _legacy_base()
    if not parent_group:
        analysis = analyze_surface_wallpaper(project, source=slab_path, output_root=output_root)
        parent_group = str(analysis["recommended_parent_group"])
    if include_subgroups:
        bundle = B.build_subgroup_bundle_for_slab(slab, parent_group)
    else:
        parent = B.build_group_record_for_slab(slab, parent_group)
        bundle = {"parent_group": parent_group, "surface_info": parent["surface_info"], "parent_result": parent, "candidate_subgroups": []}
    outdir = _default_outdir(project, slab_path, output_root)
    _write_json(outdir / "subgroup_bundle.json", bundle)
    try:
        B.export_subgroup_artifacts(slab, bundle, outdir)
    except Exception as exc:
        bundle["export_warning"] = str(exc)
        _write_json(outdir / "subgroup_bundle.json", bundle)
    rows = []
    rows.append(_group_summary_row(bundle["parent_result"], role="parent"))
    for item in bundle.get("candidate_subgroups", []):
        rows.append(_group_summary_row(item, role="subgroup"))
    _write_rows(outdir / "groups_summary.csv", rows)
    payload = {"task_type": "surface_symmetry.asymmetric_unit", "source_poscar": str(slab_path), "output_dir": str(outdir), "parent_group": parent_group, "bundle": bundle}
    warning = _record_task_or_warning(project, "surface_symmetry.asymmetric_unit", f"{slab_path.name}:{parent_group}", "created", input_path=slab_path, output_path=outdir / "subgroup_bundle.json", parameters={"parent_group": parent_group, "include_subgroups": include_subgroups})
    if warning:
        payload["task_record_warning"] = warning
    return _to_jsonable(payload)


def _group_summary_row(item: dict[str, Any], role: str) -> dict[str, Any]:
    if not item.get("ok", True):
        return {"role": role, "group": item.get("group", ""), "ok": False, "error": item.get("error", "")}
    au = item.get("asymmetric_unit", {})
    info = item.get("surface_info", {})
    return {
        "role": role,
        "group": item.get("group", ""),
        "ok": True,
        "lattice_class": info.get("lattice_class", ""),
        "multiplicity_general": au.get("multiplicity_general", ""),
        "area_fraction": au.get("area_fraction", ""),
        "validation_passed": au.get("validation_passed", ""),
        "validation_score": au.get("validation_score", ""),
        "description": au.get("description", ""),
    }


# Keep disabled legacy generators internally coherent.  Enabled v0.1.26 entry
# points are defined at the end of this module.
_legacy_build_asymmetric_unit_bundle = build_asymmetric_unit_bundle


def _orbit_summary_row(orbit: Any) -> dict[str, Any]:
    row = asdict(orbit)
    return {
        "orbit_id": row.get("orbit_id", ""),
        "representative_frac_xy": row.get("representative_frac_xy", ""),
        "representative_cart_xy": row.get("representative_cart_xy", ""),
        "multiplicity": row.get("multiplicity", ""),
        "is_special_position": row.get("is_special_position", ""),
        "source_seed_ids": row.get("source_seed_ids", ""),
        "frac_points": row.get("frac_points", ""),
        "cart_points": row.get("cart_points", ""),
    }


def _write_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or ["status"], extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _get_bundle(project: Project, source: str | Path, parent_group: str, slab_name: str | None, output_root: str | Path | None, reuse_bundle: bool = True) -> tuple[Path, Any, dict[str, Any], Path]:
    slab_path, slab = _load_slab(project, source, slab_name=slab_name)
    outdir = _default_outdir(project, slab_path, output_root)
    bundle_path = outdir / "subgroup_bundle.json"
    if reuse_bundle and bundle_path.is_file():
        bundle = json.loads(bundle_path.read_text(encoding="utf-8"))
        if str(bundle.get("parent_group") or "") != str(parent_group):
            bundle = _legacy_build_asymmetric_unit_bundle(project, source=slab_path, parent_group=parent_group, include_subgroups=True, output_root=output_root)["bundle"]
    else:
        bundle = _legacy_build_asymmetric_unit_bundle(project, source=slab_path, parent_group=parent_group, include_subgroups=True, output_root=output_root)["bundle"]
    return slab_path, slab, bundle, outdir


def _make_ads_config(
    A: Any,
    group: str,
    seed_mode: str,
    domain_kind: str,
    adsorbate_elements: str | list[str] = "H",
    site_spacing: float = 2.0,
    adsorption_height: float = 2.0,
    allow_special_positions: bool = False,
    wyckoff_line_spacing: float | None = None,
    enumeration_mode: str = "single_test",
    exact_total_occupied: int | None = None,
    max_output_structures: int = 100,
    min_ads_ads_dist: float = 1.2,
    min_ads_slab_dist: float = 1.0,
) -> Any:
    elements = adsorbate_elements if isinstance(adsorbate_elements, list) else parse_elements(str(adsorbate_elements))
    if len(elements) > 5:
        raise ValueError("At most 5 adsorbate elements are supported.")
    use_wyckoff = seed_mode in {"wyckoff", "wyckoff_special_only", "wyckoff_special_plus_lines"}
    wyckoff_submode = None
    if use_wyckoff:
        wyckoff_submode = "wyckoff_special_plus_lines" if seed_mode == "wyckoff_special_plus_lines" else "wyckoff_special_only"
        domain_kind = "validation_domain"
        allow_special_positions = True
        if wyckoff_submode == "wyckoff_special_only":
            site_spacing = 0.0
    return A.AdsorptionGenConfigV2(
        enabled=True,
        mode="wyckoff" if use_wyckoff else "fixed_spacing",
        mode_variant=wyckoff_submode or "fixed_spacing",
        wallpaper_group=group,
        domain_kind=domain_kind,
        adsorbate_elements=elements,
        site_spacing=float(site_spacing),
        adsorption_height=float(adsorption_height),
        allow_special_positions=bool(allow_special_positions),
        wyckoff_submode=wyckoff_submode,
        wyckoff_line_spacing=wyckoff_line_spacing,
        enumeration_mode=enumeration_mode,
        exact_total_occupied=exact_total_occupied,
        occupied_range=None,
        max_output_structures=int(max_output_structures),
        dedup_mode="fast",
        pbc_check_shell=1,
        threshold_rule="manual",
        manual_min_ads_ads_dist=float(min_ads_ads_dist),
        manual_min_ads_slab_dist=float(min_ads_slab_dist),
        distance_scale_ads_ads=0.80,
        distance_scale_ads_slab=0.65,
        reference_inputs=[],
        reference_recursive=False,
        reference_pair_stats={},
        reference_scale_ads_ads=0.95,
        reference_scale_ads_slab=0.95,
        export_seed_plot=True,
    )


def _seed_orbits(slab: Any, bundle: dict[str, Any], config: Any) -> tuple[Any, list[Any], list[Any]]:
    A = _legacy_ads()
    group_record = A.get_generation_group_record(bundle, config.wallpaper_group)
    surface_info = group_record["surface_info"]
    domain_poly_frac = list(group_record[config.domain_kind]["polygon_frac"])
    if config.mode == "fixed_spacing":
        seeds = A.generate_fixed_spacing_seed_points(slab=slab, domain_poly_frac=domain_poly_frac, spacing=config.site_spacing, domain_kind=config.domain_kind, include_boundary=True)
    else:
        seeds = A.generate_wyckoff_seed_points(slab=slab, wallpaper_group=config.wallpaper_group, domain_poly_frac=domain_poly_frac, domain_kind=config.domain_kind, wyckoff_submode=str(config.wyckoff_submode or "wyckoff_special_only"), wyckoff_line_spacing=config.wyckoff_line_spacing)
    orbits = A.build_site_orbits_from_seed_points(slab=slab, seed_points=seeds, wallpaper_group=config.wallpaper_group, angle_tag=surface_info.get("angle_tag", None), allow_special_positions=config.allow_special_positions, tol=1e-5)
    return group_record, seeds, orbits


def _asu_fallback_frac_points(domain_poly_frac: list[tuple[float, float]]) -> list[tuple[float, float]]:
    pts = [(float(x), float(y)) for x, y in domain_poly_frac]
    if not pts:
        return []
    cx = sum(x for x, _ in pts) / len(pts)
    cy = sum(y for _, y in pts) / len(pts)
    out: list[tuple[float, float]] = [(cx, cy)]
    n = len(pts)
    for i, p1 in enumerate(pts):
        p2 = pts[(i + 1) % n]
        out.append(p1)
        out.append(((2.0 * p1[0] + p2[0]) / 3.0, (2.0 * p1[1] + p2[1]) / 3.0))
        out.append(((p1[0] + p2[0]) / 2.0, (p1[1] + p2[1]) / 2.0))
        out.append(((p1[0] + 2.0 * p2[0]) / 3.0, (p1[1] + 2.0 * p2[1]) / 3.0))
    return out


def _ensure_fixed_spacing_orbits(slab: Any, bundle: dict[str, Any], config: Any) -> tuple[Any, list[Any], list[Any], Any, list[str]]:
    """Return usable fixed-spacing seeds/orbits, falling back for tiny high-symmetry ASUs."""
    if config.mode != "fixed_spacing":
        group_record, seeds, orbits = _seed_orbits(slab, bundle, config)
        return group_record, seeds, orbits, config, []

    A = _legacy_ads()
    notes: list[str] = []
    group_record, seeds, orbits = _seed_orbits(slab, bundle, config)
    if seeds and orbits:
        return group_record, seeds, orbits, config, notes

    trial_configs = []
    if config.domain_kind != "validation_domain":
        trial_configs.append(replace(config, domain_kind="validation_domain"))
    for factor in (0.5, 0.25):
        spacing = max(float(config.site_spacing) * factor, 0.05)
        trial_configs.append(replace(config, site_spacing=spacing))
        trial_configs.append(replace(config, domain_kind="validation_domain", site_spacing=spacing))

    for trial in trial_configs:
        g, s, o = _seed_orbits(slab, bundle, trial)
        if s and not o and not trial.allow_special_positions:
            trial_special = replace(trial, allow_special_positions=True)
            g2, s2, o2 = _seed_orbits(slab, bundle, trial_special)
            if o2:
                notes.append("fixed_spacing produced only special-position orbits; allow_special_positions was enabled automatically.")
                notes.append(f"fallback domain={trial_special.domain_kind}, spacing={trial_special.site_spacing}")
                return g2, s2, o2, trial_special, notes
        if s and o:
            notes.append(f"fixed_spacing fallback used domain={trial.domain_kind}, spacing={trial.site_spacing}")
            return g, s, o, trial, notes

    fallback_config = replace(config, domain_kind="validation_domain", allow_special_positions=True)
    group_record = A.get_generation_group_record(bundle, fallback_config.wallpaper_group)
    surface_info = group_record["surface_info"]
    domain_poly_frac = list(group_record[fallback_config.domain_kind]["polygon_frac"])
    frac_points = _asu_fallback_frac_points(domain_poly_frac)
    seeds = A._build_candidate_sites_from_frac_points(
        slab=slab,
        frac_points=frac_points,
        domain_poly_frac=domain_poly_frac,
        domain_kind=fallback_config.domain_kind,
        include_boundary=True,
    )
    orbits = A.build_site_orbits_from_seed_points(
        slab=slab,
        seed_points=seeds,
        wallpaper_group=fallback_config.wallpaper_group,
        angle_tag=surface_info.get("angle_tag", None),
        allow_special_positions=True,
        tol=1e-5,
    )
    if seeds or orbits:
        notes.append("fixed_spacing generated no usable ASU points; fallback used ASU centroid/edges/vertices in validation_domain with special positions enabled.")
    return group_record, seeds, orbits, fallback_config, notes


def generate_symmetry_seed_sites(
    project: Project,
    source: str | Path = "POSCAR",
    parent_group: str = "p1",
    wallpaper_group: str | None = None,
    slab_name: str | None = None,
    seed_mode: str = "fixed_spacing",
    domain_kind: str = "search_domain",
    adsorbate_elements: str = "H",
    site_spacing: float = 2.0,
    adsorption_height: float = 2.0,
    allow_special_positions: bool = False,
    wyckoff_line_spacing: float | None = None,
    output_root: str | Path | None = None,
) -> dict[str, Any]:
    project.ensure_layout()
    group = wallpaper_group or parent_group
    slab_path, slab, bundle, outdir = _get_bundle(project, source, parent_group, slab_name, output_root)
    A = _legacy_ads()
    config = _make_ads_config(
        A,
        group,
        seed_mode,
        domain_kind,
        adsorbate_elements=adsorbate_elements,
        site_spacing=site_spacing,
        adsorption_height=adsorption_height,
        allow_special_positions=allow_special_positions,
        wyckoff_line_spacing=wyckoff_line_spacing,
    )
    group_record, seeds, orbits = _seed_orbits(slab, bundle, config)
    ads_dir = outdir / "adsorption_generation" / f"group_{group}"
    A.export_adsorption_generation_v2(slab=slab, group_record=group_record, config=config, seed_points=seeds, site_orbits=orbits, enumeration_stats={}, pattern_records=[], outdir=ads_dir)
    _write_rows(ads_dir / "seed_points.csv", [asdict(seed) for seed in seeds])
    _write_rows(ads_dir / "site_orbits.csv", [_orbit_summary_row(orbit) for orbit in orbits])
    payload = {
        "task_type": "surface_symmetry.seeds",
        "source_poscar": str(slab_path),
        "output_dir": str(ads_dir),
        "parent_group": parent_group,
        "wallpaper_group": group,
        "seed_mode": seed_mode,
        "domain_kind": config.domain_kind,
        "adsorbate_elements": config.adsorbate_elements,
        "adsorption_height": config.adsorption_height,
        "allow_special_positions": config.allow_special_positions,
        "n_seed_points": len(seeds),
        "n_site_orbits": len(orbits),
        "seed_points_csv": str(ads_dir / "seed_points.csv"),
        "site_orbits_csv": str(ads_dir / "site_orbits.csv"),
        "seed_points": [asdict(seed) for seed in seeds],
        "site_orbits": [asdict(orbit) for orbit in orbits],
    }
    _write_json(ads_dir / "seed_sites.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.seeds", f"{slab_path.name}:{group}", "created", input_path=slab_path, output_path=ads_dir / "seed_sites.json", parameters={"parent_group": parent_group, "wallpaper_group": group, "seed_mode": seed_mode})
    if warning:
        payload["task_record_warning"] = warning
    return _to_jsonable(payload)


def generate_asu_exhaustive_search_seeds(
    project: Project,
    source: str | Path = "POSCAR",
    slab_name: str | None = None,
    source_mode: str = "slab",
    parent_group: str = "p1",
    wallpaper_group: str | None = None,
    bulk_miller: str = "111",
    bulk_layers: str = "6",
    bulk_terminations: str = "all",
    symprec: float = 0.01,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None,
    domain_kind: str = "search_domain",
    adsorbate_elements: str = "H",
    site_spacing: float = 2.0,
    adsorption_height: float = 2.0,
    allow_special_positions: bool = False,
    enumeration_mode: str = "single_test",
    exact_total_occupied: int | None = None,
    max_output_structures: int = 100,
    min_ads_ads_dist: float = 1.2,
    min_ads_slab_dist: float = 1.0,
    output_root: str | Path | None = None,
    reuse_bundle: bool = True,
) -> dict[str, Any]:
    mode = source_mode.lower().replace("-", "_")
    if mode in {"bulk", "bulk_mode"}:
        source = _prepare_bulk_slab(
            project,
            source,
            miller=bulk_miller,
            layers=bulk_layers,
            terminations=bulk_terminations,
            symprec=symprec,
            output_root=output_root,
        )
        slab_name = None
    group = wallpaper_group or parent_group
    prepared_slab_path, prepared_slab = _load_slab(project, source, slab_name=slab_name)
    prepared_slab_path, _, supercell_payload = _prepare_optional_surface_supercell(
        project,
        prepared_slab_path,
        prepared_slab,
        supercell_mode=supercell_mode,
        diagonal=diagonal,
        matrix2d=matrix2d,
        named_choice=named_choice,
        supercell_info=supercell_info,
        output_root=output_root,
    )
    source = prepared_slab_path
    slab_name = None
    slab_path, slab, bundle, outdir = _get_bundle(project, source, parent_group, slab_name, output_root, reuse_bundle=reuse_bundle)
    A = _legacy_ads()
    config = _make_ads_config(
        A,
        group,
        "fixed_spacing",
        domain_kind,
        adsorbate_elements=adsorbate_elements,
        site_spacing=site_spacing,
        adsorption_height=adsorption_height,
        allow_special_positions=allow_special_positions,
        enumeration_mode=enumeration_mode,
        exact_total_occupied=exact_total_occupied,
        max_output_structures=max_output_structures,
        min_ads_ads_dist=min_ads_ads_dist,
        min_ads_slab_dist=min_ads_slab_dist,
    )
    group_record, seeds, orbits, config, fallback_notes = _ensure_fixed_spacing_orbits(slab, bundle, config)
    patterns, enum_stats = A.enumerate_adsorption_patterns_v2(slab, orbits, config)
    ads_dir = outdir / "adsorption_generation" / f"group_{group}"
    ads_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(ads_dir / "seed_points.csv", [asdict(seed) for seed in seeds])
    _write_rows(ads_dir / "site_orbits.csv", [_orbit_summary_row(orbit) for orbit in orbits])
    pattern_records: list[dict[str, Any]] = []
    kept = 0
    try:
        from pymatgen.io.cif import CifWriter
        from pymatgen.io.xyz import XYZ
    except ModuleNotFoundError:
        CifWriter = XYZ = None
    for pat in patterns:
        ads_slab = A.build_adsorbed_slab_from_pattern_v2(slab, pat)
        ok, info = A.final_validate_pattern_with_pbc(slab, ads_slab, pat, config)
        orbit_species_text = "; ".join(f"orbit{oid}={sp}" for oid, sp in sorted(pat.orbit_species.items()))
        rec = {
            "pattern_id": pat.pattern_id,
            "kept": ok,
            "n_occupied_orbits": pat.n_occupied_orbits,
            "n_adsorbates_total": pat.n_adsorbates_total,
            "orbit_species": orbit_species_text,
            "reason": info.get("reason", ""),
            "min_ads_ads": info.get("min_ads_ads", ""),
            "min_ads_slab": info.get("min_ads_slab", ""),
            "pattern": asdict(pat),
            "filter": info,
        }
        if ok:
            kept += 1
            pdir = ads_dir / f"pattern_{pat.pattern_id:06d}"
            A.write_structure_files_with_species_summary(pdir, ads_slab, selective_dynamics=None)
            if CifWriter is not None:
                CifWriter(ads_slab).write_file(str(pdir / "adsorption.cif"))
            if XYZ is not None:
                try:
                    XYZ(ads_slab).write_file(str(pdir / "adsorption.xyz"))
                except Exception:
                    pass
            _write_json(
                pdir / "case_info.json",
                {
                    "task_type": "surface_symmetry.asu_exhaustive_search.pattern",
                    "wallpaper_group": group,
                    "parent_group": parent_group,
                    "seed_mode": "fixed_spacing",
                    "source_poscar": str(slab_path),
                    "pattern": rec,
                },
            )
        pattern_records.append(rec)
    A.export_adsorption_generation_v2(slab=slab, group_record=group_record, config=config, seed_points=seeds, site_orbits=orbits, enumeration_stats=enum_stats, pattern_records=pattern_records, outdir=ads_dir)
    payload = {
        "task_type": "surface_symmetry.asu_exhaustive_search",
        "source_mode": source_mode,
        "source_poscar": str(slab_path),
        "output_dir": str(ads_dir),
        "parent_group": parent_group,
        "wallpaper_group": group,
        "supercell": supercell_payload,
        "seed_mode": "fixed_spacing",
        "domain_kind": config.domain_kind,
        "reuse_bundle": bool(reuse_bundle),
        "bundle_json": str(outdir / "subgroup_bundle.json"),
        "adsorbate_elements": config.adsorbate_elements,
        "adsorption_height": config.adsorption_height,
        "allow_special_positions": config.allow_special_positions,
        "fallback_notes": fallback_notes,
        "n_seed_points": len(seeds),
        "n_site_orbits": len(orbits),
        "patterns": len(patterns),
        "kept": kept,
        "summary_json": str(ads_dir / "adsorption_generation_summary.json"),
        "seed_points_csv": str(ads_dir / "seed_points.csv"),
        "site_orbits_csv": str(ads_dir / "site_orbits.csv"),
        "seed_points": [asdict(seed) for seed in seeds],
        "site_orbits": [asdict(orbit) for orbit in orbits],
    }
    _write_json(ads_dir / "seed_sites.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.asu_exhaustive_search", f"{slab_path.name}:{group}", "created", input_path=slab_path, output_path=ads_dir / "seed_sites.json", parameters={"parent_group": parent_group, "wallpaper_group": group, "source_mode": source_mode, "reuse_bundle": reuse_bundle}, metrics={"patterns": len(patterns), "kept": kept})
    if warning:
        payload["task_record_warning"] = warning
    return _to_jsonable(payload)


# Native v0.1.29 input-cell metric workflow.  The aliases keep the v0.1.28
# atomic-primitive implementation byte-for-byte available to existing callers.
_atomic_analyze_surface_wallpaper = analyze_surface_wallpaper
_atomic_build_asymmetric_unit_bundle = build_asymmetric_unit_bundle
_atomic_generate_asu_exhaustive_search_seeds = generate_asu_exhaustive_search_seeds
_legacy_generate_symmetry_adsorption_structures_v128: Any = None


def _normalise_analysis_basis(value: str) -> str:
    basis = str(value or "atomic_primitive").strip().lower().replace("-", "_")
    if basis not in {"atomic_primitive", "input_cell_metric"}:
        raise ValueError("analysis_basis must be atomic_primitive or input_cell_metric.")
    return basis


def _mode_outdir(project: Project, source: Path, output_root: str | Path | None,
                 analysis_basis: str) -> Path:
    base = _default_outdir(project, source, output_root)
    if analysis_basis == "atomic_primitive" or base.name == "input_cell_metric":
        return base
    return base / "input_cell_metric"


def _metric_payload(
    lattice_matrix: Any,
    selection: dict[str, Any] | None,
    *,
    xy_tolerance_A: float = .05,
    z_tolerance_A: float = .05,
    layer_tolerance_A: float = .20,
) -> dict[str, Any]:
    """Build the input-cell metric analysis from the a/b lattice alone.

    ``input_cell_metric`` answers a pure crystallographic question: which
    wallpaper groups can the supplied two-dimensional cell carry?  Surface atom
    positions, layer clustering and atomic motif matching never take part, so
    every metric-compatible group is reported as available and no substrate
    atomic audit is produced.  ``selection`` is used only to draw the structure
    picture and carries no symmetry meaning.
    """

    from ..symmetry2d import (MULTIPLICITY, OPERATION_SET_VERSION, compatible_groups,
                              equivalent_basis_orientations, lattice_geometry)

    lattice = type("L", (), {"matrix": np.asarray(lattice_matrix, float)})()
    allowed = compatible_groups(lattice)
    standard = np.asarray(equivalent_basis_orientations(lattice)[0][1], float).tolist()
    rows = [
        {
            "group": group, "metric_compatible": True, "allowed": True,
            "orientation_name": "standard", "orientation": standard,
            "origin_frac": [0.0, 0.0],
            "canonical_operation_count": MULTIPLICITY[group], "operation_count": MULTIPLICITY[group],
            "translation_cosets": [[0.0, 0.0]],
            "substrate_atomic_audit": "not_evaluated",
            "reason": "",
        }
        for group in allowed
    ]
    recommended = sorted(allowed, key=lambda group: (-MULTIPLICITY[group], allowed.index(group)))[0]
    return {
        "analysis_basis": "input_cell_metric",
        "symmetry_target": "added_atom_decoration",
        "lattice": lattice_geometry(lattice),
        "selection": selection or {"indices": []},
        "metric_candidates": allowed,
        "metric_allowed_groups": allowed,
        "candidate_results": rows,
        "substrate_atomic_audit": "not_evaluated",
        "recommended_group": recommended,
        "recommended_result": next(row for row in rows if row["group"] == recommended),
        "translation_cosets": [[0.0, 0.0]],
        "input_cell_multiplicity": 1,
        "operation_set_version": OPERATION_SET_VERSION,
        "xy_tolerance_A": float(xy_tolerance_A),
        "z_tolerance_A": float(z_tolerance_A),
        "layer_tolerance_A": float(layer_tolerance_A),
    }


def analyze_surface_wallpaper(
    project: Project, source: str | Path = "POSCAR", slab_name: str | None = None,
    source_mode: str = "slab", bulk_miller: str = "111", bulk_layers: str = "6",
    bulk_terminations: str = "all", symprec: float = .01,
    supercell_mode: str = "none", diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None, named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None, output_root: str | Path | None = None,
    atom_scope: str = "top", top_layers: int = 1, elements: list[str] | str | None = None,
    xy_tolerance_A: float = .05, z_tolerance_A: float = .05,
    layer_tolerance_A: float = .20, source_metadata: dict[str, Any] | None = None,
    progress: ProgressCallback | None = None, analysis_basis: str = "atomic_primitive",
) -> dict[str, Any]:
    basis = _normalise_analysis_basis(analysis_basis)
    if basis == "atomic_primitive":
        payload = _atomic_analyze_surface_wallpaper(
            project, source, slab_name, source_mode, bulk_miller, bulk_layers,
            bulk_terminations, symprec, supercell_mode, diagonal, matrix2d, named_choice,
            supercell_info, output_root, atom_scope, top_layers, elements,
            xy_tolerance_A, z_tolerance_A, layer_tolerance_A, source_metadata, progress,
        )
        payload["analysis_basis"] = basis
        payload["symmetry_target"] = "substrate_atomic_motif"
        payload["metric_allowed_groups"] = payload.get("metric_candidates", [])
        payload["substrate_atomically_confirmed_groups"] = payload.get("confirmed_groups", [])
        _write_json(Path(payload["output_dir"]) / "wallpaper_analysis.json", payload)
        return payload
    # The input-cell metric mode answers a pure crystallographic question: the
    # allowed wallpaper groups follow from the supplied a/b vectors alone.
    # Surface atoms are read only to draw the picture; no internal-translation
    # search and no atomic motif matching is performed.
    if source_mode.lower().replace("-", "_") in {"bulk", "bulk_mode"}:
        source = _prepare_bulk_slab(project, source, bulk_miller, bulk_layers,
                                    bulk_terminations, symprec, output_root)
        slab_name = None
    slab_path, slab = _load_slab(project, source, slab_name)
    slab_path, slab, supercell_payload = _prepare_optional_surface_supercell(
        project, slab_path, slab, supercell_mode, diagonal, matrix2d, named_choice,
        supercell_info, output_root,
    )
    from ..symmetry2d import compatible_groups, lattice_geometry, surface_atom_selection
    selected_elements = parse_elements(elements) if isinstance(elements, str) and elements.strip() else list(elements or [])
    metric_groups = compatible_groups(slab.lattice)
    _notify(progress, "selection", selected_atoms=len(slab), candidates=metric_groups,
            lattice=lattice_geometry(slab.lattice))
    try:
        selection = surface_atom_selection(slab, scope=atom_scope, top_layers=top_layers,
                                           elements=selected_elements,
                                           layer_tolerance_A=layer_tolerance_A)
    except Exception:
        selection = {"indices": [], "scope": atom_scope, "top_layers": top_layers,
                     "elements": sorted(selected_elements)}
    analysis = _metric_payload(slab.lattice.matrix, selection,
                               xy_tolerance_A=xy_tolerance_A, z_tolerance_A=z_tolerance_A,
                               layer_tolerance_A=layer_tolerance_A)
    _notify(progress, "metric_groups", groups=metric_groups, count=len(metric_groups))
    outdir = _mode_outdir(project, slab_path, output_root, basis); outdir.mkdir(parents=True, exist_ok=True)
    _notify(progress, "write_start")
    rows = [{"group": row["group"], "metric_allowed": True,
             "operation_count": row["operation_count"],
             "substrate_atomic_audit": row["substrate_atomic_audit"], "reason": row["reason"]}
            for row in analysis["candidate_results"]]
    _write_rows(outdir / "wallpaper_candidates.csv", rows)
    selected_points = [{"index_1based": index + 1, "frac_coord": np.asarray(slab[index].frac_coords).tolist()}
                       for index in analysis["selection"]["indices"]]
    _native_plot(outdir / "wallpaper_analysis.png", slab, points=selected_points,
                 title=f"Input-cell metric groups: {analysis['recommended_group']}")
    payload = {"task_type": "surface_symmetry.analyze", "source_poscar": str(slab_path),
               "output_dir": str(outdir), "source_mode": source_mode, "supercell": supercell_payload,
               "slab_source": source_metadata or {"slab_source_type": source_mode}, **analysis,
               "surface_info": analysis["lattice"], "wallpaper_candidates": analysis["metric_allowed_groups"],
               "recommended_parent_group": analysis["recommended_group"],
               "candidates_csv": str(outdir / "wallpaper_candidates.csv"),
               "visualization_png": str(outdir / "wallpaper_analysis.png")}
    _write_json(outdir / "wallpaper_analysis.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.analyze", slab_path.name, "created",
        input_path=slab_path, output_path=outdir / "wallpaper_analysis.json",
        parameters={"analysis_basis": basis, "atom_scope": atom_scope})
    if warning: payload["task_record_warning"] = warning
    _notify(progress, "write_done")
    return _to_jsonable(payload)


def _analysis_for_group(project: Project, slab_path: Path, group: str | None,
                        output_root: str | Path | None, allow_override: bool,
                        atom_scope: str, top_layers: int, elements: list[str] | str | None,
                        xy_tolerance_A: float, z_tolerance_A: float,
                        layer_tolerance_A: float = .20, progress: ProgressCallback | None = None,
                        analysis_payload: dict[str, Any] | None = None,
                        analysis_basis: str = "atomic_primitive",
                        symmetry_origin: tuple[float, float] = (0.0, 0.0),
                        basis_orientation: str = "standard",
                        ) -> tuple[Any, dict[str, Any], dict[str, Any], str]:
    from ..symmetry2d import canonical_group, equivalent_basis_orientations
    _, slab = _load_slab(project, slab_path)
    if analysis_payload is not None:
        analysis_basis = str(analysis_payload.get("analysis_basis") or analysis_basis)
    basis = _normalise_analysis_basis(analysis_basis)
    if basis == "input_cell_metric" and analysis_payload is not None:
        if tuple(symmetry_origin) == (0.0, 0.0) and analysis_payload.get("selected_symmetry_origin_frac") is not None:
            symmetry_origin = tuple(float(value) for value in analysis_payload["selected_symmetry_origin_frac"][:2])
        if basis_orientation == "standard" and analysis_payload.get("selected_basis_orientation"):
            basis_orientation = str(analysis_payload["selected_basis_orientation"])
    analysis = analysis_payload or analyze_surface_wallpaper(
        project, slab_path, output_root=output_root, atom_scope=atom_scope, top_layers=top_layers,
        elements=elements, xy_tolerance_A=xy_tolerance_A, z_tolerance_A=z_tolerance_A,
        layer_tolerance_A=layer_tolerance_A, progress=progress, analysis_basis=basis)
    selected = canonical_group(group or analysis["recommended_parent_group"])
    allowed = analysis.get("metric_allowed_groups") or analysis.get("metric_candidates") or []
    if selected not in allowed:
        raise ValueError(f"Wallpaper group {selected} is incompatible with the input a/b metric.")
    result = dict(next(row for row in analysis["candidate_results"] if row["group"] == selected))
    if basis == "atomic_primitive" and not result["confirmed"] and not allow_override:
        raise ValueError(f"Wallpaper group {selected} failed atomic motif validation; use allow_override=True only after review.")
    if basis == "input_cell_metric":
        orientation = dict(equivalent_basis_orientations(slab.lattice)).get(basis_orientation)
        if orientation is None:
            raise ValueError(f"Unknown metric-compatible basis orientation: {basis_orientation}")
        result.update({"orientation_name": basis_orientation, "orientation": np.asarray(orientation).tolist(),
                       "origin_frac": list(np.mod(symmetry_origin, 1.0)),
                       "translation_cosets": [[0.0, 0.0]], "allowed": True})
    return slab, analysis, result, selected


def build_asymmetric_unit_bundle(
    project: Project, source: str | Path = "POSCAR", parent_group: str | None = None,
    slab_name: str | None = None, include_subgroups: bool = False,
    output_root: str | Path | None = None, allow_override: bool = False,
    atom_scope: str = "top", top_layers: int = 1, elements: list[str] | str | None = None,
    xy_tolerance_A: float = .05, z_tolerance_A: float = .05, layer_tolerance_A: float = .20,
    progress: ProgressCallback | None = None, analysis_payload: dict[str, Any] | None = None,
    analysis_basis: str = "atomic_primitive", symmetry_origin: tuple[float, float] = (0.0, 0.0),
    basis_orientation: str = "standard",
) -> dict[str, Any]:
    basis = _normalise_analysis_basis(analysis_payload.get("analysis_basis", analysis_basis) if analysis_payload else analysis_basis)
    if basis == "input_cell_metric" and analysis_payload:
        if tuple(symmetry_origin) == (0.0, 0.0) and analysis_payload.get("selected_symmetry_origin_frac") is not None:
            symmetry_origin = tuple(float(value) for value in analysis_payload["selected_symmetry_origin_frac"][:2])
        if basis_orientation == "standard" and analysis_payload.get("selected_basis_orientation"):
            basis_orientation = str(analysis_payload["selected_basis_orientation"])
    if basis == "atomic_primitive":
        return _atomic_build_asymmetric_unit_bundle(project, source, parent_group, slab_name, include_subgroups,
            output_root, allow_override, atom_scope, top_layers, elements, xy_tolerance_A,
            z_tolerance_A, layer_tolerance_A, progress, analysis_payload)
    from ..symmetry2d import (asu_display_fragments, compact_asu_polygon, input_cell_operations,
                              polygon_area, symmetry_elements)
    slab_path, _ = _load_slab(project, source, slab_name)
    slab, analysis, result, group = _analysis_for_group(project, slab_path, parent_group, output_root,
        allow_override, atom_scope, top_layers, elements, xy_tolerance_A, z_tolerance_A,
        layer_tolerance_A, progress, analysis_payload, basis, symmetry_origin, basis_orientation)
    operations = input_cell_operations(group, slab.lattice, symmetry_origin, basis_orientation)
    polygon = compact_asu_polygon(slab.lattice, operations); fraction = polygon_area(polygon)
    variants = []
    for op in operations:
        transformed = [np.mod(op.M @ np.asarray(point) + op.t, 1.0).tolist() for point in polygon]
        if not any(np.allclose(transformed, item["polygon_frac"], atol=1e-7) for item in variants):
            variants.append({"operation": op.name, "polygon_frac": transformed,
                             "display_fragments": asu_display_fragments(transformed)})
    bundle = {"group": group, "analysis_basis": basis, "symmetry_target": "added_atom_decoration",
        "symmetry_origin_frac": list(np.mod(symmetry_origin, 1.0)), "basis_orientation": basis_orientation,
        "substrate_atomic_audit": "not_evaluated",
        "notice": "The selected group constrains the added decoration; it does not assert that the slab has this group.",
        "operations": [{"name": op.name, "matrix": op.M.tolist(), "translation": op.t.tolist()} for op in operations],
        "asymmetric_unit": {"scheme": "input_cell_metric_compact", "polygon_frac": polygon,
            "area_fraction": fraction, "expected_area_fraction": 1.0 / len(operations),
            "area_validation_passed": abs(fraction - 1.0 / len(operations)) <= 1e-6,
            "area_A2": fraction * float(np.linalg.norm(np.cross(slab.lattice.matrix[0], slab.lattice.matrix[1]))),
            "variants": variants}, "symmetry_elements": symmetry_elements(operations),
        "independent_atoms": [], "atom_orbits": [], "analysis_result": result,
        "operation_set_version": analysis["operation_set_version"]}
    outdir = _mode_outdir(project, slab_path, output_root, basis) / f"group_{group}" / "asu"
    outdir.mkdir(parents=True, exist_ok=True); _write_json(outdir / "asymmetric_unit.json", bundle)
    _write_rows(outdir / "asymmetric_unit.csv", [{"group": group, "area_fraction": fraction,
        "expected_area_fraction": 1.0 / len(operations), "origin_u": symmetry_origin[0],
        "origin_v": symmetry_origin[1], "basis_orientation": basis_orientation}])
    _native_plot(outdir / "asymmetric_unit.png", slab, polygon, [], f"{group} input-cell ASU")
    _native_plot(outdir / "asymmetric_unit.svg", slab, polygon, [], f"{group} input-cell ASU")
    payload = {"task_type": "surface_symmetry.asymmetric_unit", "source_poscar": str(slab_path),
        "output_dir": str(outdir), "parent_group": group, "analysis_basis": basis, "bundle": bundle,
        "asymmetric_unit_json": str(outdir / "asymmetric_unit.json"),
        "visualization_png": str(outdir / "asymmetric_unit.png"),
        "visualization_svg": str(outdir / "asymmetric_unit.svg")}
    _record_task_or_warning(project, "surface_symmetry.asymmetric_unit", f"{slab_path.name}:{group}", "created",
        input_path=slab_path, output_path=outdir / "asymmetric_unit.json",
        parameters={"group": group, "analysis_basis": basis, "origin": symmetry_origin,
                    "basis_orientation": basis_orientation})
    return _to_jsonable(payload)


def build_same_cell_subgroup_bundle(project: Project, source: str | Path = "POSCAR",
    parent_group: str = "p1", slab_name: str | None = None, output_root: str | Path | None = None,
    analysis_basis: str = "input_cell_metric", symmetry_origin: tuple[float, float] = (0.0, 0.0),
    basis_orientation: str = "standard", **_: Any) -> dict[str, Any]:
    from ..symmetry2d import same_cell_subgroups
    slab_path, slab = _load_slab(project, source, slab_name)
    rows = same_cell_subgroups(parent_group, slab.lattice, symmetry_origin, basis_orientation)
    outdir = _mode_outdir(project, slab_path, output_root, _normalise_analysis_basis(analysis_basis)) / f"group_{parent_group}" / "subgroups"
    outdir.mkdir(parents=True, exist_ok=True)
    payload = {"task_type": "surface_symmetry.same_cell_subgroups", "source_poscar": str(slab_path),
        "analysis_basis": analysis_basis, "parent_group": parent_group,
        "scope": "same_input_cell_operation_subsets_only", "subgroups": rows, "output_dir": str(outdir)}
    _write_json(outdir / "subgroup_bundle.json", payload); _write_rows(outdir / "subgroups.csv", rows)
    try:
        import matplotlib.pyplot as plt
        fig, axis = plt.subplots(figsize=(7, max(3, .42 * len(rows))))
        axis.axis("off"); axis.set_title(f"{parent_group}: same-input-cell operation subgroups")
        parent_count = max(int(row["operation_count"]) for row in rows) if rows else 1
        levels: dict[int, list[dict[str, Any]]] = {}
        for row in rows: levels.setdefault(int(row["operation_count"]), []).append(row)
        ymap = {count: rank for rank, count in enumerate(sorted(levels, reverse=True))}
        for count, items in levels.items():
            for index, row in enumerate(items):
                x = (index + 1) / (len(items) + 1); y = 1 - ymap[count] / max(1, len(levels) - 1)
                axis.text(x, y, f"{row['group']}\n|G|={count}", ha="center", va="center",
                          bbox={"boxstyle": "round", "facecolor": "#d9e8f5"})
                if count != parent_count: axis.plot([.5, x], [1, y], color="#888888", linewidth=.7)
        fig.tight_layout(); fig.savefig(outdir / "subgroup_relations.png", dpi=180)
        fig.savefig(outdir / "subgroup_relations.svg"); plt.close(fig)
        payload["relationship_png"] = str(outdir / "subgroup_relations.png")
        payload["relationship_svg"] = str(outdir / "subgroup_relations.svg")
        _write_json(outdir / "subgroup_bundle.json", payload)
    except (ModuleNotFoundError, RuntimeError):
        pass
    _record_task_or_warning(project, "surface_symmetry.subgroups", f"{slab_path.name}:{parent_group}", "created",
        input_path=slab_path, output_path=outdir / "subgroup_bundle.json", parameters=payload)
    return _to_jsonable(payload)


_PHYSICAL_ORIGIN_CANDIDATE_LIMIT = 32
_PHYSICAL_ORBIT_SAMPLE_LIMIT = 48
_PHYSICAL_MATCH_FRACTION_WARN = 0.5
MAX_ADSORBATE_ELEMENTS = 5
DEFAULT_BOND_LENGTH_TOLERANCE = 0.10
DEFAULT_BOND_LENGTH_STEPS = 5


def _validate_adsorbate_elements(elements: Sequence[str]) -> list[str]:
    parsed = [str(element).strip() for element in elements if str(element).strip()]
    if not parsed:
        raise ValueError("At least one adsorbate element is required.")
    if len(parsed) > MAX_ADSORBATE_ELEMENTS:
        raise ValueError(
            f"At most {MAX_ADSORBATE_ELEMENTS} adsorbate elements are supported; received {len(parsed)}: "
            + " ".join(parsed)
        )
    return parsed


def _normalise_element_input(value: str | Sequence[str]) -> list[str]:
    """Accept a space/comma separated string or a sequence and apply the 5-element cap."""

    if isinstance(value, str):
        return _validate_adsorbate_elements(parse_elements(value))
    return _validate_adsorbate_elements([str(item) for item in value])


def _bond_length_scales(tolerance: float, steps: int) -> list[float]:
    """Return the multiplicative bond-length window, centred on the reference value."""

    tolerance = float(tolerance)
    steps = int(steps)
    if steps < 1:
        raise ValueError("bond_length_steps must be at least 1.")
    if tolerance < 0:
        raise ValueError("bond_length_tolerance must not be negative.")
    if steps == 1 or tolerance <= 0:
        return [1.0]
    return [float(round(1.0 + offset, 6)) for offset in np.linspace(-tolerance, tolerance, steps)]


def _auto_site_spacing(elements: Sequence[str], minimum: float = 2.0) -> float:
    """Element-aware default grid spacing derived from the largest covalent radius."""

    from pymatgen.core import Element

    radii: list[float] = []
    for symbol in elements:
        try:
            radius = Element(str(symbol)).atomic_radius
        except Exception:
            radius = None
        if radius is not None:
            radii.append(float(radius))
    if not radii:
        return float(minimum)
    return float(max(minimum, round(2.2 * max(radii), 3)))


def _covalent_lateral_spacing(elements: Sequence[str], minimum: float = 1.2) -> tuple[float, dict[str, float]]:
    """Return one conservative shared lateral spacing for an element palette."""

    from .adsorption import _covalent_radius_A

    pair_values: dict[str, float] = {}
    for index, left in enumerate(elements):
        for right in elements[index:]:
            pair_values[f"{left}-{right}"] = float(_covalent_radius_A(left) + _covalent_radius_A(right))
    return float(max([float(minimum), *pair_values.values()])), pair_values


def _reference_lateral_spacing(
    elements: Sequence[str], reference_poscars: Sequence[str | Path] | None,
    minimum: float = 1.2,
) -> tuple[float, dict[str, Any]]:
    """Extract requested-element nearest-neighbour distances, with radius fallback per missing pair."""

    from pymatgen.core import Structure

    radius_spacing, radius_pairs = _covalent_lateral_spacing(elements, minimum)
    observed: dict[str, float] = {}
    files: list[str] = []
    for value in reference_poscars or []:
        path = Path(value)
        candidates = [path] if path.is_file() else sorted(path.rglob("POSCAR*")) if path.is_dir() else []
        for candidate in candidates:
            try:
                structure = Structure.from_file(str(candidate))
            except Exception:
                continue
            files.append(str(candidate))
            for first in range(len(structure)):
                left = structure[first].specie.symbol
                if left not in elements:
                    continue
                for second in range(first + 1, len(structure)):
                    right = structure[second].specie.symbol
                    if right not in elements:
                        continue
                    key = "-".join(sorted((left, right), key=lambda item: elements.index(item)))
                    distance = float(structure.get_distance(first, second))
                    if distance > 1.0e-6:
                        observed[key] = min(observed.get(key, math.inf), distance)
    values: dict[str, float] = {}
    fallback_pairs: list[str] = []
    for key, fallback in radius_pairs.items():
        reverse = "-".join(reversed(key.split("-")))
        if key in observed:
            values[key] = observed[key]
        elif reverse in observed:
            values[key] = observed[reverse]
        else:
            values[key] = fallback
            fallback_pairs.append(key)
    return float(max([float(minimum), *values.values(), radius_spacing])), {
        "pair_distances_A": values,
        "radius_fallback_pairs": fallback_pairs,
        "reference_files": files,
    }


def _resolve_lateral_spacing(
    elements: Sequence[str], mode: str, manual_spacing_A: float | None,
    reference_poscars: Sequence[str | Path] | None,
) -> dict[str, Any]:
    value = str(mode).strip().lower()
    if value not in {"covalent_radius", "manual", "reference"}:
        raise ValueError("lateral_spacing_mode must be covalent_radius, manual, or reference.")
    if value == "manual":
        spacing = float(2.0 if manual_spacing_A is None else manual_spacing_A)
        if spacing <= 0:
            raise ValueError("lateral_spacing_A must be positive.")
        return {"source": "manual", "requested_spacing_A": spacing,
                "pair_distances_A": {}, "radius_fallback_pairs": []}
    if value == "reference":
        spacing, audit = _reference_lateral_spacing(elements, reference_poscars)
        return {"source": "reference", "requested_spacing_A": spacing, **audit}
    spacing, pairs = _covalent_lateral_spacing(elements)
    return {"source": "covalent_radius", "requested_spacing_A": spacing,
            "pair_distances_A": pairs, "radius_fallback_pairs": []}


_P_AU_AU111_PROFILE: dict[str, Any] = {
    "name": "p_au_au111",
    "description": "Broad P and P-Au adlayer search on Au(111); not a ground-state assertion.",
    "references": [
        "https://doi.org/10.1103/PhysRevB.109.115430",
        "https://doi.org/10.1016/j.matt.2019.08.001",
    ],
    "pairs": {
        "P-P": {"target_A": 2.18, "hard_min_A": 1.75, "bond_tolerance_fraction": 0.15,
                "source": "p_au_au111_profile:representative_P-P"},
        "P-Au": {"target_A": 2.33, "hard_min_A": 1.95, "bond_tolerance_fraction": 0.15,
                 "source": "p_au_au111_profile:AuPhoN_P-Au"},
        "Au-Au": {"target_A": 2.88, "hard_min_A": 2.30, "bond_tolerance_fraction": 0.15,
                  "source": "p_au_au111_profile:bulk_Au_nearest_neighbour"},
    },
    "topology": {
        "pure_P_coordination": [2, 3],
        "mixed_P_total_coordination": [2, 3],
        "mixed_Au_P_coordination": [2, 3],
        "require_periodic_connectivity": True,
    },
}


def _pair_label(left: str, right: str) -> str:
    """Return a stable element-pair label ordered by atomic number."""

    try:
        from pymatgen.core import Element
        ordered = sorted((str(left), str(right)), key=lambda item: (int(Element(item).Z), item))
    except Exception:
        ordered = sorted((str(left), str(right)))
    return f"{ordered[0]}-{ordered[1]}"


def _normalise_pair_label(value: str) -> str:
    parts = [item for item in re.split(r"[-:/,\s]+", str(value).strip()) if item]
    if len(parts) != 2:
        raise ValueError(f"Element-pair key must contain exactly two symbols: {value!r}")
    parsed = [parse_elements(item)[0] for item in parts]
    return _pair_label(parsed[0], parsed[1])


def _load_chemistry_profile(value: str | Path | dict[str, Any] | None) -> dict[str, Any] | None:
    if value is None or (isinstance(value, str) and value.strip().lower() in {"", "none", "off"}):
        return None
    if isinstance(value, dict):
        return dict(value)
    text_value = str(value).strip()
    if text_value.lower() == "p_au_au111":
        return json.loads(json.dumps(_P_AU_AU111_PROFILE))
    path = Path(text_value).expanduser()
    if not path.is_file():
        raise ValueError(f"Chemistry profile must be 'p_au_au111' or an existing JSON file: {path}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Chemistry profile JSON must contain one object.")
    payload.setdefault("name", path.stem)
    payload.setdefault("profile_path", str(path))
    return payload


def _reference_pair_targets(
    elements: Sequence[str], reference_poscars: Sequence[str | Path] | None,
) -> tuple[dict[str, float], list[str]]:
    """Estimate bonded pair distances from references without treating distant pairs as bonds."""

    from pymatgen.core import Structure
    from .adsorption import _covalent_radius_A

    requested = {_pair_label(left, right) for index, left in enumerate(elements) for right in elements[index:]}
    values: dict[str, list[float]] = {key: [] for key in requested}
    files: list[str] = []
    for raw in reference_poscars or []:
        path = Path(raw)
        candidates = [path] if path.is_file() else sorted(path.rglob("POSCAR*")) if path.is_dir() else []
        for candidate in candidates:
            try:
                structure = Structure.from_file(str(candidate))
            except Exception:
                continue
            files.append(str(candidate))
            for first in range(len(structure)):
                left = structure[first].specie.symbol
                if left not in elements:
                    continue
                for second in range(first + 1, len(structure)):
                    right = structure[second].specie.symbol
                    key = _pair_label(left, right)
                    if key not in values:
                        continue
                    distance = float(structure.get_distance(first, second))
                    covalent_sum = _covalent_radius_A(left) + _covalent_radius_A(right)
                    if 1.0e-6 < distance <= 1.35 * covalent_sum:
                        values[key].append(distance)
    return ({key: float(np.median(distances)) for key, distances in values.items() if distances}, files)


def _resolve_pair_distance_rules(
    elements: Sequence[str], *, distance_policy: str, global_minimum_A: float,
    pair_distance_overrides: dict[str, Any] | None,
    chemistry_profile: str | Path | dict[str, Any] | None,
    pair_reference_poscars: Sequence[str | Path] | None,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any] | None]:
    """Resolve auditable element-pair collision and optional bond-window rules."""

    from .adsorption import _covalent_radius_A

    policy = str(distance_policy).strip().lower()
    if policy not in {"element_aware", "legacy_global"}:
        raise ValueError("distance_policy must be element_aware or legacy_global.")
    if float(global_minimum_A) < 0:
        raise ValueError("min_ads_ads_dist must not be negative.")
    profile = _load_chemistry_profile(chemistry_profile)
    profile_pairs = {
        _normalise_pair_label(key): dict(value) if isinstance(value, dict) else {"target_A": float(value)}
        for key, value in ((profile or {}).get("pairs") or {}).items()
    }
    reference_targets, reference_files = _reference_pair_targets(elements, pair_reference_poscars)
    overrides = {
        _normalise_pair_label(key): dict(value) if isinstance(value, dict) else {"hard_min_A": float(value)}
        for key, value in (pair_distance_overrides or {}).items()
    }
    rules: dict[str, dict[str, Any]] = {}
    for index, left in enumerate(elements):
        for right in elements[index:]:
            label = _pair_label(left, right)
            covalent_sum = float(_covalent_radius_A(left) + _covalent_radius_A(right))
            row: dict[str, Any] = {
                "pair": label,
                "elements": label.split("-"),
                "covalent_radius_sum_A": covalent_sum,
                "global_minimum_A": float(global_minimum_A),
                "hard_min_A": (float(global_minimum_A) if policy == "legacy_global"
                               else max(float(global_minimum_A), 0.80 * covalent_sum)),
                "hard_min_source": ("legacy_global" if policy == "legacy_global"
                                    else "max(global_minimum,0.80*covalent_radius_sum)"),
                "target_A": covalent_sum,
                "target_source": "covalent_radius_sum",
            }
            if label in profile_pairs:
                configured = profile_pairs[label]
                if configured.get("target_A") is not None:
                    row["target_A"] = float(configured["target_A"])
                    row["target_source"] = str(configured.get("source") or f"chemistry_profile:{profile.get('name')}")
                if configured.get("hard_min_A") is not None:
                    row["hard_min_A"] = float(configured["hard_min_A"])
                    row["hard_min_source"] = str(
                        configured.get("source") or f"chemistry_profile:{profile.get('name')}"
                    )
                row["bond_tolerance_fraction"] = float(configured.get("bond_tolerance_fraction", 0.15))
            if label in reference_targets:
                row["target_A"] = float(reference_targets[label])
                row["target_source"] = "reference_poscar_median_bonded_pair"
                row["hard_min_A"] = 0.80 * float(reference_targets[label])
                row["hard_min_source"] = "0.80*reference_poscar_median_bonded_pair"
            override = overrides.get(label, {})
            for field in ("target_A", "hard_min_A", "bond_min_A", "bond_max_A", "bond_tolerance_fraction"):
                if override.get(field) is not None:
                    row[field] = float(override[field])
            if override:
                if override.get("hard_min_A") is not None:
                    row["hard_min_source"] = "user_pair_override"
                if override.get("target_A") is not None:
                    row["target_source"] = "user_pair_override"
            tolerance = float(row.get("bond_tolerance_fraction", 0.15))
            row.setdefault("bond_min_A", float(row["target_A"]) * (1.0 - tolerance))
            row.setdefault("bond_max_A", float(row["target_A"]) * (1.0 + tolerance))
            row["hard_min_A"] = max(float(global_minimum_A), float(row["hard_min_A"]))
            if float(row["bond_min_A"]) > float(row["bond_max_A"]):
                raise ValueError(f"Invalid bond window for {label}: minimum exceeds maximum.")
            rules[label] = row
    if profile is not None:
        profile["reference_pair_poscars"] = reference_files
    return rules, profile


def _pair_geometry_audit(
    slab: Any, elements: Sequence[str], targets: Sequence[dict[str, Any]],
    rules: dict[str, dict[str, Any]], *, left_count: int | None = None,
) -> dict[str, Any]:
    """Audit complete 3D PBC distances for one orbit, two orbits, or a final decoration."""

    from .adsorption import introduced_atom_cart_coord, slab_pair_distance_cart

    if len(elements) != len(targets):
        raise ValueError("Pair-distance audit requires one element for every target.")
    coordinates = [introduced_atom_cart_coord(slab, dict(target)) for target in targets]
    minima: dict[str, float] = {}
    edges: list[dict[str, Any]] = []
    violations: list[dict[str, Any]] = []
    for first, second in combinations(range(len(coordinates)), 2):
        if left_count is not None and ((first < left_count) == (second < left_count)):
            continue
        label = _pair_label(str(elements[first]), str(elements[second]))
        rule = rules[label]
        distance = float(slab_pair_distance_cart(slab, coordinates[first], coordinates[second]))
        minima[label] = min(minima.get(label, math.inf), distance)
        if float(rule["bond_min_A"]) <= distance <= float(rule["bond_max_A"]):
            edges.append({"atoms_1based": [first + 1, second + 1], "pair": label,
                          "distance_A": distance, "target_A": float(rule["target_A"]),
                          "relative_deviation": abs(distance - float(rule["target_A"])) / float(rule["target_A"])})
        if distance + 1.0e-9 < float(rule["hard_min_A"]):
            violations.append({
                "reason": "element_pair_distance_too_short",
                "atoms_1based": [first + 1, second + 1],
                "pair": label,
                "distance_A": distance,
                "hard_min_A": float(rule["hard_min_A"]),
                "hard_min_source": rule["hard_min_source"],
            })
    return {
        "valid": not violations,
        "minimum_by_pair_A": {key: float(value) for key, value in sorted(minima.items())},
        "minimum_distance_A": min(minima.values(), default=None),
        "bond_edges": edges,
        "violations": violations,
    }


def _topology_audit(
    elements: Sequence[str], pair_audit: dict[str, Any], profile: dict[str, Any] | None,
) -> dict[str, Any]:
    """Build an adsorbate-only bond graph; substrate atoms never enter this graph."""

    count = len(elements)
    adjacency = [set() for _ in range(count)]
    deviations: list[float] = []
    for edge in pair_audit.get("bond_edges", []):
        left, right = (int(value) - 1 for value in edge["atoms_1based"])
        adjacency[left].add(right); adjacency[right].add(left)
        deviations.append(float(edge["relative_deviation"]))
    visited: set[int] = set()
    if count:
        stack = [0]
        while stack:
            current = stack.pop()
            if current in visited:
                continue
            visited.add(current); stack.extend(adjacency[current] - visited)
    degrees = [len(value) for value in adjacency]
    isolated = [index + 1 for index, value in enumerate(degrees) if value == 0]
    species = set(map(str, elements))
    classification = ("pure_P" if species == {"P"} else
                      "p_au_mixed" if species == {"P", "Au"} else "generic")
    constraints: list[dict[str, Any]] = []
    topology = (profile or {}).get("topology") or {}
    if classification == "pure_P" and topology:
        lower, upper = topology.get("pure_P_coordination", [2, 3])
        for index, degree in enumerate(degrees):
            constraints.append({"atom_1based": index + 1, "element": elements[index],
                                "constraint": "P-P coordination", "value": degree,
                                "allowed": [lower, upper], "passed": lower <= degree <= upper})
    elif classification == "p_au_mixed" and topology:
        p_bounds = topology.get("mixed_P_total_coordination", [2, 3])
        au_bounds = topology.get("mixed_Au_P_coordination", [2, 3])
        for index, element in enumerate(elements):
            if element == "P":
                value, bounds, label = degrees[index], p_bounds, "P total coordination"
            else:
                value = sum(1 for neighbour in adjacency[index] if elements[neighbour] == "P")
                bounds, label = au_bounds, "Au-P coordination"
            constraints.append({"atom_1based": index + 1, "element": element,
                                "constraint": label, "value": value, "allowed": list(bounds),
                                "passed": int(bounds[0]) <= value <= int(bounds[1])})
    connected = bool(count and len(visited) == count)
    constraint_passed = all(bool(row["passed"]) for row in constraints)
    connectivity_required = bool(topology.get("require_periodic_connectivity", False))
    valid = constraint_passed and (connected or not connectivity_required)
    rms = math.sqrt(sum(value * value for value in deviations) / len(deviations)) if deviations else None
    score = max(0.0, 1.0 - (float(rms or 0.0) + len(isolated) / max(1, count)))
    if connectivity_required and not connected:
        score *= 0.5
    return {
        "classification": classification,
        "adsorbate_only": True,
        "bond_graph": {"edges": pair_audit.get("bond_edges", []), "degrees": degrees},
        "connected": connected,
        "isolated_atoms_1based": isolated,
        "bond_relative_deviation_rms": rms,
        "constraints": constraints,
        "valid": valid,
        "score": float(score),
    }


def _lattice_aligned_grid(
    lattice: Any, spacing_A: float, origin: Sequence[float], lattice_family: str,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Build a full-cell regular grid parallel to input a/b with a safe actual spacing."""

    a = np.asarray(lattice.matrix[0], dtype=float)
    b = np.asarray(lattice.matrix[1], dtype=float)
    la, lb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if spacing_A <= 0:
        raise ValueError("lateral grid spacing must be positive.")
    na = max(1, int(math.floor(la / spacing_A)))
    nb = max(1, int(math.floor(lb / spacing_A)))
    if lattice_family in {"hexagonal", "square", "centered_rectangular"}:
        common = max(1, min(na, nb))
        na = nb = common

    def shortest_grid_vector(count_a: int, count_b: int) -> float:
        ga, gb = a / count_a, b / count_b
        return min(float(np.linalg.norm(vector)) for vector in (ga, gb, ga + gb, ga - gb)
                   if np.linalg.norm(vector) > 1.0e-10)

    while shortest_grid_vector(na, nb) + 1.0e-9 < spacing_A and (na > 1 or nb > 1):
        if lattice_family in {"hexagonal", "square", "centered_rectangular"}:
            na = nb = max(1, na - 1)
        elif la / na <= lb / nb and na > 1:
            na -= 1
        elif nb > 1:
            nb -= 1
        else:
            break
    origin_uv = np.mod(np.asarray(origin, dtype=float)[:2], 1.0)
    rows: list[dict[str, Any]] = []
    for i in range(na):
        for j in range(nb):
            frac = np.mod(origin_uv + np.asarray([i / na, j / nb]), 1.0)
            rows.append({"frac_coord": frac.tolist(), "grid_index": [i, j],
                         "position_class": "free_grid"})
    return rows, {
        "grid_divisions": [na, nb],
        "full_cell_grid_point_count": na * nb,
        "actual_minimum_spacing_A": shortest_grid_vector(na, nb),
        "grid_basis_cart_A": [(a / na).tolist(), (b / nb).tolist()],
        "grid_angle_deg": float(np.degrees(np.arccos(np.clip(np.dot(a, b) / (la * lb), -1.0, 1.0)))),
    }


def _grid_compatibility_key(
    lattice: Any, group: str, origin: Sequence[float], basis_orientation: str,
) -> dict[str, Any]:
    """Stable identity of the geometry that a locked lateral grid belongs to."""

    matrix = np.asarray(lattice.matrix, dtype=float)
    return {
        "surface_lattice_ab_A": np.round(matrix[:2], 8).tolist(),
        "wallpaper_group": str(group),
        "symmetry_origin_frac": np.round(np.mod(np.asarray(origin, dtype=float)[:2], 1.0), 8).tolist(),
        "basis_orientation": str(basis_orientation),
    }


def _grid_catalog_id(compatibility: dict[str, Any], rows: Sequence[dict[str, Any]]) -> str:
    payload = {
        "compatibility": compatibility,
        "points": [{"grid_index": row.get("grid_index"),
                    "frac_coord": np.round(np.asarray(row["frac_coord"], dtype=float)[:2], 10).tolist()}
                   for row in rows],
    }
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return f"grid_{digest[:16]}"


def _load_grid_catalog(value: str | Path | dict[str, Any]) -> dict[str, Any]:
    if isinstance(value, dict):
        return dict(value)
    path = Path(value)
    if path.is_dir():
        path = path / "grid_catalog.json"
    if not path.is_file():
        raise ValueError(f"Locked grid catalog does not exist: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _validate_grid_catalog(
    payload: dict[str, Any], lattice: Any, group: str,
    origin: Sequence[float], basis_orientation: str,
) -> None:
    expected = _grid_compatibility_key(lattice, group, origin, basis_orientation)
    actual = payload.get("compatibility") or {}
    if actual != expected:
        raise ValueError(
            "The locked grid catalog is incompatible with the current surface lattice, wallpaper group, "
            "symmetry origin, or basis orientation. Create a new grid catalog."
        )
    if not payload.get("grid_rows"):
        raise ValueError("The locked grid catalog contains no grid points.")


def _save_grid_catalog(
    root: Path, lattice: Any, group: str, origin: Sequence[float], basis_orientation: str,
    rows: Sequence[dict[str, Any]], audit: dict[str, Any], spacing_audit: dict[str, Any] | None,
) -> dict[str, Any]:
    compatibility = _grid_compatibility_key(lattice, group, origin, basis_orientation)
    grid_id = _grid_catalog_id(compatibility, rows)
    directory = root / "grid_catalogs" / f"group_{group}" / grid_id
    payload = {
        "schema_version": 1,
        "grid_id": grid_id,
        "locked": True,
        "compatibility": compatibility,
        "grid_rows": list(rows),
        "grid": dict(audit),
        "creation_spacing": spacing_audit,
        "element_independent_lateral_coordinates": True,
    }
    path = directory / "grid_catalog.json"
    _write_json(path, payload)
    latest = directory.parent / "latest.json"
    _write_json(latest, {"grid_id": grid_id, "grid_catalog": str(path)})
    payload["grid_catalog_path"] = str(path)
    return payload


def _minimum_orbit_distance_A(lattice: Any, left: dict[str, Any], right: dict[str, Any]) -> float:
    from ..symmetry2d import periodic_xy_vector

    left_points = left.get("orbit_frac_2d") or [left["frac_coord"][:2]]
    right_points = right.get("orbit_frac_2d") or [right["frac_coord"][:2]]
    return min(float(np.linalg.norm(periodic_xy_vector(lattice, a, b)))
               for a in left_points for b in right_points)


def _orbit_self_minimum_distance_A(lattice: Any, row: dict[str, Any]) -> float:
    from ..symmetry2d import periodic_xy_vector

    points = row.get("orbit_frac_2d") or [row["frac_coord"][:2]]
    return min((float(np.linalg.norm(periodic_xy_vector(lattice, left, right)))
                for left, right in combinations(points, 2)), default=math.inf)


def _thin_physical_orbits_by_spacing(
    lattice: Any, seeds: Sequence[dict[str, Any]], spacing_A: float,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Deterministically thin already closed standard-site orbits.

    The operation works on real standard-site orbits, so an ASU sampling grid
    can no longer disappear merely because its spacing exceeds the ASU size.
    """

    # Prefer the most internally dispersed closed orbit in each sampling
    # neighbourhood.  This prevents a tightly self-colliding orbit from being
    # selected first and then greedily deleting a nearby usable orbit.
    ordered = sorted((dict(row) for row in seeds), key=lambda row: (
        -_orbit_self_minimum_distance_A(lattice, row),
        str(row.get("orbit_site_family") or row.get("site_label") or ""),
        str(row.get("physical_site_id") or row.get("target_name") or ""),
        int(row.get("seed_id", 0)),
    ))
    kept: list[dict[str, Any]] = []
    removed: list[dict[str, Any]] = []
    for row in ordered:
        distances = [(_minimum_orbit_distance_A(lattice, row, chosen), chosen) for chosen in kept]
        nearest = min(distances, key=lambda item: item[0]) if distances else None
        if nearest is None or nearest[0] + 1.0e-9 >= float(spacing_A):
            item = dict(row)
            item["snap_source_frac"] = list(map(float, row["frac_coord"][:2]))
            item["snap_distance_A"] = 0.0
            item["nearest_retained_orbit_distance_A"] = None if nearest is None else float(nearest[0])
            kept.append(item)
        else:
            removed.append({
                "seed_id": int(row["seed_id"]),
                "physical_site_id": row.get("physical_site_id") or row.get("target_name"),
                "nearest_retained_seed_id": int(nearest[1]["seed_id"]),
                "nearest_retained_distance_A": float(nearest[0]),
                "reason": "removed_by_physical_orbit_spacing",
            })
    for index, row in enumerate(kept, 1):
        row["original_seed_id"] = int(row["seed_id"])
        row["seed_id"] = index
    retained_original_ids = {int(row["original_seed_id"]) for row in kept}
    return kept, {
        "method": "self_dispersion_first_standard_orbit_sampling",
        "spacing_semantics": "candidate_sampling_resolution_only",
        "requested_spacing_A": float(spacing_A),
        "closed_orbit_count_before_thinning": len(ordered),
        "retained_orbit_count": len(kept),
        "removed_orbit_count": len(removed),
        "removed_orbits": removed,
        "source_orbits": [{
            "seed_id": int(row["seed_id"]),
            "site_family": _seed_family(row),
            "orbit_multiplicity": int(row.get("orbit_multiplicity") or 1),
            "self_minimum_image_distance_A": _orbit_self_minimum_distance_A(lattice, row),
            "retained": int(row["seed_id"]) in retained_original_ids,
        } for row in ordered],
        "nonempty_guarantee": bool(not ordered or kept),
    }


def _normalise_seed_id_filter(value: Sequence[int] | str | None) -> set[int] | None:
    if value is None:
        return None
    if isinstance(value, str):
        text_value = value.strip().lower()
        if not text_value or text_value == "all":
            return None
        result: set[int] = set()
        for token in re.split(r"[\s,]+", text_value):
            if not token:
                continue
            if "-" in token:
                first, last = token.split("-", 1)
                lower, upper = int(first), int(last)
                if lower < 1 or upper < lower:
                    raise ValueError(f"Invalid seed ID range: {token}")
                result.update(range(lower, upper + 1))
            else:
                result.add(int(token))
        return result
    return {int(item) for item in value}


def _seed_family(row: dict[str, Any]) -> str:
    return str(row.get("orbit_site_family") or row.get("site_label") or
               row.get("raw_site_type") or row.get("position_class") or "unknown").lower()


def _availability_adjusted_assignment_count(
    catalog: Sequence[dict[str, Any]], elements: Sequence[str], occupancy_selection: str,
    independent_orbit_count: int, count_bounds: dict[str, tuple[int, int]] | None,
    target_adsorbate_count: int | None, max_states: int = 200000,
) -> int | None:
    """Coefficient count of the finite seed generating function.

    A bounded state table keeps this diagnostic from becoming the expensive
    part of a large search.  ``None`` means the symbolic formula remains valid
    but the exact coefficient was intentionally not expanded.
    """

    mode = str(occupancy_selection)
    zero = tuple(0 for _ in elements)
    states: dict[tuple[tuple[int, ...], int], int] = {(zero, 0): 1}
    for row in catalog:
        updated = dict(states)
        multiplicity = int(row.get("orbit_multiplicity") or 0)
        availability = row.get("element_availability") or {}
        for (counts, final_atoms), ways in states.items():
            for element_index, element in enumerate(elements):
                if not bool((availability.get(element) or {}).get("available")):
                    continue
                new_counts = list(counts)
                new_counts[element_index] += 1
                if mode == "independent_orbits" and sum(new_counts) > int(independent_orbit_count):
                    continue
                if mode == "per_element_orbits" and count_bounds is not None:
                    if new_counts[element_index] > int(count_bounds[element][1]):
                        continue
                new_final = final_atoms + multiplicity
                if mode == "total_adsorbates" and new_final > int(target_adsorbate_count or 0):
                    continue
                key = (tuple(new_counts), new_final)
                updated[key] = updated.get(key, 0) + ways
        states = updated
        if len(states) > max_states:
            return None
    total = 0
    for (counts, final_atoms), ways in states.items():
        if mode == "independent_orbits" and sum(counts) == int(independent_orbit_count):
            total += ways
        elif mode == "per_element_orbits" and count_bounds is not None and all(
                count_bounds[element][0] <= counts[index] <= count_bounds[element][1]
                for index, element in enumerate(elements)) and sum(counts) > 0:
            total += ways
        elif mode == "total_adsorbates" and final_atoms == int(target_adsorbate_count or 0):
            total += ways
    return int(total)


def _configuration_count_report(
    summary: dict[str, Any], elements: Sequence[str], catalog_before_filter: int,
) -> dict[str, Any]:
    catalog = list(summary.get("orbit_catalog") or [])
    m = len(catalog)
    mode = str(summary.get("occupancy_selection"))
    formula = r"P({x_e},y) = product_s (1 + sum_{e in A_s} x_e y^{m_s})"
    if mode == "independent_orbits":
        k = int(summary.get("independent_orbit_count") or 0)
        simplified = f"C({m},{k}) * {len(elements)}^{k}"
    elif mode == "per_element_orbits" and summary.get("independent_orbit_counts_by_element"):
        counts = summary["independent_orbit_counts_by_element"]
        k = sum(int(value) for value in counts.values())
        denominator = " * ".join(f"{name}!" for name, value in counts.items() if int(value) > 0) or "1"
        simplified = f"{m}! / (({m}-{k})! * {denominator})"
    elif mode == "total_adsorbates":
        simplified = f"coefficient of y^{int(summary.get('target_adsorbate_count') or 0)} in P"
    else:
        simplified = "catalog only"
    stages = [
        {"name": "fixed_complete_grid_or_physical_catalog", "count": int(catalog_before_filter)},
        {"name": "seed_and_family_filter", "count": m},
        {"name": "element_height_feasibility", "count": summary.get("availability_adjusted_assignment_count")},
        {"name": "requested_composition_upper_bound", "count": int(summary.get("raw_assignment_count") or 0)},
        {"name": "geometry_compatible_leaves", "count": int(summary.get("considered_structures") or 0)},
        {"name": "symmetry_unique", "count": int(summary.get("unique_candidate_count_before_output_limit") or 0)},
        {"name": str(summary.get("output_selection_policy") or "output"),
         "count": int(summary.get("candidate_count") or 0)},
    ]
    return {
        "schema_version": 1,
        "wallpaper_group": summary.get("wallpaper_group"),
        "site_pool": summary.get("site_pool"),
        "grid_id": (summary.get("lattice_aligned_grid") or {}).get("grid_id"),
        "element_palette": list(elements),
        "independent_seed_count_M": m,
        "orbit_multiplicities": [int(row.get("orbit_multiplicity") or 0) for row in catalog],
        "general_generating_function": formula,
        "request_formula": simplified,
        "availability_adjusted_assignment_count": summary.get("availability_adjusted_assignment_count"),
        "stages": stages,
        "tree": [row["name"] for row in stages],
    }


def _write_configuration_count_report(outdir: Path, report: dict[str, Any]) -> tuple[Path, Path]:
    json_path = outdir / "configuration_count_report.json"
    markdown_path = outdir / "configuration_count_report.md"
    _write_json(json_path, report)
    lines = [
        "# Symmetry adsorption configuration count report", "",
        f"- Wallpaper group: `{report.get('wallpaper_group')}`",
        f"- Site pool: `{report.get('site_pool')}`",
        f"- Locked grid ID: `{report.get('grid_id') or 'not applicable'}`",
        f"- Independent available seeds M: `{report.get('independent_seed_count_M')}`",
        f"- Elements: `{', '.join(report.get('element_palette') or [])}`", "",
        "## Counting expressions", "",
        f"- Request: `{report.get('request_formula')}`",
        f"- General: `{report.get('general_generating_function')}`",
        f"- Availability-adjusted coefficient: `{report.get('availability_adjusted_assignment_count')}`", "",
        "## Generation tree", "",
    ]
    stages = report.get("stages") or []
    for index, row in enumerate(stages):
        lines.append(f"{'  ' * index}{'└─' if index else ''} {row['name']}: {row.get('count')}")
    markdown_path.parent.mkdir(parents=True, exist_ok=True)
    markdown_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return markdown_path, json_path


def _plot_orbit_pool_selection(outdir: Path, rows: Sequence[dict[str, Any]]) -> tuple[Path, Path]:
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7, 7))
    for eligible, color, marker, label in (
        (True, "tab:blue", "o", "eligible orbit"),
        (False, "tab:gray", "x", "excluded orbit"),
    ):
        selected = [row for row in rows if bool(row.get("orbit_pool_eligible")) is eligible]
        if selected:
            uv = np.asarray([row["frac_coord"][:2] for row in selected], dtype=float)
            axis.scatter(uv[:, 0], uv[:, 1], c=color, marker=marker, s=45, label=label)
            for row, point in zip(selected, uv):
                axis.annotate(str(row["seed_id"]), (point[0], point[1]), xytext=(3, 3),
                              textcoords="offset points", fontsize=7)
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="fractional u", ylabel="fractional v",
             title="ASU orbit-pool selection (occupancy is optional)")
    axis.set_aspect("equal")
    axis.grid(alpha=0.2)
    if rows:
        axis.legend(loc="best")
    png = outdir / "orbit_pool_selection.png"
    svg = outdir / "orbit_pool_selection.svg"
    figure.tight_layout()
    figure.savefig(png, dpi=220)
    figure.savefig(svg)
    plt.close(figure)
    return png, svg


def _structure_dedup_key(structure: Any, adsorbate_count: int, neighbor_count: int = 8) -> tuple[Any, ...]:
    """Cheap rigid-motion-invariant descriptor used to bucket structures.

    It only has to be a superset filter: distances and heights are invariant
    under translation and rotation, and the expensive StructureMatcher confirms
    the real equivalence afterwards, so a false positive here is harmless while
    a false negative is not.
    """

    total = len(structure)
    count = max(0, min(int(adsorbate_count), total))
    adsorbate_indices = list(range(total - count, total))
    substrate_indices = list(range(total - count))
    lattice = np.asarray(structure.lattice.matrix, dtype=float)
    shifts = [np.asarray([u, v, 0.0], dtype=float) @ lattice for u, v in product((-1, 0, 1), repeat=2)]
    species = tuple(sorted(str(structure[index].specie) for index in adsorbate_indices))
    substrate_cart = np.asarray([structure[index].coords for index in substrate_indices], dtype=float)
    substrate_z = float(substrate_cart[:, 2].max()) if substrate_indices else 0.0
    heights: list[float] = []
    local_distances: list[float] = []
    for index in adsorbate_indices:
        cart = np.asarray(structure[index].coords, dtype=float)
        heights.append(round(float(cart[2] - substrate_z), 3))
        if substrate_indices:
            delta = substrate_cart - cart
            nearest = np.full(len(substrate_indices), np.inf, dtype=float)
            for shift in shifts:
                nearest = np.minimum(nearest, np.linalg.norm(delta + shift, axis=1))
            local_distances.extend(round(float(value), 3) for value in np.sort(nearest)[:neighbor_count])
    pair_distances: list[float] = []
    for first in range(len(adsorbate_indices)):
        for second in range(first + 1, len(adsorbate_indices)):
            delta = (np.asarray(structure[adsorbate_indices[first]].coords, dtype=float)
                     - np.asarray(structure[adsorbate_indices[second]].coords, dtype=float))
            pair_distances.append(round(min(float(np.linalg.norm(delta + shift)) for shift in shifts), 3))
    return (species, tuple(sorted(heights)), tuple(sorted(local_distances)), tuple(sorted(pair_distances)),
            tuple(round(float(value), 3) for value in structure.lattice.parameters))


def _deduplicate_structures(
    entries: list[dict[str, Any]],
    *,
    ltol: float = 0.05,
    stol: float = 0.05,
    angle_tol: float = 1.0,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], int]:
    """Drop translation/rotation-equivalent structures, keeping the first representative.

    The tolerances are deliberately tight: every candidate shares the same
    substrate, so only the adsorbate placement can differ, and structures that
    differ by more than a few hundredths of an Angstrom are genuinely different
    relaxation starting points that must not be merged.
    """

    if len(entries) < 2:
        return list(entries), [], 0
    from pymatgen.analysis.structure_matcher import StructureMatcher

    matcher = StructureMatcher(ltol=ltol, stol=stol, angle_tol=angle_tol,
                               primitive_cell=False, scale=False, attempt_supercell=False)
    buckets: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    unique: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []
    comparisons = 0
    for entry in entries:
        key = _structure_dedup_key(entry["structure"], int(entry.get("adsorbate_count") or 0))
        matched: dict[str, Any] | None = None
        for representative in buckets.get(key, []):
            comparisons += 1
            try:
                if matcher.fit(representative["structure"], entry["structure"]):
                    matched = representative
                    break
            except Exception:
                continue
        if matched is None:
            buckets.setdefault(key, []).append(entry)
            unique.append(entry)
            continue
        duplicates.append({
            "duplicate_of": matched.get("structure_id"),
            "reason": "geometrically_equivalent",
            "site_label": entry.get("site_label"),
            "adsorbate": entry.get("adsorbate"),
            "bond_scale": entry.get("bond_scale"),
        })
    return unique, duplicates, comparisons


def _canonical_decoration_fingerprint(
    lattice: Any,
    targets: Sequence[dict[str, Any]],
    elements: Sequence[str],
    operations: Sequence[Any],
    *,
    fractional_digits: int = 8,
    height_digits: int = 6,
) -> tuple[Any, ...]:
    """Canonical added-atom occupancy under 2D PBC and wallpaper operations.

    All candidates in the native 06 workflow share the exact same substrate.
    Comparing the several-hundred-atom slab repeatedly is therefore unnecessary:
    only the species-labelled decoration can distinguish two candidates.
    """

    if len(targets) != len(elements):
        raise ValueError("Decoration targets and elements must have the same length.")
    operation_list = list(operations)
    if not operation_list:
        raise ValueError("At least one wallpaper operation is required for decoration deduplication.")
    representations: list[tuple[Any, ...]] = []
    for operation in operation_list:
        rows: list[tuple[Any, ...]] = []
        for target, element in zip(targets, elements):
            frac = np.asarray(
                target.get("frac_coord") or lattice.get_fractional_coords(target["cart_coord"]),
                dtype=float,
            )
            uv = np.mod(operation.M @ frac[:2] + operation.t, 1.0)
            uv[np.isclose(uv, 1.0, atol=10.0 ** (-fractional_digits))] = 0.0
            cart = np.asarray(target.get("cart_coord") or lattice.get_cartesian_coords(frac), dtype=float)
            rows.append((
                str(element),
                round(float(uv[0]), fractional_digits),
                round(float(uv[1]), fractional_digits),
                round(float(cart[2]), height_digits),
            ))
        representations.append(tuple(sorted(rows)))
    return min(representations)


def _deduplicate_decorations(
    entries: list[dict[str, Any]],
    lattice: Any,
    operations: Sequence[Any],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], float]:
    """Deduplicate decorations without invoking full-slab StructureMatcher."""

    started = time.perf_counter()
    seen: dict[tuple[Any, ...], dict[str, Any]] = {}
    unique: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []
    for entry in entries:
        fingerprint = _canonical_decoration_fingerprint(
            lattice,
            entry["targets"],
            entry["atom_elements"],
            operations,
        )
        entry["decoration_fingerprint"] = fingerprint
        representative = seen.get(fingerprint)
        if representative is None:
            seen[fingerprint] = entry
            unique.append(entry)
            continue
        duplicates.append({
            "duplicate_of": representative.get("candidate_id", representative.get("seed_id")),
            "reason": "wallpaper_occupancy_equivalent",
            "site_label": entry.get("site_label"),
            "adsorbate": entry.get("adsorbate"),
            "bond_scale": entry.get("bond_scale"),
            "candidate_id": entry.get("candidate_id"),
        })
    return unique, duplicates, time.perf_counter() - started


def _top_layer_dedup_operations(
    slab: Any,
    requested_operations: Sequence[Any],
    *,
    xy_tolerance_A: float = 0.05,
    z_tolerance_A: float = 0.05,
    layer_tolerance_A: float = 0.20,
) -> tuple[list[Any], dict[str, Any]]:
    """Find affine operations that preserve the real outermost-layer motif."""

    from scipy.spatial import cKDTree

    from ..symmetry2d import AffineOp2D, surface_atom_selection

    selection = surface_atom_selection(slab, "top", 1, None, layer_tolerance_A)
    indices = list(selection["indices"])
    heights = np.asarray(selection["heights_A"], dtype=float)
    lattice_ab = np.asarray(slab.lattice.matrix[:2], dtype=float)
    symbols = [slab[index].specie.symbol for index in indices]
    frac_rows = np.asarray([slab[index].frac_coords[:2] for index in indices], dtype=float)
    periodic_shifts = np.asarray(list(product((-1, 0, 1), repeat=2)), dtype=float)
    lookup: dict[str, dict[str, Any]] = {}
    for symbol in sorted(set(symbols)):
        local_rows = np.asarray([row for row, value in enumerate(symbols) if value == symbol], dtype=int)
        tiled_frac = np.concatenate([frac_rows[local_rows] + shift for shift in periodic_shifts], axis=0)
        lookup[symbol] = {
            "rows": local_rows,
            "tree": cKDTree(tiled_frac @ lattice_ab),
            "target_rows": np.tile(local_rows, len(periodic_shifts)),
        }

    def preserves(operation: Any) -> bool:
        transformed = np.mod(
            frac_rows @ np.asarray(operation.M, dtype=float).T + np.asarray(operation.t, dtype=float),
            1.0,
        )
        for symbol, data in lookup.items():
            source_rows = data["rows"]
            tree = data["tree"]
            target_rows = data["target_rows"]
            query_count = min(9, len(target_rows))
            distances, nearest = tree.query(transformed[source_rows] @ lattice_ab, k=query_count)
            distances = np.atleast_2d(distances)
            nearest = np.atleast_2d(nearest)
            if len(source_rows) == 1:
                distances = distances.reshape(1, -1)
                nearest = nearest.reshape(1, -1)
            matched: list[int] = []
            for local_index, source_row in enumerate(source_rows):
                target_row: int | None = None
                for distance, tiled_index in zip(distances[local_index], nearest[local_index]):
                    candidate_row = int(target_rows[int(tiled_index)])
                    if float(distance) <= xy_tolerance_A and abs(
                        float(heights[indices[int(source_row)]] - heights[indices[candidate_row]])
                    ) <= z_tolerance_A:
                        target_row = candidate_row
                        break
                if target_row is None:
                    return False
                matched.append(target_row)
            if len(set(matched)) != len(source_rows):
                return False
        return True

    anchor = min(indices)
    translations: list[list[float]] = []
    for index in indices:
        if slab[index].specie.symbol != slab[anchor].specie.symbol:
            continue
        if abs(float(heights[index] - heights[anchor])) > z_tolerance_A:
            continue
        translation = np.mod(np.asarray(slab[index].frac_coords[:2]) - np.asarray(slab[anchor].frac_coords[:2]), 1.0)
        trial = AffineOp2D("T", ((1.0, 0.0), (0.0, 1.0)), tuple(translation.tolist()))
        if preserves(trial) and not any(np.linalg.norm(np.mod(translation - old + 0.5, 1.0) - 0.5) < 1.0e-7
                                        for old in map(np.asarray, translations)):
            translations.append(translation.tolist())
    if not translations:
        translations = [[0.0, 0.0]]
    accepted: list[Any] = []
    seen: set[tuple[float, ...]] = set()
    for operation in requested_operations:
        matching_offset: np.ndarray | None = None
        for translation in translations:
            trial = AffineOp2D(
                f"{operation.name}+T",
                tuple(map(tuple, np.asarray(operation.M, dtype=float).tolist())),
                tuple(np.mod(np.asarray(operation.t) + np.asarray(translation), 1.0).tolist()),
            )
            if preserves(trial):
                matching_offset = np.asarray(translation, dtype=float)
                break
        if matching_offset is None:
            continue
        for translation in translations:
            total_translation = np.mod(
                np.asarray(operation.t) + matching_offset + np.asarray(translation), 1.0,
            )
            key = tuple(np.round(operation.M, 8).ravel()) + tuple(np.round(total_translation, 8))
            if key in seen:
                continue
            seen.add(key)
            accepted.append(AffineOp2D(
                f"top:{operation.name}",
                tuple(map(tuple, np.asarray(operation.M, dtype=float).tolist())),
                tuple(total_translation.tolist()),
            ))
    if not accepted:
        identity = next((op for op in requested_operations if np.allclose(op.M, np.eye(2))), None)
        accepted = [identity] if identity is not None else [requested_operations[0]]
    return accepted, {
        "top_layer_atom_count": len(indices),
        "top_layer_internal_translation_count": len(translations),
        "top_layer_dedup_operation_count": len(accepted),
        "top_layer_atom_indices_1based": [index + 1 for index in indices],
    }


def _seed_operation_maps(
    catalog: Sequence[dict[str, Any]], lattice: Any, operations: Sequence[Any],
    tolerance_A: float = 0.05,
    respect_site_family: bool = False,
    require_complete: bool = False,
) -> list[dict[int, int]]:
    """Precompute how real top-layer symmetries permute ASU seed orbits."""

    from scipy.spatial import cKDTree

    lattice_ab = np.asarray(lattice.matrix[:2], dtype=float)
    shifts = np.asarray(list(product((-1, 0, 1), repeat=2)), dtype=float)
    orbit_points: list[np.ndarray] = []
    orbit_seed_ids: list[int] = []
    for candidate in catalog:
        for point in candidate.get("orbit_frac_2d") or [candidate["frac_coord"][:2]]:
            orbit_points.append(np.mod(np.asarray(point, dtype=float)[:2], 1.0))
            orbit_seed_ids.append(int(candidate["seed_id"]))
    if not orbit_points:
        return []
    base_points = np.asarray(orbit_points, dtype=float)
    tiled_points = np.concatenate([base_points + shift for shift in shifts], axis=0)
    tiled_ids = np.tile(np.asarray(orbit_seed_ids, dtype=int), len(shifts))
    tree = cKDTree(tiled_points @ lattice_ab)
    representatives = np.asarray([seed["frac_coord"][:2] for seed in catalog], dtype=float)
    representative_ids = [int(seed["seed_id"]) for seed in catalog]
    families = {
        int(seed["seed_id"]): str(seed.get("orbit_site_family") or seed.get("site_label") or
                                  seed.get("position_class") or "")
        for seed in catalog
    }
    maps: list[dict[int, int]] = []
    seen_maps: set[tuple[tuple[int, int], ...]] = set()
    for operation in operations:
        transformed = np.mod(
            representatives @ np.asarray(operation.M, dtype=float).T + np.asarray(operation.t, dtype=float), 1.0)
        distances, nearest = tree.query(transformed @ lattice_ab, k=1)
        mapping = {}
        for source_id, distance, target_index in zip(representative_ids, distances, nearest):
            target_id = int(tiled_ids[int(target_index)])
            if float(distance) > float(tolerance_A):
                continue
            if respect_site_family and families.get(source_id) != families.get(target_id):
                continue
            mapping[source_id] = target_id
        fingerprint = tuple(sorted(mapping.items()))
        if require_complete and len(mapping) != len(catalog):
            continue
        if fingerprint not in seen_maps:
            seen_maps.add(fingerprint)
            maps.append(mapping)
    return maps


def _deduplicate_orbit_occupancies(
    entries: list[dict[str, Any]], seed_maps: Sequence[dict[int, int]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], float]:
    """Canonicalize occupied seed orbits under real top-layer symmetries."""

    started = time.perf_counter()
    seen: dict[tuple[Any, ...], dict[str, Any]] = {}
    unique: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []
    for entry in entries:
        occupied = list(zip(entry["orbit_ids"], entry["orbit_elements"],
                            entry["shared_orbit_heights_A"], entry["orbit_multiplicities"]))
        representations: list[tuple[Any, ...]] = []
        for mapping in seed_maps:
            if not all(int(seed_id) in mapping for seed_id, _, _, _ in occupied):
                continue
            representations.append(tuple(sorted(
                (mapping[int(seed_id)], str(element), round(float(height), 6), int(multiplicity))
                for seed_id, element, height, multiplicity in occupied
            )))
        fingerprint = min(representations) if representations else tuple(sorted(
            (int(seed_id), str(element), round(float(height), 6), int(multiplicity))
            for seed_id, element, height, multiplicity in occupied
        ))
        entry["decoration_fingerprint"] = fingerprint
        representative = seen.get(fingerprint)
        if representative is None:
            seen[fingerprint] = entry
            unique.append(entry)
        else:
            duplicates.append({
                "candidate_id": entry.get("candidate_id"),
                "duplicate_of": representative.get("candidate_id"),
                "reason": "top_layer_plus_adsorbates_equivalent",
            })
    return unique, duplicates, time.perf_counter() - started


def _orbit_occupancy_fingerprint(
    entry: dict[str, Any], seed_maps: Sequence[dict[int, int]],
) -> tuple[Any, ...]:
    """Return the canonical top-layer-aware fingerprint for one decoration."""

    occupied = list(zip(entry["orbit_ids"], entry["orbit_elements"],
                        entry["shared_orbit_heights_A"], entry["orbit_multiplicities"]))
    representations = [tuple(sorted(
        (mapping[int(seed_id)], str(element), round(float(height), 6), int(multiplicity))
        for seed_id, element, height, multiplicity in occupied
    )) for mapping in seed_maps if all(int(seed_id) in mapping for seed_id, _, _, _ in occupied)]
    return min(representations) if representations else tuple(sorted(
        (int(seed_id), str(element), round(float(height), 6), int(multiplicity))
        for seed_id, element, height, multiplicity in occupied
    ))


def _bitset_occupancy_fingerprint(
    occupied: Sequence[tuple[int, str, float, int]],
    seed_maps: Sequence[dict[int, int]],
) -> tuple[Any, ...]:
    """Fast canonical occupancy fingerprint using compact integer bitsets."""

    if len(seed_maps) == 1:
        mapping = seed_maps[0]
        if all(int(seed_id) in mapping for seed_id, _, _, _ in occupied):
            masks: dict[tuple[str, float, int], int] = {}
            for seed_id, element, height, multiplicity in occupied:
                key = (str(element), round(float(height), 6), int(multiplicity))
                masks[key] = masks.get(key, 0) | (1 << max(0, int(mapping[int(seed_id)]) - 1))
            return tuple(sorted((element, height, multiplicity, mask)
                                for (element, height, multiplicity), mask in masks.items()))
    representations: list[tuple[Any, ...]] = []
    for mapping in seed_maps:
        if not all(int(seed_id) in mapping for seed_id, _, _, _ in occupied):
            continue
        masks: dict[tuple[str, float, int], int] = {}
        for seed_id, element, height, multiplicity in occupied:
            key = (str(element), round(float(height), 6), int(multiplicity))
            mapped = int(mapping[int(seed_id)])
            masks[key] = masks.get(key, 0) | (1 << max(0, mapped - 1))
        representations.append(tuple(sorted(
            (element, height, multiplicity, mask)
            for (element, height, multiplicity), mask in masks.items()
        )))
    if representations:
        return min(representations)
    masks: dict[tuple[str, float, int], int] = {}
    for seed_id, element, height, multiplicity in occupied:
        key = (str(element), round(float(height), 6), int(multiplicity))
        masks[key] = masks.get(key, 0) | (1 << max(0, int(seed_id) - 1))
    return tuple(sorted((element, height, multiplicity, mask)
                        for (element, height, multiplicity), mask in masks.items()))


def _seed_height_variants(
    slab: Any,
    seed: dict[str, Any],
    element: str,
    height_mode: str,
    adsorption_height: float,
    height_sampling_policy: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    bond_scales: Sequence[float],
) -> list[dict[str, Any]]:
    """Height/bond variants for one (seed, element) pair.

    ``radius_scan`` and ``manual_height`` already carry their own height family
    and are returned once.  The bond-based modes are evaluated over the whole
    bond-length window so a mismatched default bond can still match the substrate.
    """

    mode = str(height_mode).strip().lower()
    if mode not in {"reference_bond", "manual_bond"} or (mode == "reference_bond" and not (reference_info or {}).get("valid")):
        produced = _symmetry_adsorption_height_variants(
            slab, seed, element, mode, adsorption_height, height_sampling_policy, reference_info, manual_bond_A)
        return [dict(entry, bond_scale=1.0) for entry in produced]
    if mode == "manual_bond" and (manual_bond_A is None or float(manual_bond_A) <= 0):
        raise ValueError("manual_bond_A must be a positive number for height_mode='manual_bond'.")
    output: list[dict[str, Any]] = []
    for scale in bond_scales:
        if mode == "reference_bond":
            info = dict(reference_info or {})
            base = float(info.get("bond_target_A") or info.get("bond_mean_A") or 0.0)
            if base > 0:
                info["bond_target_A"] = base * float(scale)
            produced = _symmetry_adsorption_height_variants(
                slab, seed, element, mode, adsorption_height, height_sampling_policy, info, manual_bond_A)
        else:
            produced = _symmetry_adsorption_height_variants(
                slab, seed, element, mode, adsorption_height, height_sampling_policy,
                reference_info, float(manual_bond_A) * float(scale))
        output.extend(dict(entry, bond_scale=float(scale)) for entry in produced)
    return output


def _nearest_physical_family_match(
    slab: Any,
    lateral: dict[str, Any],
    seed: dict[str, Any],
    physical_targets: Sequence[dict[str, Any]],
    tolerance_A: float,
) -> tuple[dict[str, Any] | None, float | None]:
    """Find the nearest real adsorption site belonging to the seed's family."""

    from ..symmetry2d import periodic_xy_vector

    family = _physical_target_family(list(physical_targets), seed)
    if not family:
        return None, None
    point = np.asarray(lateral["frac_coord"], dtype=float)
    ranked = sorted(
        ((float(np.linalg.norm(periodic_xy_vector(slab.lattice, point, row["frac_coord"]))), row)
         for row in family),
        key=lambda item: (item[0], str(item[1].get("target_name", ""))),
    )
    distance, matched = ranked[0]
    return (dict(matched), distance) if distance <= float(tolerance_A) + 1.0e-9 else (None, distance)


def _orbit_height_variants(
    slab: Any,
    seed: dict[str, Any],
    element: str,
    height_mode: str,
    adsorption_height: float,
    height_sampling_policy: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    bond_scales: Sequence[float],
    *,
    site_pool: str = "physical_sites",
    physical_targets: Sequence[dict[str, Any]] | None = None,
    physical_match_tolerance_A: float = 0.05,
    physical_site_policy: str = "strict_same_site",
    grid_support_policy: str = "nearest_surface_support",
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Fit one shared height to every image of one wallpaper orbit.

    The selected wallpaper operation leaves the surface-normal coordinate
    unchanged.  A single common z is therefore fitted against the supports of
    every orbit image; changing individual image heights would silently break
    the requested decoration symmetry.
    """

    from .adsorption import (
        _covalent_radius_A,
        nearest_surface_neighbors_for_target,
        slab_pair_distance_cart,
        substrate_elements_from_slab,
        surface_adsorption_target_with_z,
        surface_site_neighbor_count,
        top_surface_z_info,
    )

    mode = str(height_mode).strip().lower()
    if mode not in {"manual_height", "radius_scan", "reference_bond", "manual_bond"}:
        raise ValueError("height_mode must be radius_scan, reference_bond, manual_bond, or manual_height.")
    sampling = str(height_sampling_policy).strip().lower()
    if sampling not in {"recommended", "scan"}:
        raise ValueError("height_sampling_policy must be recommended or scan.")
    if mode == "manual_bond" and (manual_bond_A is None or float(manual_bond_A) <= 0):
        raise ValueError("manual_bond_A must be positive.")
    if physical_site_policy == "strict_same_type":
        physical_site_policy = "strict_same_site"
    if physical_site_policy not in {"symmetry_priority", "strict_same_site"}:
        raise ValueError("physical_site_policy must be symmetry_priority, strict_same_site, or strict_same_type.")
    if grid_support_policy != "nearest_surface_support":
        raise ValueError("grid_support_policy must be nearest_surface_support.")

    substrate = substrate_elements_from_slab(slab)
    seed_frac = np.asarray(seed["frac_coord"], dtype=float)
    lateral_images: list[dict[str, Any]] = []
    support_groups: list[list[dict[str, Any]]] = []
    fidelity_rows: list[dict[str, Any]] = []
    uses_manual_height = mode == "manual_height" or (
        mode == "reference_bond" and not (reference_info or {}).get("valid")
    )
    for image_index, point in enumerate(seed.get("orbit_frac_2d") or [seed_frac[:2]]):
        frac = np.asarray([float(point[0]) % 1.0, float(point[1]) % 1.0, float(seed_frac[2])], dtype=float)
        cart = np.asarray(slab.lattice.get_cartesian_coords(frac), dtype=float)
        lateral = {**seed, "frac_coord": frac.tolist(), "cart_coord": cart.tolist()}
        matched: dict[str, Any] | None = None
        match_distance: float | None = None
        if site_pool == "physical_sites" and physical_targets:
            matched, match_distance = _nearest_physical_family_match(
                slab, lateral, seed, physical_targets, physical_match_tolerance_A,
            )
        if site_pool == "physical_sites" and matched is not None:
            support_count = surface_site_neighbor_count(str(matched.get("raw_site_type", "")))
            fidelity = "matched_physical_site"
            support_label = str(matched.get("site_label", matched.get("raw_site_type", "physical_site")))
        else:
            if site_pool == "physical_sites" and physical_site_policy == "strict_same_site":
                return [], [{"seed_id": seed.get("seed_id"), "adsorbate": element,
                             "orbit_image_index": image_index,
                             "site_match_distance_A": match_distance,
                             "reason": "physical_site_orbit_not_closed_with_same_type"}]
            support_count = 1
            fidelity = "transformed_general" if site_pool == "physical_sites" else "general_grid"
            support_label = "nearest_surface_support"
        lateral_images.append(lateral)
        support = nearest_surface_neighbors_for_target(
            slab, lateral, substrate, max_count=support_count,
        )
        if len(support) != support_count:
            return [], [{"seed_id": seed.get("seed_id"), "adsorbate": element,
                         "orbit_image_index": image_index,
                         "reason": "orbit_image_has_insufficient_surface_support"}]
        support_groups.append(support)
        fidelity_rows.append({
            "orbit_image_index": image_index,
            "site_fidelity": fidelity,
            "support_class": support_label,
            "support_count": support_count,
            "support_indices_1based": [int(row["index"]) + 1 for row in support],
            "physical_site_match_distance_A": match_distance,
        })

    top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    variant_specs: list[tuple[str, list[list[float]] | None, float | None, float]] = []
    if uses_manual_height:
        reference_fallback = mode == "reference_bond"
        variant_specs.append((
            "manual_height_fallback" if reference_fallback else "manual_height",
            None,
            None,
            top_z + max(float(adsorption_height), 1.0e-4),
        ))
    else:
        if mode == "radius_scan":
            scales = (0.95, 1.00, 1.05) if sampling == "scan" else (1.00,)
        else:
            scales = tuple(float(value) for value in bond_scales)
        for scale in scales:
            target_groups: list[list[float]] = []
            for support in support_groups:
                if mode == "radius_scan":
                    desired = [float(scale) * (_covalent_radius_A(element) + _covalent_radius_A(row["element"]))
                               for row in support]
                elif mode == "reference_bond":
                    base = float((reference_info or {}).get("bond_target_A")
                                 or (reference_info or {}).get("bond_mean_A") or 0.0)
                    desired = [float(scale) * base for _ in support]
                else:
                    desired = [float(scale) * float(manual_bond_A) for _ in support]
                target_groups.append(desired)
            maximum_target = max(value for group in target_groups for value in group)
            lateral_distances: list[float] = []
            support_z: list[float] = []
            desired_bonds: list[float] = []
            for lateral, support, desired in zip(lateral_images, support_groups, target_groups):
                point = np.asarray(lateral["cart_coord"], dtype=float).copy()
                point[2] = 0.0
                for row, target_bond in zip(support, desired):
                    support_point = np.asarray(row["coords"], dtype=float).copy()
                    support_point[2] = 0.0
                    lateral_distances.append(slab_pair_distance_cart(slab, point, support_point))
                    support_z.append(float(np.asarray(row["coords"], dtype=float)[2]))
                    desired_bonds.append(float(target_bond))
            z_grid = np.linspace(top_z + 1.0e-4, top_z + max(4.0, 2.0 * maximum_target), 800)
            dxy = np.asarray(lateral_distances, dtype=float)[None, :]
            dz = z_grid[:, None] - np.asarray(support_z, dtype=float)[None, :]
            errors = np.sqrt(dxy * dxy + dz * dz) - np.asarray(desired_bonds, dtype=float)[None, :]
            rms_values = np.sqrt(np.mean(errors * errors, axis=1))
            best_index = int(np.argmin(rms_values))
            best_z = float(z_grid[best_index])
            variant_specs.append((f"{mode}_{float(scale):.2f}", target_groups,
                                  float(np.mean([value for group in target_groups for value in group])), best_z))

    variants: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []
    ads_radius = _covalent_radius_A(element)
    for label, target_groups, target_mean, z_value in variant_specs:
        orbit_targets: list[dict[str, Any]] = []
        support_bonds: list[float] = []
        target_bonds: list[float] = []
        minimum_distance = math.inf
        valid = True
        failure_metrics: dict[str, Any] = {}
        for image_index, (lateral, support) in enumerate(zip(lateral_images, support_groups)):
            target = surface_adsorption_target_with_z(
                slab,
                {**lateral, "height_mode": mode, "height_variant": label,
                 "target_bond_length_A": target_mean,
                 "support_indices_1based": [int(row["index"]) + 1 for row in support],
                 **fidelity_rows[image_index]},
                z_value,
            )
            point = np.asarray(target["cart_coord"], dtype=float)
            bonds = [slab_pair_distance_cart(slab, point, row["coords"]) for row in support]
            all_distances = [slab_pair_distance_cart(slab, point, site.coords) for site in slab]
            minimum_distance = min(minimum_distance, min(all_distances))
            if target_groups is not None and any(
                distance < 0.80 * (ads_radius + _covalent_radius_A(site.specie.symbol)) - 1.0e-8
                for distance, site in zip(all_distances, slab)
            ):
                valid = False
                failure_metrics = {"minimum_substrate_distance_A": minimum_distance}
                break
            if target_groups is not None:
                desired = target_groups[image_index]
                if any(not 0.85 * expected <= actual <= 1.20 * expected
                       for actual, expected in zip(bonds, desired)):
                    valid = False
                    failure_metrics = {
                        "support_bonds_A": bonds,
                        "target_support_bonds_A": desired,
                    }
                    break
                target_bonds.extend(desired)
            support_bonds.extend(bonds)
            orbit_targets.append(target)
        rms = (float(math.sqrt(np.mean(np.square(np.asarray(support_bonds) - np.asarray(target_bonds)))))
               if target_bonds else 0.0)
        if target_bonds and rms > 0.15 * float(np.mean(target_bonds)):
            valid = False
            failure_metrics["best_support_bond_rms_A"] = rms
            failure_metrics["allowed_support_bond_rms_A"] = 0.15 * float(np.mean(target_bonds))
        if not valid:
            rejected.append({"seed_id": seed.get("seed_id"), "adsorbate": element,
                             "height_variant": label,
                             "reason": "no_safe_shared_orbit_height", **failure_metrics})
            continue
        representative = dict(orbit_targets[0])
        representative.update({
            "orbit_targets": orbit_targets,
            "bond_scale": float(label.rsplit("_", 1)[-1]) if label.rsplit("_", 1)[-1].replace(".", "", 1).isdigit() else 1.0,
            "support_bond_rms_A": rms,
            "target_bond_length_A": target_mean,
            "initial_minimum_substrate_distance_A": minimum_distance,
            "site_fidelity": (
                "all_physical" if all(row["site_fidelity"] == "matched_physical_site" for row in fidelity_rows)
                else "symmetry_priority_mixed" if site_pool == "physical_sites" else "general_grid"
            ),
            "orbit_image_supports": fidelity_rows,
        })
        variants.append(representative)
    return variants, rejected


def _is_auto_symmetry_origin(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, str):
        return value.strip().lower() in {"auto", "detect", ""}
    return False


def _physical_target_family(
    raw: list[dict[str, Any]], target: dict[str, Any],
    hollow_orbit_policy: str = "separate",
) -> list[dict[str, Any]]:
    """Same-site-family targets used to judge one physical-site orbit image."""

    label = target.get("site_label")
    if label in {"fcc_hollow", "hcp_hollow"} and hollow_orbit_policy == "merge_fcc_hcp":
        return [row for row in raw if row.get("site_label") in {"fcc_hollow", "hcp_hollow"}]
    if label in {"fcc_hollow", "hcp_hollow"}:
        return [row for row in raw if row.get("site_label") == label]
    return [row for row in raw if row.get("raw_site_type") == target.get("raw_site_type")]


def _physical_orbit_match(
    lattice: Any,
    orbit: Sequence[Sequence[float]],
    raw: Sequence[dict[str, Any]],
    target: dict[str, Any],
    tolerance_A: float,
    hollow_orbit_policy: str,
) -> dict[str, Any]:
    """Match every requested-group orbit image to an ideal physical site."""

    from ..symmetry2d import _periodic_xy_distance_matrix

    family = _physical_target_family(list(raw), target, hollow_orbit_policy)
    if not family or not orbit:
        return {"closed": False, "match_fraction": 0.0, "max_residual_A": None,
                "site_family_sequence": [], "physical_site_ids": []}
    distances = np.asarray(_periodic_xy_distance_matrix(
        lattice, [list(point) for point in orbit], [row["frac_coord"] for row in family]), dtype=float)
    nearest = distances.argmin(axis=1)
    residuals = distances[np.arange(len(orbit)), nearest]
    matched = residuals <= float(tolerance_A) + 1.0e-9
    sequence = [_physical_target_type(family[int(index)]) for index in nearest]
    ids = [str(family[int(index)].get("physical_site_id") or
               family[int(index)].get("target_name")) for index in nearest]
    hollow_types = {value for value in sequence if value in {"fcc_hollow", "hcp_hollow"}}
    orbit_family = ("mixed_hollow" if len(hollow_types) > 1 else
                    next(iter(hollow_types)) if hollow_types else _physical_target_type(target))
    return {
        "closed": bool(np.all(matched)),
        "match_fraction": float(np.count_nonzero(matched) / len(matched)),
        "max_residual_A": float(residuals.max()),
        "site_family_sequence": sequence,
        "physical_site_ids": ids,
        "orbit_site_family": orbit_family,
        "fcc_image_count": int(sum(value == "fcc_hollow" for value in sequence)),
        "hcp_image_count": int(sum(value == "hcp_hollow" for value in sequence)),
    }


_PHYSICAL_SITE_TYPES = ("top", "bridge", "fcc_hollow", "hcp_hollow")


def _normalise_physical_site_types(values: Sequence[str] | str | None) -> list[str]:
    if values is None:
        return list(_PHYSICAL_SITE_TYPES)
    tokens = re.split(r"[\s,]+", values.strip()) if isinstance(values, str) else [str(value).strip() for value in values]
    aliases = {
        "ontop": "top", "top": "top", "bridge": "bridge",
        "fcc": "fcc_hollow", "fcc_hollow": "fcc_hollow",
        "hcp": "hcp_hollow", "hcp_hollow": "hcp_hollow",
    }
    if any(token.lower() == "all" for token in tokens if token):
        return list(_PHYSICAL_SITE_TYPES)
    parsed: list[str] = []
    for token in tokens:
        if not token:
            continue
        key = token.lower()
        if key not in aliases:
            raise ValueError("physical_site_types must contain top, bridge, fcc_hollow, hcp_hollow, or all.")
        value = aliases[key]
        if value not in parsed:
            parsed.append(value)
    if not parsed:
        raise ValueError("At least one physical adsorption-site type is required.")
    return parsed


def _physical_target_type(target: dict[str, Any]) -> str:
    label = str(target.get("site_label", "")).lower()
    if label in {"fcc_hollow", "hcp_hollow"}:
        return label
    raw = str(target.get("raw_site_type", "")).lower()
    return "top" if raw in {"top", "ontop"} else raw


def _filter_physical_targets(raw: Sequence[dict[str, Any]], site_types: Sequence[str]) -> list[dict[str, Any]]:
    allowed = set(_normalise_physical_site_types(site_types))
    return [dict(row) for row in raw if _physical_target_type(row) in allowed]


def _enumerate_standard_physical_targets(
    slab: Any,
    matrix2d: Any,
    adsorption_height: float,
    site_types: Sequence[str],
) -> list[dict[str, Any]]:
    """Build ideal top/bridge/fcc/hcp coordinates without a full ASF search."""

    from .adsorption import (compute_surface_adsorbate_z_from_height, get_surface_layers_by_z,
                             nearest_surface_neighbors_for_target, periodic_xy_distance_cart,
                             substrate_elements_from_slab)

    selected = set(_normalise_physical_site_types(site_types))
    layers = get_surface_layers_by_z(slab)
    top_indices = list(layers.get("first_indices") or layers.get("top_indices") or [])
    second_indices = list(layers.get("second_indices") or [])
    third_indices = list(layers.get("third_indices") or [])
    if not top_indices:
        return []
    matrix = np.asarray(matrix2d, dtype=float)
    u, v = np.linalg.inv(matrix) @ np.asarray(slab.lattice.matrix[:2, :], dtype=float)
    target_z = compute_surface_adsorbate_z_from_height(slab, adsorption_height)
    substrate_elements = substrate_elements_from_slab(slab)
    rows: list[dict[str, Any]] = []
    seen: set[tuple[str, int, int]] = set()
    for top_index in top_indices:
        origin = np.asarray(slab[top_index].coords, dtype=float)
        offsets: list[tuple[str, np.ndarray]] = []
        if "top" in selected:
            offsets.append(("ontop", np.zeros(3)))
        if "bridge" in selected:
            offsets.extend((("bridge", 0.5 * u), ("bridge", 0.5 * v),
                            ("bridge", 0.5 * (u + v))))
        if selected & {"fcc_hollow", "hcp_hollow"}:
            offsets.extend((("hollow", (u + v) / 3.0),
                            ("hollow", 2.0 * (u + v) / 3.0)))
        for raw_type, offset in offsets:
            cart = origin + np.asarray(offset, dtype=float)
            cart[2] = target_z
            frac = np.asarray(slab.lattice.get_fractional_coords(cart), dtype=float)
            frac[:2] %= 1.0
            cart = np.asarray(slab.lattice.get_cartesian_coords(frac), dtype=float)
            cart[2] = target_z
            if raw_type == "hollow":
                if not second_indices or not third_indices:
                    continue
                second_distance = min(periodic_xy_distance_cart(
                    slab, frac, slab[index].frac_coords) for index in second_indices)
                third_distance = min(periodic_xy_distance_cart(
                    slab, frac, slab[index].frac_coords) for index in third_indices)
                label = "hcp_hollow" if second_distance <= third_distance else "fcc_hollow"
            else:
                label = "top" if raw_type == "ontop" else "bridge"
            if label not in selected:
                continue
            key = (label, int(round(float(frac[0]) * 1.0e8)),
                   int(round(float(frac[1]) * 1.0e8)))
            if key in seen:
                continue
            seen.add(key)
            support_count = {"ontop": 1, "bridge": 2, "hollow": 3}[raw_type]
            support = nearest_surface_neighbors_for_target(
                slab, {"frac_coord": frac.tolist(), "cart_coord": cart.tolist()},
                substrate_elements, max_count=support_count,
            )
            rows.append({
                "target_name": f"standard_{len(rows) + 1:04d}_{label}",
                "operation": "surface_adsorption",
                "site_label": label,
                "raw_site_type": raw_type,
                "frac_coord": frac.tolist(),
                "cart_coord": cart.tolist(),
                "support_indices_1based": [int(row["index"]) + 1 for row in support],
                "site_construction": "ideal_1x1_surface_registry",
            })
    return rows


def _idealize_physical_registry(
    slab: Any, raw: Sequence[dict[str, Any]], matrix2d: Any, cluster_tolerance_A: float = 0.35,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Project slightly distorted physical targets onto fitted 1x1 registry phases."""

    from ..symmetry2d import periodic_xy_vector

    matrix = np.asarray(matrix2d, dtype=float)
    inverse = np.linalg.inv(matrix)
    by_type: dict[str, list[dict[str, Any]]] = {}
    for row in raw:
        by_type.setdefault(_physical_target_type(row), []).append(dict(row))
    result: list[dict[str, Any]] = []
    family_audit: dict[str, Any] = {}
    for site_type, family in sorted(by_type.items()):
        clusters: list[dict[str, Any]] = []
        for row in family:
            primitive = np.asarray(row["frac_coord"][:2], dtype=float) @ matrix
            offset = np.mod(primitive, 1.0)
            matched = None
            for cluster in clusters:
                delta_primitive = np.mod(offset - cluster["offset"] + 0.5, 1.0) - 0.5
                delta_input = delta_primitive @ inverse
                distance = float(np.linalg.norm(delta_input[0] * slab.lattice.matrix[0]
                                                + delta_input[1] * slab.lattice.matrix[1]))
                if distance <= cluster_tolerance_A:
                    matched = cluster
                    break
            if matched is None:
                matched = {"offset": offset, "members": []}
                clusters.append(matched)
            matched["members"].append((row, primitive))
        residuals: list[float] = []
        for phase_index, cluster in enumerate(clusters, 1):
            offsets = np.asarray([np.mod(primitive, 1.0) for _, primitive in cluster["members"]])
            angles = 2.0 * np.pi * offsets
            phase = np.mod(np.arctan2(np.sin(angles).mean(axis=0), np.cos(angles).mean(axis=0))
                           / (2.0 * np.pi), 1.0)
            for member_index, (row, primitive) in enumerate(cluster["members"], 1):
                ideal_primitive = np.rint(primitive - phase) + phase
                ideal_frac_2d = np.mod(ideal_primitive @ inverse, 1.0)
                residual = float(np.linalg.norm(periodic_xy_vector(
                    slab.lattice, row["frac_coord"], ideal_frac_2d)))
                residuals.append(residual)
                cart = np.asarray(slab.lattice.get_cartesian_coords(
                    [ideal_frac_2d[0], ideal_frac_2d[1], row["frac_coord"][2]]), dtype=float)
                item = dict(row)
                item.update({
                    "frac_coord": [float(ideal_frac_2d[0]), float(ideal_frac_2d[1]),
                                   float(row["frac_coord"][2])],
                    "cart_coord": cart.tolist(),
                    "physical_registry_phase": phase.tolist(),
                    "physical_registry_phase_index": phase_index,
                    "physical_registry_residual_A": residual,
                    "physical_site_id": f"{site_type}_p{phase_index}_{member_index:04d}",
                })
                result.append(item)
        family_audit[site_type] = {
            "site_count": len(family), "registry_phase_count": len(clusters),
            "maximum_projection_residual_A": max(residuals, default=0.0),
            "rms_projection_residual_A": (float(np.sqrt(np.mean(np.square(residuals))))
                                          if residuals else 0.0),
        }
    seen: set[tuple[str, int, int]] = set()
    unique: list[dict[str, Any]] = []
    for row in sorted(result, key=lambda item: (_physical_target_type(item),
                                                int(item.get("physical_registry_phase_index", 0)),
                                                *np.mod(item["frac_coord"][:2], 1.0))):
        key = (_physical_target_type(row), int(round(float(row["frac_coord"][0]) * 1.0e8)),
               int(round(float(row["frac_coord"][1]) * 1.0e8)))
        if key not in seen:
            seen.add(key)
            unique.append(row)
    return unique, {"matrix2d": np.asarray(matrix2d, dtype=int).tolist(),
                    "site_family_audit": family_audit, "site_count": len(unique)}


def _physical_group_closure_audit(
    slab: Any,
    raw: Sequence[dict[str, Any]],
    operations: Sequence[Any],
    site_types: Sequence[str],
    tolerance_A: float,
) -> tuple[bool, dict[str, Any]]:
    """Audit whether every requested physical-site family is closed by ``operations``."""

    from scipy.spatial import cKDTree

    rows: dict[str, Any] = {}
    all_closed = True
    for site_type in _normalise_physical_site_types(site_types):
        family = [row for row in raw if _physical_target_type(row) == site_type]
        if not family:
            rows[site_type] = {"site_count": 0, "closed": False, "max_residual_A": None,
                               "reason": "site_family_not_identified"}
            all_closed = False
            continue
        source = np.asarray([row["frac_coord"][:2] for row in family], dtype=float)
        lattice2d = np.asarray(slab.lattice.matrix[:2, :], dtype=float)
        tiled_frac = np.vstack([
            source + np.asarray([i, j], dtype=float)
            for i in (-1, 0, 1) for j in (-1, 0, 1)
        ])
        tree = cKDTree(tiled_frac @ lattice2d)
        worst = 0.0
        closed = True
        for operation in operations:
            transformed = np.mod(source @ np.asarray(operation.M, dtype=float).T
                                 + np.asarray(operation.t, dtype=float), 1.0)
            nearest, _ = tree.query(transformed @ lattice2d, k=1)
            nearest = np.asarray(nearest, dtype=float)
            worst = max(worst, float(nearest.max()))
            if np.any(nearest > float(tolerance_A) + 1.0e-9):
                closed = False
                break
        rows[site_type] = {"site_count": len(family), "closed": closed,
                           "max_residual_A": float(worst),
                           "reason": None if closed else "wallpaper_operation_leaves_site_family"}
        all_closed = all_closed and closed
    return all_closed, rows


def _highest_compatible_physical_subgroup(
    slab: Any,
    requested_group: str,
    origin: Sequence[float],
    basis_orientation: str,
    raw: Sequence[dict[str, Any]],
    site_types: Sequence[str],
    tolerance_A: float = 0.08,
) -> dict[str, Any]:
    """Choose the highest same-cell subgroup that preserves each requested site family."""

    from ..symmetry2d import input_cell_operations, same_cell_subgroups

    records = [{"group": requested_group, "basis_orientation": basis_orientation,
                "operation_count": len(input_cell_operations(requested_group, slab.lattice, origin,
                                                              basis_orientation))}]
    records.extend(same_cell_subgroups(requested_group, slab.lattice, origin, basis_orientation))
    unique: dict[tuple[str, str], dict[str, Any]] = {}
    for record in records:
        unique[(str(record["group"]), str(record["basis_orientation"]))] = record
    audits: list[dict[str, Any]] = []
    for record in unique.values():
        operations = input_cell_operations(str(record["group"]), slab.lattice, origin,
                                           str(record["basis_orientation"]))
        closed, families = _physical_group_closure_audit(
            slab, raw, operations, site_types, tolerance_A,
        )
        audits.append({**record, "closed": closed, "site_family_audit": families})
    audits.sort(key=lambda row: (-int(row.get("operation_count", 0)),
                                 0 if row["group"] == requested_group else 1,
                                 str(row["group"]), str(row["basis_orientation"])))
    family_groups: dict[str, dict[str, Any]] = {}
    for site_type in _normalise_physical_site_types(site_types):
        best = next((row for row in audits
                     if (row.get("site_family_audit") or {}).get(site_type, {}).get("closed")), None)
        if best is not None:
            family_groups[site_type] = {
                "group": str(best["group"]),
                "basis_orientation": str(best["basis_orientation"]),
                "operation_count": int(best.get("operation_count", 1)),
            }
    selected = next((row for row in audits if row["closed"]), None)
    if selected is None:
        raise ValueError(
            "No same-cell subgroup preserves the requested standard physical-site families. "
            "Use a different site-family selection or the lattice-aligned free grid."
        )
    return {
        "requested_group": requested_group,
        "requested_basis_orientation": basis_orientation,
        "effective_group": str(selected["group"]),
        "effective_basis_orientation": str(selected["basis_orientation"]),
        "downgraded": str(selected["group"]) != requested_group,
        "reason": (None if str(selected["group"]) == requested_group else
                   "requested metric group does not preserve every selected standard physical-site family"),
        "selected_site_family_audit": selected["site_family_audit"],
        "highest_compatible_group_by_site_family": family_groups,
        "candidate_audits": audits,
    }


def _physical_origin_candidates(
    slab: Any,
    raw: Sequence[dict[str, Any]],
    layer_tolerance_A: float = 0.20,
) -> list[tuple[float, float]]:
    """Return a small deterministic set of plausible physical symmetry centres."""

    from ..symmetry2d import surface_atom_selection

    candidates: list[tuple[float, float]] = [(0.0, 0.0), (0.5, 0.5)]
    seen = {(0.0, 0.0), (0.5, 0.5)}

    def add(value: Sequence[float]) -> None:
        frac = np.mod(np.asarray(value, dtype=float)[:2], 1.0)
        key = (round(float(frac[0]), 8), round(float(frac[1]), 8))
        if key not in seen and len(candidates) < _PHYSICAL_ORIGIN_CANDIDATE_LIMIT:
            seen.add(key)
            candidates.append((float(frac[0]), float(frac[1])))

    try:
        selection = surface_atom_selection(
            slab, scope="top", top_layers=1, layer_tolerance_A=layer_tolerance_A,
        )
    except Exception:
        selection = {"indices": []}
    for index in selection.get("indices", []):
        add(slab[index].frac_coords[:2])
    for row in sorted(raw, key=lambda item: (_physical_target_type(item),
                                             *np.mod(item["frac_coord"][:2], 1.0))):
        add(row["frac_coord"][:2])
    return candidates


def _highest_compatible_physical_embedding(
    slab: Any,
    requested_group: str,
    origins: Sequence[Sequence[float]],
    basis_orientation: str,
    raw: Sequence[dict[str, Any]],
    site_types: Sequence[str],
    tolerance_A: float = 0.08,
) -> dict[str, Any]:
    """Jointly choose the origin and highest same-cell physical subgroup."""

    results: list[dict[str, Any]] = []
    for origin_index, origin in enumerate(origins):
        audit = _highest_compatible_physical_subgroup(
            slab, requested_group, origin, basis_orientation, raw, site_types, tolerance_A,
        )
        selected_families = audit.get("selected_site_family_audit") or {}
        finite_residuals = [float(row["max_residual_A"])
                            for row in selected_families.values()
                            if row.get("max_residual_A") is not None]
        selected_record = next(
            row for row in audit["candidate_audits"]
            if row["closed"] and str(row["group"]) == audit["effective_group"]
            and str(row["basis_orientation"]) == audit["effective_basis_orientation"]
        )
        results.append({
            "origin_index": origin_index,
            "origin_frac": [float(origin[0]), float(origin[1])],
            "operation_count": int(selected_record.get("operation_count", 1)),
            "max_residual_A": max(finite_residuals, default=0.0),
            "audit": audit,
        })
    selected = min(
        results,
        key=lambda row: (-row["operation_count"],
                         0 if row["audit"]["effective_group"] == requested_group else 1,
                         round(row["max_residual_A"], 8), row["origin_index"]),
    )
    answer = dict(selected["audit"])
    answer["effective_origin_frac"] = selected["origin_frac"]
    answer["origin_selection"] = "joint_highest_compatible_subgroup"
    answer["origin_candidate_count"] = len(results)
    answer["origin_candidate_summary"] = [
        {key: row[key] for key in ("origin_frac", "operation_count", "max_residual_A")}
        | {"effective_group": row["audit"]["effective_group"],
           "effective_basis_orientation": row["audit"]["effective_basis_orientation"]}
        for row in results
    ]
    return answer


def _best_requested_physical_embedding(
    slab: Any,
    requested_group: str,
    requested_origin: Sequence[float] | str | None,
    requested_orientation: str,
    raw: Sequence[dict[str, Any]],
    tolerance_A: float = 0.08,
    hollow_orbit_policy: str = "merge_fcc_hcp",
) -> dict[str, Any]:
    """Find the best origin/orientation while keeping the requested group fixed.

    The score is the number of individual ideal physical-site orbits that close
    exactly.  It deliberately does not require an entire site family to be
    globally invariant, and it never substitutes a lower wallpaper group.
    """

    from ..symmetry2d import equivalent_basis_orientations, input_cell_operations, unique_orbit

    preferred_origin = ((0.0, 0.0) if _is_auto_symmetry_origin(requested_origin)
                        else tuple(float(value) % 1.0 for value in requested_origin[:2]))  # type: ignore[index]
    origins = _physical_origin_candidates(slab, raw)
    if preferred_origin not in origins:
        origins.insert(0, preferred_origin)
    else:
        origins.remove(preferred_origin)
        origins.insert(0, preferred_origin)
    orientation_names = [name for name, _ in equivalent_basis_orientations(slab.lattice)]
    if requested_orientation in orientation_names:
        orientation_names.remove(requested_orientation)
        orientation_names.insert(0, requested_orientation)
    sample = list(raw)
    if len(sample) > _PHYSICAL_ORBIT_SAMPLE_LIMIT:
        # Preserve every requested family in the embedding score.
        grouped: dict[str, list[dict[str, Any]]] = {}
        for row in sample:
            grouped.setdefault(_physical_target_type(row), []).append(row)
        sample = []
        quota = max(1, _PHYSICAL_ORBIT_SAMPLE_LIMIT // max(1, len(grouped)))
        for family in sorted(grouped):
            rows = grouped[family]
            step = max(1, len(rows) // quota)
            sample.extend(rows[::step][:quota])
    audits: list[dict[str, Any]] = []
    for orientation_index, orientation in enumerate(orientation_names):
        for origin_index, origin in enumerate(origins):
            operations = input_cell_operations(requested_group, slab.lattice, origin, orientation)
            exact = 0
            residuals: list[float] = []
            families: set[str] = set()
            for target in sample:
                orbit = unique_orbit(target["frac_coord"][:2], operations)
                match = _physical_orbit_match(
                    slab.lattice, orbit, raw, target, tolerance_A, hollow_orbit_policy)
                if match["closed"]:
                    exact += 1
                    families.add(str(match["orbit_site_family"]))
                if match["max_residual_A"] is not None:
                    residuals.append(float(match["max_residual_A"]))
            audits.append({
                "origin_frac": [float(origin[0]), float(origin[1])],
                "basis_orientation": orientation,
                "exact_sample_orbit_count": exact,
                "sample_count": len(sample),
                "closed_family_count": len(families),
                "closed_families": sorted(families),
                "median_max_residual_A": float(np.median(residuals)) if residuals else None,
                "preferred_origin": origin_index == 0,
                "preferred_orientation": orientation_index == 0,
            })
    selected = min(audits, key=lambda row: (
        -int(row["exact_sample_orbit_count"]), -int(row["closed_family_count"]),
        math.inf if row["median_max_residual_A"] is None else float(row["median_max_residual_A"]),
        0 if row["preferred_orientation"] else 1, 0 if row["preferred_origin"] else 1,
        str(row["basis_orientation"]), tuple(row["origin_frac"]),
    ))
    return {
        "requested_group": requested_group,
        "effective_group": requested_group,
        "downgraded": False,
        "effective_origin_frac": selected["origin_frac"],
        "effective_basis_orientation": selected["basis_orientation"],
        "origin_selection": "best_exact_requested_group_embedding",
        "hollow_orbit_policy": hollow_orbit_policy,
        "exact_requested_group_closure": bool(selected["exact_sample_orbit_count"]),
        "selected_embedding_audit": selected,
        "embedding_candidate_count": len(audits),
        "candidate_audits": audits,
    }


def _orbit_image_deviation(
    lattice: Any,
    orbit: Sequence[Sequence[float]],
    family: Sequence[dict[str, Any]],
    tolerance_A: float,
) -> tuple[float, float]:
    """Return (max image distance to a same-family site, matched image fraction)."""

    from ..symmetry2d import _periodic_xy_distance_matrix

    if not family or not orbit:
        return math.inf, 0.0
    matrix = _periodic_xy_distance_matrix(
        lattice,
        [list(point) for point in orbit],
        [row["frac_coord"] for row in family],
    )
    nearest = np.asarray(matrix, dtype=float).min(axis=1)
    matched = int(np.count_nonzero(nearest <= tolerance_A + 1e-9))
    return float(nearest.max()), matched / float(len(orbit))


def _estimate_surface_d_nn_A(lattice: Any, raw: Sequence[dict[str, Any]]) -> float | None:
    """Median nearest-neighbour in-plane distance inside one site family."""

    from ..symmetry2d import _periodic_xy_distance_matrix

    pool = [row for row in raw if row.get("raw_site_type") == "ontop"] or list(raw)
    if len(pool) < 2:
        return None
    sample = list(pool[: min(len(pool), _PHYSICAL_ORBIT_SAMPLE_LIMIT)])
    matrix = np.asarray(
        _periodic_xy_distance_matrix(lattice, [row["frac_coord"] for row in sample],
                                     [row["frac_coord"] for row in sample]),
        dtype=float,
    )
    np.fill_diagonal(matrix, np.inf)
    nearest = matrix.min(axis=1)
    finite = nearest[np.isfinite(nearest)]
    return float(np.median(finite)) if finite.size else None


def _select_physical_symmetry_origin(
    slab: Any,
    raw: Sequence[dict[str, Any]],
    group: str,
    basis_orientation: str,
    *,
    layer_tolerance_A: float,
    tolerance_A: float,
) -> tuple[tuple[float, float], list[dict[str, Any]]]:
    """Pick the input-cell origin whose group operations best close the physical-site pool.

    Only the lattice-metric group is imposed here; the origin decides where its
    rotation centres sit.  Rotating a real adsorption site about an origin that
    is *not* a true rotation centre of the surface lattice scatters every orbit
    onto non-site positions, so the origin is scored by how well the sampled
    orbits still land on same-family physical sites.
    """

    from ..symmetry2d import input_cell_operations, surface_atom_selection, unique_orbit

    candidates: list[tuple[float, float]] = [(0.0, 0.0), (0.5, 0.5)]
    seen = {(0.0, 0.0), (0.5, 0.5)}
    try:
        selection = surface_atom_selection(slab, scope="top", top_layers=1,
                                           layer_tolerance_A=layer_tolerance_A)
    except Exception:
        selection = {"indices": []}
    for index in selection.get("indices", []):
        frac = np.mod(np.asarray(slab[index].frac_coords[:2], dtype=float), 1.0)
        key = (round(float(frac[0]), 3), round(float(frac[1]), 3))
        if key in seen:
            continue
        seen.add(key)
        candidates.append((float(frac[0]), float(frac[1])))
        if len(candidates) >= _PHYSICAL_ORIGIN_CANDIDATE_LIMIT:
            break
    if len(raw) > _PHYSICAL_ORBIT_SAMPLE_LIMIT:
        step = max(1, len(raw) // _PHYSICAL_ORBIT_SAMPLE_LIMIT)
        sample = list(raw[::step])[:_PHYSICAL_ORBIT_SAMPLE_LIMIT]
    else:
        sample = list(raw)
    table: list[dict[str, Any]] = []
    for origin in candidates:
        operations = input_cell_operations(group, slab.lattice, origin, basis_orientation)
        deviations: list[float] = []
        for target in sample:
            orbit = unique_orbit(np.mod(np.asarray(target["frac_coord"][:2], dtype=float), 1.0), operations)
            worst, _ = _orbit_image_deviation(
                slab.lattice, orbit, _physical_target_family(list(raw), target), tolerance_A,
            )
            if math.isfinite(worst):
                deviations.append(worst)
        score = float(np.median(deviations)) if deviations else math.inf
        table.append({"origin_frac": [float(origin[0]), float(origin[1])],
                      "median_orbit_image_deviation_A": None if math.isinf(score) else score,
                      "sampled_targets": len(deviations)})
    if not table:
        return (0.0, 0.0), []
    best_index = min(range(len(table)),
                     key=lambda index: (math.inf if table[index]["median_orbit_image_deviation_A"] is None
                                        else round(float(table[index]["median_orbit_image_deviation_A"]), 6),
                                        index))
    chosen = candidates[best_index]
    for index, row in enumerate(table):
        row["selected"] = index == best_index
    return (float(chosen[0]), float(chosen[1])), table


def generate_asu_exhaustive_search_seeds(
    project: Project, source: str | Path = "POSCAR", slab_name: str | None = None,
    source_mode: str = "slab", parent_group: str = "p1", wallpaper_group: str | None = None,
    bulk_miller: str = "111", bulk_layers: str = "6", bulk_terminations: str = "all",
    symprec: float = .01, supercell_mode: str = "none", diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None, named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None, domain_kind: str = "search_domain",
    adsorbate_elements: str | list[str] = "H", site_spacing: float | str | None = 2.0,
    adsorption_height: float = 2.0,
    allow_special_positions: bool | None = None, enumeration_mode: str = "single_test",
    exact_total_occupied: int | None = None, max_output_structures: int = 100,
    min_ads_ads_dist: float = 1.2, min_ads_slab_dist: float = 1.0,
    output_root: str | Path | None = None, reuse_bundle: bool = True,
    seed_mode: str = "physical_sites", generate_structures: bool = False,
    allow_override: bool = False, atom_scope: str = "top", top_layers: int = 1,
    elements: list[str] | str | None = None, xy_tolerance_A: float = .05,
    z_tolerance_A: float = .05, layer_tolerance_A: float = .20,
    progress: ProgressCallback | None = None, analysis_payload: dict[str, Any] | None = None,
    analysis_basis: str = "atomic_primitive",
    symmetry_origin: tuple[float, float] | str | None = (0.0, 0.0),
    basis_orientation: str = "standard", site_pool: str | None = None,
    strict_physical_orbits: bool = False,
    height_mode: str = "manual_height", height_sampling_policy: str = "recommended",
    reference_poscars: list[str | Path] | None = None, manual_bond_A: float | None = None,
    bond_length_tolerance: float = DEFAULT_BOND_LENGTH_TOLERANCE,
    bond_length_steps: int = DEFAULT_BOND_LENGTH_STEPS,
    physical_site_types: Sequence[str] | str | None = None,
    grid_rows_override: Sequence[dict[str, Any]] | None = None,
    site_pool_label: str | None = None,
    physical_targets_override: Sequence[dict[str, Any]] | None = None,
    hollow_orbit_policy: str = "separate",
) -> dict[str, Any]:
    basis = _normalise_analysis_basis(analysis_payload.get("analysis_basis", analysis_basis) if analysis_payload else analysis_basis)
    mode = site_pool or seed_mode
    if mode == "fixed_spacing": mode = "fixed_spacing_grid"
    requested_mode = str(site_pool_label or mode)
    atomic_mode = "physical_sites" if mode == "physical_snap_grid" else (
        "fixed_spacing_grid" if mode == "lattice_aligned_grid" else mode)
    slab_path, slab = _load_slab(project, source, slab_name)
    if analysis_payload is None:
        analysis_payload = analyze_surface_wallpaper(project, slab_path, output_root=output_root,
            atom_scope=atom_scope, top_layers=top_layers, elements=elements,
            xy_tolerance_A=xy_tolerance_A, z_tolerance_A=z_tolerance_A,
            layer_tolerance_A=layer_tolerance_A, progress=progress, analysis_basis=basis)
    effective_root: str | Path | None = output_root
    physical_targets: list[dict[str, Any]] | None = None
    origin_table: list[dict[str, Any]] = []
    origin_selection = "manual"
    auto_origin = _is_auto_symmetry_origin(symmetry_origin)
    resolved_origin: tuple[float, float] | None = None
    if basis == "input_cell_metric":
        effective_root = _mode_outdir(project, slab_path, output_root, basis)
        group = wallpaper_group or parent_group
        if atomic_mode == "physical_sites":
            from .adsorption import enumerate_full_surface_adsorption_targets
            physical_targets = ([dict(row) for row in physical_targets_override]
                                if physical_targets_override is not None else
                                _filter_physical_targets(
                                    enumerate_full_surface_adsorption_targets(slab, adsorption_height),
                                    _normalise_physical_site_types(physical_site_types),
                                ))
            if auto_origin:
                symmetry_origin, origin_table = _select_physical_symmetry_origin(
                    slab, physical_targets, group, basis_orientation,
                    layer_tolerance_A=layer_tolerance_A, tolerance_A=xy_tolerance_A,
                )
                origin_selection = "auto"
        if auto_origin and atomic_mode != "physical_sites":
            symmetry_origin = (0.0, 0.0)
        resolved_origin = (float(symmetry_origin[0]), float(symmetry_origin[1]))  # type: ignore[index]
        # Embed the requested origin/orientation in the cached result consumed
        # by the established fast seed enumerator.
        _, _, configured, _ = _analysis_for_group(project, slab_path, group, effective_root,
            True, atom_scope, top_layers, elements, xy_tolerance_A, z_tolerance_A,
            layer_tolerance_A, progress, analysis_payload, basis, resolved_origin, basis_orientation)
        analysis_payload = dict(analysis_payload)
        analysis_payload["selected_symmetry_origin_frac"] = list(np.mod(resolved_origin, 1.0))
        analysis_payload["selected_basis_orientation"] = basis_orientation
        analysis_payload["candidate_results"] = [configured if row["group"] == configured["group"] else row
                                                   for row in analysis_payload["candidate_results"]]
    payload = _atomic_generate_asu_exhaustive_search_seeds(
        project, slab_path, None, "slab", parent_group, wallpaper_group, bulk_miller, bulk_layers,
        bulk_terminations, symprec, "none", None, None, None, None, domain_kind,
        adsorbate_elements, site_spacing, adsorption_height, allow_special_positions,
        enumeration_mode, exact_total_occupied, max_output_structures, min_ads_ads_dist,
        min_ads_slab_dist, effective_root, reuse_bundle, atomic_mode, generate_structures,
        allow_override or basis == "input_cell_metric", atom_scope, top_layers, elements,
        xy_tolerance_A, z_tolerance_A, layer_tolerance_A, progress, analysis_payload,
        height_mode, height_sampling_policy, reference_poscars, manual_bond_A,
        bond_length_tolerance, bond_length_steps, grid_rows_override, physical_targets,
        hollow_orbit_policy,
    )
    payload.update({"analysis_basis": basis, "symmetry_target": "added_atom_decoration",
                    "symmetry_origin_frac": list(np.mod(resolved_origin, 1.0)) if basis == "input_cell_metric" else list(np.mod(np.asarray(symmetry_origin, dtype=float), 1.0)),
                    "symmetry_origin_selection": origin_selection if basis == "input_cell_metric" else "manual",
                    "symmetry_origin_candidates": origin_table,
                    "basis_orientation": basis_orientation, "site_pool": requested_mode,
                    "physical_site_types": (_normalise_physical_site_types(physical_site_types)
                                            if atomic_mode == "physical_sites" else None),
                    "metric_allowed_groups": analysis_payload.get("metric_allowed_groups", []),
                    "substrate_atomic_audit": "not_evaluated"})
    if basis == "input_cell_metric" and atomic_mode == "physical_sites":
        # The physical-site pool only supplies seed positions.  The chosen
        # wallpaper group constrains the added decoration, so the substrate is
        # not required to be closed under it: each seed records how well its own
        # orbit images still coincide with real sites of the same family.
        # strict_physical_orbits=True restores the former hard requirement.
        from .adsorption import enumerate_full_surface_adsorption_targets
        if physical_targets is None:
            physical_targets = ([dict(row) for row in physical_targets_override]
                                if physical_targets_override is not None else
                                _filter_physical_targets(
                                    enumerate_full_surface_adsorption_targets(slab, adsorption_height),
                                    _normalise_physical_site_types(physical_site_types),
                                ))
        raw = list(physical_targets)
        d_nn = _estimate_surface_d_nn_A(slab.lattice, raw)
        kept, newly_rejected = [], []
        fractions: list[float] = []
        deviations: list[float] = []
        for seed in payload.get("seed_points", []):
            match = _physical_orbit_match(
                slab.lattice, seed.get("orbit_frac_2d") or [], raw, seed,
                xy_tolerance_A, hollow_orbit_policy,
            )
            worst = (math.inf if match["max_residual_A"] is None
                     else float(match["max_residual_A"]))
            fraction = float(match["match_fraction"])
            seed["orbit_max_image_deviation_A"] = None if math.isinf(worst) else float(worst)
            seed["orbit_image_match_fraction"] = float(fraction)
            seed["orbit_max_image_deviation_ratio"] = (
                None if (d_nn is None or d_nn <= 0 or not math.isfinite(worst)) else float(worst) / float(d_nn)
            )
            seed["physical_site_orbit_exact"] = bool(match["closed"])
            seed["orbit_site_family_sequence"] = list(match["site_family_sequence"])
            seed["orbit_physical_site_ids"] = list(match["physical_site_ids"])
            seed["orbit_site_family"] = str(match.get("orbit_site_family") or _physical_target_type(seed))
            seed["hollow_fcc_image_count"] = int(match.get("fcc_image_count", 0))
            seed["hollow_hcp_image_count"] = int(match.get("hcp_image_count", 0))
            if seed["orbit_site_family"] == "mixed_hollow":
                seed["site_label"] = "mixed_hollow"
            if strict_physical_orbits and not seed["physical_site_orbit_exact"]:
                newly_rejected.append({"seed_id": seed.get("seed_id"), "site_label": seed.get("site_label"),
                                       "raw_site_type": seed.get("raw_site_type"),
                                       "orbit_image_match_fraction": float(fraction),
                                       "orbit_max_image_deviation_A": seed["orbit_max_image_deviation_A"],
                                       "reason": "physical_site_orbit_not_closed_with_same_type"})
                continue
            kept.append(seed)
            fractions.append(float(fraction))
            if math.isfinite(worst):
                deviations.append(float(worst))
        orbit_seen: set[tuple[Any, ...]] = set()
        unique_kept: list[dict[str, Any]] = []
        for seed in kept:
            orbit_key = tuple(sorted(
                (round(float(point[0]) % 1.0, 8), round(float(point[1]) % 1.0, 8))
                for point in seed.get("orbit_frac_2d") or []
            )) + (str(seed.get("orbit_site_family")),)
            if orbit_key in orbit_seen:
                newly_rejected.append({"seed_id": seed.get("seed_id"),
                                       "reason": "physical_orbit_duplicate"})
                continue
            orbit_seen.add(orbit_key)
            unique_kept.append(seed)
        kept = unique_kept
        for index, seed in enumerate(kept, 1): seed["seed_id"] = index
        payload["seed_points"] = kept
        payload["site_orbits"] = [{"seed_id": row["seed_id"], "frac_points": row["orbit_frac_2d"],
                                    "multiplicity": row["orbit_multiplicity"]} for row in kept]
        payload["rejected"] = list(payload.get("rejected", [])) + newly_rejected
        payload["n_seed_points"] = payload["n_site_orbits"] = len(kept)
        payload["n_rejected"] = len(payload["rejected"])
        payload["strict_physical_orbits"] = bool(strict_physical_orbits)
        payload["physical_site_pool_size"] = len(raw)
        payload["physical_site_d_nn_A"] = d_nn
        payload["physical_site_match_tolerance_A"] = float(xy_tolerance_A)
        payload["hollow_orbit_policy"] = hollow_orbit_policy
        payload["asu_representative"] = True
        median_fraction = float(np.median(fractions)) if fractions else None
        payload["physical_site_orbit_summary"] = {
            "count": len(kept),
            "exact_count": int(sum(1 for seed in kept if seed["physical_site_orbit_exact"])),
            "median_image_match_fraction": median_fraction,
            "median_max_image_deviation_A": float(np.median(deviations)) if deviations else None,
        }
        if strict_physical_orbits and newly_rejected:
            payload.setdefault("warnings", []).append(
                f"strict_physical_orbits rejected {len(newly_rejected)} of "
                f"{len(newly_rejected) + len(kept)} physical-site orbits because their symmetry images "
                "are not existing sites of the same family. Choose a symmetry origin that is a real "
                "rotation centre of the surface lattice, or leave strict mode off."
            )
        elif median_fraction is not None and median_fraction < _PHYSICAL_MATCH_FRACTION_WARN:
            payload.setdefault("warnings", []).append(
                f"Only {median_fraction:.0%} (median) of the physical-site orbit images coincide with real "
                "sites of the same family, so these decorations are symmetry-constrained positions rather "
                "than substrate adsorption sites. Choose a symmetry origin that is a real rotation centre "
                "of the surface lattice (see symmetry_origin_candidates) to improve this."
            )
        _notify(progress, "seed_metric_filter", kept=len(kept), newly_rejected=len(newly_rejected),
                exact=payload["physical_site_orbit_summary"]["exact_count"],
                median_match_fraction=median_fraction, strict=bool(strict_physical_orbits))
    if basis == "input_cell_metric" and requested_mode == "physical_snap_grid":
        spacing_value = (_auto_site_spacing(_normalise_element_input(adsorbate_elements))
                         if site_spacing is None or str(site_spacing).strip().lower() == "auto"
                         else float(site_spacing))
        available = list(payload.get("seed_points", []))
        kept, thinning_audit = _thin_physical_orbits_by_spacing(
            slab.lattice, available, spacing_value)
        payload["seed_points"] = kept
        payload["site_orbits"] = [{"seed_id": row["seed_id"], "frac_points": row["orbit_frac_2d"],
                                   "multiplicity": row["orbit_multiplicity"]} for row in kept]
        payload["n_seed_points"] = payload["n_site_orbits"] = len(kept)
        payload["snap_sample_count"] = len(available)
        payload["snap_unique_physical_site_count"] = len(kept)
        payload["site_spacing_A"] = spacing_value
        payload["physical_snap_audit"] = thinning_audit
    payload["seed_mode"] = requested_mode
    outdir = Path(payload["output_dir"])
    _write_json(outdir / "seed_catalog.json", payload)
    _write_rows(outdir / "seed_catalog.csv", [{"seed_id": row["seed_id"],
        "site_label": row.get("site_label"), "u": row["frac_coord"][0], "v": row["frac_coord"][1],
        "orbit_multiplicity": row["orbit_multiplicity"], "analysis_basis": basis}
        for row in payload.get("seed_points", [])])
    return _to_jsonable(payload)


def _symmetry_adsorption_height_variants(slab: Any, seed: dict[str, Any], element: str,
    height_mode: str, adsorption_height: float, height_sampling_policy: str,
    reference_info: dict[str, Any] | None, manual_bond_A: float | None) -> list[dict[str, Any]]:
    from .adsorption import (radius_guided_surface_targets, reference_bond_adjusted_target,
                             surface_adsorption_target_with_z, compute_surface_adsorbate_z_from_height,
                             _height_for_support_bond)
    target = dict(seed); target["operation"] = "surface_adsorption"
    mode = str(height_mode).lower()
    if mode == "radius_scan":
        return radius_guided_surface_targets(slab, [target], element,
                                             height_sampling_policy=height_sampling_policy)
    if mode == "reference_bond":
        return [reference_bond_adjusted_target(slab, target, reference_info or {}, adsorption_height)]
    if mode == "manual_bond":
        if manual_bond_A is None or manual_bond_A <= 0: raise ValueError("manual_bond_A must be positive.")
        z, rms = _height_for_support_bond(slab, target, manual_bond_A)
        result = surface_adsorption_target_with_z(slab, target, z)
        result.update({"height_mode": mode, "target_bond_length_A": manual_bond_A,
                       "support_bond_rms_A": rms})
        return [result]
    if mode != "manual_height":
        raise ValueError("height_mode must be radius_scan, reference_bond, manual_bond, or manual_height.")
    z = compute_surface_adsorbate_z_from_height(slab, adsorption_height)
    return [surface_adsorption_target_with_z(slab, {**target, "height_mode": mode}, z)]


def _select_orbit_sets(
    catalog: Sequence[dict[str, Any]],
    occupancy_selection: str,
    independent_orbit_count: int,
    target_adsorbate_count: int | None,
    independent_orbit_counts_by_element: dict[str, int] | None = None,
) -> tuple[Iterator[tuple[dict[str, Any], ...]], list[int]]:
    """Select distinct ASU seed sets by K or by the final expanded atom count."""

    mode = str(occupancy_selection).strip().lower()
    if mode not in {"independent_orbits", "per_element_orbits", "total_adsorbates"}:
        raise ValueError("occupancy_selection must be independent_orbits, per_element_orbits, or total_adsorbates.")
    feasible = {0}
    for seed in catalog:
        multiplicity = int(seed.get("orbit_multiplicity", 0))
        feasible |= {value + multiplicity for value in tuple(feasible)}
    feasible_totals = sorted(value for value in feasible if value > 0)
    if mode in {"independent_orbits", "per_element_orbits"}:
        if mode == "per_element_orbits":
            independent_orbit_count = sum(int(value) for value in (independent_orbit_counts_by_element or {}).values())
        if int(independent_orbit_count) < 1:
            raise ValueError("independent_orbit_count must be at least 1.")
        if int(independent_orbit_count) > len(catalog):
            raise ValueError(
                f"Requested {independent_orbit_count} independent orbits, but only {len(catalog)} are available."
            )
        return combinations(catalog, int(independent_orbit_count)), feasible_totals
    if target_adsorbate_count is None or int(target_adsorbate_count) < 1:
        raise ValueError("target_adsorbate_count must be a positive integer in total_adsorbates mode.")
    target = int(target_adsorbate_count)
    # Reachable suffix sums make exact-N enumeration proportional to the
    # number of feasible branches instead of blindly walking 2**n subsets.
    suffix_reachable: list[set[int]] = [set() for _ in range(len(catalog) + 1)]
    suffix_reachable[-1] = {0}
    for index in range(len(catalog) - 1, -1, -1):
        multiplicity = int(catalog[index].get("orbit_multiplicity", 0))
        tail = suffix_reachable[index + 1]
        suffix_reachable[index] = tail | {value + multiplicity for value in tail}

    def visit(index: int, total: int, chosen: list[dict[str, Any]]) -> Iterator[tuple[dict[str, Any], ...]]:
        if total == target:
            yield tuple(chosen)
            return
        if index >= len(catalog) or total > target:
            return
        if target - total not in suffix_reachable[index]:
            return
        yield from visit(index + 1, total, chosen)
        seed = catalog[index]
        chosen.append(seed)
        yield from visit(index + 1, total + int(seed.get("orbit_multiplicity", 0)), chosen)
        chosen.pop()

    return visit(0, 0, []), feasible_totals


def _iter_element_assignments(
    orbit_count: int, elements: Sequence[str], occupancy_selection: str,
    counts_by_element: dict[str, int] | None,
) -> Iterator[tuple[str, ...]]:
    if occupancy_selection != "per_element_orbits":
        yield from product(elements, repeat=orbit_count)
        return
    counts = {str(element): int(value) for element, value in (counts_by_element or {}).items()}
    if set(counts) - set(elements):
        raise ValueError("Per-element orbit counts contain an element outside adsorbate_elements.")
    if any(value < 0 for value in counts.values()) or sum(counts.values()) != orbit_count:
        raise ValueError("Per-element independent-orbit counts must be non-negative and sum to K.")
    current: list[str] = []
    def visit() -> Iterator[tuple[str, ...]]:
        if len(current) == orbit_count:
            yield tuple(current); return
        for element in elements:
            if counts.get(element, 0) <= 0:
                continue
            counts[element] -= 1; current.append(element)
            yield from visit()
            current.pop(); counts[element] += 1
    yield from visit()


def _element_assignment_count(
    orbit_count: int, element_count: int, occupancy_selection: str,
    counts_by_element: dict[str, int] | None,
) -> int:
    if occupancy_selection != "per_element_orbits":
        return int(element_count) ** int(orbit_count)
    result = math.factorial(int(orbit_count))
    for value in (counts_by_element or {}).values():
        result //= math.factorial(int(value))
    return result


def _normalise_orbit_count_ranges(
    elements: Sequence[str], policy: str,
    exact: dict[str, int] | None,
    ranges: dict[str, tuple[int, int]] | None,
    maximum: int,
) -> dict[str, tuple[int, int]]:
    """Normalise exact/range/all per-element ASU orbit requests."""

    mode = str(policy).strip().lower()
    if mode not in {"exact", "ranges", "all_nonempty"}:
        raise ValueError("occupancy_count_policy must be exact, ranges, or all_nonempty.")
    result: dict[str, tuple[int, int]] = {}
    for element in elements:
        if mode == "exact":
            value = int((exact or {}).get(element, 0))
            lower, upper = value, value
        elif mode == "ranges":
            raw = (ranges or {}).get(element, (0, 0))
            lower, upper = int(raw[0]), int(raw[1])
        else:
            lower, upper = 0, int(maximum)
        if lower < 0 or upper < lower:
            raise ValueError(f"Invalid independent-orbit range for {element}: {lower}..{upper}.")
        result[element] = (lower, min(upper, int(maximum)))
    if not any(upper > 0 for _, upper in result.values()):
        raise ValueError("At least one per-element ASU orbit range must allow a non-zero count.")
    return result


def _multinomial_seed_assignment_count(seed_count: int, counts: Sequence[int]) -> int:
    total = sum(int(value) for value in counts)
    if total > int(seed_count):
        return 0
    result = math.factorial(int(seed_count)) // math.factorial(int(seed_count) - total)
    for value in counts:
        result //= math.factorial(int(value))
    return int(result)


def _per_element_theoretical_upper_bound(
    seed_count: int, elements: Sequence[str], bounds: dict[str, tuple[int, int]],
) -> tuple[int, list[dict[str, int]]]:
    """Count assignments without enumerating the Cartesian product of count ranges."""

    ways_by_used = {0: 1}
    for element in elements:
        lower, upper = bounds[element]
        updated: dict[int, int] = {}
        for used, ways in ways_by_used.items():
            for count in range(lower, min(upper, seed_count - used) + 1):
                updated[used + count] = updated.get(used + count, 0) + ways * math.comb(seed_count - used, count)
        ways_by_used = updated
    total = sum(ways for used, ways in ways_by_used.items() if used > 0)

    # Metadata needs examples, not a potentially enormous materialized list.
    samples: list[dict[str, int]] = []
    current: dict[str, int] = {}
    def collect(index: int, used: int) -> None:
        if len(samples) >= 100:
            return
        if index == len(elements):
            if used > 0:
                samples.append(dict(current))
            return
        element = elements[index]
        lower, upper = bounds[element]
        for count in range(lower, min(upper, seed_count - used) + 1):
            current[element] = count
            collect(index + 1, used + count)
            if len(samples) >= 100:
                break
    collect(0, 0)
    return int(total), samples


def generate_symmetry_adsorption_structures(
    project: Project, source: str | Path = "POSCAR", slab_name: str | None = None,
    parent_group: str = "p1", wallpaper_group: str | None = None,
    analysis_basis: str = "input_cell_metric",
    symmetry_origin: tuple[float, float] | str | None = (0.0, 0.0),
    basis_orientation: str = "standard", site_pool: str = "physical_sites",
    seed_mode: str | None = None, independent_orbit_count: int = 1,
    occupancy_selection: str = "independent_orbits", target_adsorbate_count: int | None = None,
    independent_orbit_counts: CountSpec | Sequence[int] | str | int | None = None,
    target_adsorbate_counts: CountSpec | Sequence[int] | str | int | None = None,
    independent_orbit_counts_by_element: dict[str, int] | None = None,
    independent_orbit_ranges_by_element: dict[str, tuple[int, int]] | None = None,
    occupancy_count_policy: str = "exact",
    adsorbate_elements: tuple[str, ...] | list[str] | str = ("H",), combination_policy: str = "all",
    site_spacing: float | str | None = 2.0, adsorption_height: float = 2.0,
    height_mode: str = "radius_scan", height_sampling_policy: str = "recommended",
    reference_poscars: list[str | Path] | None = None, manual_bond_A: float | None = None,
    bond_length_tolerance: float = DEFAULT_BOND_LENGTH_TOLERANCE,
    bond_length_steps: int = DEFAULT_BOND_LENGTH_STEPS,
    min_ads_ads_dist: float = 1.2, min_ads_slab_dist: float = 1.0,
    distance_policy: str = "element_aware",
    pair_distance_overrides: dict[str, Any] | None = None,
    chemistry_profile: str | Path | dict[str, Any] | None = None,
    topology_policy: str = "guided",
    pair_reference_poscars: list[str | Path] | None = None,
    selective_dynamics_policy: str = "preserve_source", fixed_bottom_layers: int = 0,
    kspacing: float | None = None, prepare_potcar: bool = True,
    output_root: str | Path | None = None, preview_only: bool = False,
    output_selection_policy: str = "ranked_limit", max_output_structures: int | None = 100,
    allow_large_output: bool = False,
    analysis_payload: dict[str, Any] | None = None,
    write_confirmation: Callable[[dict[str, Any]], bool] | None = None,
    allow_special_positions: bool | None = None,
    include_special_grid_positions: bool = True,
    dedup_basis: str = "top_layer_plus_adsorbates",
    occupancy_request: Callable[[dict[str, Any]], dict[str, Any] | None] | None = None,
    strict_physical_orbits: bool = False,
    physical_site_policy: str = "strict_same_site",
    grid_support_policy: str = "nearest_surface_support",
    physical_site_types: Sequence[str] | str | None = None,
    physical_group_policy: str = "keep_requested_group",
    hollow_orbit_policy: str = "merge_fcc_hcp",
    symmetry_target: str = "added_atom_decoration",
    lateral_spacing_mode: str = "covalent_radius",
    lateral_spacing_A: float | None = None,
    spacing_reference_poscars: list[str | Path] | None = None,
    allowed_seed_ids: Sequence[int] | str | None = None,
    excluded_seed_ids: Sequence[int] | str | None = None,
    excluded_site_families: Sequence[str] | str | None = None,
    grid_catalog: str | Path | dict[str, Any] | None = None,
    grid_reuse_policy: str = "prefer_locked",
    write_count_report: bool = True,
    return_internal_candidates: bool = False,
    progress: ProgressCallback | None = None,
    **legacy: Any,
) -> dict[str, Any]:
    if combination_policy != "all":
        raise ValueError("Only combination_policy='all' is supported by the input-cell workflow.")
    basis = _normalise_analysis_basis(analysis_basis)
    if basis == "atomic_primitive" and "independent_orbit_count" not in legacy:
        # Explicit atomic calls remain supported through the established v0.1.28 API.
        return _legacy_generate_symmetry_adsorption_structures_v128(
            project, source=source, slab_name=slab_name, parent_group=parent_group,
            wallpaper_group=wallpaper_group, seed_mode=seed_mode or "wyckoff_special_only",
            adsorbate_elements=" ".join(parse_elements(adsorbate_elements) if isinstance(adsorbate_elements, str) else adsorbate_elements),
            site_spacing=site_spacing, adsorption_height=adsorption_height,
            min_ads_ads_dist=min_ads_ads_dist, min_ads_slab_dist=min_ads_slab_dist,
            output_root=output_root, **legacy)
    slab_path, slab = _load_slab(project, source, slab_name)
    requested_group = wallpaper_group or parent_group
    group = requested_group
    elements = _normalise_element_input(adsorbate_elements)
    distance_policy = str(distance_policy).strip().lower()
    topology_policy = str(topology_policy).strip().lower()
    if topology_policy not in {"off", "guided", "strict"}:
        raise ValueError("topology_policy must be off, guided, or strict.")
    pair_distance_rules, resolved_chemistry_profile = _resolve_pair_distance_rules(
        elements, distance_policy=distance_policy, global_minimum_A=min_ads_ads_dist,
        pair_distance_overrides=pair_distance_overrides, chemistry_profile=chemistry_profile,
        pair_reference_poscars=pair_reference_poscars,
    )
    bond_scales = _bond_length_scales(bond_length_tolerance, bond_length_steps)
    effective_site_pool = str(seed_mode or site_pool)
    if effective_site_pool == "fixed_spacing":
        effective_site_pool = "fixed_spacing_grid"
    if effective_site_pool not in {"physical_sites", "physical_snap_grid", "lattice_aligned_grid",
                                  "fixed_spacing_grid"}:
        raise ValueError("site_pool must be physical_sites, physical_snap_grid, lattice_aligned_grid, or fixed_spacing_grid.")
    selected_physical_types = _normalise_physical_site_types(physical_site_types)
    if physical_group_policy not in {"keep_requested_group", "highest_compatible_subgroup"}:
        raise ValueError("physical_group_policy must be keep_requested_group or highest_compatible_subgroup.")
    if hollow_orbit_policy not in {"merge_fcc_hcp", "separate"}:
        raise ValueError("hollow_orbit_policy must be merge_fcc_hcp or separate.")
    if symmetry_target != "added_atom_decoration":
        raise ValueError("The input-cell workflow currently supports symmetry_target='added_atom_decoration'.")
    if grid_reuse_policy not in {"prefer_locked", "create_new", "require_locked"}:
        raise ValueError("grid_reuse_policy must be prefer_locked, create_new, or require_locked.")
    spacing_audit: dict[str, Any] | None = None
    if effective_site_pool in {"physical_snap_grid", "lattice_aligned_grid"}:
        spacing_audit = _resolve_lateral_spacing(
            elements, lateral_spacing_mode,
            lateral_spacing_A if lateral_spacing_A is not None else (
                None if site_spacing is None or str(site_spacing).strip().lower() == "auto" else float(site_spacing)),
            spacing_reference_poscars,
        )
        site_spacing = float(spacing_audit["requested_spacing_A"])
    resolved_requested_origin: tuple[float, float] | str | None = symmetry_origin
    physical_group_audit: dict[str, Any] | None = None
    primitive_surface_audit: dict[str, Any] | None = None
    physical_registry_audit: dict[str, Any] | None = None
    physical_target_catalog: list[dict[str, Any]] | None = None
    if (effective_site_pool in {"physical_sites", "physical_snap_grid"}
            and (strict_physical_orbits or str(physical_site_policy) in {"strict_same_site", "strict_same_type"})):
        from .adsorption import _collective_surface_cell
        primitive_surface_audit = _collective_surface_cell({
            "source_poscar": str(slab_path), "structure": slab, "supercell": {},
        })
        raw_physical = _enumerate_standard_physical_targets(
            slab, primitive_surface_audit["matrix2d"], adsorption_height, selected_physical_types,
        )
        if not raw_physical:
            raise ValueError("No requested standard physical adsorption sites could be identified on this slab.")
        physical_registry_audit = {
            "matrix2d": np.asarray(primitive_surface_audit["matrix2d"], dtype=int).tolist(),
            "site_count": len(raw_physical),
            "construction": "ideal_1x1_surface_registry",
            "relaxed_coordinates_used_for_lateral_sites": False,
        }
        physical_target_catalog = raw_physical
        identified_physical_types = [site_type for site_type in selected_physical_types
                                     if any(_physical_target_type(row) == site_type for row in raw_physical)]
        if physical_group_policy == "keep_requested_group":
            physical_group_audit = _best_requested_physical_embedding(
                slab, requested_group, symmetry_origin, basis_orientation, raw_physical,
                0.08, hollow_orbit_policy,
            )
            origin_for_audit = tuple(physical_group_audit["effective_origin_frac"])
            resolved_requested_origin = origin_for_audit
            group = requested_group
            basis_orientation = str(physical_group_audit["effective_basis_orientation"])
        elif _is_auto_symmetry_origin(symmetry_origin):
            physical_group_audit = _highest_compatible_physical_embedding(
                slab, requested_group, _physical_origin_candidates(slab, raw_physical),
                basis_orientation, raw_physical, identified_physical_types, 0.08,
            )
            origin_for_audit = tuple(physical_group_audit["effective_origin_frac"])
            resolved_requested_origin = origin_for_audit
        else:
            origin_for_audit = (resolved_requested_origin
                                if not isinstance(resolved_requested_origin, str) else (0.0, 0.0))
            physical_group_audit = _highest_compatible_physical_subgroup(
                slab, requested_group, origin_for_audit or (0.0, 0.0), basis_orientation,
                raw_physical, identified_physical_types, 0.08,
            )
            physical_group_audit["effective_origin_frac"] = list(origin_for_audit or (0.0, 0.0))
            physical_group_audit["origin_selection"] = "manual"
        physical_group_audit["requested_site_types"] = selected_physical_types
        physical_group_audit["identified_site_types"] = identified_physical_types
        physical_group_audit["unidentified_site_types"] = [
            value for value in selected_physical_types if value not in identified_physical_types]
        group = str(physical_group_audit["effective_group"])
        basis_orientation = str(physical_group_audit["effective_basis_orientation"])
        symmetry_origin = origin_for_audit
        strict_physical_orbits = True
        physical_site_policy = "strict_same_site"
        _notify(progress, "physical_group_selected", requested_group=requested_group,
                effective_group=group, downgraded=bool(physical_group_audit["downgraded"]),
                reason=physical_group_audit.get("reason"))
    elif effective_site_pool in {"physical_sites", "physical_snap_grid"}:
        from .adsorption import enumerate_full_surface_adsorption_targets
        physical_target_catalog = _filter_physical_targets(
            enumerate_full_surface_adsorption_targets(slab, adsorption_height), selected_physical_types,
        )
    grid_rows_override: list[dict[str, Any]] | None = None
    lattice_grid_audit: dict[str, Any] | None = None
    locked_grid_payload: dict[str, Any] | None = None
    if effective_site_pool == "lattice_aligned_grid":
        from ..symmetry2d import lattice_geometry
        origin_value = ((0.0, 0.0) if _is_auto_symmetry_origin(symmetry_origin) else symmetry_origin)
        catalog_root = _mode_outdir(project, slab_path, output_root, basis)
        latest_grid = catalog_root / "grid_catalogs" / f"group_{group}" / "latest.json"
        selected_grid: str | Path | dict[str, Any] | None = grid_catalog
        if selected_grid is None and grid_reuse_policy == "prefer_locked" and latest_grid.is_file():
            latest_payload = json.loads(latest_grid.read_text(encoding="utf-8"))
            selected_grid = latest_payload.get("grid_catalog")
        if selected_grid is None and grid_reuse_policy == "require_locked":
            raise ValueError("No compatible locked grid catalog was supplied or found.")
        if selected_grid is not None and grid_reuse_policy != "create_new":
            locked_grid_payload = _load_grid_catalog(selected_grid)
            _validate_grid_catalog(
                locked_grid_payload, slab.lattice, group, origin_value or (0.0, 0.0), basis_orientation)
            grid_rows_override = [dict(row) for row in locked_grid_payload["grid_rows"]]
            lattice_grid_audit = dict(locked_grid_payload.get("grid") or {})
            lattice_grid_audit.update({
                "grid_id": locked_grid_payload.get("grid_id"),
                "grid_catalog_path": locked_grid_payload.get("grid_catalog_path") or str(selected_grid),
                "locked": True,
                "reused": True,
                "lateral_coordinates_changed_for_elements_or_occupancy": False,
            })
        else:
            grid_rows_override, lattice_grid_audit = _lattice_aligned_grid(
                slab.lattice, float(site_spacing), origin_value or (0.0, 0.0),
                str(lattice_geometry(slab.lattice)["family"]),
            )
            locked_grid_payload = _save_grid_catalog(
                catalog_root, slab.lattice, group, origin_value or (0.0, 0.0), basis_orientation,
                grid_rows_override, lattice_grid_audit, spacing_audit,
            )
            lattice_grid_audit = dict(lattice_grid_audit)
            lattice_grid_audit.update({
                "grid_id": locked_grid_payload["grid_id"],
                "grid_catalog_path": locked_grid_payload["grid_catalog_path"],
                "locked": True,
                "reused": False,
                "lateral_coordinates_changed_for_elements_or_occupancy": False,
            })
        symmetry_origin = origin_value
    if str(physical_site_policy) in {"strict_same_site", "strict_same_type"}:
        strict_physical_orbits = True
    effective_special_positions = (
        include_special_grid_positions
        if effective_site_pool == "fixed_spacing_grid" and allow_special_positions is None
        else True if effective_site_pool == "lattice_aligned_grid" and allow_special_positions is None
        else allow_special_positions
    )
    catalog_started = time.perf_counter()
    seeds = generate_asu_exhaustive_search_seeds(project, slab_path, parent_group=group,
        wallpaper_group=group, adsorbate_elements=elements, site_spacing=site_spacing,
        adsorption_height=adsorption_height, output_root=output_root, seed_mode=effective_site_pool,
        generate_structures=False, allow_override=basis == "input_cell_metric",
        analysis_payload=analysis_payload, analysis_basis=basis, symmetry_origin=symmetry_origin,
        basis_orientation=basis_orientation, site_pool=effective_site_pool, progress=progress,
        allow_special_positions=effective_special_positions,
        strict_physical_orbits=strict_physical_orbits,
        xy_tolerance_A=0.08,
        physical_site_types=selected_physical_types,
        grid_rows_override=grid_rows_override,
        site_pool_label=effective_site_pool,
        physical_targets_override=physical_target_catalog,
        hollow_orbit_policy=hollow_orbit_policy)
    catalog_elapsed_seconds = time.perf_counter() - catalog_started
    catalog = list(seeds.get("seed_points") or [])
    from ..symmetry2d import input_cell_operations
    from .adsorption import (analyze_reference_bond_geometry, build_multi_atom_structure,
                             precheck_targets, prepare_adsorption_output_package,
                             slab_pair_distance_cart, substrate_elements_from_slab,
                             top_surface_z_info)
    resolved_origin = seeds.get("symmetry_origin_frac") or symmetry_origin or (0.0, 0.0)
    operations = input_cell_operations(group, slab.lattice, resolved_origin, basis_orientation)
    if effective_site_pool == "lattice_aligned_grid" and grid_rows_override:
        from ..symmetry2d import _periodic_xy_distance_matrix
        base_grid = [row["frac_coord"] for row in grid_rows_override]
        worst_grid_residual = 0.0
        for operation in operations:
            transformed = [np.mod(
                np.asarray(point, dtype=float)[:2] @ np.asarray(operation.M, dtype=float).T
                + np.asarray(operation.t, dtype=float), 1.0).tolist() for point in base_grid]
            distances = np.asarray(_periodic_xy_distance_matrix(
                slab.lattice, transformed, base_grid), dtype=float)
            worst_grid_residual = max(worst_grid_residual, float(distances.min(axis=1).max()))
        lattice_grid_audit = dict(lattice_grid_audit or {})
        lattice_grid_audit.update({
            "requested_wallpaper_group": requested_group,
            "symmetry_closed": worst_grid_residual <= 1.0e-6,
            "maximum_symmetry_closure_residual_A": worst_grid_residual,
            "semantics": "added_adsorbates_on_substrate_independent_free_grid",
            "substrate_atoms_replaced": False,
        })
        if not lattice_grid_audit["symmetry_closed"]:
            raise ValueError(
                "The lattice-aligned integer grid is not closed under the requested wallpaper group. "
                "Choose a symmetry-compatible origin or grid division."
            )
    reference_by_element = {element: analyze_reference_bond_geometry(reference_poscars or [], element,
        substrate_elements_from_slab(slab)) for element in elements} if height_mode == "reference_bond" else {}
    physical_targets = None
    if effective_site_pool in {"physical_sites", "physical_snap_grid"}:
        physical_targets = physical_target_catalog
    height_site_pool = ("physical_sites" if effective_site_pool in {"physical_sites", "physical_snap_grid"}
                        else "fixed_spacing_grid")
    orbit_variant_rejections: list[dict[str, Any]] = []
    self_conflict_rejections: list[dict[str, Any]] = []
    combination_rejections: list[dict[str, Any]] = []
    variant_cache: dict[tuple[int, str], list[dict[str, Any]]] = {}
    all_variants: list[dict[str, Any]] = []
    height_fit_evaluations = 0
    orbit_fit_started = time.perf_counter()
    _notify(progress, "decoration_candidate_start", seed_count=len(catalog),
            occupancy_selection=occupancy_selection, independent_orbit_count=independent_orbit_count,
            target_adsorbate_count=target_adsorbate_count, element_count=len(elements),
            occupancy_pending=occupancy_request is not None)
    _notify(progress, "decoration_orbit_cache_start", total=len(catalog) * len(elements))
    for seed in catalog:
        seed_id = int(seed["seed_id"])
        for element in elements:
            height_fit_evaluations += 1
            variants, height_rejected = _orbit_height_variants(
                slab, seed, element, height_mode, adsorption_height,
                height_sampling_policy, reference_by_element.get(element), manual_bond_A,
                bond_scales, site_pool=height_site_pool, physical_targets=physical_targets,
                physical_match_tolerance_A=float(seeds.get("physical_site_match_tolerance_A") or 0.05),
                physical_site_policy=physical_site_policy,
                grid_support_policy=grid_support_policy,
            )
            orbit_variant_rejections.extend(height_rejected)
            accepted_variants: list[dict[str, Any]] = []
            for variant_index, variant in enumerate(variants, 1):
                self_pair_audit = _pair_geometry_audit(
                    slab, [element] * len(variant["orbit_targets"]),
                    variant["orbit_targets"], pair_distance_rules,
                )
                ok = bool(self_pair_audit["valid"])
                min_pair = self_pair_audit["minimum_distance_A"]
                variant_id = f"s{seed_id}:{element}:v{variant_index}"
                variant.update({
                    "variant_id": variant_id,
                    "seed_id": seed_id,
                    "element": element,
                    "orbit_multiplicity": int(seed["orbit_multiplicity"]),
                    "self_min_adsorbate_distance_A": min_pair,
                    "self_pair_distance_minima_A": self_pair_audit["minimum_by_pair_A"],
                    "self_pair_conflict": not ok,
                })
                if not ok:
                    violation = self_pair_audit["violations"][0]
                    self_conflict_rejections.append({
                        "seed_id": seed_id, "adsorbate": element,
                        "variant_id": variant_id,
                        "reason": (f"self_{violation['pair']}_distance_too_short_"
                                   f"{float(violation['distance_A']):.4f}_lt_"
                                   f"{float(violation['hard_min_A']):.4f}"),
                        "self_pair_conflict": True,
                        "pair_distance_violation": violation,
                    })
                    continue
                accepted_variants.append(variant)
                all_variants.append(variant)
            variant_cache[(seed_id, element)] = accepted_variants

    _notify(progress, "decoration_orbit_cache_done", evaluations=height_fit_evaluations,
            accepted=len(all_variants), rejected=len(orbit_variant_rejections),
            self_conflicts=len(self_conflict_rejections))
    orbit_fit_elapsed_seconds = time.perf_counter() - orbit_fit_started

    orbit_catalog: list[dict[str, Any]] = []
    top_surface_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    from ..symmetry2d import periodic_xy_vector
    origin_uv = np.mod(np.asarray(resolved_origin, dtype=float)[:2], 1.0)
    for seed in catalog:
        seed_id = int(seed["seed_id"])
        availability = {}
        for element in elements:
            variants = variant_cache.get((seed_id, element), [])
            rejection = next((row for row in self_conflict_rejections
                              if int(row.get("seed_id", -1)) == seed_id and row.get("adsorbate") == element), None)
            if rejection is None:
                rejection = next((row for row in orbit_variant_rejections
                                  if int(row.get("seed_id", -1)) == seed_id and row.get("adsorbate") == element), None)
            availability[element] = {
                "available": bool(variants),
                "variant_count": len(variants),
                "recommended_height_A": (float(variants[0]["cart_coord"][2]) if variants else None),
                "height_above_top_surface_A": (
                    float(variants[0]["cart_coord"][2]) - top_surface_z if variants else None),
                "minimum_substrate_distance_A": (
                    float(variants[0].get("initial_minimum_substrate_distance_A")) if variants else None),
                "self_pair_minimum_distances_A": (
                    variants[0].get("self_pair_distance_minima_A") if variants else None),
                "self_conflict": any(int(row.get("seed_id", -1)) == seed_id and row.get("adsorbate") == element
                                     for row in self_conflict_rejections),
                "unavailable_reason": None if variants else str((rejection or {}).get("reason", "no_safe_variant")),
            }
        multiplicity = int(seed.get("orbit_multiplicity") or 1)
        stabilizer_order = max(1, int(round(len(operations) / multiplicity)))
        representative_uv = np.asarray(seed.get("frac_coord", [0.0, 0.0])[:2], dtype=float)
        at_origin = float(np.linalg.norm(periodic_xy_vector(
            slab.lattice, representative_uv, origin_uv))) <= 1.0e-6
        orbit_catalog.append({
            "seed_id": seed_id, "site_label": seed.get("site_label"),
            "raw_site_type": seed.get("raw_site_type"),
            "position_class": seed.get("position_class", "physical_site" if effective_site_pool == "physical_sites" else "general"),
            "frac_coord": seed.get("frac_coord"), "cart_coord": seed.get("cart_coord"),
            "physical_site_id": seed.get("physical_site_id") or seed.get("target_name"),
            "grid_index": seed.get("grid_index"),
            "snap_source_frac": seed.get("snap_source_frac"),
            "snap_distance_A": seed.get("snap_distance_A"),
            "orbit_multiplicity": seed.get("orbit_multiplicity"),
            "orbit_frac_2d": seed.get("orbit_frac_2d"),
            "stabilizer_order": stabilizer_order,
            "at_selected_symmetry_origin": at_origin,
            "occupancy_required_by_symmetry": False,
            "physical_site_orbit_exact": seed.get("physical_site_orbit_exact"),
            "orbit_image_match_fraction": seed.get("orbit_image_match_fraction"),
            "orbit_site_family": seed.get("orbit_site_family"),
            "orbit_site_family_sequence": seed.get("orbit_site_family_sequence"),
            "orbit_physical_site_ids": seed.get("orbit_physical_site_ids"),
            "hollow_fcc_image_count": seed.get("hollow_fcc_image_count", 0),
            "hollow_hcp_image_count": seed.get("hollow_hcp_image_count", 0),
            "asu_representative": True,
            "element_availability": availability,
        })
    feasibility_dir = Path(seeds["output_dir"])
    feasibility_json = feasibility_dir / "seed_feasibility.json"
    feasibility_csv = feasibility_dir / "seed_feasibility.csv"
    _write_json(feasibility_json, {
        "elements": elements, "seed_points": orbit_catalog,
        "pair_distance_policy": str(distance_policy).strip().lower(),
        "pair_distance_rules": pair_distance_rules,
        "chemistry_profile": resolved_chemistry_profile,
        "topology_policy": topology_policy,
    })
    _write_rows(feasibility_csv, [{
        "seed_id": row["seed_id"], "position_class": row["position_class"],
        "u": row["frac_coord"][0], "v": row["frac_coord"][1],
        "x_A": row["cart_coord"][0], "y_A": row["cart_coord"][1],
        "orbit_multiplicity": row["orbit_multiplicity"],
        **{f"{element}_available": row["element_availability"][element]["available"] for element in elements},
        **{f"{element}_absolute_z_A": row["element_availability"][element]["recommended_height_A"] for element in elements},
        **{f"{element}_height_above_top_A": row["element_availability"][element]["height_above_top_surface_A"] for element in elements},
        **{f"{element}_minimum_substrate_distance_A": row["element_availability"][element]["minimum_substrate_distance_A"] for element in elements},
        **{f"{element}_unavailable_reason": row["element_availability"][element]["unavailable_reason"] for element in elements},
    } for row in orbit_catalog])
    if occupancy_request is not None:
        requested = occupancy_request(_to_jsonable({
            "orbit_catalog": orbit_catalog, "adsorbate_elements": elements,
            "requested_wallpaper_group": requested_group,
            "effective_wallpaper_group": group,
            "physical_group_audit": physical_group_audit,
            "lateral_spacing": spacing_audit,
            "pair_distance_policy": str(distance_policy).strip().lower(),
            "pair_distance_rules": pair_distance_rules,
            "chemistry_profile": resolved_chemistry_profile,
            "topology_policy": topology_policy,
            "lattice_aligned_grid": lattice_grid_audit,
            "height_fit_evaluations": height_fit_evaluations,
            "orbit_variant_rejections": orbit_variant_rejections,
            "self_conflict_rejections": self_conflict_rejections,
            "seed_feasibility_json": str(feasibility_json), "seed_feasibility_csv": str(feasibility_csv),
            "seed_visualization_png": seeds.get("visualization_png"),
            "seed_visualization_svg": seeds.get("visualization_svg"),
        })) or {"occupancy_selection": "catalog_only"}
        occupancy_selection = str(requested.get("occupancy_selection", "catalog_only"))
        independent_orbit_count = int(requested.get("independent_orbit_count", independent_orbit_count))
        target_adsorbate_count = requested.get("target_adsorbate_count", target_adsorbate_count)
        independent_orbit_counts = requested.get("independent_orbit_counts", independent_orbit_counts)
        target_adsorbate_counts = requested.get("target_adsorbate_counts", target_adsorbate_counts)
        independent_orbit_counts_by_element = requested.get(
            "independent_orbit_counts_by_element", independent_orbit_counts_by_element)
        independent_orbit_ranges_by_element = requested.get(
            "independent_orbit_ranges_by_element", independent_orbit_ranges_by_element)
        occupancy_count_policy = str(requested.get("occupancy_count_policy", occupancy_count_policy))
        output_selection_policy = str(requested.get("output_selection_policy", output_selection_policy))
        if requested.get("max_output_structures") is not None:
            max_output_structures = int(requested["max_output_structures"])
        if requested.get("allow_large_output") is not None:
            allow_large_output = bool(requested["allow_large_output"])
        allowed_seed_ids = requested.get("allowed_seed_ids", allowed_seed_ids)
        excluded_seed_ids = requested.get("excluded_seed_ids", excluded_seed_ids)
        excluded_site_families = requested.get("excluded_site_families", excluded_site_families)
    full_orbit_catalog = orbit_catalog
    all_catalog_seed_ids = {int(row["seed_id"]) for row in full_orbit_catalog}
    allowed_filter = _normalise_seed_id_filter(allowed_seed_ids)
    excluded_filter = _normalise_seed_id_filter(excluded_seed_ids) or set()
    if allowed_filter is not None:
        unknown = allowed_filter - all_catalog_seed_ids
        if unknown:
            raise ValueError(f"Allowed seed IDs are not present in the catalog: {sorted(unknown)}")
    unknown_excluded = excluded_filter - all_catalog_seed_ids
    if unknown_excluded:
        raise ValueError(f"Excluded seed IDs are not present in the catalog: {sorted(unknown_excluded)}")
    if excluded_site_families is None:
        excluded_families: set[str] = set()
    elif isinstance(excluded_site_families, str):
        excluded_families = {value.lower() for value in re.split(r"[\s,]+", excluded_site_families.strip()) if value}
    else:
        excluded_families = {str(value).strip().lower() for value in excluded_site_families if str(value).strip()}
    eligible_ids = {
        int(row["seed_id"]) for row in orbit_catalog
        if (allowed_filter is None or int(row["seed_id"]) in allowed_filter)
        and int(row["seed_id"]) not in excluded_filter
        and _seed_family(row) not in excluded_families
    }
    for row in full_orbit_catalog:
        row["orbit_pool_eligible"] = int(row["seed_id"]) in eligible_ids
        row["orbit_pool_exclusion_reason"] = (
            None if row["orbit_pool_eligible"] else
            "not_in_allowed_seed_ids" if allowed_filter is not None and int(row["seed_id"]) not in allowed_filter else
            "excluded_seed_id" if int(row["seed_id"]) in excluded_filter else
            "excluded_site_family"
        )
    catalog = [row for row in catalog if int(row["seed_id"]) in eligible_ids]
    orbit_catalog = [row for row in full_orbit_catalog if int(row["seed_id"]) in eligible_ids]
    variant_cache = {key: value for key, value in variant_cache.items() if int(key[0]) in eligible_ids}
    all_variants = [row for row in all_variants if int(row["seed_id"]) in eligible_ids]
    orbit_variant_rejections = [row for row in orbit_variant_rejections
                                if int(row.get("seed_id", -1)) in eligible_ids]
    self_conflict_rejections = [row for row in self_conflict_rejections
                                if int(row.get("seed_id", -1)) in eligible_ids]
    orbit_pool_audit = {
        "catalog_seed_count_before_filter": len(all_catalog_seed_ids),
        "eligible_seed_count": len(eligible_ids),
        "allowed_seed_ids": sorted(allowed_filter) if allowed_filter is not None else "all",
        "excluded_seed_ids": sorted(excluded_filter),
        "excluded_site_families": sorted(excluded_families),
        "eligible_seed_ids": sorted(eligible_ids),
        "no_mandatory_orbits": True,
    }
    _write_json(feasibility_json, {
        "elements": elements,
        "seed_points": full_orbit_catalog,
        "orbit_pool_filter": orbit_pool_audit,
    })
    _write_rows(feasibility_csv, [{
        "seed_id": row["seed_id"],
        "site_family": _seed_family(row),
        "u": row["frac_coord"][0], "v": row["frac_coord"][1],
        "orbit_multiplicity": row["orbit_multiplicity"],
        "stabilizer_order": row.get("stabilizer_order"),
        "at_selected_symmetry_origin": row.get("at_selected_symmetry_origin"),
        "occupancy_required_by_symmetry": False,
        "orbit_pool_eligible": row.get("orbit_pool_eligible"),
        "orbit_pool_exclusion_reason": row.get("orbit_pool_exclusion_reason"),
        **{f"{element}_available": row["element_availability"][element]["available"] for element in elements},
    } for row in full_orbit_catalog])
    orbit_pool_png, orbit_pool_svg = _plot_orbit_pool_selection(feasibility_dir, full_orbit_catalog)
    if occupancy_selection == "catalog_only":
        catalog_result = {
            "task_type": "surface_symmetry.generate_adsorption", "source_poscar": str(slab_path),
            "output_dir": str(feasibility_dir), "analysis_basis": basis, "wallpaper_group": group,
            "occupancy_selection": "catalog_only", "candidate_count": 0, "written_count": 0,
            "adsorbate_elements": elements, "orbit_catalog": orbit_catalog,
            "height_fit_evaluations": height_fit_evaluations,
            "orbit_variant_rejections": orbit_variant_rejections,
            "self_conflict_rejections": self_conflict_rejections,
            "orbit_pool_filter": orbit_pool_audit,
            "orbit_catalog_all": full_orbit_catalog,
            "orbit_pool_visualization_png": str(orbit_pool_png),
            "orbit_pool_visualization_svg": str(orbit_pool_svg),
            "seed_feasibility_json": str(feasibility_json), "seed_feasibility_csv": str(feasibility_csv),
            "site_pool": effective_site_pool,
            "lattice_aligned_grid": lattice_grid_audit,
            "pair_distance_policy": str(distance_policy).strip().lower(),
            "pair_distance_rules": pair_distance_rules,
            "chemistry_profile": resolved_chemistry_profile,
            "topology_policy": topology_policy,
            "raw_assignment_count": 0,
            "considered_structures": 0,
            "unique_candidate_count_before_output_limit": 0,
            "output_selection_policy": "catalog_only",
        }
        if write_count_report:
            count_report = _configuration_count_report(catalog_result, elements, len(all_catalog_seed_ids))
            report_md, report_json = _write_configuration_count_report(feasibility_dir, count_report)
            catalog_result["configuration_count_report"] = count_report
            catalog_result["configuration_count_report_markdown"] = str(report_md)
            catalog_result["configuration_count_report_json"] = str(report_json)
        return _to_jsonable(catalog_result)
    if not catalog:
        raise ValueError("The ASU orbit pool filter leaves no seed available for structure generation.")
    # Reachable final atom totals are cheap dynamic-programming diagnostics;
    # unlike the old implementation this never materializes orbit subsets.
    reachable = {0}
    for seed in catalog:
        multiplicity = int(seed.get("orbit_multiplicity", 0))
        reachable |= {value + multiplicity for value in tuple(reachable)}
    feasible_total_adsorbate_counts = sorted(value for value in reachable if value > 0)
    independent_count_spec = CountSpec.parse(
        independent_orbit_counts if independent_orbit_counts is not None else independent_orbit_count,
        maximum=len(catalog),
    ) if occupancy_selection == "independent_orbits" else None
    total_count_spec = CountSpec.parse(
        target_adsorbate_counts if target_adsorbate_counts is not None else int(target_adsorbate_count or 0),
        maximum=max(max(feasible_total_adsorbate_counts, default=0),
                    int(target_adsorbate_count or 0) if target_adsorbate_counts is None else 0),
    ) if occupancy_selection == "total_adsorbates" else None
    independent_count_targets = set(independent_count_spec.values if independent_count_spec else ())
    total_count_targets = set(total_count_spec.values if total_count_spec else ())
    feasible_requested_totals = sorted(total_count_targets.intersection(reachable))
    if occupancy_selection == "total_adsorbates" and not feasible_requested_totals:
        combination_rejections.append({
            "target_adsorbate_count": target_adsorbate_count,
            "target_adsorbate_counts": sorted(total_count_targets),
            "composition_allowed_counts": feasible_total_adsorbate_counts,
            "reason": "no_exact_orbit_multiplicity_sum",
        })

    pair_conflicts: dict[tuple[str, str], dict[str, Any]] = {}
    pair_min_distances: dict[tuple[str, str], float] = {}
    pair_distance_minima: dict[tuple[str, str], dict[str, float]] = {}
    for left, right in combinations(all_variants, 2):
        if left["seed_id"] == right["seed_id"]:
            continue
        key = tuple(sorted((str(left["variant_id"]), str(right["variant_id"]))))
        left_targets = list(left["orbit_targets"])
        right_targets = list(right["orbit_targets"])
        audit = _pair_geometry_audit(
            slab,
            [str(left["element"])] * len(left_targets) + [str(right["element"])] * len(right_targets),
            left_targets + right_targets, pair_distance_rules, left_count=len(left_targets),
        )
        minimum = float(audit["minimum_distance_A"] if audit["minimum_distance_A"] is not None else math.inf)
        pair_min_distances[key] = float(minimum)
        pair_distance_minima[key] = dict(audit["minimum_by_pair_A"])
        if not audit["valid"]:
            violation = audit["violations"][0]
            pair_conflicts[key] = {
                "reason": (f"inter_orbit_{violation['pair']}_distance_too_short_"
                           f"{float(violation['distance_A']):.4f}_lt_"
                           f"{float(violation['hard_min_A']):.4f}"),
                "distance_A": float(minimum),
                "inter_orbit_pair_conflict": True,
                "orbit_ids": [int(left["seed_id"]), int(right["seed_id"])],
                "variant_ids": [str(left["variant_id"]), str(right["variant_id"])],
                "pair_distance_violation": violation,
            }

    # Count requests are converted to bounds, then searched directly over
    # seed/element variants.  No combinations list is ever constructed.
    available_seed_counts = {
        element: sum(bool(variant_cache.get((int(seed["seed_id"]), element))) for seed in catalog)
        for element in elements
    }
    unavailable_seed_element_count = len(catalog) * len(elements) - sum(available_seed_counts.values())
    count_bounds: dict[str, tuple[int, int]] | None = None
    requested_compositions: list[dict[str, int]] = []
    if occupancy_selection == "per_element_orbits":
        count_bounds = _normalise_orbit_count_ranges(
            elements, occupancy_count_policy, independent_orbit_counts_by_element,
            independent_orbit_ranges_by_element, len(catalog),
        )
        raw_assignment_count, requested_compositions = _per_element_theoretical_upper_bound(
            len(catalog), elements, count_bounds,
        )
    elif occupancy_selection == "independent_orbits":
        assert independent_count_spec is not None
        raw_assignment_count = sum(
            math.comb(len(catalog), count) * len(elements) ** count
            for count in independent_count_spec.values
        )
    else:
        raw_dp = {0: 1}
        for seed in catalog:
            multiplicity = int(seed.get("orbit_multiplicity", 0))
            updated = dict(raw_dp)
            for total, count in raw_dp.items():
                updated[total + multiplicity] = updated.get(total + multiplicity, 0) + count * len(elements)
            raw_dp = updated
        raw_assignment_count = sum(int(raw_dp.get(count, 0)) for count in feasible_requested_totals)
    if occupancy_selection == "independent_orbits" and independent_count_spec is not None:
        availability_adjusted_assignment_count = sum(
            _availability_adjusted_assignment_count(
                orbit_catalog, elements, occupancy_selection, count, count_bounds, None)
            for count in independent_count_spec.values)
    elif occupancy_selection == "total_adsorbates" and total_count_spec is not None:
        availability_adjusted_assignment_count = sum(
            _availability_adjusted_assignment_count(
                orbit_catalog, elements, occupancy_selection, independent_orbit_count,
                count_bounds, count)
            for count in feasible_requested_totals)
    else:
        availability_adjusted_assignment_count = _availability_adjusted_assignment_count(
            orbit_catalog, elements, occupancy_selection, independent_orbit_count,
            count_bounds, target_adsorbate_count)
    all_eligible_orbits_required = (
        occupancy_selection == "independent_orbits"
        and independent_count_targets == {len(catalog)}
    ) or (
        occupancy_selection == "per_element_orbits"
        and count_bounds is not None
        and all(lower == upper for lower, upper in count_bounds.values())
        and sum(lower for lower, _ in count_bounds.values()) == len(catalog)
    )

    policy = str(output_selection_policy).strip().lower()
    if policy not in {"ranked_limit", "exhaustive"}:
        raise ValueError("output_selection_policy must be ranked_limit or exhaustive.")
    if policy == "ranked_limit" and (max_output_structures is None or int(max_output_structures) < 1):
        raise ValueError("ranked_limit requires a positive max_output_structures value.")
    if policy == "exhaustive" and raw_assignment_count > 100000 and not allow_large_output:
        raise ValueError(
            f"Exhaustive enumeration has an upper bound of {raw_assignment_count:,} assignments. "
            "Confirm large output in the interactive menu or pass allow_large_output=True / --allow-large-output."
        )

    outdir = (_mode_outdir(project, slab_path, output_root, basis) / f"group_{group}"
              / "decorations" / effective_site_pool)
    outdir.mkdir(parents=True, exist_ok=True)
    enumeration_db = outdir / "enumeration_index.sqlite"
    connection: sqlite3.Connection | None = None
    ranked_seen: set[tuple[Any, ...]] = set()
    if policy == "exhaustive":
        connection = sqlite3.connect(str(enumeration_db))
        connection.execute("DROP TABLE IF EXISTS seen_fingerprints")
        connection.execute("DROP TABLE IF EXISTS candidates")
        connection.execute("CREATE TABLE seen_fingerprints (fingerprint TEXT PRIMARY KEY)")
        connection.execute("CREATE TABLE candidates (fingerprint TEXT PRIMARY KEY, score_min REAL, "
                           "score_topology REAL, score_rms REAL, score_mean REAL, payload TEXT NOT NULL)")

    combination_started = time.perf_counter()
    searched_branch_count = 0
    compatible_leaf_count = 0
    fingerprint_duplicate_count = 0
    pair_conflict_assignment_count = 0
    unavailable_assignment_count = 0
    bounded_score_prune_count = 0
    rejection_reason_counts: dict[str, int] = {}
    rejection_samples: list[dict[str, Any]] = []
    _notify(progress, "decoration_combination_start", orbit_sets="streaming",
            raw_assignments=raw_assignment_count)
    top_operations, top_dedup_audit = _top_layer_dedup_operations(slab, operations)
    family_sensitive = effective_site_pool in {"physical_sites", "physical_snap_grid"}
    seed_maps = _seed_operation_maps(
        catalog, slab.lattice, top_operations, respect_site_family=family_sensitive,
        require_complete=True)
    if dedup_basis not in {"top_layer_plus_adsorbates", "wallpaper_decoration"}:
        raise ValueError("dedup_basis must be top_layer_plus_adsorbates or wallpaper_decoration.")
    # Both modes use a seed-action map here; wallpaper_decoration retains the
    # requested operation set, while the default uses only real top-layer maps.
    active_seed_maps = (seed_maps if dedup_basis == "top_layer_plus_adsorbates"
                        else _seed_operation_maps(
                            catalog, slab.lattice, operations, respect_site_family=family_sensitive,
                            require_complete=True))
    if not active_seed_maps:
        active_seed_maps = [{int(seed["seed_id"]): int(seed["seed_id"]) for seed in catalog}]
    selected: list[tuple[dict[str, Any], str, dict[str, Any]]] = []
    counts = {element: 0 for element in elements}
    worst_kept_min_distance = -math.inf
    ranked_score_heap: list[tuple[float, float, float, float, str, str]] = []

    def record_rejection(reason: str, sample: dict[str, Any] | None = None) -> None:
        rejection_reason_counts[reason] = rejection_reason_counts.get(reason, 0) + 1
        if sample is not None and len(rejection_samples) < 50:
            rejection_samples.append({"reason": reason, **sample})

    def selection_is_complete() -> bool:
        if not selected:
            return False
        if occupancy_selection == "independent_orbits":
            return len(selected) in independent_count_targets
        if occupancy_selection == "total_adsorbates":
            return sum(int(seed["orbit_multiplicity"]) for seed, _, _ in selected) in total_count_targets
        assert count_bounds is not None
        return all(lower <= counts[element] <= upper for element, (lower, upper) in count_bounds.items())

    def cannot_continue(start: int) -> bool:
        remaining = len(catalog) - start
        if occupancy_selection == "independent_orbits":
            return not any(len(selected) <= target <= len(selected) + remaining
                           for target in independent_count_targets)
        if occupancy_selection == "total_adsorbates":
            current = sum(int(seed["orbit_multiplicity"]) for seed, _, _ in selected)
            return not any(target >= current for target in feasible_requested_totals)
        assert count_bounds is not None
        if any(counts[element] > count_bounds[element][1] for element in elements):
            return True
        return sum(max(0, count_bounds[element][0] - counts[element]) for element in elements) > remaining

    def emit_candidate() -> None:
        nonlocal compatible_leaf_count, fingerprint_duplicate_count, worst_kept_min_distance
        orbit_set = [row[0] for row in selected]
        assignment = [row[1] for row in selected]
        chosen = [row[2] for row in selected]
        targets: list[dict[str, Any]] = []
        atom_elements: list[str] = []
        heights: list[float] = []
        for seed, element, representative in selected:
            heights.append(float(representative["cart_coord"][2]))
            for orbit_target in representative["orbit_targets"]:
                targets.append({**orbit_target, "orbit_seed_id": seed["seed_id"]})
                atom_elements.append(element)
        final_pair_audit = _pair_geometry_audit(
            slab, atom_elements, targets, pair_distance_rules)
        if not final_pair_audit["valid"]:
            violation = final_pair_audit["violations"][0]
            atom_indices = [int(value) - 1 for value in violation["atoms_1based"]]
            record_rejection(
                f"final_{violation['pair']}_distance_too_short",
                {"final_geometry_conflict": True, "pair_distance_violation": violation,
                 "orbit_ids": [targets[value].get("orbit_seed_id") for value in atom_indices]},
            )
            return
        topology = _topology_audit(atom_elements, final_pair_audit, resolved_chemistry_profile)
        if topology_policy == "strict" and not topology["valid"]:
            record_rejection("strict_adsorbate_topology_failed", {
                "topology_classification": topology["classification"],
                "isolated_atoms_1based": topology["isolated_atoms_1based"],
                "failed_constraints": [row for row in topology["constraints"] if not row["passed"]],
            })
            return
        compatible_leaf_count += 1
        occupied = [
            (int(seed["seed_id"]), str(element), float(variant["cart_coord"][2]),
             int(seed["orbit_multiplicity"]))
            for seed, element, variant in selected
        ]
        fingerprint = _bitset_occupancy_fingerprint(occupied, active_seed_maps)
        fingerprint_text = repr(fingerprint)
        if policy == "ranked_limit":
            if fingerprint in ranked_seen:
                fingerprint_duplicate_count += 1
                return
            ranked_seen.add(fingerprint)
        else:
            assert connection is not None
            cursor = connection.execute("INSERT OR IGNORE INTO seen_fingerprints VALUES (?)", (fingerprint_text,))
            if cursor.rowcount == 0:
                fingerprint_duplicate_count += 1
                return
        pair_values = [float(value.get("self_min_adsorbate_distance_A") or math.inf) for value in chosen]
        pair_values.extend(pair_min_distances[tuple(sorted((left["variant_id"], right["variant_id"])))]
                           for left, right in combinations(chosen, 2))
        finite_pairs = [value for value in pair_values if math.isfinite(value)]
        min_pair = min(finite_pairs, default=999.0)
        mean_pair = float(sum(finite_pairs) / len(finite_pairs)) if finite_pairs else 999.0
        closest = min((float(value.get("initial_minimum_substrate_distance_A") or 999.0) for value in chosen), default=999.0)
        rms_values = [float(value) for value in (item.get("support_bond_rms_A") for item in chosen) if value is not None]
        mean_rms = float(sum(rms_values) / len(rms_values)) if rms_values else 0.0
        topology_score = float(topology["score"]) if topology_policy != "off" else 0.0
        score_prefix = (float(min_pair), topology_score, float(-mean_rms), float(mean_pair), fingerprint_text)
        if (policy == "ranked_limit" and max_output_structures
                and len(ranked_score_heap) >= int(max_output_structures)
                and score_prefix <= ranked_score_heap[0][:5]):
            return
        final_counts_by_element = {
            element: sum(int(seed["orbit_multiplicity"])
                         for seed, assigned, _ in selected if assigned == element)
            for element in elements
        }
        entry = {"orbit_ids": [row["seed_id"] for row in orbit_set],
            "orbit_multiplicities": [row["orbit_multiplicity"] for row in orbit_set],
            "orbit_elements": assignment, "shared_orbit_heights_A": heights,
            "orbit_bond_scales": [float(value.get("bond_scale") or 1.0) for value in chosen],
            "adsorbate_count": len(atom_elements), "final_adsorbate_count": len(atom_elements),
            "matched_independent_orbit_count_K": len(selected),
            "matched_final_adsorbate_count_N": len(atom_elements),
            "independent_orbit_counts_by_element": dict(counts),
            "final_adsorbate_counts_by_element": final_counts_by_element,
            "orbit_site_fidelities": [str(value.get("site_fidelity")) for value in chosen],
            "orbit_support_details": [value.get("orbit_image_supports", []) for value in chosen],
            "orbit_support_bond_rms_A": [value.get("support_bond_rms_A") for value in chosen],
            "targets": targets, "atom_elements": atom_elements,
            "pair_distance_policy": distance_policy,
            "pair_distance_rules": pair_distance_rules,
            "chemistry_profile": ((resolved_chemistry_profile or {}).get("name")),
            "topology_policy": topology_policy,
            "min_adsorbate_adsorbate_distance_A": min_pair,
            "pair_minimum_distances_A": final_pair_audit["minimum_by_pair_A"],
            "pair_distance_audit": final_pair_audit,
            "bond_graph": topology["bond_graph"],
            "topology_classification": topology["classification"],
            "topology_connected": topology["connected"],
            "topology_constraints": topology["constraints"],
            "topology_valid": topology["valid"],
            "topology_score": topology_score,
            "self_pair_conflict": False,
            "inter_orbit_pair_conflict": False,
            "final_geometry_conflict": False,
            "mean_orbit_pair_distance_A": mean_pair,
            "mean_support_bond_rms_A": mean_rms,
            "min_adsorbate_slab_distance_A": closest}
        entry["decoration_fingerprint"] = fingerprint
        payload_text = json.dumps(_to_jsonable(entry), separators=(",", ":"))
        if policy == "exhaustive":
            assert connection is not None
            connection.execute(
                "INSERT INTO candidates VALUES (?, ?, ?, ?, ?, ?)",
                (fingerprint_text, min_pair, topology_score, -mean_rms, mean_pair, payload_text),
            )
        if compatible_leaf_count % 1000 == 0:
            if connection is not None:
                connection.commit()
        if policy == "ranked_limit" and max_output_structures:
            score = (*score_prefix, payload_text)
            if len(ranked_score_heap) < int(max_output_structures):
                heapq.heappush(ranked_score_heap, score)
            elif score > ranked_score_heap[0]:
                heapq.heapreplace(ranked_score_heap, score)
            if len(ranked_score_heap) >= int(max_output_structures):
                worst_kept_min_distance = float(ranked_score_heap[0][0])

    def visit(start: int) -> None:
        nonlocal searched_branch_count, pair_conflict_assignment_count, bounded_score_prune_count
        searched_branch_count += 1
        if searched_branch_count % 100000 == 0:
            _notify(progress, "decoration_combination_progress", branches=searched_branch_count,
                    accepted=compatible_leaf_count, duplicates=fingerprint_duplicate_count,
                    conflicts=pair_conflict_assignment_count,
                    elapsed_seconds=time.perf_counter() - combination_started)
        if cannot_continue(start):
            return
        complete = selection_is_complete()
        if complete:
            emit_candidate()
            if ((occupancy_selection == "independent_orbits" and
                 len(selected) == max(independent_count_targets, default=0)) or
                (occupancy_selection == "total_adsorbates" and
                 sum(int(seed["orbit_multiplicity"]) for seed, _, _ in selected)
                 == max(feasible_requested_totals, default=0)) or
                (occupancy_selection == "per_element_orbits" and occupancy_count_policy == "exact")):
                return
        if start >= len(catalog):
            return
        for index in range(start, len(catalog)):
            seed = catalog[index]
            for element in elements:
                if count_bounds is not None and counts[element] >= count_bounds[element][1]:
                    continue
                for variant in variant_cache.get((int(seed["seed_id"]), element), []):
                    conflict = next((pair_conflicts.get(tuple(sorted((variant["variant_id"], old[2]["variant_id"]))))
                                     for old in selected
                                     if tuple(sorted((variant["variant_id"], old[2]["variant_id"]))) in pair_conflicts), None)
                    if conflict:
                        pair_conflict_assignment_count += 1
                        record_rejection(str(conflict["reason"]), {
                            "seed_id": seed["seed_id"], "element": element,
                            "inter_orbit_pair_conflict": True,
                            "orbit_ids": conflict.get("orbit_ids"),
                            "variant_ids": conflict.get("variant_ids"),
                            "pair_distance_violation": conflict.get("pair_distance_violation"),
                        })
                        continue
                    if policy == "ranked_limit" and worst_kept_min_distance > -math.inf and selected:
                        new_min = min([float(variant.get("self_min_adsorbate_distance_A") or math.inf)] +
                                      [pair_min_distances[tuple(sorted((variant["variant_id"], old[2]["variant_id"])))]
                                       for old in selected])
                        current_min = min([float(old[2].get("self_min_adsorbate_distance_A") or math.inf)
                                           for old in selected] + [new_min])
                        if current_min < worst_kept_min_distance - 1.0e-9:
                            bounded_score_prune_count += 1
                            continue
                    selected.append((seed, element, variant)); counts[element] += 1
                    visit(index + 1)
                    counts[element] -= 1; selected.pop()

    if raw_assignment_count:
        visit(0)
    if connection is not None:
        connection.commit()
    unique_candidate_count = (int(connection.execute("SELECT COUNT(*) FROM seen_fingerprints").fetchone()[0])
                              if connection is not None else len(ranked_seen))
    output_candidate_count = (unique_candidate_count if policy == "exhaustive"
                              else min(unique_candidate_count, int(max_output_structures or 0)))
    if policy == "exhaustive":
        assert connection is not None
        preview_limit = min(output_candidate_count, 100)
        rows = connection.execute(
            "SELECT payload FROM candidates ORDER BY score_min DESC, score_topology DESC, score_rms DESC, score_mean DESC, fingerprint "
            f"LIMIT {int(preview_limit)}"
        ).fetchall()
        prepared = [json.loads(row[0]) for row in rows]
    else:
        prepared = [json.loads(row[5]) for row in sorted(ranked_score_heap, reverse=True)]
    for index, entry in enumerate(prepared, 1):
        entry["candidate_id"] = index
    if connection is not None:
        connection.close()
    duplicate_records: list[dict[str, Any]] = []
    dedup_elapsed_seconds = time.perf_counter() - combination_started
    combination_elapsed_seconds = dedup_elapsed_seconds
    considered_count = compatible_leaf_count
    selected_orbit_set_count = None
    _notify(progress, "decoration_combination_done", accepted=unique_candidate_count,
            rejected=sum(rejection_reason_counts.values()))
    _notify(progress, "decoration_fast_dedup_start", total=compatible_leaf_count)
    dedup_comparisons = 0
    _notify(progress, "decoration_fast_dedup_done", kept=output_candidate_count,
            duplicates=fingerprint_duplicate_count, elapsed_seconds=dedup_elapsed_seconds)
    # Root orbit failures explain why an assignment is unavailable; they are
    # audited separately and are not added again to the final-combination
    # rejection total.
    rejected = combination_rejections + rejection_samples
    estimate = output_candidate_count * max(1, len(slab)) * 180
    summary = {"task_type": "surface_symmetry.generate_adsorption", "source_poscar": str(slab_path),
        "output_dir": str(outdir), "analysis_basis": basis, "wallpaper_group": group,
        "requested_wallpaper_group": requested_group,
        "effective_wallpaper_group": group,
        "physical_group_policy": physical_group_policy if effective_site_pool in {"physical_sites", "physical_snap_grid"} else None,
        "physical_group_audit": physical_group_audit,
        "physical_site_types": selected_physical_types if effective_site_pool in {"physical_sites", "physical_snap_grid"} else None,
        "primitive_surface_matrix": ((primitive_surface_audit or {}).get("matrix2d").tolist()
                                     if hasattr((primitive_surface_audit or {}).get("matrix2d"), "tolist")
                                     else (primitive_surface_audit or {}).get("matrix2d")),
        "primitive_surface_cell_count": (primitive_surface_audit or {}).get("n_1x1"),
        "primitive_surface_source": (primitive_surface_audit or {}).get("source"),
        "physical_registry_audit": physical_registry_audit,
        "hollow_orbit_policy": hollow_orbit_policy if effective_site_pool in {"physical_sites", "physical_snap_grid"} else None,
        "selected_origin": list(np.mod(np.asarray(resolved_origin, dtype=float), 1.0)),
        "selected_basis_orientation": basis_orientation,
        "exact_requested_group_closure": bool(
            requested_group == group and all(bool(row.get("physical_site_orbit_exact", True)) for row in orbit_catalog)),
        "asu_representative": True,
        "input_cell_physical_site_count": len(physical_target_catalog or []),
        "asu_orbit_count": len(orbit_catalog),
        "asu_area_fraction": 1.0 / max(1, len(operations)),
        "lateral_spacing": spacing_audit,
        "lateral_spacing_semantics": "candidate_sampling_resolution_only",
        "pair_distance_policy": str(distance_policy).strip().lower(),
        "pair_distance_rules": pair_distance_rules,
        "chemistry_profile": resolved_chemistry_profile,
        "topology_policy": topology_policy,
        "lattice_aligned_grid": lattice_grid_audit,
        "grid_catalog": ({
            "grid_id": (lattice_grid_audit or {}).get("grid_id"),
            "path": (lattice_grid_audit or {}).get("grid_catalog_path"),
            "locked": (lattice_grid_audit or {}).get("locked"),
            "reused": (lattice_grid_audit or {}).get("reused"),
        } if effective_site_pool == "lattice_aligned_grid" else None),
        "physical_snap_audit": seeds.get("physical_snap_audit"),
        "symmetry_target": "added_atom_decoration",
        "substrate_atoms_replaced": False,
        "substrate_coordinates_changed": False,
        "site_pool": effective_site_pool,
        "include_special_grid_positions": bool(effective_special_positions) if effective_site_pool == "fixed_spacing_grid" else None,
        "substrate_symmetry_audit": "not_evaluated",
        "decoration_symmetry_confirmed": True, "full_combined_symmetry_confirmed": None,
        "full_combined_symmetry_reason":
            "input_cell_metric does not evaluate the substrate atomic motif, so the combined structure is not audited",
        "occupancy_selection": occupancy_selection,
        "occupancy_count_policy": occupancy_count_policy,
        "output_selection_policy": policy,
        "max_output_structures": max_output_structures,
        "independent_orbit_count": independent_orbit_count,
        "independent_orbit_counts": list(independent_count_spec.values) if independent_count_spec else None,
        "independent_orbit_counts_by_element": independent_orbit_counts_by_element,
        "independent_orbit_ranges_by_element": independent_orbit_ranges_by_element,
        "normalised_independent_orbit_bounds_by_element": count_bounds,
        "requested_compositions": requested_compositions,
        "orbit_pool_filter": orbit_pool_audit,
        "orbit_pool_visualization_png": str(orbit_pool_png),
        "orbit_pool_visualization_svg": str(orbit_pool_svg),
        "all_eligible_orbits_required": all_eligible_orbits_required,
        "mandatory_orbit_ids": [],
        "availability_adjusted_assignment_count": availability_adjusted_assignment_count,
        "available_independent_seed_counts_by_element": available_seed_counts,
        "target_adsorbate_count": target_adsorbate_count,
        "target_adsorbate_counts": list(total_count_spec.values) if total_count_spec else None,
        "feasible_total_adsorbate_counts": feasible_total_adsorbate_counts,
        "composition_allowed_counts": feasible_total_adsorbate_counts,
        "selected_orbit_set_count": selected_orbit_set_count,
        "raw_assignment_count": raw_assignment_count,
        "unavailable_element_assignment_count": unavailable_assignment_count,
        "unavailable_seed_element_count": unavailable_seed_element_count,
        "orbit_pair_conflict_assignment_count": pair_conflict_assignment_count,
        "adsorbate_elements": elements,
        "physical_site_policy": physical_site_policy,
        "grid_support_policy": grid_support_policy,
        "height_fit_evaluations": height_fit_evaluations,
        "catalog_elapsed_seconds": float(catalog_elapsed_seconds),
        "orbit_fit_elapsed_seconds": float(orbit_fit_elapsed_seconds),
        "combination_elapsed_seconds": float(combination_elapsed_seconds),
        "height_variant_attempt_count": (len(all_variants) + len(orbit_variant_rejections)
                                         + len(self_conflict_rejections)),
        "orbit_variant_cache_entries": len(variant_cache),
        "accepted_orbit_variant_count": len(all_variants),
        "pair_conflict_cache_entries": len(pair_conflicts),
        "orbit_variant_rejection_count": len(orbit_variant_rejections),
        "self_conflict_rejection_count": len(self_conflict_rejections),
        "combination_rejection_count": sum(rejection_reason_counts.values()),
        "combination_rejection_reason_counts": rejection_reason_counts,
        "topology_rejection_count": int(rejection_reason_counts.get("strict_adsorbate_topology_failed", 0)),
        "combination_rejection_samples": rejection_samples,
        "searched_branch_count": searched_branch_count,
        "bounded_score_prune_count": bounded_score_prune_count,
        "configuration_search_exhaustive": bounded_score_prune_count == 0,
        "unique_candidate_count_before_output_limit": unique_candidate_count,
        "peak_python_candidate_cache_count": len(prepared),
        "enumeration_index_sqlite": str(enumeration_db) if policy == "exhaustive" else None,
        "bitset_fingerprint": True,
        "ranked_in_memory_fingerprint_count": len(ranked_seen),
        "bond_length_tolerance": float(bond_length_tolerance),
        "bond_length_steps": int(bond_length_steps),
        "bond_length_scales": bond_scales,
        "considered_structures": considered_count,
        "duplicate_count": fingerprint_duplicate_count,
        "fingerprint_duplicate_count": fingerprint_duplicate_count,
        "fingerprint_duplicates": [],
        "duplicates": [],
        "dedup_matcher_comparisons": dedup_comparisons,
        "dedup_method": ("top_layer_plus_adsorbates_fingerprint"
                         if dedup_basis == "top_layer_plus_adsorbates" else "wallpaper_occupancy_fingerprint"),
        "dedup_basis": dedup_basis,
        **top_dedup_audit,
        "complete_seed_action_map_count": len(active_seed_maps),
        "dedup_elapsed_seconds": float(dedup_elapsed_seconds),
        "combination_policy": "all", "candidate_count": output_candidate_count,
        "rejected_count": sum(rejection_reason_counts.values()) + fingerprint_duplicate_count,
        "root_orbit_rejection_count": len(orbit_variant_rejections) + len(self_conflict_rejections),
        "estimated_disk_bytes": estimate, "preview_only": preview_only,
        "orbit_catalog": orbit_catalog,
        "orbit_catalog_all": full_orbit_catalog,
        "seed_feasibility_json": str(feasibility_json),
        "seed_feasibility_csv": str(feasibility_csv),
        "candidate_preview_truncated": output_candidate_count > len(prepared),
        "candidates": [{key: value for key, value in row.items() if key not in {"structure", "targets"}} for row in prepared],
        "orbit_variant_rejections": orbit_variant_rejections,
        "self_conflict_rejections": self_conflict_rejections,
        "combination_rejections": combination_rejections,
        "rejected": rejected}
    if write_count_report:
        count_report = _configuration_count_report(summary, elements, len(all_catalog_seed_ids))
        report_md, report_json = _write_configuration_count_report(outdir, count_report)
        summary["configuration_count_report"] = count_report
        summary["configuration_count_report_markdown"] = str(report_md)
        summary["configuration_count_report_json"] = str(report_json)
    if preview_only:
        if return_internal_candidates:
            summary["_internal_candidates"] = prepared
            summary["_internal_operations"] = operations
            summary["_internal_slab"] = slab
            return summary
        return _to_jsonable(summary)
    if policy == "exhaustive" and output_candidate_count > 100000 and write_confirmation is None and not allow_large_output:
        summary["large_output_authorization_required"] = True
        summary["written_count"] = 0
        return _to_jsonable(summary)
    if write_confirmation is not None and not write_confirmation(_to_jsonable(summary)):
        summary["write_cancelled"] = True
        summary["written_count"] = 0
        return _to_jsonable(summary)
    from pymatgen.io.vasp.inputs import Poscar
    source_poscar = Poscar.from_file(str(slab_path), check_for_potcar=False)
    source_sd = source_poscar.selective_dynamics
    outdir.mkdir(parents=True, exist_ok=True); written: list[dict[str, Any]] = []
    base_order = []
    for site in slab:
        if site.specie.symbol not in base_order: base_order.append(site.specie.symbol)
    def output_entries() -> Iterator[dict[str, Any]]:
        if policy != "exhaustive":
            yield from prepared
            return
        database = sqlite3.connect(str(enumeration_db))
        try:
            cursor = database.execute(
                "SELECT payload FROM candidates ORDER BY score_min DESC, score_topology DESC, "
                "score_rms DESC, score_mean DESC, fingerprint")
            for payload_row in cursor:
                yield json.loads(payload_row[0])
        finally:
            database.close()

    summary_json = outdir / "adsorption_generation_summary.json"
    summary_csv = outdir / "adsorption_generation_summary.csv"
    rejection_csv = outdir / "adsorption_generation_rejections.csv"
    csv_fields = [
        "candidate", "occupancy_selection", "requested_independent_orbits_K",
        "requested_independent_orbit_counts", "matched_independent_orbit_count_K",
        "requested_independent_orbits_by_element", "requested_independent_orbit_ranges_by_element",
        "requested_final_adsorbates_N", "requested_final_adsorbate_counts",
        "matched_final_adsorbate_count_N", "orbit_ids", "orbit_multiplicities", "orbit_elements",
        "final_adsorbate_count", "final_adsorbate_counts_by_element", "site_fidelities",
        "support_classes", "support_bond_rms_A", "min_adsorbate_adsorbate_distance_A",
        "pair_distance_policy", "pair_distance_rules", "pair_minimum_distances_A",
        "topology_policy", "topology_classification", "topology_connected",
        "topology_score", "topology_valid", "self_pair_conflict",
        "inter_orbit_pair_conflict", "final_geometry_conflict",
        "min_adsorbate_slab_distance_A", "workdir",
    ]
    written_count = 0
    with summary_csv.open("w", encoding="utf-8", newline="") as csv_handle:
        csv_writer = csv.DictWriter(csv_handle, fieldnames=csv_fields)
        csv_writer.writeheader()
        for index, row in enumerate(output_entries(), 1):
            row["candidate_id"] = index
            _notify(progress, "decoration_structure", current=index, total=output_candidate_count)
            selection_tag = (f"K{len(row['orbit_ids'])}" if occupancy_selection in {"independent_orbits", "per_element_orbits"}
                             else f"N{row['final_adsorbate_count']}")
            workdir = outdir / f"candidate_{index:06d}_{selection_tag}"
            final_pair_audit = _pair_geometry_audit(
                slab, row["atom_elements"], row["targets"], pair_distance_rules)
            if not final_pair_audit["valid"]:
                violation = final_pair_audit["violations"][0]
                raise RuntimeError(
                    "Validated decoration failed the final element-pair geometry check: "
                    f"{violation['pair']}={float(violation['distance_A']):.4f} A < "
                    f"{float(violation['hard_min_A']):.4f} A"
                )
            row["pair_distance_audit"] = final_pair_audit
            row["pair_minimum_distances_A"] = final_pair_audit["minimum_by_pair_A"]
            row["final_geometry_conflict"] = False
            structure, reason, _, _ = build_multi_atom_structure(
                slab, row["atom_elements"], row["targets"], min_ads_ads_dist,
            )
            if structure is None:
                raise RuntimeError(f"Validated decoration could not be rebuilt: {reason}")
            override = None
            if selective_dynamics_policy == "preserve_source" and source_sd is not None:
                override = [list(map(bool, flags)) for flags in source_sd] + [[True, True, True] for _ in row["atom_elements"]]
            if "selective_dynamics" in structure.site_properties:
                for site in structure:
                    site.properties.pop("selective_dynamics", None)
            info = {key: value for key, value in row.items() if key not in {"structure", "targets"}}
            info.update({"analysis_basis": basis, "wallpaper_group": group,
                         "requested_wallpaper_group": requested_group,
                         "site_pool": effective_site_pool,
                         "grid_id": (lattice_grid_audit or {}).get("grid_id"),
                         "grid_catalog_path": (lattice_grid_audit or {}).get("grid_catalog_path"),
                         "orbit_pool_filter": orbit_pool_audit,
                         "mandatory_orbit_ids": [],
                         "substrate_symmetry_audit": "not_evaluated",
                         "decoration_symmetry_confirmed": True,
                         "full_combined_symmetry_confirmed": None})
            record = prepare_adsorption_output_package(project, workdir, structure, base_order + elements,
                fixed_bottom_layers=fixed_bottom_layers, kspacing=kspacing, submit=False,
                prepare_potcar=prepare_potcar, prepare_lsf=False, info=info,
                selective_dynamics_override=override, selective_dynamics_policy=selective_dynamics_policy,
                preserve_atom_order=True, incar_extra={"ISYM": 2})
            written_count += 1
            if len(written) < 100:
                written.append(record)
            csv_writer.writerow({
                "candidate": index, "occupancy_selection": occupancy_selection,
                "requested_independent_orbits_K": independent_orbit_count,
                "requested_independent_orbit_counts": json.dumps(
                    list(independent_count_spec.values) if independent_count_spec else []),
                "matched_independent_orbit_count_K": row["matched_independent_orbit_count_K"],
                "requested_independent_orbits_by_element": json.dumps(independent_orbit_counts_by_element or {}, sort_keys=True),
                "requested_independent_orbit_ranges_by_element": json.dumps(independent_orbit_ranges_by_element or {}, sort_keys=True),
                "requested_final_adsorbates_N": target_adsorbate_count,
                "requested_final_adsorbate_counts": json.dumps(
                    list(total_count_spec.values) if total_count_spec else []),
                "matched_final_adsorbate_count_N": row["matched_final_adsorbate_count_N"],
                "orbit_ids": " ".join(map(str, row["orbit_ids"])),
                "orbit_multiplicities": " ".join(map(str, row["orbit_multiplicities"])),
                "orbit_elements": " ".join(row["orbit_elements"]),
                "final_adsorbate_count": row["final_adsorbate_count"],
                "final_adsorbate_counts_by_element": json.dumps(row["final_adsorbate_counts_by_element"], sort_keys=True),
                "site_fidelities": " ".join(row["orbit_site_fidelities"]),
                "support_classes": " | ".join(
                    ",".join(str(image.get("support_class", "")) for image in orbit)
                    for orbit in row["orbit_support_details"]),
                "support_bond_rms_A": " ".join(
                    "" if value is None else f"{float(value):.8f}" for value in row["orbit_support_bond_rms_A"]),
                "min_adsorbate_adsorbate_distance_A": row["min_adsorbate_adsorbate_distance_A"],
                "pair_distance_policy": row["pair_distance_policy"],
                "pair_distance_rules": json.dumps(row["pair_distance_rules"], sort_keys=True),
                "pair_minimum_distances_A": json.dumps(row["pair_minimum_distances_A"], sort_keys=True),
                "topology_policy": row["topology_policy"],
                "topology_classification": row["topology_classification"],
                "topology_connected": row["topology_connected"],
                "topology_score": row["topology_score"],
                "topology_valid": row["topology_valid"],
                "self_pair_conflict": row["self_pair_conflict"],
                "inter_orbit_pair_conflict": row["inter_orbit_pair_conflict"],
                "final_geometry_conflict": row["final_geometry_conflict"],
                "min_adsorbate_slab_distance_A": row["min_adsorbate_slab_distance_A"],
                "workdir": record["workdir"],
            })
    summary["written_count"] = written_count
    summary["written"] = written
    summary["written_preview_truncated"] = written_count > len(written)
    summary.update({"summary_json": str(summary_json), "summary_csv": str(summary_csv),
                    "rejection_csv": str(rejection_csv)})
    _write_json(summary_json, summary)
    _write_rows(rejection_csv,
        [{"rejection_layer": layer, **row}
         for layer, rows in (
             ("orbit_variant", orbit_variant_rejections),
             ("self_conflict", self_conflict_rejections),
             ("combination", combination_rejections),
             ("fingerprint_duplicate", duplicate_records),
         ) for row in rows])
    _record_task_or_warning(project, "surface_symmetry.generate_adsorption", f"{slab_path.name}:{group}", "created",
        input_path=slab_path, output_path=summary_json,
        parameters={"analysis_basis": basis, "group": group, "K": independent_orbit_count,
                    "occupancy_selection": occupancy_selection,
                    "target_adsorbate_count": target_adsorbate_count,
                    "elements": elements}, metrics={"written": written_count, "rejected": summary["rejected_count"]})
    return _to_jsonable(summary)


def extract_reference_fragments(
    reference_poscar: str | Path,
    *,
    atom_count: int | None = None,
    composition: dict[str, int] | None = None,
    bond_scale: float = 1.35,
    max_fragments: int = 100,
) -> list[dict[str, Any]]:
    """Cut deterministic connected rigid fragments from a periodic POSCAR.

    Connectivity is defined by an element-aware covalent-radius graph.  Minimum
    image vectors are accumulated while unwrapping, so fragments crossing a
    reference-cell boundary retain their real local geometry.
    """

    Structure = _require_structure()
    from .adsorption import _covalent_radius_A

    path = Path(reference_poscar).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Reference POSCAR not found: {path}")
    structure = Structure.from_file(str(path))
    wanted = {str(key): int(value) for key, value in (composition or {}).items() if int(value) > 0}
    size = int(atom_count or sum(wanted.values()))
    if size < 1:
        raise ValueError("Fragment atom_count must be positive.")
    source_cell_atom_count = len(structure)
    reference_supercell = [1, 1, 1]
    if size > len(structure):
        repeat = max(2, int(math.ceil((size / max(1, len(structure))) ** (1.0 / 3.0))))
        if repeat > 4:
            raise ValueError("Requested fragment requires a reference supercell larger than 4x4x4; provide a larger reference POSCAR.")
        reference_supercell = [repeat, repeat, repeat]
        structure.make_supercell(reference_supercell)
    if wanted and sum(wanted.values()) != size:
        raise ValueError("Fragment composition must sum to atom_count.")
    if bond_scale <= 0 or max_fragments < 1:
        raise ValueError("bond_scale and max_fragments must be positive.")
    adjacency: dict[int, list[tuple[int, np.ndarray]]] = {index: [] for index in range(len(structure))}
    for left, right in combinations(range(len(structure)), 2):
        distance, image = structure.lattice.get_distance_and_image(
            structure[left].frac_coords, structure[right].frac_coords)
        threshold = float(bond_scale) * (
            _covalent_radius_A(structure[left].specie.symbol)
            + _covalent_radius_A(structure[right].specie.symbol))
        if float(distance) <= threshold + 1.0e-8:
            shift = np.asarray(image, dtype=int)
            adjacency[left].append((right, shift))
            adjacency[right].append((left, -shift))
    subsets: set[tuple[int, ...]] = set()
    frontier = {frozenset((index,)) for index in range(len(structure))}
    for _ in range(1, size):
        grown: set[frozenset[int]] = set()
        for subset in frontier:
            neighbors = {other for index in subset for other, _ in adjacency[index] if other not in subset}
            for other in neighbors:
                candidate = frozenset((*subset, other))
                if wanted:
                    counts: dict[str, int] = {}
                    for index in candidate:
                        symbol = structure[index].specie.symbol
                        counts[symbol] = counts.get(symbol, 0) + 1
                    if any(counts.get(symbol, 0) > limit for symbol, limit in wanted.items()):
                        continue
                    if any(symbol not in wanted for symbol in counts):
                        continue
                grown.add(candidate)
        frontier = grown
        if len(frontier) > 100000:
            frontier = set(sorted(frontier, key=lambda row: tuple(sorted(row)))[:100000])
        if not frontier:
            break
    for subset in frontier:
        if len(subset) != size:
            continue
        counts: dict[str, int] = {}
        for index in subset:
            symbol = structure[index].specie.symbol
            counts[symbol] = counts.get(symbol, 0) + 1
        if wanted and counts != wanted:
            continue
        subsets.add(tuple(sorted(subset)))
    unique: dict[tuple[Any, ...], dict[str, Any]] = {}
    for indices in sorted(subsets):
        allowed = set(indices); root = indices[0]
        shifts: dict[int, np.ndarray] = {root: np.zeros(3, dtype=int)}
        queue = [root]
        while queue:
            left = queue.pop(0)
            for right, image in adjacency[left]:
                if right not in allowed or right in shifts:
                    continue
                shifts[right] = shifts[left] + image
                queue.append(right)
        if len(shifts) != size:
            continue
        elements = [structure[index].specie.symbol for index in indices]
        frac = np.asarray([structure[index].frac_coords + shifts[index] for index in indices], dtype=float)
        coords = np.asarray(structure.lattice.get_cartesian_coords(frac), dtype=float)
        pair_rows = []
        for left, right in combinations(range(size), 2):
            pair_rows.append((tuple(sorted((elements[left], elements[right]))),
                              round(float(np.linalg.norm(coords[left] - coords[right])), 6)))
        fingerprint = (tuple(sorted(elements)), tuple(sorted(pair_rows)))
        if fingerprint in unique:
            continue
        unique[fingerprint] = {
            "fragment_id": f"fragment_{len(unique) + 1:04d}",
            "reference_poscar": str(path),
            "reference_source_cell_atom_count": source_cell_atom_count,
            "reference_search_supercell": reference_supercell,
            "source_indices_1based": [index + 1 for index in indices],
            "elements": elements,
            "composition": counts,
            "cart_coords_A": coords.tolist(),
            "bond_scale": float(bond_scale),
            "distance_fingerprint": repr(fingerprint),
        }
        if len(unique) >= int(max_fragments):
            break
    if not unique:
        detail = f" with composition {wanted}" if wanted else ""
        raise ValueError(f"No connected {size}-atom fragment{detail} was found in {path}.")
    return list(unique.values())


def _oriented_fragment_variants(fragment: dict[str, Any], spec: ReferenceFragmentSpec) -> list[dict[str, Any]]:
    coords = np.asarray(fragment["cart_coords_A"], dtype=float)
    centred = coords - coords.mean(axis=0)
    policy = str(spec.orientation_policy).strip().lower()
    if policy == "auto_principal_plane" and len(coords) > 1:
        _, _, vh = np.linalg.svd(centred, full_matrices=True)
        basis = np.asarray(vh, dtype=float).T
        if np.linalg.det(basis) < 0:
            basis[:, 2] *= -1
        local = centred @ basis
    elif policy == "preserve_reference":
        local = centred
    else:
        if policy not in {"auto_principal_plane", "preserve_reference"}:
            raise ValueError("orientation_policy must be auto_principal_plane or preserve_reference.")
        local = centred
    anchor = int(spec.anchor_index) - 1 if spec.anchor_index is not None else int(
        min(range(len(local)), key=lambda index: (round(float(local[index, 2]), 8),
                                                   float(np.linalg.norm(local[index, :2])), index)))
    if anchor < 0 or anchor >= len(local):
        raise ValueError(f"Fragment anchor_index must be within 1..{len(local)}.")
    output = []
    flip_values = (False, True) if spec.allow_normal_flip else (False,)
    for flipped in flip_values:
        base = local.copy()
        if flipped:
            base[:, 2] *= -1
        base[:, :2] -= base[anchor, :2]
        base[:, 2] -= base[:, 2].min()
        for angle in spec.in_plane_angles_deg or (0.0,):
            radians = math.radians(float(angle)); c, s = math.cos(radians), math.sin(radians)
            rotation = np.asarray([[c, -s], [s, c]], dtype=float)
            oriented = base.copy(); oriented[:, :2] = base[:, :2] @ rotation.T
            output.append({**fragment, "local_coords_A": oriented.tolist(),
                           "anchor_index_1based": anchor + 1,
                           "orientation_policy": policy,
                           "in_plane_angle_deg": float(angle), "normal_flipped": flipped})
    return output


def _expand_rigid_decorator(
    slab: Any, seed: dict[str, Any], template: dict[str, Any], operations: Sequence[Any],
    anchor_z_A: float,
) -> tuple[list[str], list[dict[str, Any]], dict[str, Any]]:
    representative = np.asarray(seed["frac_coord"][:2], dtype=float)
    local = np.asarray(template["local_coords_A"], dtype=float)
    local_frac = np.asarray([slab.lattice.get_fractional_coords(row) for row in local], dtype=float)
    generated: list[tuple[str, np.ndarray]] = []
    for operation in operations:
        anchor_uv = np.mod(operation.M @ representative + operation.t, 1.0)
        for local_index, (symbol, offset) in enumerate(zip(template["elements"], local_frac)):
            uv = np.mod(anchor_uv + operation.M @ offset[:2], 1.0)
            cart = np.asarray(slab.lattice.get_cartesian_coords([uv[0], uv[1], 0.0]), dtype=float)
            cart[2] = float(anchor_z_A + local[local_index, 2])
            generated.append((str(symbol), cart))
    unique: list[tuple[str, np.ndarray]] = []
    duplicate_counts: list[int] = []
    from .adsorption import slab_pair_distance_cart
    for symbol, coord in generated:
        match = next((index for index, (old_symbol, old) in enumerate(unique)
                      if old_symbol == symbol and slab_pair_distance_cart(slab, coord, old) <= 1.0e-5), None)
        if match is None:
            unique.append((symbol, coord)); duplicate_counts.append(1)
        else:
            duplicate_counts[match] += 1
    expected_stabilizer = max(1, int(round(len(operations) / int(seed.get("orbit_multiplicity") or 1))))
    compatible = bool(duplicate_counts) and all(value == expected_stabilizer for value in duplicate_counts)
    maximum_residual = 0.0
    for operation in operations:
        for symbol, coord in unique:
            frac = np.asarray(slab.lattice.get_fractional_coords(coord), dtype=float)
            uv = np.mod(operation.M @ frac[:2] + operation.t, 1.0)
            transformed = np.asarray(slab.lattice.get_cartesian_coords([uv[0], uv[1], frac[2]]), dtype=float)
            residual = min((slab_pair_distance_cart(slab, transformed, other)
                            for other_symbol, other in unique if other_symbol == symbol), default=math.inf)
            maximum_residual = max(maximum_residual, float(residual))
    compatible = compatible and maximum_residual <= 1.0e-5
    audit = {"generated_operation_atom_count": len(generated), "unique_atom_count": len(unique),
             "expected_stabilizer_order": expected_stabilizer,
             "duplicate_multiplicities": duplicate_counts,
             "special_position_fragment_compatible": compatible,
             "wallpaper_mapping_residual_A": maximum_residual,
             "wallpaper_mapping_tolerance_A": 1.0e-5}
    targets = [{"operation": "surface_adsorption", "cart_coord": coord.tolist(),
                "frac_coord": slab.lattice.get_fractional_coords(coord).tolist(),
                "site_label": f"{template.get('fragment_id', 'atomic')}@{seed['seed_id']}"}
               for _, coord in unique]
    return [symbol for symbol, _ in unique], targets, audit


def generate_asu_grid_adsorption_structures(
    project: Project, source: str | Path = "POSCAR", *, wallpaper_group: str = "p1",
    symmetry_origin: tuple[float, float] | str | None = (0.0, 0.0),
    basis_orientation: str = "standard", decoration_mode: str = "atomic",
    adsorbate_elements: Sequence[str] | str = ("H",),
    fragment_specs: Sequence[ReferenceFragmentSpec | dict[str, Any]] | None = None,
    independent_orbit_counts: CountSpec | Sequence[int] | str | int | None = None,
    independent_decorator_counts_by_label: dict[str, CountSpec | Sequence[int] | str | int] | None = None,
    target_adsorbate_counts: CountSpec | Sequence[int] | str | int | None = None,
    final_adsorbate_counts_by_element: dict[str, CountSpec | Sequence[int] | str | int] | None = None,
    lateral_spacing_mode: str = "covalent_radius", lateral_spacing_A: float | None = None,
    spacing_reference_poscars: list[str | Path] | None = None,
    height_mode: str = "radius_scan", adsorption_height: float = 2.0,
    manual_bond_A: float | None = None, reference_poscars: list[str | Path] | None = None,
    min_ads_ads_dist: float = 1.2, min_ads_slab_dist: float = 1.0,
    distance_policy: str = "element_aware", pair_distance_overrides: dict[str, Any] | None = None,
    chemistry_profile: str | Path | dict[str, Any] | None = None, topology_policy: str = "guided",
    output_selection_policy: str = "ranked_limit", max_output_structures: int | None = 100,
    allow_large_output: bool = False, output_root: str | Path | None = None,
    preview_only: bool = False, prepare_potcar: bool = True, kspacing: float | None = None,
    progress: ProgressCallback | None = None,
) -> dict[str, Any]:
    """Enumerate substrate-independent ASU-grid atomic and rigid-fragment decorations."""

    mode = str(decoration_mode).strip().lower()
    if mode not in {"atomic", "reference_fragment", "mixed"}:
        raise ValueError("decoration_mode must be atomic, reference_fragment, or mixed.")
    output_selection_policy = str(output_selection_policy).strip().lower()
    if output_selection_policy not in {"ranked_limit", "exhaustive"}:
        raise ValueError("output_selection_policy must be ranked_limit or exhaustive.")
    atomic_elements = _normalise_element_input(adsorbate_elements)
    if independent_orbit_counts is None:
        independent_orbit_counts = (
            "all" if target_adsorbate_counts is not None or final_adsorbate_counts_by_element else 1)
    specs = [item if isinstance(item, ReferenceFragmentSpec) else ReferenceFragmentSpec(**item)
             for item in (fragment_specs or [])]
    if mode == "reference_fragment" and not specs:
        raise ValueError("reference_fragment mode requires at least one ReferenceFragmentSpec.")
    if mode == "atomic" and not final_adsorbate_counts_by_element and not independent_decorator_counts_by_label:
        result = generate_symmetry_adsorption_structures(
            project, source=source, parent_group=wallpaper_group, wallpaper_group=wallpaper_group,
            analysis_basis="input_cell_metric", symmetry_origin=symmetry_origin,
            basis_orientation=basis_orientation, site_pool="lattice_aligned_grid",
            adsorbate_elements=atomic_elements, independent_orbit_counts=independent_orbit_counts,
            occupancy_selection=("total_adsorbates" if target_adsorbate_counts is not None else "independent_orbits"),
            target_adsorbate_counts=target_adsorbate_counts,
            lateral_spacing_mode=lateral_spacing_mode, lateral_spacing_A=lateral_spacing_A,
            spacing_reference_poscars=spacing_reference_poscars, height_mode=height_mode,
            adsorption_height=adsorption_height, manual_bond_A=manual_bond_A,
            reference_poscars=reference_poscars, min_ads_ads_dist=min_ads_ads_dist,
            min_ads_slab_dist=min_ads_slab_dist, distance_policy=distance_policy,
            pair_distance_overrides=pair_distance_overrides, chemistry_profile=chemistry_profile,
            topology_policy=topology_policy, output_selection_policy=output_selection_policy,
            max_output_structures=max_output_structures, allow_large_output=allow_large_output,
            output_root=output_root, preview_only=preview_only, prepare_potcar=prepare_potcar,
            kspacing=kspacing, progress=progress)
        result.update({"entry_point": "generate_asu_grid_adsorption_structures",
                       "decoration_mode": "atomic",
                       "substrate_lateral_distribution_used_for_grid": False})
        if result.get("summary_json") and Path(str(result["summary_json"])).is_file():
            _write_json(Path(str(result["summary_json"])), result)
        return result

    templates: list[dict[str, Any]] = []
    if mode in {"atomic", "mixed"}:
        templates.extend({"fragment_id": f"atom_{element}", "elements": [element],
                          "composition": {element: 1}, "local_coords_A": [[0.0, 0.0, 0.0]],
                          "reference_poscar": None, "orientation_policy": "atomic",
                          "decorator_label": f"atom:{element}"}
                         for element in atomic_elements)
    for spec_index, spec in enumerate(specs, 1):
        decorator_label = spec.label or f"reference:{spec_index}"
        fragments = extract_reference_fragments(
            spec.reference_poscar, atom_count=spec.atom_count, composition=spec.composition,
            bond_scale=spec.bond_scale, max_fragments=spec.max_fragments)
        for fragment in fragments:
            for variant in _oriented_fragment_variants(fragment, spec):
                variant["fragment_id"] = f"{_sanitize_token(decorator_label)}_{variant['fragment_id']}"
                variant["decorator_label"] = decorator_label
                templates.append(variant)
    all_elements = sorted({symbol for template in templates for symbol in template["elements"]})
    if not templates:
        raise ValueError("No atomic or reference-fragment decorator template is available.")
    slab_path, slab = _load_slab(project, source)
    catalog = generate_symmetry_adsorption_structures(
        project, source=source, parent_group=wallpaper_group, wallpaper_group=wallpaper_group,
        analysis_basis="input_cell_metric", symmetry_origin=symmetry_origin,
        basis_orientation=basis_orientation, site_pool="lattice_aligned_grid",
        adsorbate_elements=all_elements, occupancy_selection="catalog_only",
        lateral_spacing_mode=lateral_spacing_mode, lateral_spacing_A=lateral_spacing_A,
        spacing_reference_poscars=spacing_reference_poscars, height_mode=height_mode,
        adsorption_height=adsorption_height, manual_bond_A=manual_bond_A,
        reference_poscars=reference_poscars, min_ads_ads_dist=min_ads_ads_dist,
        min_ads_slab_dist=min_ads_slab_dist, distance_policy=distance_policy,
        pair_distance_overrides=pair_distance_overrides, chemistry_profile=chemistry_profile,
        topology_policy=topology_policy, output_root=output_root, preview_only=True,
        prepare_potcar=False, write_count_report=False, progress=progress)
    seeds = list(catalog.get("orbit_catalog") or [])
    if not seeds:
        raise ValueError("The symmetry-compatible ASU free grid contains no available orbit.")
    from ..symmetry2d import input_cell_operations
    operations = input_cell_operations(wallpaper_group, slab.lattice, symmetry_origin, basis_orientation)
    k_spec = CountSpec.parse(independent_orbit_counts, maximum=len(seeds))
    maximum_atoms = sum(int(seed.get("orbit_multiplicity") or 1) for seed in seeds) * max(
        len(template["elements"]) for template in templates)
    n_spec = CountSpec.parse(target_adsorbate_counts, maximum=maximum_atoms) if target_adsorbate_counts is not None else None
    element_specs = {element: CountSpec.parse(value, maximum=maximum_atoms, minimum=0)
                     for element, value in (final_adsorbate_counts_by_element or {}).items()}
    decorator_specs = {label: CountSpec.parse(value, maximum=len(seeds), minimum=0)
                       for label, value in (independent_decorator_counts_by_label or {}).items()}
    known_decorator_labels = {str(template.get("decorator_label")) for template in templates}
    unknown_decorators = set(decorator_specs) - known_decorator_labels
    if unknown_decorators:
        raise ValueError(f"Unknown decorator labels: {sorted(unknown_decorators)}; available: {sorted(known_decorator_labels)}")
    rules, profile = _resolve_pair_distance_rules(
        all_elements, distance_policy=distance_policy, global_minimum_A=min_ads_ads_dist,
        pair_distance_overrides=pair_distance_overrides, chemistry_profile=chemistry_profile,
        pair_reference_poscars=reference_poscars)
    theoretical = sum(math.comb(len(seeds), k) * len(templates) ** k for k in k_spec.values)
    if output_selection_policy == "exhaustive" and theoretical > 100000 and not allow_large_output:
        raise ValueError(f"Exhaustive free-grid decorator search has {theoretical:,} assignments; pass allow_large_output=True after review.")
    if max_output_structures is None or int(max_output_structures) < 1:
        raise ValueError("max_output_structures must be positive.")
    candidates: list[dict[str, Any]] = []; seen: set[tuple[Any, ...]] = set(); rejection_counts: dict[str, int] = {}
    from .adsorption import (_covalent_radius_A, build_multi_atom_structure,
                             prepare_adsorption_output_package, slab_pair_distance_cart)
    def reject(reason: str) -> None:
        rejection_counts[reason] = rejection_counts.get(reason, 0) + 1
    for k in k_spec.values:
        for chosen_seeds in combinations(seeds, k):
            for chosen_templates in product(templates, repeat=k):
                decorator_composition = {
                    label: sum(str(template.get("decorator_label")) == label for template in chosen_templates)
                    for label in decorator_specs}
                if any(decorator_composition[label] not in set(spec.values)
                       for label, spec in decorator_specs.items()):
                    reject("asu_decorator_count_not_requested"); continue
                elements: list[str] = []; targets: list[dict[str, Any]] = []; audits = []
                for seed, template in zip(chosen_seeds, chosen_templates):
                    anchor_symbol = str(template["elements"][0])
                    availability = (seed.get("element_availability") or {}).get(anchor_symbol) or {}
                    anchor_z = availability.get("recommended_height_A")
                    if anchor_z is None:
                        reject("anchor_height_unavailable"); break
                    expanded_elements, expanded_targets, audit = _expand_rigid_decorator(
                        slab, seed, template, operations, float(anchor_z))
                    audit.update({"seed_id": int(seed["seed_id"]),
                                  "decorator_id": str(template["fragment_id"]),
                                  "decorator_label": str(template.get("decorator_label")),
                                  "representative_anchor_frac_2d": list(seed["frac_coord"][:2]),
                                  "anchor_z_A": float(anchor_z),
                                  "in_plane_angle_deg": float(template.get("in_plane_angle_deg", 0.0)),
                                  "normal_flipped": bool(template.get("normal_flipped", False))})
                    if not audit["special_position_fragment_compatible"]:
                        reject("special_position_fragment_incompatible"); break
                    elements.extend(expanded_elements); targets.extend(expanded_targets); audits.append(audit)
                else:
                    composition = {element: elements.count(element) for element in sorted(set(elements))}
                    if n_spec is not None and len(elements) not in set(n_spec.values):
                        reject("final_total_count_not_requested"); continue
                    if any(composition.get(element, 0) not in set(spec.values) for element, spec in element_specs.items()):
                        reject("final_element_count_not_requested"); continue
                    pair_audit = _pair_geometry_audit(slab, elements, targets, rules)
                    if not pair_audit["valid"]:
                        reject("adsorbate_pair_distance_conflict"); continue
                    clearance = min((slab_pair_distance_cart(slab, target["cart_coord"], site.coords)
                                     for target, symbol in zip(targets, elements) for site in slab), default=math.inf)
                    hard_collision = any(
                        slab_pair_distance_cart(slab, target["cart_coord"], site.coords)
                        < max(float(min_ads_slab_dist), 0.80 * (_covalent_radius_A(symbol) + _covalent_radius_A(site.specie.symbol)))
                        for target, symbol in zip(targets, elements) for site in slab)
                    if hard_collision:
                        reject("adsorbate_substrate_collision"); continue
                    topology = _topology_audit(elements, pair_audit, profile)
                    mixed_connectivity_required = mode == "mixed" and len(set(elements)) > 1
                    if mixed_connectivity_required and not topology["connected"]:
                        reject("mixed_adsorbate_network_disconnected"); continue
                    if topology_policy == "strict" and not topology["valid"]:
                        reject("strict_adsorbate_topology_failed"); continue
                    fingerprint = _canonical_decoration_fingerprint(slab.lattice, targets, elements, operations)
                    if fingerprint in seen:
                        reject("symmetry_duplicate"); continue
                    seen.add(fingerprint)
                    candidates.append({"elements": elements, "targets": targets,
                        "orbit_ids": [int(seed["seed_id"]) for seed in chosen_seeds],
                        "decorator_ids": [str(template["fragment_id"]) for template in chosen_templates],
                        "final_adsorbate_count": len(elements), "final_adsorbate_counts_by_element": composition,
                        "fragment_expansion_audits": audits, "pair_distance_audit": pair_audit,
                        "topology_audit": topology, "min_adsorbate_slab_distance_A": clearance,
                        "mixed_adsorbate_connectivity_required": mixed_connectivity_required,
                        "min_adsorbate_adsorbate_distance_A": pair_audit["minimum_distance_A"],
                        "decoration_fingerprint": fingerprint})
    candidates.sort(key=lambda row: (-float(row["min_adsorbate_adsorbate_distance_A"] or math.inf),
                                     tuple(row["orbit_ids"]), tuple(row["decorator_ids"]),
                                     repr(row["decoration_fingerprint"])))
    unique_count = len(candidates)
    if output_selection_policy == "ranked_limit":
        candidates = candidates[:int(max_output_structures)]
    outdir = (_mode_outdir(project, slab_path, output_root, "input_cell_metric") /
              f"group_{wallpaper_group}" / "free_grid_reference_fragments")
    summary = {"task_type": "surface_symmetry.generate_asu_grid_adsorption",
        "source_poscar": str(slab_path), "output_dir": str(outdir), "analysis_basis": "input_cell_metric",
        "site_pool": "lattice_aligned_grid", "decoration_mode": mode,
        "wallpaper_group": wallpaper_group, "independent_orbit_counts": list(k_spec.values),
        "target_adsorbate_counts": list(n_spec.values) if n_spec else None,
        "final_adsorbate_count_specs_by_element": {key: list(value.values) for key, value in element_specs.items()},
        "independent_decorator_count_specs_by_label": {key: list(value.values) for key, value in decorator_specs.items()},
        "substrate_lateral_distribution_used_for_grid": False,
        "substrate_coordinates_changed": False, "substrate_atoms_replaced": False,
        "template_count": len(templates), "templates": templates,
        "raw_assignment_count": theoretical, "unique_candidate_count_before_output_limit": unique_count,
        "candidate_count": len(candidates), "rejection_reason_counts": rejection_counts,
        "output_selection_policy": output_selection_policy,
        "candidates": [{key: value for key, value in row.items() if key != "targets"} for row in candidates],
        "preview_only": preview_only, "written_count": 0}
    if preview_only:
        return _to_jsonable(summary)
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for index, row in enumerate(candidates, 1):
        structure, reason, _, _ = build_multi_atom_structure(slab, row["elements"], row["targets"], min_ads_ads_dist)
        if structure is None:
            raise RuntimeError(f"Validated rigid-fragment decoration could not be rebuilt: {reason}")
        workdir = outdir / f"candidate_{index:06d}_N{len(row['elements'])}"
        info = {key: value for key, value in row.items() if key != "targets"}
        info.update({"decoration_mode": mode, "wallpaper_group": wallpaper_group,
                     "substrate_coordinates_changed": False, "substrate_atoms_replaced": False})
        record = prepare_adsorption_output_package(
            project, workdir, structure, list(dict.fromkeys([site.specie.symbol for site in slab] + all_elements)),
            kspacing=kspacing, submit=False, prepare_potcar=prepare_potcar, prepare_lsf=False,
            info=info, preserve_atom_order=True, incar_extra={"ISYM": 2})
        written.append(record)
    summary["written_count"] = len(written); summary["written"] = written
    summary_json = outdir / "asu_grid_adsorption_summary.json"
    summary_csv = outdir / "asu_grid_adsorption_summary.csv"
    summary["summary_json"] = str(summary_json); summary["summary_csv"] = str(summary_csv)
    _write_json(summary_json, summary)
    _write_rows(summary_csv, [{
        "candidate": index,
        "orbit_ids": " ".join(map(str, row["orbit_ids"])),
        "decorator_ids": " ".join(row["decorator_ids"]),
        "final_adsorbate_count": row["final_adsorbate_count"],
        "final_adsorbate_counts_by_element": json.dumps(row["final_adsorbate_counts_by_element"], sort_keys=True),
        "min_adsorbate_adsorbate_distance_A": row["min_adsorbate_adsorbate_distance_A"],
        "min_adsorbate_slab_distance_A": row["min_adsorbate_slab_distance_A"],
        "wallpaper_mapping_residual_A": max(
            (float(audit["wallpaper_mapping_residual_A"]) for audit in row["fragment_expansion_audits"]),
            default=0.0),
        "workdir": written[index - 1]["workdir"] if index <= len(written) else "",
    } for index, row in enumerate(candidates, 1)])
    _record_task_or_warning(project, "surface_symmetry.generate_asu_grid_adsorption",
                            f"{slab_path.name}:{wallpaper_group}", "created",
                            input_path=slab_path, output_path=summary_json,
                            parameters={"mode": mode, "group": wallpaper_group},
                            metrics={"written": len(written), "rejected": sum(rejection_counts.values())})
    return _to_jsonable(summary)


def summarize_symmetry_outputs(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    base = resolve_project_path(project, root, default=project.path("analysis", "surface_symmetry")) if root else project.path("analysis", "surface_symmetry")
    categories = {"analysis": "wallpaper_analysis.json", "asu": "asymmetric_unit.json",
                  "subgroups": "subgroup_bundle.json", "seeds": "seed_catalog.json",
                  "structures": "adsorption_generation_summary.json",
                  "free_grid_fragment_structures": "asu_grid_adsorption_summary.json"}
    counts = {key: len(list(base.rglob(filename))) if base.exists() else 0 for key, filename in categories.items()}
    pngs = sorted(str(path) for path in base.rglob("*.png")) if base.exists() else []
    svgs = sorted(str(path) for path in base.rglob("*.svg")) if base.exists() else []
    payload = {"task_type": "surface_symmetry.summarize", "root": str(base), **counts,
               "poscars": len(list(base.rglob("POSCAR"))) if base.exists() else 0,
               "pngs": len(pngs), "svgs": len(svgs), "visualizations": pngs + svgs}
    out = project.path("analysis", "surface_symmetry_summary.json"); _write_json(out, payload)
    _write_rows(project.path("analysis", "surface_symmetry_summary.csv"), [payload])
    _record_task_or_warning(project, "surface_symmetry.summarize", "surface_symmetry", "created",
                            output_path=out, parameters={"root": str(base)}, metrics=counts)
    return _to_jsonable(payload)


def list_surface_symmetry_records(project: Project, limit: int = 50) -> dict[str, Any]:
    db = project.db()
    try:
        rows = [row for row in db.list_tasks(limit=max(limit * 5, 100))
                if str(row.get("task_type", "")).startswith("surface_symmetry.")][:limit]
    finally:
        db.close()
    return {"task_type": "surface_symmetry.records", "count": len(rows), "records": rows}


def _legacy_generate_symmetry_adsorption_structures_v128(
    project: Project,
    source: str | Path = "POSCAR",
    parent_group: str = "p1",
    wallpaper_group: str | None = None,
    slab_name: str | None = None,
    seed_mode: str = "wyckoff_special_only",
    domain_kind: str = "search_domain",
    adsorbate_elements: str = "H",
    site_spacing: float = 2.0,
    adsorption_height: float = 2.0,
    wyckoff_line_spacing: float | None = None,
    enumeration_mode: str = "single_test",
    exact_total_occupied: int | None = None,
    max_output_structures: int = 100,
    min_ads_ads_dist: float = 1.2,
    min_ads_slab_dist: float = 1.0,
    output_root: str | Path | None = None,
) -> dict[str, Any]:
    project.ensure_layout()
    group = wallpaper_group or parent_group
    slab_path, slab, bundle, outdir = _get_bundle(project, source, parent_group, slab_name, output_root)
    A = _legacy_ads()
    config = _make_ads_config(
        A,
        group,
        seed_mode,
        domain_kind,
        adsorbate_elements=adsorbate_elements,
        site_spacing=site_spacing,
        adsorption_height=adsorption_height,
        wyckoff_line_spacing=wyckoff_line_spacing,
        enumeration_mode=enumeration_mode,
        exact_total_occupied=exact_total_occupied,
        max_output_structures=max_output_structures,
        min_ads_ads_dist=min_ads_ads_dist,
        min_ads_slab_dist=min_ads_slab_dist,
    )
    group_record, seeds, orbits = _seed_orbits(slab, bundle, config)
    patterns, enum_stats = A.enumerate_adsorption_patterns_v2(slab, orbits, config)
    ads_dir = outdir / "adsorption_generation" / f"group_{group}"
    ads_dir.mkdir(parents=True, exist_ok=True)
    pattern_records: list[dict[str, Any]] = []
    kept = 0
    try:
        from pymatgen.io.cif import CifWriter
        from pymatgen.io.xyz import XYZ
    except ModuleNotFoundError:
        CifWriter = XYZ = None
    for pat in patterns:
        ads_slab = A.build_adsorbed_slab_from_pattern_v2(slab, pat)
        ok, info = A.final_validate_pattern_with_pbc(slab, ads_slab, pat, config)
        orbit_species_text = "; ".join(f"orbit{oid}={sp}" for oid, sp in sorted(pat.orbit_species.items()))
        rec = {
            "pattern_id": pat.pattern_id,
            "kept": ok,
            "n_occupied_orbits": pat.n_occupied_orbits,
            "n_adsorbates_total": pat.n_adsorbates_total,
            "orbit_species": orbit_species_text,
            "reason": info.get("reason", ""),
            "min_ads_ads": info.get("min_ads_ads", ""),
            "min_ads_slab": info.get("min_ads_slab", ""),
            "pattern": asdict(pat),
            "filter": info,
        }
        if ok:
            kept += 1
            pdir = ads_dir / f"pattern_{pat.pattern_id:06d}"
            A.write_structure_files_with_species_summary(pdir, ads_slab, selective_dynamics=None)
            if CifWriter is not None:
                CifWriter(ads_slab).write_file(str(pdir / "adsorption.cif"))
            if XYZ is not None:
                try:
                    XYZ(ads_slab).write_file(str(pdir / "adsorption.xyz"))
                except Exception:
                    pass
            _write_json(pdir / "case_info.json", {"wallpaper_group": group, "parent_group": parent_group, "pattern": rec, "source_poscar": str(slab_path)})
        pattern_records.append(rec)
    A.export_adsorption_generation_v2(slab=slab, group_record=group_record, config=config, seed_points=seeds, site_orbits=orbits, enumeration_stats=enum_stats, pattern_records=pattern_records, outdir=ads_dir)
    payload = {
        "task_type": "surface_symmetry.generate_adsorption",
        "source_poscar": str(slab_path),
        "output_dir": str(ads_dir),
        "parent_group": parent_group,
        "wallpaper_group": group,
        "seed_mode": seed_mode,
        "n_seed_points": len(seeds),
        "n_site_orbits": len(orbits),
        "patterns": len(patterns),
        "kept": kept,
        "summary_json": str(ads_dir / "adsorption_generation_summary.json"),
    }
    warning = _record_task_or_warning(project, "surface_symmetry.generate_adsorption", f"{slab_path.name}:{group}", "created", input_path=slab_path, output_path=ads_dir / "adsorption_generation_summary.json", parameters=payload, metrics={"patterns": len(patterns), "kept": kept})
    if warning:
        payload["task_record_warning"] = warning
    return _to_jsonable(payload)


def _legacy_summarize_symmetry_outputs_v128(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    base = resolve_project_path(project, root, default=project.path("analysis", "surface_symmetry")) if root else project.path("analysis", "surface_symmetry")
    json_files = sorted(str(path) for path in base.glob("**/*.json")) if base.is_dir() else []
    poscars = sorted(str(path) for path in base.glob("**/POSCAR")) if base.is_dir() else []
    pngs = sorted(str(path) for path in base.glob("**/*.png")) if base.is_dir() else []
    payload = {"task_type": "surface_symmetry.summarize", "root": str(base), "json_files": len(json_files), "poscars": len(poscars), "pngs": len(pngs), "sample_json": json_files[:20], "sample_poscars": poscars[:20], "sample_pngs": pngs[:20]}
    write_workflow_json(project.path("analysis", "surface_symmetry_summary.json"), payload)
    return payload


# Native v0.1.26 implementations.  These are named aliases in v0.1.29 so the
# public wrappers above can select atomic-primitive or input-cell behaviour.
# for compatibility with disabled legacy menu entries; these definitions are
# the public 06 -> 01/02/04 entry points.
def _native_plot(path: Path, slab: Any, polygon: list[list[float]] | None = None,
                 points: list[dict[str, Any]] | None = None, title: str = "") -> None:
    try:
        import matplotlib.pyplot as plt
    except ModuleNotFoundError:
        return
    fig, axis = plt.subplots(figsize=(7, 7))
    cell = np.asarray([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]], float)
    cart_cell = cell @ np.asarray(slab.lattice.matrix[:2, :2], float)
    axis.plot(cart_cell[:, 0], cart_cell[:, 1], color="black", linewidth=1.3, label="surface cell")
    if polygon:
        closed = np.asarray(polygon + [polygon[0]], float)
        cart = closed @ np.asarray(slab.lattice.matrix[:2, :2], float)
        axis.fill(cart[:, 0], cart[:, 1], color="#4c78a8", alpha=.18, label="ASU")
        axis.plot(cart[:, 0], cart[:, 1], color="#2b5c8a")
    selected = points or []
    if selected:
        xy = np.asarray([row["frac_coord"][:2] for row in selected]) @ np.asarray(slab.lattice.matrix[:2, :2], float)
        axis.scatter(xy[:, 0], xy[:, 1], color="#e45756", s=32, zorder=3, label="representatives")
        for row, pos in zip(selected, xy):
            axis.annotate(str(row.get("seed_id") or row.get("index_1based") or ""), pos, fontsize=7)
    axis.set_aspect("equal", adjustable="box")
    axis.set_xlabel("x (A)"); axis.set_ylabel("y (A)"); axis.set_title(title)
    if polygon or selected:
        axis.legend(loc="best")
    fig.tight_layout(); path.parent.mkdir(parents=True, exist_ok=True); fig.savefig(path, dpi=180); plt.close(fig)


def _atomic_analyze_surface_wallpaper(
    project: Project, source: str | Path = "POSCAR", slab_name: str | None = None,
    source_mode: str = "slab", bulk_miller: str = "111", bulk_layers: str = "6",
    bulk_terminations: str = "all", symprec: float = .01,
    supercell_mode: str = "none", diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None, named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None, output_root: str | Path | None = None,
    atom_scope: str = "top", top_layers: int = 1, elements: list[str] | str | None = None,
    xy_tolerance_A: float = .05, z_tolerance_A: float = .05,
    layer_tolerance_A: float = .20, source_metadata: dict[str, Any] | None = None,
    progress: ProgressCallback | None = None,
) -> dict[str, Any]:
    from ..symmetry2d import analyze_structure
    project.ensure_layout()
    _notify(progress, "load_start", source=str(source), source_mode=source_mode)
    if source_mode.lower().replace("-", "_") in {"bulk", "bulk_mode"}:
        _notify(progress, "slab_generation_start", source=str(source))
        source = _prepare_bulk_slab(project, source, miller=bulk_miller, layers=bulk_layers,
                                    terminations=bulk_terminations, symprec=symprec, output_root=output_root)
        slab_name = None
        _notify(progress, "slab_generation_done", source=str(source))
    slab_path, slab = _load_slab(project, source, slab_name)
    slab_path, slab, supercell_payload = _prepare_optional_surface_supercell(
        project, slab_path, slab, supercell_mode, diagonal, matrix2d, named_choice,
        supercell_info, output_root,
    )
    selected_elements = parse_elements(elements) if isinstance(elements, str) and elements.strip() else list(elements or [])
    _notify(progress, "load_done", source=str(slab_path), atoms=len(slab))
    analysis = analyze_structure(slab, scope=atom_scope, top_layers=top_layers,
                                 elements=selected_elements, xy_tolerance_A=xy_tolerance_A,
                                 z_tolerance_A=z_tolerance_A, layer_tolerance_A=layer_tolerance_A,
                                 progress=progress)
    _notify(progress, "write_start")
    outdir = _default_outdir(project, slab_path, output_root)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for row in analysis["candidate_results"]:
        rows.append({"group": row["group"], "metric_compatible": True, "atomic_confirmed": row["confirmed"],
                     "operation_count": row["operation_count"], "orientation": row["orientation_name"],
                     "origin_u": row["origin_frac"][0], "origin_v": row["origin_frac"][1],
                     "max_residual_A": row["max_residual_A"], "rms_residual_A": row["rms_residual_A"],
                     "unmatched_indices_1based": " ".join(map(str, row["unmatched_indices_1based"])),
                     "reason": row.get("reason", "")})
    _write_rows(outdir / "wallpaper_candidates.csv", rows)
    selected_points = [{"index_1based": index + 1, "frac_coord": np.asarray(slab[index].frac_coords).tolist()}
                       for index in analysis["selection"]["indices"]]
    _native_plot(outdir / "wallpaper_analysis.png", slab, points=selected_points,
                 title=f"Wallpaper candidates: {analysis['recommended_group']}")
    payload = {"task_type": "surface_symmetry.analyze", "source_poscar": str(slab_path),
               "output_dir": str(outdir), "source_mode": source_mode, "supercell": supercell_payload,
               "slab_source": source_metadata or {"slab_source_type": source_mode},
               **analysis, "surface_info": analysis["lattice"],
               "wallpaper_candidates": analysis["confirmed_groups"],
               "recommended_parent_group": analysis["recommended_group"],
               "candidates_csv": str(outdir / "wallpaper_candidates.csv"),
               "visualization_png": str(outdir / "wallpaper_analysis.png")}
    _write_json(outdir / "wallpaper_analysis.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.analyze", slab_path.name, "created",
                                      input_path=slab_path, output_path=outdir / "wallpaper_analysis.json",
                                      parameters={"atom_scope": atom_scope, "top_layers": top_layers,
                                                  "elements": selected_elements, "xy_tolerance_A": xy_tolerance_A,
                                                  "z_tolerance_A": z_tolerance_A})
    if warning: payload["task_record_warning"] = warning
    _notify(progress, "write_done", output_dir=str(outdir))
    return _to_jsonable(payload)


def _atomic_analysis_for_group(project: Project, slab_path: Path, group: str | None,
                        output_root: str | Path | None, allow_override: bool,
                        atom_scope: str, top_layers: int, elements: list[str] | str | None,
                        xy_tolerance_A: float, z_tolerance_A: float,
                        layer_tolerance_A: float = .20, progress: ProgressCallback | None = None,
                        analysis_payload: dict[str, Any] | None = None,
                        ) -> tuple[Any, dict[str, Any], dict[str, Any], str]:
    from ..symmetry2d import canonical_group
    _, slab = _load_slab(project, slab_path)
    analysis_path = _default_outdir(project, slab_path, output_root) / "wallpaper_analysis.json"
    requested_elements = (
        parse_elements(elements) if isinstance(elements, str) and elements.strip()
        else list(elements or [])
    )

    def matches(candidate: dict[str, Any]) -> bool:
        try:
            return (
                Path(str(candidate.get("source_poscar", ""))).resolve() == slab_path.resolve()
                and candidate.get("selection", {}).get("scope") == atom_scope
                and int(candidate.get("selection", {}).get("top_layers", 1)) == int(top_layers)
                and sorted(candidate.get("selection", {}).get("elements") or []) == sorted(requested_elements)
                and abs(float(candidate.get("xy_tolerance_A", -1)) - xy_tolerance_A) < 1e-12
                and abs(float(candidate.get("z_tolerance_A", -1)) - z_tolerance_A) < 1e-12
                and abs(float(candidate.get("layer_tolerance_A", -1)) - layer_tolerance_A) < 1e-12
            )
        except (OSError, ValueError, TypeError):
            return False

    analysis: dict[str, Any] | None = analysis_payload if analysis_payload and matches(analysis_payload) else None
    if analysis is not None:
        _notify(progress, "analysis_reused", source=str(slab_path))
    if analysis is None and analysis_path.is_file():
        try:
            candidate = json.loads(analysis_path.read_text(encoding="utf-8"))
            if matches(candidate):
                analysis = candidate
                _notify(progress, "analysis_reused", source=str(slab_path))
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            analysis = None
    if analysis is None:
        analysis = analyze_surface_wallpaper(project, slab_path, output_root=output_root, atom_scope=atom_scope,
                                             top_layers=top_layers, elements=elements,
                                             xy_tolerance_A=xy_tolerance_A, z_tolerance_A=z_tolerance_A,
                                             layer_tolerance_A=layer_tolerance_A, progress=progress)
    selected = canonical_group(group or analysis["recommended_parent_group"])
    result = next((row for row in analysis["candidate_results"] if row["group"] == selected), None)
    if result is None:
        raise ValueError(f"Wallpaper group {selected} is incompatible with the slab lattice.")
    if not result["confirmed"] and not allow_override:
        raise ValueError(f"Wallpaper group {selected} failed atomic motif validation; use allow_override=True only after review.")
    return slab, analysis, result, selected


def _atomic_build_asymmetric_unit_bundle(
    project: Project, source: str | Path = "POSCAR", parent_group: str | None = None,
    slab_name: str | None = None, include_subgroups: bool = False,
    output_root: str | Path | None = None, allow_override: bool = False,
    atom_scope: str = "top", top_layers: int = 1, elements: list[str] | str | None = None,
    xy_tolerance_A: float = .05, z_tolerance_A: float = .05, layer_tolerance_A: float = .20,
    progress: ProgressCallback | None = None, analysis_payload: dict[str, Any] | None = None,
) -> dict[str, Any]:
    from ..symmetry2d import (MULTIPLICITY, asu_display_fragments, atom_orbits, compact_asu_polygon, polygon_area,
                              symmetry_elements, transform_ops_for_result, unique_orbit)
    project.ensure_layout(); slab_path, _ = _load_slab(project, source, slab_name)
    _notify(progress, "asu_analysis_start")
    slab, analysis, result, group = _analysis_for_group(project, slab_path, parent_group, output_root,
                                                        allow_override, atom_scope, top_layers, elements,
                                                        xy_tolerance_A, z_tolerance_A, layer_tolerance_A,
                                                        progress, analysis_payload)
    _notify(progress, "asu_geometry_start", group=group)
    angle_tag = str(analysis["lattice"].get("angle_tag") or "") or None
    operations = transform_ops_for_result(group, result, angle_tag)
    polygon = compact_asu_polygon(slab.lattice, operations)
    area_fraction = polygon_area(polygon)
    expected = 1.0 / len(operations)
    variants = []
    for operation in operations:
        transformed = [np.mod(operation.M @ np.asarray(point) + operation.t, 1.0).tolist() for point in polygon]
        if not any(np.allclose(transformed, row["polygon_frac"], atol=1e-7) for row in variants):
            variants.append({"operation": operation.name, "polygon_frac": transformed,
                             "display_fragments": asu_display_fragments(transformed)})
    orbits = atom_orbits(slab, analysis["selection"], operations, xy_tolerance_A)
    independent = [{"orbit_id": row["orbit_id"], "index_1based": row["representative_index_1based"],
                    "element": row["element"], "frac_coord": row["representative_frac"]} for row in orbits]
    bundle = {"group": group, "override": bool(not result["confirmed"]), "analysis_result": result,
              "operation_set_version": analysis["operation_set_version"],
              "operations": [{"name": op.name, "matrix": op.M.tolist(), "translation": op.t.tolist()} for op in operations],
              "asymmetric_unit": {"scheme": "compact", "polygon_frac": polygon,
                                  "area_fraction": area_fraction, "expected_area_fraction": expected,
                                  "area_validation_passed": abs(area_fraction - expected) <= 1e-6,
                                  "variants": variants},
              "symmetry_elements": symmetry_elements(operations), "independent_atoms": independent,
              "atom_orbits": orbits, "source_analysis_json": str(_default_outdir(project, slab_path, output_root) / "wallpaper_analysis.json")}
    outdir = _default_outdir(project, slab_path, output_root); outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / "asymmetric_unit.json", bundle)
    _write_rows(outdir / "independent_atoms.csv", independent)
    _write_rows(outdir / "atom_orbits.csv", [{**row, "member_indices_1based": " ".join(map(str, row["member_indices_1based"])),
                                               "orbit_frac_2d": json.dumps(row["orbit_frac_2d"])} for row in orbits])
    _native_plot(outdir / "asymmetric_unit.png", slab, polygon, independent, f"{group} asymmetric unit")
    _native_plot(outdir / "asymmetric_unit.svg", slab, polygon, independent, f"{group} asymmetric unit")
    payload = {"task_type": "surface_symmetry.asymmetric_unit", "source_poscar": str(slab_path),
               "output_dir": str(outdir), "parent_group": group, "bundle": bundle,
               "asymmetric_unit_json": str(outdir / "asymmetric_unit.json"),
               "visualization_png": str(outdir / "asymmetric_unit.png"),
               "visualization_svg": str(outdir / "asymmetric_unit.svg")}
    warning = _record_task_or_warning(project, "surface_symmetry.asymmetric_unit", f"{slab_path.name}:{group}", "created",
                                      input_path=slab_path, output_path=outdir / "asymmetric_unit.json",
                                      parameters={"group": group, "allow_override": allow_override})
    if warning: payload["task_record_warning"] = warning
    _notify(progress, "asu_write_done", output_dir=str(outdir))
    return _to_jsonable(payload)


def _seed_equivalent(point: Any, accepted: list[dict[str, Any]], operations: list[Any], slab: Any,
                     tolerance_A: float = .05) -> bool:
    from ..symmetry2d import periodic_xy_vector, unique_orbit
    orbit = unique_orbit(point, operations)
    return any(min(np.linalg.norm(periodic_xy_vector(slab.lattice, member, row["frac_coord"])) for member in orbit) <= tolerance_A
               for row in accepted)


def _atomic_generate_asu_exhaustive_search_seeds(
    project: Project, source: str | Path = "POSCAR", slab_name: str | None = None,
    source_mode: str = "slab", parent_group: str = "p1", wallpaper_group: str | None = None,
    bulk_miller: str = "111", bulk_layers: str = "6", bulk_terminations: str = "all",
    symprec: float = .01, supercell_mode: str = "none", diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None, named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None, domain_kind: str = "search_domain",
    adsorbate_elements: str = "H", site_spacing: float = 2.0, adsorption_height: float = 2.0,
    allow_special_positions: bool | None = None, enumeration_mode: str = "single_test",
    exact_total_occupied: int | None = None, max_output_structures: int = 100,
    min_ads_ads_dist: float = 1.2, min_ads_slab_dist: float = 1.0,
    output_root: str | Path | None = None, reuse_bundle: bool = True,
    seed_mode: str = "physical_sites", generate_structures: bool = False,
    allow_override: bool = False, atom_scope: str = "top", top_layers: int = 1,
    elements: list[str] | str | None = None, xy_tolerance_A: float = .05,
    z_tolerance_A: float = .05, layer_tolerance_A: float = .20,
    progress: ProgressCallback | None = None, analysis_payload: dict[str, Any] | None = None,
    height_mode: str = "manual_height", height_sampling_policy: str = "recommended",
    reference_poscars: list[str | Path] | None = None, manual_bond_A: float | None = None,
    bond_length_tolerance: float = DEFAULT_BOND_LENGTH_TOLERANCE,
    bond_length_steps: int = DEFAULT_BOND_LENGTH_STEPS,
    grid_rows_override: Sequence[dict[str, Any]] | None = None,
    physical_targets_override: Sequence[dict[str, Any]] | None = None,
    hollow_orbit_policy: str = "separate",
) -> dict[str, Any]:
    from ..symmetry2d import (MULTIPLICITY, fixed_spacing_points, fixed_spacing_special_points,
                              point_in_polygon, transform_ops_for_result, unique_orbit)
    from .adsorption import (analyze_reference_bond_geometry, build_single_atom_structure,
                             compute_surface_adsorbate_z_from_height,
                             enumerate_full_surface_adsorption_targets, nearest_surface_neighbors_for_target,
                             substrate_elements_from_slab, surface_site_neighbor_count,
                             write_adsorption_structure_files)
    if seed_mode not in {"physical_sites", "fixed_spacing_grid", "fixed_spacing"}:
        raise ValueError("seed_mode must be physical_sites or fixed_spacing_grid.")
    if allow_special_positions is None:
        allow_special_positions = seed_mode == "physical_sites"
    if source_mode.lower().replace("-", "_") in {"bulk", "bulk_mode"}:
        source = _prepare_bulk_slab(project, source, bulk_miller, bulk_layers, bulk_terminations, symprec, output_root)
        slab_name = None
    slab_path, slab = _load_slab(project, source, slab_name)
    slab_path, slab, supercell_payload = _prepare_optional_surface_supercell(project, slab_path, slab,
        supercell_mode, diagonal, matrix2d, named_choice, supercell_info, output_root)
    group = wallpaper_group or parent_group
    _notify(progress, "seed_analysis_start")
    slab, analysis, result, group = _analysis_for_group(project, slab_path, group, output_root,
        allow_override, atom_scope, top_layers, elements, xy_tolerance_A, z_tolerance_A,
        layer_tolerance_A, progress, analysis_payload)
    angle_tag = str(analysis["lattice"].get("angle_tag") or "") or None
    operations = transform_ops_for_result(group, result, angle_tag)
    bundle = build_asymmetric_unit_bundle(project, slab_path, group, output_root=output_root,
        allow_override=allow_override, atom_scope=atom_scope, top_layers=top_layers, elements=elements,
        xy_tolerance_A=xy_tolerance_A, z_tolerance_A=z_tolerance_A,
        layer_tolerance_A=layer_tolerance_A, progress=progress, analysis_payload=analysis)["bundle"]
    polygon = bundle["asymmetric_unit"]["polygon_frac"]
    _notify(progress, "seed_enumeration_start", mode=seed_mode)
    raw: list[dict[str, Any]] = []
    configured_elements = _normalise_element_input(adsorbate_elements)
    if site_spacing is None or (isinstance(site_spacing, str) and site_spacing.strip().lower() == "auto"):
        site_spacing = _auto_site_spacing(configured_elements)
    site_spacing = float(site_spacing)
    if site_spacing <= 0:
        raise ValueError("site_spacing must be positive.")
    if seed_mode == "physical_sites":
        raw = ([dict(row) for row in physical_targets_override]
               if physical_targets_override is not None
               else enumerate_full_surface_adsorption_targets(slab, adsorption_height))
    else:
        z = compute_surface_adsorbate_z_from_height(slab, adsorption_height)
        grid_rows = ([dict(row) for row in grid_rows_override] if grid_rows_override is not None else
                     [{"frac_coord": point, "position_class": "general"}
                      for point in fixed_spacing_points(slab.lattice, polygon, site_spacing, False)])
        if allow_special_positions and grid_rows_override is None:
            grid_rows.extend(fixed_spacing_special_points(slab.lattice, polygon, operations, site_spacing))
        for grid_row in grid_rows:
            point = grid_row["frac_coord"]
            frac = np.asarray([point[0] % 1, point[1] % 1, 0.0]); cart = slab.lattice.get_cartesian_coords(frac); cart[2] = z
            full_frac = slab.lattice.get_fractional_coords(cart)
            raw.append({"target_name": f"grid_{len(raw)+1:04d}", "operation": "surface_adsorption",
                        "site_label": f"asu_grid_{grid_row['position_class']}", "raw_site_type": "grid",
                        "position_class": grid_row["position_class"], "frac_coord": full_frac.tolist(),
                        "cart_coord": cart.tolist(),
                        **({"grid_index": grid_row["grid_index"]} if grid_row.get("grid_index") is not None else {})})
    accepted: list[dict[str, Any]] = []; rejected: list[dict[str, Any]] = []
    substrate = substrate_elements_from_slab(slab)
    class_priority = {"rotation_center": 0, "mirror_line": 1, "glide_line": 2,
                      "asu_boundary": 3, "general": 4, "physical_site": 0}
    for target in sorted(raw, key=lambda row: (class_priority.get(str(row.get("position_class", "physical_site")), 5),
                                                str(row.get("site_label")), *np.mod(row["frac_coord"][:2], 1.0))):
        frac = np.mod(np.asarray(target["frac_coord"][:2], float), 1.0)
        orbit = unique_orbit(frac, operations)
        representatives = [point for point in orbit if point_in_polygon(point, polygon, include_boundary=allow_special_positions)]
        if not representatives:
            rejected.append({"target": target.get("target_name"), "reason": "orbit_has_no_ASU_representative"}); continue
        representative = min(representatives, key=lambda value: (round(value[0], 10), round(value[1], 10)))
        target_family = _physical_target_type(target)
        comparison_pool = (accepted if seed_mode != "physical_sites" else
                           [row for row in accepted if (
                               _physical_target_type(row) == target_family or
                               (hollow_orbit_policy == "merge_fcc_hcp" and
                                target_family in {"fcc_hollow", "hcp_hollow"} and
                                _physical_target_type(row) in {"fcc_hollow", "hcp_hollow"})
                           )])
        if _seed_equivalent(representative, comparison_pool, operations, slab, xy_tolerance_A):
            rejected.append({"target": target.get("target_name"), "reason": "symmetry_equivalent_duplicate"}); continue
        cart = slab.lattice.get_cartesian_coords([representative[0], representative[1], target["frac_coord"][2]])
        item = dict(target); item["frac_coord"] = [representative[0], representative[1], float(target["frac_coord"][2])]
        item["cart_coord"] = cart.tolist(); item["seed_id"] = len(accepted) + 1; item["orbit_frac_2d"] = orbit
        item["orbit_multiplicity"] = len(orbit); item["stabilizer_order"] = len(operations) // max(1, len(orbit))
        item["is_special_position"] = len(orbit) < len(operations)
        if seed_mode != "physical_sites":
            if item.get("grid_index") is not None and str(item.get("position_class")) in {
                    "lattice_aligned_grid", "free_grid"}:
                item["position_class"] = "free_grid"
            else:
                item["position_class"] = (str(item.get("position_class", "general"))
                                          if item["is_special_position"] else "general")
        if item["is_special_position"] and not allow_special_positions:
            rejected.append({"target": target.get("target_name"), "reason": "special_position_disabled"}); continue
        neighbors = nearest_surface_neighbors_for_target(
            slab, item, substrate,
            max_count=surface_site_neighbor_count(str(item.get("raw_site_type", ""))),
        )
        item["support_indices_1based"] = [int(row["index"]) + 1 for row in neighbors]
        item["nearest_support_distance_xy_A"] = float(neighbors[0]["dxy_A"]) if neighbors else None
        accepted.append(item)
    _notify(progress, "seed_dedup_done", accepted=len(accepted), rejected=len(rejected))
    outdir = _default_outdir(project, slab_path, output_root) / "adsorption_seeds" / f"group_{group}"
    outdir.mkdir(parents=True, exist_ok=True)
    generated: list[dict[str, Any]] = []
    duplicate_records: list[dict[str, Any]] = []
    dedup_comparisons = 0
    dedup_elapsed_seconds = 0.0
    considered = 0
    if generate_structures:
        adsorbates = list(configured_elements)
        scales = _bond_length_scales(bond_length_tolerance, bond_length_steps)
        reference_by_element: dict[str, dict[str, Any]] = {}
        if str(height_mode).strip().lower() == "reference_bond":
            substrate_symbols = substrate_elements_from_slab(slab)
            reference_by_element = {
                element: analyze_reference_bond_geometry(reference_poscars or [], element, substrate_symbols)
                for element in adsorbates
            }
        prepared: list[dict[str, Any]] = []
        for item in accepted:
            for element in adsorbates:
                for variant in _seed_height_variants(
                        slab, item, element, height_mode, adsorption_height, height_sampling_policy,
                        reference_by_element.get(element), manual_bond_A, scales):
                    considered += 1
                    from .adsorption import slab_pair_distance_cart
                    closest = min(slab_pair_distance_cart(slab, variant["cart_coord"], site.coords)
                                  for site in slab)
                    if closest < min_ads_slab_dist:
                        rejected.append({"seed_id": item["seed_id"], "adsorbate": element,
                                         "bond_scale": variant.get("bond_scale"),
                                         "reason": "adsorbate_slab_distance_too_short",
                                         "distance_A": closest})
                        continue
                    prepared.append({
                        "candidate_id": considered,
                        "targets": [variant], "atom_elements": [element],
                        "adsorbate_count": 1, "seed_id": item["seed_id"],
                        "site_label": item.get("site_label"), "adsorbate": element,
                        "bond_scale": float(variant.get("bond_scale") or 1.0),
                        "height_mode": variant.get("height_mode", height_mode),
                        "target_bond_length_A": variant.get("target_bond_length_A"),
                        "support_bond_rms_A": variant.get("support_bond_rms_A"),
                        "adsorbate_z": float(variant.get("adsorbate_z", 0.0)),
                        "min_adsorbate_slab_distance_A": closest,
                    })
        if prepared:
            _notify(progress, "seed_fast_dedup_start", total=len(prepared))
        prepared, duplicate_records, dedup_elapsed_seconds = _deduplicate_decorations(
            prepared, slab.lattice, operations,
        )
        _notify(progress, "seed_fast_dedup_done", kept=len(prepared),
                duplicates=len(duplicate_records), elapsed_seconds=dedup_elapsed_seconds)
        if prepared:
            _notify(progress, "seed_structure_start", total=len(prepared))
        for structure_index, entry in enumerate(prepared[:max_output_structures], 1):
            entry["structure_id"] = structure_index
            _notify(progress, "seed_structure", current=structure_index,
                    total=min(len(prepared), max_output_structures))
            workdir = (outdir / f"seed_{entry['seed_id']:04d}_"
                       f"{_sanitize_token(str(entry.get('site_label', 'site')))}_{entry['adsorbate']}"
                       f"_b{round(float(entry['bond_scale']) * 100):03d}")
            structure = build_single_atom_structure(slab, entry["adsorbate"], entry["targets"][0])
            source_sd = slab.site_properties.get("selective_dynamics")
            selective = ([list(map(bool, flags)) for flags in source_sd] + [[True, True, True]]
                         if source_sd is not None else None)
            if "selective_dynamics" in structure.site_properties:
                for site in structure:
                    site.properties.pop("selective_dynamics", None)
            poscar = write_adsorption_structure_files(workdir, structure, selective_dynamics=selective)
            record = {"structure_id": structure_index, "seed_id": entry["seed_id"],
                      "site_label": entry.get("site_label"),
                      "workdir": str(workdir), "poscar": str(poscar),
                      "adsorbate": entry["adsorbate"], "bond_scale": entry["bond_scale"],
                      "height_mode": entry["height_mode"],
                      "target_bond_length_A": entry["target_bond_length_A"],
                      "support_bond_rms_A": entry["support_bond_rms_A"],
                      "min_adsorbate_slab_distance_A": entry["min_adsorbate_slab_distance_A"]}
            _write_json(workdir / "case_info.json",
                        {"task_type": "surface_symmetry.seed_structure", **record, "seed_id_origin": entry["seed_id"]})
            generated.append(record)
        rejected.extend(duplicate_records)
    flat_rows = [{"seed_id": row["seed_id"], "site_label": row.get("site_label"),
                  "position_class": row.get("position_class", "physical_site"),
                  "u": row["frac_coord"][0], "v": row["frac_coord"][1],
                  "height_A": adsorption_height, "orbit_multiplicity": row["orbit_multiplicity"],
                  "stabilizer_order": row["stabilizer_order"], "is_special_position": row["is_special_position"],
                  "support_indices_1based": " ".join(map(str, row["support_indices_1based"]))} for row in accepted]
    _write_rows(outdir / "seed_catalog.csv", flat_rows); _write_rows(outdir / "rejected_seeds.csv", rejected)
    _native_plot(outdir / "seed_catalog.png", slab, polygon, accepted, f"{group} {seed_mode} seeds")
    _native_plot(outdir / "seed_catalog.svg", slab, polygon, accepted, f"{group} {seed_mode} seeds")
    payload = {"task_type": "surface_symmetry.asu_exhaustive_search", "source_poscar": str(slab_path),
               "output_dir": str(outdir), "wallpaper_group": group, "parent_group": parent_group,
               "operation_set_version": analysis["operation_set_version"],
               "seed_mode": "fixed_spacing_grid" if seed_mode == "fixed_spacing" else seed_mode,
               "site_spacing_A": site_spacing if seed_mode != "physical_sites" else None,
               "adsorption_height_A": adsorption_height, "allow_special_positions": allow_special_positions,
               "height_mode": str(height_mode), "height_sampling_policy": str(height_sampling_policy),
               "bond_length_tolerance": float(bond_length_tolerance),
               "bond_length_steps": int(bond_length_steps),
               "bond_length_scales": _bond_length_scales(bond_length_tolerance, bond_length_steps),
               "adsorbate_elements": configured_elements,
               "considered_structures": considered,
               "duplicate_count": len(duplicate_records),
               "fingerprint_duplicate_count": len(duplicate_records),
               "duplicates": duplicate_records,
               "dedup_matcher_comparisons": dedup_comparisons,
               "dedup_method": "wallpaper_occupancy_fingerprint",
               "dedup_elapsed_seconds": float(dedup_elapsed_seconds),
               "max_output_structures": int(max_output_structures),
               "override": bool(not result.get("confirmed", True)), "supercell": supercell_payload,
               "n_seed_points": len(accepted), "n_site_orbits": len(accepted),
               "n_rejected": len(rejected), "n_generated_structures": len(generated),
               "seed_points": accepted, "site_orbits": [{"seed_id": row["seed_id"], "frac_points": row["orbit_frac_2d"],
                                                           "multiplicity": row["orbit_multiplicity"]} for row in accepted],
               "rejected": rejected, "generated_structures": generated,
               "seed_catalog_csv": str(outdir / "seed_catalog.csv"),
               "visualization_png": str(outdir / "seed_catalog.png")}
    payload["visualization_svg"] = str(outdir / "seed_catalog.svg")
    _write_json(outdir / "seed_catalog.json", payload)
    warning = _record_task_or_warning(project, "surface_symmetry.asu_exhaustive_search", f"{slab_path.name}:{group}", "created",
        input_path=slab_path, output_path=outdir / "seed_catalog.json",
        parameters={"group": group, "seed_mode": seed_mode, "generate_structures": generate_structures},
        metrics={"seeds": len(accepted), "generated": len(generated)})
    if warning: payload["task_record_warning"] = warning
    _notify(progress, "seed_write_done", output_dir=str(outdir))
    return _to_jsonable(payload)
