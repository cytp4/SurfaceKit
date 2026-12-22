from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Callable

import numpy as np

from ..parsing import parse_layer_spec, parse_miller_index
from ..project import Project
from ..scheduler import make_scheduler
from ..summary import write_workflow_json
from ..vasp import prepare_vasp_package, validate_vacuum_axis_for_structure
from .bulk import (
    analyze_structure_object,
    extract_final_energy_from_oszicar,
    extract_final_energy_from_outcar,
    find_poscar_files,
    format_poscar_analysis_report,
    parse_workdir_name,
    poscar_analysis_csv_fieldnames,
    structure_fingerprint,
)
from .jobs import classify_vasp_completion, classify_vasp_failure


DEFAULT_SYMPREC = 0.01
LAYER_Z_TOL = 0.35
SLAB_CELL_PRIMITIVE = "primitive"
SLAB_CELL_INPUT = "input"
SLAB_CELL_CONVENTIONAL = "conventional"
SLAB_GENERATION_CELLS = {SLAB_CELL_PRIMITIVE, SLAB_CELL_INPUT, SLAB_CELL_CONVENTIONAL}


def _require_pymatgen() -> tuple[Any, Any, Any, Any, Any, Any, Any, Any, Any]:
    try:
        from pymatgen.core import Composition, Lattice, Structure
        from pymatgen.core.surface import SlabGenerator, get_symmetrically_distinct_miller_indices
        from pymatgen.io.cif import CifWriter
        from pymatgen.io.vasp import Poscar
        from pymatgen.io.xyz import XYZ
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is required for Surface Slab Workflow. Install it with: python -m pip install pymatgen") from exc
    return Composition, Lattice, Structure, SlabGenerator, get_symmetrically_distinct_miller_indices, CifWriter, Poscar, XYZ, SpacegroupAnalyzer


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


def hkl_to_str(hkl: tuple[int, int, int]) -> str:
    if any(abs(value) > 9 for value in hkl):
        return f"h{hkl[0]}k{hkl[1]}l{hkl[2]}"
    return "".join(str(x) for x in hkl)


def _safe_directory_token(value: object, default: str = "unknown") -> str:
    text = str(value or default).strip().replace(" ", "")
    text = re.sub(r"[^A-Za-z0-9+\-.]", "", text)
    return text or default


def surface_family_dir_name(structure: Any, hkl_name: str, symmetry: dict[str, Any]) -> str:
    """Return a readable material/surface label, e.g. Au_111_Fm-3m225."""
    formula = _safe_directory_token(structure.composition.reduced_formula, "material")
    symbol = _safe_directory_token(symmetry.get("space_group_symbol"), "SG")
    number = _safe_directory_token(symmetry.get("space_group_number"), "0")
    return f"{formula}_{_safe_directory_token(hkl_name, 'hkl')}_{symbol}{number}"


def _surface_family_dir(out_root: Path, label: str, fingerprint: str) -> Path:
    family = out_root / label
    marker = family / "surface_family.json"
    if not family.exists():
        return family
    if not marker.is_file():
        return out_root / f"{label}_id{fingerprint[:8]}"
    try:
        existing = json.loads(marker.read_text(encoding="utf-8"))
    except Exception:
        existing = {}
    if existing.get("bulk_structure_fingerprint") == fingerprint:
        return family
    return out_root / f"{label}_id{fingerprint[:8]}"


def matrix_to_list(matrix: np.ndarray) -> list[list[int]]:
    m = np.array(matrix, dtype=int)
    return [[int(m[0, 0]), int(m[0, 1])], [int(m[1, 0]), int(m[1, 1])]]


def matrix_label(matrix: np.ndarray) -> str:
    m = np.array(matrix, dtype=int)
    return f"[[{m[0,0]}, {m[0,1]}], [{m[1,0]}, {m[1,1]}]]"


def surface_cell_metrics(structure: Any) -> dict[str, float]:
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    area = float(np.linalg.norm(np.cross(a_vec, b_vec)))
    return {
        "a_length": float(np.linalg.norm(a_vec)),
        "b_length": float(np.linalg.norm(b_vec)),
        "area": area,
    }


def preview_surface_supercell(structure: Any, input_matrix2d: Any, applied_matrix2d: Any, convention: str = "current_basis_direct") -> dict[str, Any]:
    applied, det = validate_matrix2d(applied_matrix2d)
    slab = apply_surface_supercell_2d_matrix(structure, applied)
    lattice = classify_surface_2d_lattice(slab)
    metrics = surface_cell_metrics(slab)
    return {
        "input_convention": convention,
        "input_matrix2d": matrix_to_list(np.array(input_matrix2d, dtype=int)),
        "applied_matrix2d": matrix_to_list(applied),
        "determinant": det,
        "a_length": metrics["a_length"],
        "b_length": metrics["b_length"],
        "angle": lattice["angle"],
        "area": metrics["area"],
        "lattice_type": lattice["type"],
        "angle_tag": lattice["angle_tag"],
    }


def format_supercell_preview(preview: dict[str, Any]) -> str:
    return "\n".join(
        [
            "超胞矩阵预览：",
            f"  输入约定 = {preview['input_convention']}",
            f"  输入矩阵 = {matrix_label(preview['input_matrix2d'])}",
            f"  实际应用矩阵 = {matrix_label(preview['applied_matrix2d'])}",
            f"  预测 det = {preview['determinant']}",
            "  预测 supercell 面内晶格信息：",
            f"    |a1| = {preview['a_length']:.6f} A",
            f"    |a2| = {preview['b_length']:.6f} A",
            f"    angle = {preview['angle']:.3f} deg",
            f"    area = {preview['area']:.6f} A^2",
            f"    二维晶格类型 = {preview['lattice_type']}",
            f"    primitive cell angle tag = {preview['angle_tag']}",
        ]
    )


def assert_supercell_matches_preview(structure: Any, matrix2d: Any, preview: dict[str, Any] | None, tol_length: float = 1e-5, tol_angle: float = 1e-4) -> None:
    if not preview:
        return
    actual = preview_surface_supercell(structure, preview.get("input_matrix2d", matrix2d), matrix2d, str(preview.get("input_convention", "current_basis_direct")))
    checks = [
        abs(float(actual["a_length"]) - float(preview["a_length"])) <= tol_length,
        abs(float(actual["b_length"]) - float(preview["b_length"])) <= tol_length,
        abs(float(actual["angle"]) - float(preview["angle"])) <= tol_angle,
        abs(float(actual["area"]) - float(preview["area"])) <= max(tol_length, tol_length * max(1.0, float(preview["area"]))),
        actual["lattice_type"] == preview["lattice_type"],
        actual["angle_tag"] == preview["angle_tag"],
    ]
    if not all(checks):
        raise RuntimeError(f"Supercell preview does not match actual result. preview={preview}; actual={actual}")


def resolve_project_path(project: Project, path: str | Path | None, default: str | Path = ".") -> Path:
    raw = Path(path if path not in (None, "") else default)
    return raw if raw.is_absolute() else project.root / raw


def latest_surface_analysis_path(project: Project) -> Path:
    return project.path(".swf", "latest_surface_analysis.json")


def get_poscar_element_order(poscar_path: str | Path) -> list[str]:
    lines = Path(poscar_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 6:
        raise ValueError(f"POSCAR is too short: {poscar_path}")
    elements = lines[5].split()
    if not elements:
        raise ValueError(f"Cannot read element order from POSCAR line 6: {poscar_path}")
    return elements


def standardize_bulk_structure(structure: Any, symprec: float = DEFAULT_SYMPREC) -> tuple[Any, Any, dict[str, Any]]:
    *_, SpacegroupAnalyzer = _require_pymatgen()
    sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
    conventional = sga.get_conventional_standard_structure()
    primitive = sga.get_primitive_standard_structure()
    return conventional, primitive, {
        "space_group_symbol": sga.get_space_group_symbol(),
        "space_group_number": sga.get_space_group_number(),
        "crystal_system": sga.get_crystal_system(),
        "lattice_type": sga.get_lattice_type(),
        "symprec": symprec,
    }


def normalize_slab_generation_cell(value: str | None) -> str:
    normalized = (value or SLAB_CELL_PRIMITIVE).strip().lower().replace("-", "_")
    aliases = {
        "primitive_standard": SLAB_CELL_PRIMITIVE,
        "primitive_standard_structure": SLAB_CELL_PRIMITIVE,
        "input_like": SLAB_CELL_INPUT,
        "input_structure": SLAB_CELL_INPUT,
        "original": SLAB_CELL_INPUT,
        "conventional_standard": SLAB_CELL_CONVENTIONAL,
        "conventional_standard_structure": SLAB_CELL_CONVENTIONAL,
    }
    normalized = aliases.get(normalized, normalized)
    if normalized not in SLAB_GENERATION_CELLS:
        raise ValueError(f"Unknown slab_generation_cell: {value}. Expected primitive, input, or conventional.")
    return normalized


def select_slab_generation_structure(original: Any, conventional: Any, primitive: Any, mode: str) -> Any:
    normalized = normalize_slab_generation_cell(mode)
    if normalized == SLAB_CELL_INPUT:
        return original
    if normalized == SLAB_CELL_CONVENTIONAL:
        return conventional
    return primitive


def _integer_miller_from_float(values: Any, tol: float = 1e-6, max_denominator: int = 48) -> tuple[int, int, int]:
    fractions = [Fraction(float(value)).limit_denominator(max_denominator) for value in values]
    approximated = np.array([float(frac) for frac in fractions], dtype=float)
    raw = np.array(values, dtype=float)
    if np.max(np.abs(approximated - raw)) > tol:
        raise ValueError(f"Cannot convert transformed Miller index to small integers: {raw.tolist()}")
    denominator = 1
    for frac in fractions:
        denominator = math.lcm(denominator, frac.denominator)
    ints = [int(frac.numerator * (denominator // frac.denominator)) for frac in fractions]
    divisor = 0
    for value in ints:
        divisor = math.gcd(divisor, abs(value))
    if divisor:
        ints = [value // divisor for value in ints]
    if not any(ints):
        raise ValueError(f"Transformed Miller index is zero: {raw.tolist()}")
    for value in ints:
        if value != 0:
            if value < 0:
                ints = [-x for x in ints]
            break
    return (ints[0], ints[1], ints[2])


def transform_miller_index_between_lattices(hkl: tuple[int, int, int], from_structure: Any, to_structure: Any) -> tuple[int, int, int]:
    """Transform a Miller index from one lattice basis to another.

    Lattice matrices are row-vector bases. If G = T C maps the target basis to
    the source basis, fractional coordinates satisfy f_source = f_target T, so
    reciprocal Miller coefficients transform as h_target = T h_source.
    """
    source_matrix = np.array(from_structure.lattice.matrix, dtype=float)
    target_matrix = np.array(to_structure.lattice.matrix, dtype=float)
    transform = target_matrix @ np.linalg.inv(source_matrix)
    transformed = transform @ np.array(hkl, dtype=float)
    return _integer_miller_from_float(transformed)


def resolve_generation_hkl(
    conventional_hkl: tuple[int, int, int],
    conventional_structure: Any,
    slab_structure: Any,
    slab_generation_cell: str,
) -> tuple[int, int, int]:
    mode = normalize_slab_generation_cell(slab_generation_cell)
    if mode == SLAB_CELL_CONVENTIONAL:
        return conventional_hkl
    if mode == SLAB_CELL_INPUT:
        return conventional_hkl
    return transform_miller_index_between_lattices(conventional_hkl, conventional_structure, slab_structure)


def analyze_surface_poscar_files(project: Project, poscars: list[str | Path], symprec: float = DEFAULT_SYMPREC, *,
                                 _web_previews: tuple[Path, int, int] | None = None) -> dict[str, Any]:
    _, _, Structure, _, _, _, Poscar, XYZ, _ = _require_pymatgen()
    poscar_paths = [Path(path) for path in poscars]
    records: list[dict[str, Any]] = []
    outdir = project.path("analysis", "surface_poscar_analysis")
    outdir.mkdir(parents=True, exist_ok=True)
    standardized_dir = outdir / "standardized"
    standardized_dir.mkdir(parents=True, exist_ok=True)

    for poscar in poscar_paths:
        structure = Structure.from_file(str(poscar))
        row = {"poscar": str(poscar)}
        row.update(analyze_structure_object(structure, symprec=symprec))
        try:
            conventional, primitive, symmetry = standardize_bulk_structure(structure, symprec=symprec)
        except Exception as exc:
            warning = str(row.get("symmetry_warning") or exc)
            row.update(
                {
                    "surface_standardization": "unavailable",
                    "surface_miller_index_cell": "unavailable",
                    "surface_generation_cell": "unavailable",
                    "surface_generation_num_atoms": "",
                    "primitive_standard_num_atoms": "",
                    "conventional_standard_num_atoms": "",
                    "symprec": symprec,
                    "symmetry_warning": warning,
                }
            )
            records.append(row)
            continue
        row.update(
            {
                "surface_standardization": "conventional_for_miller_index",
                "surface_miller_index_cell": "conventional_standard_structure",
                "surface_generation_cell": "primitive_standard_structure",
                "surface_generation_num_atoms": len(primitive),
                "primitive_standard_num_atoms": len(primitive),
                "conventional_standard_num_atoms": len(conventional),
                "space_group_symbol": symmetry["space_group_symbol"],
                "space_group_number": symmetry["space_group_number"],
                "crystal_system": symmetry["crystal_system"],
                "lattice_type": symmetry["lattice_type"],
                "symprec": symprec,
            }
        )
        if _web_previews:
            from ..web.surface_visualization import record_planes
            record_planes(row, len(records), structure, conventional, primitive, _web_previews)
        records.append(row)
        safe_name = parse_workdir_name(poscar.name)
        Poscar(conventional).write_file(str(standardized_dir / f"{safe_name}_POSCAR_conventional"))
        Poscar(primitive).write_file(str(standardized_dir / f"{safe_name}_POSCAR_primitive"))
        try:
            XYZ(conventional).write_file(str(standardized_dir / f"{safe_name}_conventional.xyz"))
        except Exception:
            pass

    txt = outdir / "surface_poscar_analysis.txt"
    csv_path = outdir / "surface_poscar_analysis.csv"
    txt.write_text(format_poscar_analysis_report(records, "Surface bulk POSCAR symmetry / lattice analysis"), encoding="utf-8")
    fieldnames = poscar_analysis_csv_fieldnames(records)
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in records:
            writer.writerow(row)

    latest = {"source": "selected_files", "mode": "selected", "symprec": symprec, "poscars": [str(p) for p in poscar_paths], "analysis_dir": str(outdir)}
    write_workflow_json(latest_surface_analysis_path(project), latest)
    payload = {"task_type": "surface.analyze_poscar", "count": len(records), "records": records, "files": {"text": txt, "csv": csv_path, "latest": latest_surface_analysis_path(project)}}
    warning = _record_task_or_warning(project, "surface.analyze_poscar", "surface_poscar_analysis", "analyzed", output_path=outdir, metrics={"count": len(records)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def analyze_surface_poscars(project: Project, source: str | Path = ".", mode: str = "auto", symprec: float = DEFAULT_SYMPREC, *,
                            max_miller: int = 2, preview_layers: int = 4,
                            _source_allowed: Callable[[Path], bool] | None = None,
                            _visualization_dir: Path | None = None) -> dict[str, Any]:
    source_path = resolve_project_path(project, source)
    if _visualization_dir and (not 1 <= max_miller <= 3 or not 3 <= preview_layers <= 8):
        raise ValueError('晶面预览的最大米勒指数应为 1–3，目标层数应为 3–8。')
    previews = (_visualization_dir, max_miller, preview_layers) if _visualization_dir else None
    return analyze_surface_poscar_files(project, find_poscar_files(source_path, mode=mode, allowed=_source_allowed),
                                      symprec=symprec, _web_previews=previews)


def load_latest_surface_analysis(project: Project) -> dict[str, Any] | None:
    path = latest_surface_analysis_path(project)
    if not path.is_file():
        return None
    import json

    return json.loads(path.read_text(encoding="utf-8"))


def inequivalent_miller_indices(poscar: str | Path, max_miller: int, symprec: float = DEFAULT_SYMPREC) -> dict[str, Any]:
    _, _, Structure, _, get_symmetrically_distinct_miller_indices, _, _, _, _ = _require_pymatgen()
    if max_miller <= 0:
        raise ValueError("max_miller must be a positive integer.")
    structure = Structure.from_file(str(poscar))
    conventional, primitive, symmetry = standardize_bulk_structure(structure, symprec=symprec)
    hkls = [tuple(int(x) for x in hkl) for hkl in get_symmetrically_distinct_miller_indices(conventional, max_miller)]
    return {
        "source_poscar": str(Path(poscar).resolve()),
        "max_miller": max_miller,
        "symmetry": symmetry,
        "input_num_atoms": len(structure),
        "conventional_num_atoms": len(conventional),
        "primitive_num_atoms": len(primitive),
        "hkls": hkls,
    }


def typical_miller_indices(conventional: Any, crystal_system: str, symprec: float = DEFAULT_SYMPREC) -> list[tuple[int, int, int]]:
    """Common orientations in the standard conventional setting, reduced by the actual crystal symmetry."""
    *_, SpacegroupAnalyzer = _require_pymatgen()
    axial = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    axial_and_prismatic = axial + [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    seeds = {
        'cubic': [(1, 1, 1), (1, 0, 0), (1, 1, 0)],
        'hexagonal': [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1)],
        'trigonal': [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1)],
        'tetragonal': [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1)],
        'orthorhombic': axial_and_prismatic,
    }.get(crystal_system, axial)
    rotations = [np.linalg.inv(op.rotation_matrix).T for op in
                 SpacegroupAnalyzer(conventional, symprec=symprec).get_point_group_operations()]
    seen: set[tuple[int, int, int]] = set()
    unique = []
    for normal in [*seeds, *(tuple(-value for value in hkl) for hkl in seeds)]:
        if normal not in seen:
            unique.append(normal)
            seen.update(tuple(np.rint(rotation @ normal).astype(int).tolist()) for rotation in rotations)
    return unique


def parse_surface_selection(selection: str | list[str] | list[tuple[int, int, int]],
                            available_hkls: list[tuple[int, int, int]] | None = None) -> list[tuple[int, int, int]]:
    if isinstance(selection, str) and selection.strip().lower() == "all":
        return list(available_hkls or [])
    if isinstance(selection, str):
        tokens = re.findall(r"\([^()]*\)|[^\s;()]+", selection.strip())
        chosen = [parse_miller_index(tok) for tok in tokens]
    else:
        chosen = [parse_miller_index(item) if isinstance(item, str) else tuple(int(x) for x in item) for item in selection]
    if not chosen or any(len(hkl) != 3 or not any(hkl) for hkl in chosen):
        raise ValueError("Select one or more nonzero Miller indices (h, k, l).")
    if available_hkls is not None:
        available = set(available_hkls)
        bad = [hkl for hkl in chosen if hkl not in available]
        if bad:
            raise ValueError(f"Surface(s) not in inequivalent Miller list: {', '.join(hkl_to_str(x) for x in bad)}")
    else:
        chosen = [tuple(value // math.gcd(*hkl) for value in hkl) for hkl in chosen]
    out: list[tuple[int, int, int]] = []
    seen: set[tuple[int, int, int]] = set()
    for hkl in chosen:
        if hkl not in seen:
            out.append(hkl)
            seen.add(hkl)
    return out


def parse_termination_selection(selection: str | list[int], candidates: list[dict[str, Any]]) -> list[dict[str, Any]]:
    if isinstance(selection, str) and selection.strip().lower() == "all":
        return candidates
    ids = [int(x) for x in re.split(r"[\s,;]+", selection.strip()) if x] if isinstance(selection, str) else [int(x) for x in selection]
    valid = {int(item["index"]) for item in candidates}
    bad = [idx for idx in ids if idx not in valid]
    if bad:
        raise ValueError(f"Invalid termination id(s): {bad}")
    wanted = set(ids)
    return [item for item in candidates if int(item["index"]) in wanted]


def get_surface_layer_formula(slab: Any, side: str = "top", dz_tol: float = 0.30) -> str:
    Composition, *_ = _require_pymatgen()
    z_values = [site.coords[2] for site in slab.sites]
    target = max(z_values) if side == "top" else min(z_values)
    chosen = [site.specie.symbol for site in slab.sites if abs(site.coords[2] - target) <= dz_tol]
    return Composition(Counter(chosen)).reduced_formula if chosen else "Unknown"


def slab_size_from_layer_count(structure: Any, hkl: tuple[int, int, int], n_layers: int) -> float:
    d_hkl = float(structure.lattice.d_hkl(hkl))
    if d_hkl <= 1e-8:
        raise ValueError(f"Cannot calculate d_hkl for surface {hkl}.")
    return n_layers * d_hkl


def get_termination_candidates(
    conv_structure: Any,
    hkl: tuple[int, int, int],
    probe_layers: int = 8,
    vacuum: float = 12.0,
    primitive: bool = True,
) -> list[dict[str, Any]]:
    _, _, _, SlabGenerator, *_ = _require_pymatgen()
    generator = SlabGenerator(
        initial_structure=conv_structure,
        miller_index=hkl,
        min_slab_size=probe_layers,
        min_vacuum_size=vacuum,
        lll_reduce=False,
        center_slab=True,
        primitive=primitive,
        max_normal_search=None,
        reorient_lattice=True,
        in_unit_planes=True,
    )
    candidates: list[dict[str, Any]] = []
    seen: set[tuple[Any, str, str]] = set()
    for slab in generator.get_slabs(symmetrize=False):
        shift = round(float(slab.shift), 8) if hasattr(slab, "shift") else 0.0
        top_formula = get_surface_layer_formula(slab, "top")
        bottom_formula = get_surface_layer_formula(slab, "bottom")
        key = (shift, top_formula, bottom_formula)
        if key in seen:
            continue
        seen.add(key)
        candidates.append(
            {
                "index": len(candidates) + 1,
                "shift": shift,
                "top_formula": top_formula,
                "bottom_formula": bottom_formula,
                "label": f"top={top_formula}, bottom={bottom_formula}, shift={shift}",
            }
        )
    return candidates


def _candidate_unit_plane_counts(layers: int) -> list[int]:
    values = [layers]
    for delta in range(1, max(8, layers + 3)):
        for candidate in (layers - delta, layers + delta):
            if candidate > 0 and candidate not in values:
                values.append(candidate)
    return values


def _count_slab_layers_for_validation(slab: Any, vacuum: float) -> int:
    try:
        normalized = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=vacuum)
        _, count = assign_layer_indices_by_z(normalized)
        return count
    except Exception:
        _, count = assign_layer_indices_by_z(slab)
        return count


class SlabLayerCountError(ValueError):
    def __init__(self, layers: int, hkl: tuple[int, int, int], tried: list[tuple[int, int]]):
        self.available = sorted({actual for _, actual in tried})
        tried_text = ", ".join(f"{planes}->{actual}" for planes, actual in tried[:20])
        super().__init__(f"Could not generate slab with exactly {layers} detected layers for hkl {hkl}. "
                         f"Tried unit_planes->layers: {tried_text}")


def make_single_slab(
    conv_structure: Any,
    hkl: tuple[int, int, int],
    layers: int,
    shift: float,
    vacuum: float,
    primitive: bool = True,
    *,
    nearest_preview: bool = False,
) -> Any:
    _, _, _, SlabGenerator, *_ = _require_pymatgen()
    tried: list[tuple[int, int]] = []
    best: Any | None = None
    best_delta: int | None = None
    for unit_planes in _candidate_unit_plane_counts(layers):
        generator = SlabGenerator(
            initial_structure=conv_structure,
            miller_index=hkl,
            min_slab_size=unit_planes,
            min_vacuum_size=vacuum,
            lll_reduce=False,
            center_slab=True,
            primitive=primitive,
            max_normal_search=None,
            reorient_lattice=True,
            in_unit_planes=True,
        )
        slab = generator.get_slab(shift=shift)
        actual_layers = _count_slab_layers_for_validation(slab, vacuum)
        tried.append((unit_planes, actual_layers))
        if actual_layers == layers:
            return slab
        delta = abs(actual_layers - layers)
        if (not nearest_preview or actual_layers >= 3) and (best_delta is None or delta < best_delta):
            best = slab
            best_delta = delta
        if unit_planes > layers + 12 and actual_layers > layers:
            break
    if nearest_preview and best is not None:
        return best
    raise SlabLayerCountError(layers, hkl, tried)


def classify_surface_2d_lattice(structure: Any, angle_tol: float = 3.0, length_rel_tol: float = 0.03) -> dict[str, Any]:
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    a_len = float(np.linalg.norm(a_vec))
    b_len = float(np.linalg.norm(b_vec))
    cosang = float(np.dot(a_vec, b_vec) / (a_len * b_len))
    cosang = max(-1.0, min(1.0, cosang))
    angle = math.degrees(math.acos(cosang))
    equal_len = abs(a_len - b_len) / max(a_len, b_len) < length_rel_tol
    if equal_len and abs(angle - 60.0) < angle_tol:
        kind, tag = "hexagonal-like", "60"
    elif equal_len and abs(angle - 120.0) < angle_tol:
        kind, tag = "hexagonal-like", "120"
    elif equal_len and abs(angle - 90.0) < angle_tol:
        kind, tag = "square-like", "90"
    else:
        kind, tag = "general", None
    return {"type": kind, "a_length": a_len, "b_length": b_len, "angle": angle, "angle_tag": tag}


def validate_matrix2d(matrix: Any) -> tuple[np.ndarray, int]:
    m = np.array(matrix, dtype=int)
    if m.shape != (2, 2):
        raise ValueError("2D supercell matrix must be 2x2.")
    det = int(round(float(np.linalg.det(m))))
    if det == 0:
        raise ValueError("2D supercell matrix determinant cannot be 0.")
    if det < 0:
        m = np.array([m[0], -m[1]], dtype=int)
        det = int(round(float(np.linalg.det(m))))
    return m, det


def convert_hex_matrix_from_canonical_60_to_current_basis(matrix2d: Any, basis_angle_tag: str | None) -> np.ndarray:
    m = np.array(matrix2d, dtype=int)
    if basis_angle_tag == "120":
        converted = np.array([[m[0, 0], -m[0, 1]], [-m[1, 0], m[1, 1]]], dtype=int)
        converted, _ = validate_matrix2d(converted)
        return converted
    return m


def get_named_supercell_options(lattice_class: str) -> dict[str, tuple[str, np.ndarray]]:
    if lattice_class == "hexagonal-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("sqrt3xsqrt3_R30", np.array([[1, 1], [-1, 2]], dtype=int)),
            "4": ("sqrt7xsqrt7", np.array([[2, 1], [-1, 3]], dtype=int)),
            "5": ("sqrt13xsqrt13", np.array([[3, 1], [-1, 4]], dtype=int)),
        }
    if lattice_class == "square-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("sqrt2xsqrt2_R45", np.array([[1, 1], [-1, 1]], dtype=int)),
            "4": ("sqrt5xsqrt5", np.array([[2, 1], [-1, 2]], dtype=int)),
        }
    return {}


def hex_rn_matrix(n: int) -> np.ndarray | None:
    if n <= 0:
        return None
    limit = int(math.sqrt(n)) + 1
    for m in range(limit, -1, -1):
        for k in range(0, m + 1):
            if m * m + m * k + k * k == n:
                return np.array([[m, k], [-k, m + k]], dtype=int)
    return None


def parse_custom_hex_rn(text: str) -> int | None:
    match = re.fullmatch(r"r(\d+)xr\1", text.strip().lower())
    return int(match.group(1)) if match else None


def resolve_named_supercell(structure: Any, choice: str) -> dict[str, Any]:
    info = classify_surface_2d_lattice(structure)
    lattice_class = str(info["type"])
    angle_tag = info["angle_tag"]
    normalized = choice.strip()
    options = get_named_supercell_options(lattice_class)
    by_name = {name.lower(): (name, matrix) for name, matrix in options.values()}
    if normalized in options:
        label, canonical = options[normalized]
    elif normalized.lower() in by_name:
        label, canonical = by_name[normalized.lower()]
    else:
        rn = parse_custom_hex_rn(normalized)
        if rn is None:
            raise ValueError(f"Unknown named surface cell: {choice}")
        if lattice_class != "hexagonal-like":
            raise ValueError("rNxrN custom named cells are only supported for hexagonal-like surfaces. Use matrix2d for this surface.")
        canonical = hex_rn_matrix(rn)
        if canonical is None:
            raise ValueError(f"sqrt{rn}xsqrt{rn} supercell does not exist for a hexagonal-like 1x1 surface.")
        label = f"sqrt{rn}xsqrt{rn}"
    applied = convert_hex_matrix_from_canonical_60_to_current_basis(canonical, str(angle_tag) if lattice_class == "hexagonal-like" else None)
    applied, det = validate_matrix2d(applied)
    convention = f"named hex cell: canonical_hex_60 -> current {angle_tag} basis" if lattice_class == "hexagonal-like" else "named current_basis_direct"
    preview = preview_surface_supercell(structure, canonical, applied, convention=convention)
    return {
        "enabled": True,
        "mode": "named_surface_cell",
        "label": label,
        "matrix2d": applied,
        "standard_matrix2d": canonical,
        "input_matrix2d": canonical,
        "input_convention": convention,
        "determinant": det,
        "surface_lattice": info,
        "preview": preview,
    }


def build_reference_slab_for_supercell(conv_structure: Any, hkl: tuple[int, int, int], vacuum: float, bottom_surface_z: float) -> Any:
    candidates = get_termination_candidates(conv_structure, hkl, probe_layers=3, vacuum=vacuum)
    if not candidates:
        raise ValueError(f"Cannot build a reference 1x1 slab for surface {hkl_to_str(hkl)}.")
    slab = make_single_slab(conv_structure, hkl, layers=3, shift=float(candidates[0]["shift"]), vacuum=vacuum)
    return orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=vacuum, bottom_surface_z=bottom_surface_z)


def resolve_supercell_info(
    conv_structure: Any,
    hkl: tuple[int, int, int],
    mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    vacuum: float = 12.0,
    bottom_surface_z: float = 2.0,
) -> dict[str, Any]:
    normalized = (mode or "none").lower()
    if normalized in {"none", "no", "1x1"}:
        return {"enabled": False, "mode": "none", "label": "1x1", "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "determinant": 1}
    if normalized == "diagonal":
        if diagonal is None:
            raise ValueError("diagonal supercell mode requires n1,n2.")
        n1, n2 = int(diagonal[0]), int(diagonal[1])
        if n1 <= 0 or n2 <= 0:
            raise ValueError("diagonal supercell values must be positive.")
        m, det = validate_matrix2d([[n1, 0], [0, n2]])
        ref = build_reference_slab_for_supercell(conv_structure, hkl, vacuum=vacuum, bottom_surface_z=bottom_surface_z)
        preview = preview_surface_supercell(ref, m, m, convention="current_basis_direct (diagonal)")
        return {"enabled": True, "mode": "diagonal", "label": f"{n1}x{n2}", "matrix2d": m, "standard_matrix2d": m, "input_matrix2d": m, "input_convention": "current_basis_direct (diagonal)", "determinant": det, "preview": preview}
    if normalized == "matrix2d":
        if matrix2d is None:
            raise ValueError("matrix2d supercell mode requires a 2x2 matrix.")
        ref = build_reference_slab_for_supercell(conv_structure, hkl, vacuum=vacuum, bottom_surface_z=bottom_surface_z)
        lattice_info = classify_surface_2d_lattice(ref)
        standard = np.array(matrix2d, dtype=int)
        applied = convert_hex_matrix_from_canonical_60_to_current_basis(standard, lattice_info["angle_tag"] if lattice_info["type"] == "hexagonal-like" else None)
        applied, det = validate_matrix2d(applied)
        convention = "canonical_hex_60" if lattice_info["type"] == "hexagonal-like" else "current_basis_direct"
        if lattice_info["type"] == "hexagonal-like" and lattice_info["angle_tag"] == "120":
            convention = "canonical_hex_60 -> current 120 basis"
        preview = preview_surface_supercell(ref, standard, applied, convention=convention)
        return {
            "enabled": True,
            "mode": "matrix2d",
            "label": "matrix",
            "matrix2d": applied,
            "standard_matrix2d": standard,
            "input_matrix2d": standard,
            "input_convention": convention,
            "determinant": det,
            "surface_lattice": lattice_info,
            "preview": preview,
        }
    if normalized == "named_surface_cell":
        if not named_choice:
            raise ValueError("named_surface_cell mode requires a named cell choice.")
        ref = build_reference_slab_for_supercell(conv_structure, hkl, vacuum=vacuum, bottom_surface_z=bottom_surface_z)
        return resolve_named_supercell(ref, named_choice)
    raise ValueError(f"Unknown supercell mode: {mode}")


def apply_surface_supercell_2d_matrix(slab: Any, matrix2d: Any) -> Any:
    m = np.array(matrix2d, dtype=int)
    slab = slab.copy()
    slab.make_supercell(np.array([[int(m[0, 0]), int(m[0, 1]), 0], [int(m[1, 0]), int(m[1, 1]), 0], [0, 0, 1]], dtype=int))
    return slab


def format_supercell_dir_label(supercell_info: dict[str, Any]) -> str:
    m = np.array(supercell_info["matrix2d"], dtype=int)
    label = str(supercell_info.get("label") or "matrix")
    if supercell_info.get("mode") == "matrix2d":
        label = "matrix"
    return f"{label}_M_{m[0,0]}_{m[0,1]}_{m[1,0]}_{m[1,1]}"


def orthogonalize_slab_cell_and_set_vacuum(structure: Any, vacuum_thickness: float = 12.0, bottom_surface_z: float = 2.0) -> Any:
    _, Lattice, Structure, *_ = _require_pymatgen()
    s = structure.copy()
    lat = np.array(s.lattice.matrix, dtype=float)
    a_vec, b_vec, c_vec = lat[0], lat[1], lat[2]
    ex = a_vec / np.linalg.norm(a_vec)
    normal = np.cross(a_vec, b_vec)
    norm_n = np.linalg.norm(normal)
    if norm_n < 1e-10:
        raise ValueError("Slab a and b vectors are nearly collinear.")
    ez = normal / norm_n
    ey = np.cross(ez, ex)
    ey = ey / np.linalg.norm(ey)
    a_p = np.array([np.dot(a_vec, ex), np.dot(a_vec, ey), np.dot(a_vec, ez)])
    b_p = np.array([np.dot(b_vec, ex), np.dot(b_vec, ey), np.dot(b_vec, ez)])
    c_p = np.array([np.dot(c_vec, ex), np.dot(c_vec, ey), np.dot(c_vec, ez)])
    a2 = np.array([[a_p[0], b_p[0]], [a_p[1], b_p[1]]], dtype=float)
    if abs(float(np.linalg.det(a2))) < 1e-12:
        raise ValueError("Slab in-plane lattice is singular.")
    p, q = np.linalg.solve(a2, np.array([c_p[0], c_p[1]], dtype=float))
    frac_old = np.array([site.frac_coords for site in s.sites], dtype=float)
    frac_sheared = frac_old.copy()
    frac_sheared[:, 0] += frac_old[:, 2] * p
    frac_sheared[:, 1] += frac_old[:, 2] * q
    c_z_tmp = abs(float(c_p[2]))
    if c_z_tmp < 1e-8:
        cart_old = np.array([site.coords for site in s.sites], dtype=float)
        cart_new = np.column_stack([cart_old @ ex, cart_old @ ey, cart_old @ ez])
        c_z_tmp = max(float(cart_new[:, 2].max() - cart_new[:, 2].min()) + vacuum_thickness, vacuum_thickness + 1.0)
    lattice_tmp = Lattice(np.array([[a_p[0], a_p[1], 0.0], [b_p[0], b_p[1], 0.0], [0.0, 0.0, c_z_tmp]]))
    tmp = Structure(lattice_tmp, [site.species for site in s.sites], frac_sheared, coords_are_cartesian=False, to_unit_cell=False)
    cart_tmp = np.array([site.coords for site in tmp.sites], dtype=float)
    z_min = float(cart_tmp[:, 2].min())
    z_max = float(cart_tmp[:, 2].max())
    cart_tmp[:, 2] += bottom_surface_z - z_min
    final = Structure(
        Lattice(np.array([[a_p[0], a_p[1], 0.0], [b_p[0], b_p[1], 0.0], [0.0, 0.0, z_max - z_min + vacuum_thickness]])),
        [site.species for site in tmp.sites],
        cart_tmp,
        coords_are_cartesian=True,
        to_unit_cell=False,
    )
    return wrap_xy_to_unit_cell(final)


def wrap_xy_to_unit_cell(structure: Any) -> Any:
    _, _, Structure, *_ = _require_pymatgen()
    frac = np.array([site.frac_coords for site in structure.sites], dtype=float)
    frac[:, 0] = frac[:, 0] % 1.0
    frac[:, 1] = frac[:, 1] % 1.0
    return Structure(structure.lattice, [site.species for site in structure.sites], frac, coords_are_cartesian=False, to_unit_cell=False)


def assign_layer_indices_by_z(structure: Any, z_tol: float = LAYER_Z_TOL) -> tuple[dict[int, int], int]:
    if len(structure.sites) == 0:
        return {}, 0
    z_sorted = sorted((i, float(site.coords[2])) for i, site in enumerate(structure.sites))
    groups: list[list[tuple[int, float]]] = [[z_sorted[0]]]
    for item in z_sorted[1:]:
        if abs(item[1] - groups[-1][-1][1]) <= z_tol:
            groups[-1].append(item)
        else:
            groups.append([item])
    atom_to_layer: dict[int, int] = {}
    for layer_idx, group in enumerate(groups, start=1):
        for atom_idx, _ in group:
            atom_to_layer[atom_idx] = layer_idx
    return atom_to_layer, len(groups)


def get_selective_dynamics_flags(structure: Any, fixed_bottom_layers: int, z_tol: float = LAYER_Z_TOL) -> list[list[bool]]:
    if fixed_bottom_layers <= 0:
        return [[True, True, True] for _ in structure.sites]
    atom_to_layer, _ = assign_layer_indices_by_z(structure, z_tol=z_tol)
    return [[False, False, False] if atom_to_layer[i] <= fixed_bottom_layers else [True, True, True] for i in range(len(structure.sites))]


def reorder_structure_by_element_and_z(structure: Any, element_order: list[str], selective_dynamics: list[list[bool]] | None = None) -> tuple[Any, list[list[bool]] | None]:
    _, _, Structure, *_ = _require_pymatgen()
    grouped: dict[str, list[dict[str, Any]]] = {element: [] for element in element_order}
    others: list[dict[str, Any]] = []
    for idx, site in enumerate(structure.sites):
        item = {"old_index": idx, "species": site.species, "frac_coords": site.frac_coords, "cart_z": site.coords[2], "symbol": site.specie.symbol}
        grouped.get(site.specie.symbol, others).append(item)
    for items in grouped.values():
        items.sort(key=lambda item: item["cart_z"], reverse=True)
    others.sort(key=lambda item: (item["symbol"], -item["cart_z"]))
    new_species: list[Any] = []
    new_frac: list[Any] = []
    new_sd: list[list[bool]] = []
    for element in element_order:
        for item in grouped[element]:
            new_species.append(item["species"])
            new_frac.append(item["frac_coords"])
            if selective_dynamics is not None:
                new_sd.append(selective_dynamics[item["old_index"]])
    for item in others:
        new_species.append(item["species"])
        new_frac.append(item["frac_coords"])
        if selective_dynamics is not None:
            new_sd.append(selective_dynamics[item["old_index"]])
    reordered = Structure(structure.lattice, new_species, new_frac, coords_are_cartesian=False, to_unit_cell=False)
    return reordered, new_sd if selective_dynamics is not None else None


def check_surface_primitive_xy(structure: Any, top_n_layers: int = 3, z_tol: float = LAYER_Z_TOL, xy_tol: float = 1e-3, max_denominator: int = 4) -> tuple[bool, str]:
    atom_to_layer, n_layers = assign_layer_indices_by_z(structure, z_tol=z_tol)
    if n_layers == 0:
        return True, "no_atoms"
    selected_layers = set(range(max(max(atom_to_layer.values()) - top_n_layers + 1, 1), max(atom_to_layer.values()) + 1))
    selected = [i for i in range(len(structure.sites)) if atom_to_layer[i] in selected_layers]
    if len(selected) <= 1:
        return True, "too_few_atoms_to_check"
    frac = np.array([structure[i].frac_coords for i in selected], dtype=float)
    ref = [(structure[i].specie.symbol, atom_to_layer[i], frac[j, 0] % 1.0, frac[j, 1] % 1.0) for j, i in enumerate(selected)]

    def has_match(symbol: str, layer: int, tx: float, ty: float) -> bool:
        for symbol2, layer2, fx, fy in ref:
            if symbol != symbol2 or layer != layer2:
                continue
            dx = min(abs(tx - fx), 1.0 - abs(tx - fx))
            dy = min(abs(ty - fy), 1.0 - abs(ty - fy))
            if dx < xy_tol and dy < xy_tol:
                return True
        return False

    seen: set[tuple[float, float]] = set()
    for den in range(2, max_denominator + 1):
        for m in range(den):
            for n in range(den):
                if m == 0 and n == 0:
                    continue
                du, dv = m / den, n / den
                key = (round(du, 8), round(dv, 8))
                if key in seen:
                    continue
                seen.add(key)
                ok = True
                for idx, atom_index in enumerate(selected):
                    tx = (frac[idx, 0] + du) % 1.0
                    ty = (frac[idx, 1] + dv) % 1.0
                    if not has_match(structure[atom_index].specie.symbol, atom_to_layer[atom_index], tx, ty):
                        ok = False
                        break
                if ok:
                    return False, f"found_smaller_inplane_translation=({du:.6f},{dv:.6f})"
    return True, "no_smaller_inplane_translation_found"


def write_surface_structure_files(workdir: Path, structure: Any, selective_dynamics: list[list[bool]] | None = None) -> Path:
    *_, CifWriter, Poscar, XYZ, _ = _require_pymatgen()
    workdir.mkdir(parents=True, exist_ok=True)
    poscar_path = workdir / "POSCAR"
    Poscar(structure, selective_dynamics=selective_dynamics).write_file(str(poscar_path))
    XYZ(structure).write_file(str(workdir / "slab.xyz"))
    CifWriter(structure).write_file(str(workdir / "slab.cif"))
    return poscar_path


def write_layer_visualization_files(workdir: Path, structure: Any, selective_dynamics: list[list[bool]], z_tol: float = LAYER_Z_TOL) -> tuple[Path, Path]:
    atom_to_layer, _ = assign_layer_indices_by_z(structure, z_tol=z_tol)
    cart = np.array([site.coords for site in structure.sites], dtype=float)
    txt = workdir / "layer_info.txt"
    with txt.open("w", encoding="utf-8") as handle:
        handle.write("# index  element   x(Ang)       y(Ang)       z(Ang)       layer_from_bottom   fixed\n")
        for i, site in enumerate(structure.sites):
            fixed = 0 if all(selective_dynamics[i]) else 1
            handle.write(f"{i+1:5d}  {site.specie.symbol:>3s}  {cart[i,0]:12.6f}  {cart[i,1]:12.6f}  {cart[i,2]:12.6f}  {atom_to_layer[i]:6d}  {fixed:3d}\n")
    xyz = workdir / "slab_layer_check.xyz"
    with xyz.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(structure.sites)}\n")
        handle.write("Properties=species:S:1:pos:R:3:layer:I:1:fixed:I:1\n")
        for i, site in enumerate(structure.sites):
            fixed = 0 if all(selective_dynamics[i]) else 1
            handle.write(f"{site.specie.symbol} {cart[i,0]:.8f} {cart[i,1]:.8f} {cart[i,2]:.8f} {atom_to_layer[i]} {fixed}\n")
    return txt, xyz


def write_surface_metadata(workdir: Path, payload: dict[str, Any]) -> Path:
    meta = workdir / "surface_info.txt"
    with meta.open("w", encoding="utf-8") as handle:
        for key, value in payload.items():
            handle.write(f"{key} = {value}\n")
    write_workflow_json(workdir / "workflow.json", payload)
    return meta


def surface_case_record(workdir: Path) -> dict[str, Any]:
    """Read the provenance of a surface case without following companion file symlinks."""
    path = workdir / 'workflow.json'
    if path.is_symlink() or not path.is_file():
        return {}
    try:
        value = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def surface_case_matches(record: dict[str, Any], expected: dict[str, Any]) -> bool:
    fingerprint = record.get('bulk_structure_fingerprint')
    parent = fingerprint == expected.get('bulk_structure_fingerprint') if fingerprint else (
        record.get('source_poscar') == expected.get('source_poscar'))
    return bool(record and parent and all(record.get(key) == expected.get(key) for key in
                ('surface_hkl', 'termination_index', 'requested_layers', 'supercell_matrix2d')))


def inspect_surface_case(workdir: Path, record: dict[str, Any]) -> dict[str, Any]:
    """Return geometric facts of a valid saved slab. An empty folder or a partial write is not a saved slab."""
    poscar = workdir / 'POSCAR'
    if not record.get('actual_detected_layers') or poscar.is_symlink() or not poscar.is_file():
        return {}
    keys = ('actual_detected_layers', 'n_atoms', 'vacuum_gap_A', 'lattice_a', 'lattice_b', 'lattice_c',
            'fixed_bottom_layers', 'surface_hkl_generation', 'slab_generation_cell')
    geometry = {key: record[key] for key in keys if key in record}
    try:
        if record.get('poscar_sha256') and record['poscar_sha256'] == hashlib.sha256(poscar.read_bytes()).hexdigest():
            return geometry
        from pymatgen.io.vasp import Poscar
        document = Poscar.from_file(poscar, check_for_potcar=False)
        slab = document.structure
        mapping, layers = assign_layer_indices_by_z(slab)
        if not len(slab) or layers != record['actual_detected_layers']:
            return {}
        vacuum = validate_vacuum_axis_for_structure(slab, 'c')
        flags = document.selective_dynamics
        fixed_bottom = 0
        if flags is not None:
            free_layers = {mapping[index] for index, flags_i in enumerate(flags) if any(flags_i)}
            fixed_bottom = min(free_layers, default=max(mapping.values()) + 1) - min(mapping.values())
        geometry.update(actual_detected_layers=layers, n_atoms=len(slab), vacuum_gap_A=vacuum['vacuum_gap_A'],
                        fixed_bottom_layers=fixed_bottom, **{f'lattice_{axis}': f'{length:.6f}'
                        for axis, length in zip('abc', slab.lattice.abc)})
    except (ValueError, OSError, IndexError, TypeError):
        return {}
    return geometry


def surface_case_receipt(workdir: Path) -> dict[str, Any]:
    path = workdir / 'submit_info.json'
    if path.is_symlink():
        return {'status': 'unknown_receipt'}
    if path.is_file():
        try:
            payload = json.loads(path.read_text(encoding='utf-8'))
            if isinstance(payload, dict):
                return payload
        except (OSError, ValueError):
            pass
        return {'status': 'unknown_receipt'}
    return {}


def surface_case_has_calculation(workdir: Path, record: dict[str, Any], receipt: dict[str, Any]) -> bool:
    return bool(record.get('job_id') or receipt.get('job_id') or record.get('status') == 'submitted' or
                receipt.get('status') in {'submitted', 'unknown_receipt'} or
                any((workdir / name).exists() for name in ('OUTCAR', 'CONTCAR', 'OSZICAR', 'vasprun.xml', 'cal.out')))


def _publish_surface_case(stage: Path, workdir: Path) -> None:
    if not workdir.exists():
        stage.rename(workdir)
        return
    if workdir.is_symlink() or not workdir.is_dir():
        raise ValueError('The slab destination is not an ordinary directory.')
    # Commit the record last so it describes the POSCAR that has been published.
    for file in sorted(stage.iterdir(), key=lambda path: path.name == 'workflow.json'):
        os.replace(file, workdir / file.name)


def init_slab_summary(csv_path: Path) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "path",
                "source_poscar",
                "surface_hkl",
                "surface_hkl_conventional",
                "surface_hkl_generation",
                "termination_index",
                "termination_top",
                "termination_bottom",
                "requested_layers",
                "actual_detected_layers",
                "slab_generation_cell",
                "slab_generation_bulk_atoms",
                "supercell_label",
                "supercell_mode",
                "supercell_matrix2d",
                "fixed_bottom_layers",
                "submitted",
                "n_atoms",
                "lattice_a",
                "lattice_b",
                "lattice_c",
                "primitive_surface_check",
                "primitive_surface_note",
            ]
        )


def append_slab_summary(csv_path: Path, row: dict[str, Any]) -> None:
    with csv_path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                row.get("workdir"),
                row.get("source_poscar"),
                row.get("surface_hkl"),
                row.get("surface_hkl_conventional"),
                row.get("surface_hkl_generation"),
                row.get("termination_index"),
                row.get("termination_top"),
                row.get("termination_bottom"),
                row.get("requested_layers"),
                row.get("actual_detected_layers"),
                row.get("slab_generation_cell"),
                row.get("slab_generation_bulk_atoms"),
                row.get("supercell_label"),
                row.get("supercell_mode"),
                row.get("supercell_matrix2d"),
                row.get("fixed_bottom_layers"),
                row.get("submitted"),
                row.get("n_atoms"),
                row.get("lattice_a"),
                row.get("lattice_b"),
                row.get("lattice_c"),
                row.get("primitive_surface_check"),
                row.get("primitive_surface_note"),
            ]
        )


def generate_surface_slabs(
    project: Project,
    poscar: str | Path,
    max_miller: int = 3,
    surfaces: str | list[str] | list[tuple[int, int, int]] = "all",
    layers: str | list[int] = "6",
    terminations: str | list[int] = "all",
    symprec: float = DEFAULT_SYMPREC,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_resolver: Callable[[tuple[int, int, int], Any], dict[str, Any]] | None = None,
    fixed_bottom_layers: int = 0,
    slab_generation_cell: str = SLAB_CELL_PRIMITIVE,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    output_root: str | Path | None = None,
    bulk_source_metadata: dict[str, Any] | None = None,
    skip_existing: bool = True,
    reset_summary: bool = True,
) -> dict[str, Any]:
    _, _, Structure, _, _, CifWriter, Poscar, XYZ, _ = _require_pymatgen()
    source = resolve_project_path(project, poscar)
    if not source.is_file():
        raise FileNotFoundError(f"POSCAR not found: {source}")
    bulk_source = {
        "bulk_source_type": "raw_input",
        "optimized_bulk_method": "",
        "optimized_bulk_manifest": "",
    }
    if bulk_source_metadata:
        bulk_source.update({str(key): value for key, value in bulk_source_metadata.items()})
    layer_values = parse_layer_spec(layers) if isinstance(layers, str) else [int(x) for x in layers]
    if fixed_bottom_layers < 0:
        raise ValueError("fixed_bottom_layers cannot be negative.")
    vacuum = project.config.vacuum_thickness
    bottom_surface_z = project.config.bottom_surface_z
    profile_spacing = project.config.vasp_profiles.get("surface_relax", {}).get("kspacing", project.config.kspacing_surface)
    spacing = float(kspacing if kspacing is not None else profile_spacing)
    original = Structure.from_file(str(source))
    source_fingerprint = structure_fingerprint(original)
    element_order = get_poscar_element_order(source)
    conv_structure, prim_structure, symm_info = standardize_bulk_structure(original, symprec=symprec)
    slab_cell_mode = normalize_slab_generation_cell(slab_generation_cell)
    slab_bulk_structure = select_slab_generation_structure(original, conv_structure, prim_structure, slab_cell_mode)
    primitive_slab = slab_cell_mode == SLAB_CELL_PRIMITIVE
    selection = surfaces.strip().lower() if isinstance(surfaces, str) else 'manual'
    if selection == 'typical':
        miller_mode = 'typical'
        chosen_hkls = typical_miller_indices(conv_structure, symm_info['crystal_system'], symprec)
    elif selection == 'all':
        miller_mode = 'enumerated'
        miller_payload = inequivalent_miller_indices(source, max_miller=max_miller, symprec=symprec)
        chosen_hkls = [tuple(hkl) for hkl in miller_payload['hkls']]
    else:
        miller_mode = 'manual'
        chosen_hkls = parse_surface_selection(surfaces)
    out_root = resolve_project_path(project, output_root, default=project.path("generated", "surface")) if output_root else project.path("generated", "surface")
    out_root.mkdir(parents=True, exist_ok=True)
    summary_csv = out_root / "slab_summary.csv"
    if (reset_summary and not (skip_existing and summary_csv.exists())) or not summary_csv.exists():
        init_slab_summary(summary_csv)
    bulk_dir = out_root / "bulk_standardized"
    bulk_dir.mkdir(exist_ok=True)
    Poscar(conv_structure).write_file(str(bulk_dir / "POSCAR_conventional"))
    Poscar(prim_structure).write_file(str(bulk_dir / "POSCAR_primitive"))
    CifWriter(conv_structure).write_file(str(bulk_dir / "bulk_standardized_conventional.cif"))
    CifWriter(prim_structure).write_file(str(bulk_dir / "bulk_standardized_primitive.cif"))
    try:
        XYZ(conv_structure).write_file(str(bulk_dir / "bulk_standardized_conventional.xyz"))
        XYZ(prim_structure).write_file(str(bulk_dir / "bulk_standardized_primitive.xyz"))
    except Exception:
        pass

    scheduler = make_scheduler(project.config)
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    generation_labels: list[str] = []
    created = skipped = submitted_count = 0
    for hkl in chosen_hkls:
        try:
            hkl_generation = resolve_generation_hkl(hkl, conv_structure, slab_bulk_structure, slab_cell_mode)
            generation_labels.append(hkl_to_str(hkl_generation))
            candidates = get_termination_candidates(
                slab_bulk_structure,
                hkl_generation,
                probe_layers=8,
                vacuum=vacuum,
                primitive=primitive_slab,
            )
            selected_terms = parse_termination_selection(terminations, candidates)
            if supercell_resolver is not None:
                supercell_info = supercell_resolver(hkl_generation, slab_bulk_structure)
            else:
                supercell_info = resolve_supercell_info(slab_bulk_structure, hkl_generation, mode=supercell_mode, diagonal=diagonal, matrix2d=matrix2d, named_choice=named_choice, vacuum=vacuum, bottom_surface_z=bottom_surface_z)
        except Exception as exc:
            errors.append({"surface_hkl": hkl_to_str(hkl), "error": str(exc)})
            continue
        for term in selected_terms:
            for layer_count in layer_values:
                hkl_name = hkl_to_str(hkl)
                family_label = surface_family_dir_name(original, hkl_name, symm_info)
                family_dir = _surface_family_dir(out_root, family_label, source_fingerprint)
                family_dir.mkdir(parents=True, exist_ok=True)
                write_workflow_json(
                    family_dir / "surface_family.json",
                    {
                        "material_formula": original.composition.reduced_formula,
                        "surface_hkl": hkl_name,
                        "bulk_space_group_symbol": symm_info["space_group_symbol"],
                        "bulk_space_group_number": symm_info["space_group_number"],
                        "bulk_structure_fingerprint": source_fingerprint,
                    },
                )
                workdir = family_dir / f"termination_{term['index']}" / f"{layer_count}_layers" / format_supercell_dir_label(supercell_info)
                row: dict[str, Any] = {
                    "source_poscar": str(source),
                    "material_formula": original.composition.reduced_formula,
                    "surface_family": family_dir.name,
                    "bulk_structure_fingerprint": source_fingerprint,
                    **bulk_source,
                    "surface_hkl": hkl_name,
                    "surface_hkl_conventional": hkl_name,
                    "surface_hkl_generation": hkl_to_str(hkl_generation),
                    "termination_index": term["index"],
                    "termination_top": term["top_formula"],
                    "termination_bottom": term["bottom_formula"],
                    "requested_layers": layer_count,
                    "slab_generation_cell": slab_cell_mode,
                    "slab_generation_bulk_atoms": len(slab_bulk_structure),
                    "supercell_label": supercell_info["label"],
                    "supercell_mode": supercell_info["mode"] if supercell_info.get("enabled") else "none",
                    "supercell_matrix2d": matrix_label(np.array(supercell_info["matrix2d"], dtype=int)),
                    "fixed_bottom_layers": fixed_bottom_layers,
                    "workdir": str(workdir),
                }
                try:
                    if workdir.is_symlink() or not workdir.resolve().is_relative_to(out_root.resolve()):
                        raise ValueError('算例路径指向输出目录以外的位置。')
                    existing = surface_case_record(workdir)
                    if existing and not surface_case_matches(existing, row):
                        raise ValueError('算例目录已有不同来源或不同晶面的记录，请选用另一个输出目录。')
                    geometry = inspect_surface_case(workdir, existing)
                    receipt = surface_case_receipt(workdir)
                    protected = surface_case_has_calculation(workdir, existing, receipt)
                    if geometry and (skip_existing or protected):
                        row.update(geometry, status='skipped_existing')
                        skipped += 1
                        rows.append(row)
                        continue
                    if protected:
                        raise ValueError('该目录已有作业回执或计算结果，无法安全重建。')
                    slab = make_single_slab(
                        slab_bulk_structure,
                        hkl_generation,
                        layers=layer_count,
                        shift=float(term["shift"]),
                        vacuum=vacuum,
                        primitive=primitive_slab,
                    )
                    ref_for_preview = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=vacuum, bottom_surface_z=bottom_surface_z)
                    assert_supercell_matches_preview(ref_for_preview, supercell_info["matrix2d"], supercell_info.get("preview"))
                    slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
                    slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=vacuum, bottom_surface_z=bottom_surface_z)
                    selective_dynamics = get_selective_dynamics_flags(slab, fixed_bottom_layers=fixed_bottom_layers)
                    slab, selective_dynamics = reorder_structure_by_element_and_z(slab, element_order=element_order, selective_dynamics=selective_dynamics)
                    vacuum_info = validate_vacuum_axis_for_structure(slab, "c")
                    _, actual_layers = assign_layer_indices_by_z(slab)
                    primitive_ok, primitive_note = check_surface_primitive_xy(slab)
                    generated_row = {
                            **row,
                            "status": "created",
                            "job_id": "",
                            "submitted": False,
                            "actual_detected_layers": actual_layers,
                            "fixed_bottom_layers": min(fixed_bottom_layers, actual_layers),
                            "n_atoms": len(slab.sites),
                            "lattice_a": f"{slab.lattice.abc[0]:.6f}",
                            "lattice_b": f"{slab.lattice.abc[1]:.6f}",
                            "lattice_c": f"{slab.lattice.abc[2]:.6f}",
                            "vacuum_axis": "c",
                            "vacuum_gap_A": float(vacuum_info["vacuum_gap_A"]),
                            "vacuum_gap_by_axis_A": vacuum_info["vacuum_gap_by_axis_A"],
                            "vacuum_axis_source": "generated_surface",
                            "primitive_surface_check": primitive_ok,
                            "primitive_surface_note": primitive_note,
                    }
                    metadata = {
                        **generated_row,
                        "space_group_symbol": symm_info["space_group_symbol"],
                        "space_group_number": symm_info["space_group_number"],
                        "crystal_system": symm_info["crystal_system"],
                        "lattice_type": symm_info["lattice_type"],
                        "symprec": symprec,
                        "slab_generation_cell": slab_cell_mode,
                        "slab_generation_bulk_atoms": len(slab_bulk_structure),
                        "input_bulk_atoms": len(original),
                        "primitive_standard_bulk_atoms": len(prim_structure),
                        "conventional_standard_bulk_atoms": len(conv_structure),
                        "termination_shift": term["shift"],
                        "vacuum_A": vacuum,
                        "bottom_surface_target_z_A": bottom_surface_z,
                        "surface_lattice": supercell_info.get("surface_lattice", ""),
                        "standard_supercell_matrix2d": matrix_label(np.array(supercell_info.get("standard_matrix2d", supercell_info["matrix2d"]), dtype=int)),
                        "supercell_preview": supercell_info.get("preview", ""),
                    }
                    workdir.parent.mkdir(parents=True, exist_ok=True)
                    with TemporaryDirectory(prefix='.surface-case-', dir=workdir.parent) as temporary:
                        stage = Path(temporary)
                        generated_poscar = write_surface_structure_files(stage, slab, selective_dynamics=selective_dynamics)
                        write_layer_visualization_files(stage, slab, selective_dynamics=selective_dynamics or [])
                        prepare_vasp_package(stage, generated_poscar, project.config, profile='surface_relax', queue=queue,
                                             overwrite=True, prepare_potcar=prepare_potcar, prepare_lsf=prepare_lsf,
                                             kspacing=kspacing, expected_vacuum_axis='c',
                                             incar_extra={'SYSTEM': f'{original.composition.reduced_formula}_{hkl_name}'})
                        metadata['poscar_sha256'] = hashlib.sha256(generated_poscar.read_bytes()).hexdigest()
                        write_surface_metadata(stage, metadata)
                        _publish_surface_case(stage, workdir)
                    row.update(generated_row)
                    if submit:
                        submission = scheduler.submit(workdir)
                        row.update(status=submission.status, job_id=submission.job_id, submitted=True)
                        write_surface_metadata(workdir, {**metadata, **row})
                        submitted_count += 1
                    append_slab_summary(summary_csv, row)
                    created += 1
                    rows.append(row)
                except Exception as exc:
                    row["status"] = "failed"
                    row["error"] = str(exc)
                    if isinstance(exc, SlabLayerCountError):
                        row['error_code'] = 'layer_count_unavailable'
                        row['available_layer_counts'] = exc.available
                    errors.append(row)
                    rows.append(row)
    payload = {
        "task_type": "surface.generate_slabs",
        "source_poscar": str(source),
        **bulk_source,
        "output_root": str(out_root),
        "summary_csv": str(summary_csv),
        "miller_selection": miller_mode,
        "chosen_hkls": [hkl_to_str(hkl) for hkl in chosen_hkls],
        "chosen_generation_hkls": generation_labels,
        "slab_generation_cell": slab_cell_mode,
        "slab_generation_bulk_atoms": len(slab_bulk_structure),
        "created": created,
        "skipped_existing": skipped,
        "submitted": submitted_count,
        "rows": rows,
        "errors": errors,
    }
    write_workflow_json(out_root / "surface_generation_summary.json", payload)
    warning = _record_task_or_warning(project, "surface.generate_slabs", source.stem, "created", input_path=source, output_path=out_root, parameters=payload, metrics={"created": created, "errors": len(errors)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def summarize_generated_slabs(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    slab_root = resolve_project_path(project, root, default=project.path("generated", "surface")) if root else project.path("generated", "surface")
    summary_csv = slab_root / "slab_summary.csv"
    rows: list[dict[str, str]] = []
    if summary_csv.is_file():
        with summary_csv.open("r", newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
    poscars = sorted(str(path) for path in _canonical_surface_poscars(slab_root)) if slab_root.is_dir() else []
    by_surface: Counter[str] = Counter()
    by_supercell: Counter[str] = Counter()
    for row in rows:
        by_surface[row.get("surface_hkl", "")] += 1
        by_supercell[row.get("supercell_label", "")] += 1
    payload = {
        "task_type": "surface.summarize",
        "root": str(slab_root),
        "summary_csv": str(summary_csv) if summary_csv.is_file() else "",
        "summary_rows": len(rows),
        "poscar_count": len(poscars),
        "by_surface": dict(by_surface),
        "by_supercell": dict(by_supercell),
        "poscars": poscars,
    }
    write_workflow_json(slab_root / "surface_slab_summary.json", payload)
    return payload


def _surface_metadata_from_workdir(workdir: Path) -> dict[str, Any]:
    workflow_json = workdir / "workflow.json"
    if workflow_json.is_file():
        try:
            data = json.loads(workflow_json.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                data["_metadata_source"] = "workflow.json"
                return data
        except Exception:
            pass
    parts = workdir.parts
    metadata: dict[str, Any] = {
        "surface_hkl": "",
        "termination_index": "",
        "requested_layers": "",
        "supercell_label": workdir.name,
        "supercell_mode": "",
        "n_atoms": "",
        "_metadata_source": "directory_fallback",
    }
    try:
        metadata["requested_layers"] = workdir.parent.name.replace("_layers", "")
        metadata["termination_index"] = workdir.parent.parent.name.replace("termination_", "")
        family_name = workdir.parent.parent.parent.name
        family_info = workdir.parent.parent.parent / "surface_family.json"
        if family_info.is_file():
            family_payload = json.loads(family_info.read_text(encoding="utf-8"))
            metadata["surface_hkl"] = str(family_payload.get("surface_hkl", ""))
            metadata["material_formula"] = str(family_payload.get("material_formula", ""))
            metadata["_metadata_source"] = "surface_family.json"
        else:
            metadata["surface_hkl"] = family_name.replace("surface_", "") if family_name.startswith("surface_") else ""
    except Exception:
        pass
    return metadata


def discover_generated_surface_slab_poscars(
    project: Project,
    root: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Discover only canonical SurfaceKit slab POSCAR outputs.

    The fixed canonical depth excludes bulk_standardized and other POSCAR*
    files. Both legacy ``surface_111`` and material-aware family names are read.
    """
    slab_root = (
        resolve_project_path(project, root, default=project.path("generated", "surface"))
        if root
        else project.path("generated", "surface")
    )
    if not slab_root.is_dir():
        return []
    records: list[dict[str, Any]] = []
    for poscar in _canonical_surface_poscars(slab_root):
        if not poscar.is_file():
            continue
        workdir = poscar.parent
        metadata = _surface_metadata_from_workdir(workdir)
        records.append(
            {
                "poscar": str(poscar.resolve()),
                "workdir": str(workdir.resolve()),
                "relative_workdir": str(workdir.relative_to(project.root)) if workdir.is_relative_to(project.root) else str(workdir),
                "surface_hkl": str(metadata.get("surface_hkl", "")),
                "termination_index": str(metadata.get("termination_index", "")),
                "requested_layers": str(metadata.get("requested_layers", "")),
                "supercell_label": str(metadata.get("supercell_label", workdir.name)),
                "supercell_mode": str(metadata.get("supercell_mode", "")),
                "n_atoms": metadata.get("n_atoms", ""),
                "status": str(metadata.get("status", "")),
                "metadata_source": str(metadata.get("_metadata_source", "directory_fallback")),
            }
        )
    return records


def _canonical_surface_poscars(slab_root: Path) -> list[Path]:
    if not slab_root.is_dir():
        return []
    candidates = slab_root.glob("*/termination_*/*_layers/*/POSCAR")
    return sorted((path for path in candidates if not path.parent.name.startswith('.surface-case-') and path.is_file()),
                  key=lambda path: str(path))


def _surface_result_status(workdir: Path) -> tuple[str, dict[str, Any], dict[str, Any] | None]:
    completion = classify_vasp_completion(workdir)
    status = str(completion.get("status"))
    if status == "converged":
        return "CONVERGED", completion, None
    if status == "not_started":
        return "NOT_STARTED", completion, None
    if status == "missing_inputs":
        return "MISSING_INPUTS", completion, None
    failure = classify_vasp_failure(workdir)
    failure_status = str(failure.get("status"))
    if failure_status == "FAILED":
        return "FAILED", completion, failure
    if failure_status == "CONVERGED":
        return "CONVERGED", completion, failure
    return failure_status or "RUNNING_OR_UNKNOWN", completion, failure


def analyze_generated_slab_vasp_results(
    project: Project, root: str | Path | None = None, bulk_reference: str | Path | None = None,
    *, _report_task: str | None = None,
) -> dict[str, Any]:
    """Check slab results and compare the surface excess across thicknesses."""
    from .slab_convergence import SlabSurfaceEnergies, surface_convergence_workdirs

    slab_root = resolve_project_path(project, root, default=project.path("generated", "surface")).resolve()
    reference = resolve_project_path(project, bulk_reference) if bulk_reference else None
    surface_energies = SlabSurfaceEnergies(project.root, reference)
    rows: list[dict[str, Any]] = []
    for workdir in surface_convergence_workdirs(slab_root):
        meta = _surface_metadata_from_workdir(workdir)
        status, completion, failure = _surface_result_status(workdir)
        if ((status == 'MISSING_INPUTS' and (workdir / 'OUTCAR').is_file()) or
                (status in ('MISSING_INPUTS', 'NOT_STARTED', 'RUNNING_OR_UNKNOWN') and (workdir / 'vasprun.xml').is_file())):
            from .surface_energy_reporting import inspect_analysis_result

            inspected = inspect_analysis_result(workdir, 'slab')
            if inspected['converged']:
                status, failure = 'CONVERGED', {'status': 'CONVERGED', 'reason': inspected['convergence_reason']}
        energy = extract_final_energy_from_oszicar(workdir / "OSZICAR")
        if energy is None:
            energy = extract_final_energy_from_outcar(workdir / "OUTCAR")
        missing = completion.get("missing") if isinstance(completion.get("missing"), list) else []
        row = {
            "workdir": str(workdir),
            "relative_workdir": str(workdir.relative_to(project.root)) if workdir.is_relative_to(project.root) else str(workdir),
            "surface_hkl": meta.get("surface_hkl", ""),
            "surface_hkl_generation": meta.get("surface_hkl_generation", ""),
            "termination_index": meta.get("termination_index", ""),
            "requested_layers": meta.get("requested_layers", ""),
            "actual_detected_layers": meta.get("actual_detected_layers", ""),
            "fixed_bottom_layers": meta.get("fixed_bottom_layers"),
            "formula": meta.get("material_formula", ""),
            "supercell_label": meta.get("supercell_label", workdir.name),
            "supercell_mode": meta.get("supercell_mode", ""),
            "n_atoms": meta.get("n_atoms", ""),
            "status": status,
            "completion_status": completion.get("status", ""),
            "failure_status": failure.get("status", "") if failure else "",
            "reason": (failure or completion).get("reason", ""),
            "missing_inputs": " ".join(str(item) for item in missing),
            "energy": energy,
            "has_outcar": (workdir / "OUTCAR").is_file(),
            "has_oszicar": (workdir / "OSZICAR").is_file(),
            "has_contcar": (workdir / "CONTCAR").is_file() and (workdir / "CONTCAR").stat().st_size > 0,
        }
        surface_energies.add(workdir, meta, row)
        rows.append(row)
    counts = Counter(row["status"] for row in rows)
    complete_input_count = sum(1 for row in rows if row["completion_status"] != "missing_inputs")
    converged = sorted([row for row in rows if row["status"] == "CONVERGED" and row["energy"] is not None], key=lambda row: float(row["energy"]))
    outdir = project.path("analysis", "surface_slab_results")
    if _report_task:
        outdir /= _report_task
    outdir.mkdir(parents=True, exist_ok=True)
    json_path = outdir / "surface_slab_convergence.json"
    csv_path = outdir / "surface_slab_convergence.csv"
    fieldnames = [
        "relative_workdir",
        "surface_hkl",
        "surface_hkl_generation",
        "termination_index",
        "requested_layers",
        "actual_detected_layers",
        "supercell_label",
        "supercell_mode",
        "n_atoms",
        "status",
        "energy",
        "reason",
        "missing_inputs",
        "formula",
        "fixed_bottom_layers",
        "surface_energy_series",
        "surface_energy_status",
        "surface_energy_reason",
        "area_a2",
        "energy_e0_ev",
        "energy_e0_source",
        "bulk_reference",
        "bulk_energy_ev_per_atom",
        "encut_ev",
        "bulk_encut_ev",
        "excess_energy_ev",
        "surface_energy_ev_per_a2",
        "surface_energy_j_per_m2",
        "excess_energy_ev_per_atom",
        "workdir",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    payload = {
        "task_type": "surface.analyze_slab_vasp_convergence",
        "root": str(slab_root),
        "workdir_count": len(rows),
        "complete_input_count": complete_input_count,
        "counts": dict(counts),
        "converged_sorted_by_energy": converged,
        "surface_energy": surface_energies.report(),
        "rows": rows,
        "files": {"json": str(json_path), "csv": str(csv_path)},
    }
    write_workflow_json(json_path, payload)
    return payload


def build_surface_placeholder(
    project: Project,
    poscar: str | Path,
    miller: str,
    layers: str | list[int] | None = None,
    output_name: str | None = None,
) -> dict[str, Any]:
    output_root = project.path("generated", "surface", output_name) if output_name else None
    return generate_surface_slabs(project, poscar=poscar, max_miller=max(abs(x) for x in parse_miller_index(miller)) or 1, surfaces=[parse_miller_index(miller)], layers=layers or "6", terminations="all", output_root=output_root, prepare_potcar=False)


def symmetry_placeholder(project: Project, poscar: str | Path) -> dict[str, object]:
    project.ensure_layout()
    source = resolve_project_path(project, poscar)
    out = project.path("analysis", "surface_symmetry_placeholder.json")
    payload = {
        "task_type": "surface.symmetry",
        "status": "created",
        "source_poscar": source,
        "note": "Use Surface Symmetry / Wallpaper Group migration for detailed 2D symmetry analysis.",
    }
    write_workflow_json(out, payload)
    warning = _record_task_or_warning(project, "surface.symmetry", source.name, "created", input_path=source, output_path=out, parameters=payload)
    if warning:
        payload["task_record_warning"] = warning
    return payload
