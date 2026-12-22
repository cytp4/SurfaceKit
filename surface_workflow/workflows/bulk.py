from __future__ import annotations

import csv
import hashlib
import itertools
import json
import os
import re
import shutil
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import Any, Callable

from ..parsing import parse_scale_factors, scale_label
from ..project import Project
from ..scheduler import resolve_lsf_resources
from ..summary import append_summary_csv, write_workflow_json
from ..vasp import estimate_kmesh_for_structure, normalize_kmesh, prepare_vasp_package
from .jobs import submit_vasp_workdir


SCALE_DECIMALS = 3
SCAN_DIR_RE = re.compile(r"^(?:[a-z]+_-?\d+\.\d+(?:_[a-z]+_-?\d+\.\d+)*)(?:_eos_fitted)?$")
OSZICAR_E0_RE = re.compile(r"E0=\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)")
TOTEN_RE = re.compile(r"free\s+energy\s+TOTEN\s+=\s+([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)", re.I)
BULK_KPOINTS_FIXED = "fixed_kmesh_for_scan"
BULK_KPOINTS_PER_STRUCTURE = "per_structure_kspacing"
BULK_KPOINTS_MANUAL = "manual_kmesh"
BULK_KPOINTS_MODES = {BULK_KPOINTS_FIXED, BULK_KPOINTS_PER_STRUCTURE, BULK_KPOINTS_MANUAL}


def _require_pymatgen() -> tuple[Any, Any, Any, Any, Any]:
    try:
        from pymatgen.analysis.eos import EOS
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.vasp import Poscar
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is required for Bulk Workflow. Install it with: python -m pip install pymatgen") from exc
    return Structure, Lattice, Poscar, SpacegroupAnalyzer, EOS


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


def _safe_write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def parse_workdir_name(filename: str) -> str:
    parts = filename.split("_")
    mp_index = next((i for i, part in enumerate(parts) if re.fullmatch(r"mp-\d+", part)), None)
    if mp_index is not None:
        formula = "".join(parts[mp_index + 1 :]).replace(" ", "")
        formula = re.sub(r"[^A-Za-z0-9+\-.]", "", formula) or "UNKNOWN"
        return f"{parts[mp_index]}_{formula}"
    stem = re.sub(r"^POSCAR[_-]*", "", Path(filename).stem)
    return re.sub(r"[^A-Za-z0-9+\-.]", "", stem) or "POSCAR"


def _directory_token(value: object, default: str = "unknown") -> str:
    text = str(value or default).strip().replace(" ", "")
    text = re.sub(r"[^A-Za-z0-9+\-.]", "", text)
    return text or default


def structure_fingerprint(structure: Any) -> str:
    """Return a stable identity used only when readable names collide."""
    payload = {
        "lattice": [[round(float(value), 8) for value in row] for row in structure.lattice.matrix],
        "species": [site.species_string for site in structure],
        "frac_coords": [[round(float(value), 8) for value in row] for row in structure.frac_coords],
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def bulk_generated_dir_name(structure: Any, symmetry: dict[str, Any], lattice_basis: str) -> str:
    """Build a readable generated-bulk label without a database id."""
    formula = _directory_token(structure.composition.reduced_formula, "formula")
    symbol = _directory_token(symmetry.get("space_group_symbol"), "SG")
    number = _directory_token(symmetry.get("space_group_number"), "0")
    mode = str(symmetry.get("mode") or lattice_basis).strip().lower().replace("-", "_")
    if mode in {"preserve", "preserve_input", "input", "none"}:
        cell = _optimized_bulk_cell_suffix(str(symmetry.get("cell_type_estimate", "unknown")))
        cell = "input" if cell == "unknown" else cell
    elif mode in {"primitive", "conventional", "refined"}:
        cell = mode
    else:
        cell = _directory_token(mode, "input")
    return f"{formula}_{symbol}{number}_{cell}"


def _bulk_output_directory(base: Path, manifest: str, identity: dict[str, str]) -> Path:
    """Reuse directories for the same input, keeping other calculations separate."""
    digest = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:10]
    for serial in itertools.count(1):
        stamp = f"_id{digest}" + (f"_{serial - 1}" if serial > 2 else "")
        directory = base if serial == 1 else base.with_name(base.name + stamp)
        try:
            directory.mkdir(parents=True)
            return directory
        except FileExistsError:
            try:
                previous = json.loads((directory / manifest).read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if isinstance(previous, dict) and all(previous.get(k) == v for k, v in identity.items()):
                return directory


def find_poscar_files(source: str | Path = ".", mode: str = "auto", *,
                      allowed: Callable[[Path], bool] | None = None) -> list[Path]:
    path = Path(source).resolve()
    if allowed is not None and not allowed(path):
        raise ValueError("POSCAR source is outside the accessible directory")
    if path.is_file():
        return [path]
    if not path.is_dir():
        raise FileNotFoundError(f"POSCAR source not found: {path}")
    normalized = mode.lower()
    direct = path / "POSCAR"
    direct_exists = direct.is_file() and (allowed is None or allowed(direct))
    if normalized == "single":
        if not direct_exists:
            raise FileNotFoundError(f"POSCAR not found: {direct}")
        return [direct]
    if normalized not in {"auto", "all"}:
        raise ValueError(f"Unknown POSCAR source mode: {mode}")
    if normalized == "auto" and direct_exists:
        return [direct]
    if allowed is None:
        files = sorted(p for p in path.rglob("POSCAR*") if p.is_file())
    else:
        candidates = []
        for directory, folders, names in os.walk(path):
            parent = Path(directory)
            folders[:] = [name for name in folders if allowed(parent / name)]
            for name in names:
                candidate = parent / name
                if name.startswith("POSCAR") and allowed(candidate) and candidate.is_file():
                    candidates.append(candidate)
        files = sorted(candidates)
    if not files:
        raise FileNotFoundError(f"No POSCAR* files found in {path}")
    return files


def estimate_cell_type(num_atoms: int, primitive_atoms: int | str, conventional_atoms: int | str) -> tuple[str, bool, bool, int | str]:
    if primitive_atoms in ("", None, 0) or conventional_atoms in ("", None, 0):
        return "unknown", False, False, ""
    primitive_n = int(primitive_atoms)
    conventional_n = int(conventional_atoms)
    multiplier: int | str = num_atoms // primitive_n if primitive_n and num_atoms % primitive_n == 0 else ""
    is_primitive = num_atoms == primitive_n
    is_conventional = num_atoms == conventional_n
    if is_primitive and is_conventional:
        return "primitive_cell+conventional_cell", True, True, multiplier
    if is_primitive:
        return "primitive_cell", True, False, multiplier
    if is_conventional:
        return "conventional_cell", False, True, multiplier
    if isinstance(multiplier, int) and multiplier > 1:
        return f"supercell_or_nonprimitive_cell_{multiplier}x_primitive", False, False, multiplier
    return "nonstandard_or_unknown_cell", False, False, multiplier


def bond_statistics(structure: Any) -> dict[str, Any]:
    distances: list[tuple[str, float]] = []
    for i in range(len(structure)):
        for j in range(i + 1, len(structure)):
            distances.append((f"{structure[i].specie}-{structure[j].specie}", float(structure.get_distance(i, j))))
    distances = sorted(distances, key=lambda item: item[1])
    positive = [value for _, value in distances if value > 1e-8]
    min_bond = min(positive) if positive else None
    cutoff = min_bond * 1.25 if min_bond else None
    neighbor_map: dict[int, list[int]] = defaultdict(list)
    if cutoff:
        for i in range(len(structure)):
            for j in range(len(structure)):
                if i != j and structure.get_distance(i, j) <= cutoff:
                    neighbor_map[i].append(j)
    angles: list[float] = []
    for center, neighbors in neighbor_map.items():
        for left, right in itertools.combinations(neighbors, 2):
            try:
                angles.append(float(structure.get_angle(left, center, right)))
            except Exception:
                pass
    return {
        "min_bond_length": min_bond,
        "max_bond_length": max(positive) if positive else None,
        "nearest_bonds": [{"pair": pair, "length": length} for pair, length in distances[:20]],
        "nearest_neighbor_cutoff": cutoff,
        "angle_count": len(angles),
        "min_angle": min(angles) if angles else None,
        "max_angle": max(angles) if angles else None,
        "mean_angle": sum(angles) / len(angles) if angles else None,
    }


POSCAR_ANALYSIS_CELL_FIELDS = {"input_cell", "primitive_cell", "conventional_cell"}


def structure_cell_details(structure: Any) -> dict[str, Any]:
    """Return JSON-friendly lattice details for one structure cell."""
    lattice = structure.lattice
    a, b, c = lattice.abc
    alpha, beta, gamma = lattice.angles
    vectors = lattice.matrix
    return {
        "formula": structure.composition.reduced_formula,
        "num_atoms": len(structure),
        "volume": float(structure.volume),
        "lattice_vectors": {
            "a": [float(value) for value in vectors[0]],
            "b": [float(value) for value in vectors[1]],
            "c": [float(value) for value in vectors[2]],
        },
        "lattice_lengths": {"a": float(a), "b": float(b), "c": float(c)},
        "lattice_angles": {"alpha": float(alpha), "beta": float(beta), "gamma": float(gamma)},
    }


def poscar_analysis_csv_fieldnames(records: list[dict[str, Any]]) -> list[str]:
    """Keep nested human-report cell details out of the legacy flat CSV."""
    return sorted({key for row in records for key in row if key not in POSCAR_ANALYSIS_CELL_FIELDS})


def _report_float(value: object, digits: int) -> str:
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return "unknown"


def format_poscar_analysis_record(record: dict[str, Any], index: int | None = None) -> str:
    """Format one POSCAR symmetry/lattice record for a human reader."""
    prefix = f"{index}. " if index is not None else ""
    lines = [f"{prefix}{record.get('poscar', '')}"]
    lines.append(
        f"formula: {record.get('reduced_formula', record.get('formula', 'unknown'))}, "
        f"atoms: {record.get('num_atoms', 'unknown')}, elements: {record.get('elements', 'unknown')}"
    )
    lines.append(
        f"space group: {record.get('space_group_symbol', 'unknown')} ({record.get('space_group_number', 'unknown')}), "
        f"crystal system: {record.get('crystal_system', 'unknown')}, lattice type: {record.get('lattice_type', 'unknown')}"
    )
    lines.append(
        f"cell type: {record.get('cell_type_estimate', 'unknown')}, "
        f"primitive atoms: {record.get('primitive_num_atoms', 'unknown')}, "
        f"conventional atoms: {record.get('conventional_num_atoms', 'unknown')}"
    )
    lines.append(f"symprec: {_report_float(record.get('symprec'), 6)}")

    sections = (
        ("Input POSCAR cell", "input_cell"),
        ("Primitive standard cell", "primitive_cell"),
        ("Conventional standard cell", "conventional_cell"),
    )
    warning = str(record.get("symmetry_warning") or "").strip()
    for label, key in sections:
        lines.extend(["", label])
        cell = record.get(key)
        if not isinstance(cell, dict):
            lines.append("  unavailable" + (f": {warning}" if warning else ""))
            continue
        vectors = cell.get("lattice_vectors") if isinstance(cell.get("lattice_vectors"), dict) else {}
        lengths = cell.get("lattice_lengths") if isinstance(cell.get("lattice_lengths"), dict) else {}
        angles = cell.get("lattice_angles") if isinstance(cell.get("lattice_angles"), dict) else {}
        lines.append(f"  formula: {cell.get('formula', 'unknown')}, atoms: {cell.get('num_atoms', 'unknown')}")
        lines.append("  lattice vectors (Å):")
        for vector_name in ("a", "b", "c"):
            vector = vectors.get(vector_name)
            if isinstance(vector, (list, tuple)) and len(vector) == 3:
                formatted = ", ".join(_report_float(value, 6) for value in vector)
                lines.append(f"    {vector_name} = [{formatted}]")
            else:
                lines.append(f"    {vector_name} = unavailable")
        lines.append(
            "  lattice lengths (Å): "
            f"a={_report_float(lengths.get('a'), 6)}, b={_report_float(lengths.get('b'), 6)}, "
            f"c={_report_float(lengths.get('c'), 6)}"
        )
        lines.append(
            "  lattice angles (degree): "
            f"alpha={_report_float(angles.get('alpha'), 3)}, beta={_report_float(angles.get('beta'), 3)}, "
            f"gamma={_report_float(angles.get('gamma'), 3)}"
        )
        lines.append(f"  volume (Å³): {_report_float(cell.get('volume'), 6)}")
    if warning:
        lines.extend(["", f"warning: {warning}"])
    return "\n".join(lines)


def format_poscar_analysis_report(records: list[dict[str, Any]], title: str, limit: int | None = None) -> str:
    """Format a complete or screen-limited POSCAR analysis report."""
    shown = records if limit is None else records[: max(0, int(limit))]
    lines = [title, "-" * len(title), f"Analyzed POSCAR files: {len(records)}"]
    for index, record in enumerate(shown, start=1):
        lines.extend(["", format_poscar_analysis_record(record, index=index)])
    if len(shown) < len(records):
        lines.extend(["", f"... {len(records) - len(shown)} more records omitted from screen output."])
    return "\n".join(lines) + "\n"


def analyze_structure_object(structure: Any, symprec: float = 0.01, *, _cells: dict | None = None, include_bonds: bool = True) -> dict[str, Any]:
    _, _, _, SpacegroupAnalyzer, _ = _require_pymatgen()
    lattice = structure.lattice
    a, b, c = lattice.abc
    alpha, beta, gamma = lattice.angles
    comp = structure.composition
    input_cell = structure_cell_details(structure)
    if _cells is not None:
        _cells["input"] = structure
    primitive_cell: dict[str, Any] | None = None
    conventional_cell: dict[str, Any] | None = None
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
        primitive = sga.get_primitive_standard_structure()
        conventional = sga.get_conventional_standard_structure()
        primitive_cell = structure_cell_details(primitive)
        conventional_cell = structure_cell_details(conventional)
        if _cells is not None:
            _cells.update(primitive=primitive, conventional=conventional)
        primitive_atoms = len(primitive)
        conventional_atoms = len(conventional)
        symmetry = {
            "space_group_symbol": sga.get_space_group_symbol(),
            "space_group_number": sga.get_space_group_number(),
            "crystal_system": sga.get_crystal_system(),
            "lattice_type": sga.get_lattice_type(),
            "primitive_num_atoms": primitive_atoms,
            "primitive_formula_reduced": primitive.composition.reduced_formula,
            "conventional_num_atoms": conventional_atoms,
            "conventional_formula_reduced": conventional.composition.reduced_formula,
            "symmetry_warning": "",
        }
    except Exception as exc:
        primitive_atoms = ""
        conventional_atoms = ""
        symmetry = {
            "space_group_symbol": "unknown",
            "space_group_number": "unknown",
            "crystal_system": "unknown",
            "lattice_type": "unknown",
            "primitive_num_atoms": "",
            "primitive_formula_reduced": "",
            "conventional_num_atoms": "",
            "conventional_formula_reduced": "",
            "symmetry_warning": str(exc),
        }
    cell_type, is_primitive, is_conventional, multiplier = estimate_cell_type(len(structure), primitive_atoms, conventional_atoms)
    return {
        "formula": comp.formula.replace(" ", ""),
        "reduced_formula": comp.reduced_formula,
        "num_atoms": len(structure),
        "elements": ",".join(str(el) for el in comp.elements),
        "lattice_a": a,
        "lattice_b": b,
        "lattice_c": c,
        "angle_alpha": alpha,
        "angle_beta": beta,
        "angle_gamma": gamma,
        "volume": structure.volume,
        "symprec": symprec,
        "cell_type_estimate": cell_type,
        "is_primitive_cell_estimate": is_primitive,
        "is_conventional_cell_estimate": is_conventional,
        "supercell_multiplier_vs_primitive": multiplier,
        "input_cell": input_cell,
        "primitive_cell": primitive_cell,
        "conventional_cell": conventional_cell,
        **symmetry,
        **(bond_statistics(structure) if include_bonds else {}),
    }


def analyze_poscars(project: Project, source: str | Path = ".", mode: str = "auto", symprec: float = 0.01, *,
                    _visualization_dir: Path | None = None,
                    _source_allowed: Callable[[Path], bool] | None = None) -> dict[str, Any]:
    files = find_poscar_files(project.root / source if not Path(source).is_absolute() else source,
                             mode=mode, allowed=_source_allowed)
    return analyze_poscar_files(project, files, symprec=symprec, _visualization_dir=_visualization_dir)


def analyze_poscar_files(project: Project, poscars: list[str | Path], symprec: float = 0.01, *,
                         _visualization_dir: Path | None = None) -> dict[str, Any]:
    Structure, _, _, _, _ = _require_pymatgen()
    records: list[dict[str, Any]] = []
    files = [Path(path) for path in poscars]
    if _visualization_dir is not None:
        from ..web.files import structure_view_data
        _visualization_dir.mkdir(parents=True, exist_ok=True)
    for index, poscar in enumerate(files):
        structure = Structure.from_file(str(poscar))
        row = {"poscar": str(poscar)}
        cells = {} if _visualization_dir is not None else None
        row.update(analyze_structure_object(structure, symprec=symprec, _cells=cells))
        if cells:
            for name, cell in cells.items():
                if len(cell) <= 3000:
                    write_workflow_json(_visualization_dir / f"{index}-{name}.json", structure_view_data(cell))
        records.append(row)
    outdir = project.path("analysis", "bulk_poscar_analysis")
    if len(files) == 1:
        source_id = hashlib.sha256(str(files[0].resolve()).encode()).hexdigest()[:10]
        label = bulk_generated_dir_name(structure, records[0], "preserve_input")
        outdir = outdir / f"{label}_id{source_id}"
    txt = outdir / "bulk_poscar_analysis.txt"
    csv_path = outdir / "bulk_poscar_analysis.csv"
    outdir.mkdir(parents=True, exist_ok=True)
    txt.write_text(format_poscar_analysis_report(records, "Bulk POSCAR symmetry / lattice analysis"), encoding="utf-8")
    _safe_write_csv(csv_path, records, poscar_analysis_csv_fieldnames(records))
    payload = {"task_type": "bulk.poscar_analyze", "count": len(records), "records": records,
               "output_dir": outdir, "files": {"text": txt, "csv": csv_path}}
    if _visualization_dir is not None:
        payload["cell_snapshots"] = True
    warning = _record_task_or_warning(project, "bulk.poscar_analyze", "bulk_poscar_analysis", "analyzed", output_path=outdir, metrics={"count": len(records)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def standardize_structure(structure: Any, mode: str = "conventional", symprec: float = 0.01) -> tuple[Any, dict[str, Any]]:
    _, _, _, SpacegroupAnalyzer, _ = _require_pymatgen()
    normalized = mode.lower()
    if normalized == "none":
        info = analyze_structure_object(structure, symprec=symprec)
        info.update({"mode": "none", "symprec": symprec})
        return structure.copy(), info
    sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
    if normalized == "conventional":
        standardized = sga.get_conventional_standard_structure()
    elif normalized == "refined":
        standardized = sga.get_refined_structure()
    elif normalized == "primitive":
        standardized = sga.get_primitive_standard_structure()
    else:
        raise ValueError(f"Unknown symmetry mode: {mode}")
    info = {
        "mode": normalized,
        "symprec": symprec,
        "space_group_symbol": sga.get_space_group_symbol(),
        "space_group_number": sga.get_space_group_number(),
        "crystal_system": sga.get_crystal_system(),
        "lattice_type": sga.get_lattice_type(),
    }
    return standardized, info


def prepare_bulk_scan_structure(structure: Any, lattice_basis: str = "preserve_input", symprec: float = 0.01) -> tuple[Any, dict[str, Any]]:
    normalized = lattice_basis.strip().lower().replace("-", "_")
    if normalized in {"preserve", "preserve_input", "input", "none"}:
        info = analyze_structure_object(structure, symprec=symprec)
        info.update({"mode": "preserve_input", "symprec": symprec})
        return structure.copy(), info
    return standardize_structure(structure, mode=normalized, symprec=symprec)


def get_independent_parameters(crystal_system: str) -> list[str]:
    cs = crystal_system.lower()
    if cs == "cubic":
        return ["a"]
    if cs in {"tetragonal", "hexagonal", "trigonal"}:
        return ["a", "c"]
    if cs == "orthorhombic":
        return ["a", "b", "c"]
    return ["iso"]


def lattice_scale_axes(crystal_system: str, isotropic: bool = False) -> tuple[str, str, str]:
    """Return the scale parameter applied to each input lattice vector."""
    cs = crystal_system.lower()
    if not isotropic:
        if cs == "cubic":
            return ("a", "a", "a")
        if cs in {"tetragonal", "hexagonal", "trigonal"}:
            return ("a", "a", "c")
        if cs == "orthorhombic":
            return ("a", "b", "c")
    return ("iso", "iso", "iso")


def build_scaled_structure_by_params(structure: Any, crystal_system: str, scale_dict: dict[str, float]) -> Any:
    _, Lattice, _, _, _ = _require_pymatgen()
    vector_scales = [scale_dict.get(key, 1.0) for key in lattice_scale_axes(crystal_system, "iso" in scale_dict)]
    new_matrix = [[float(x) * float(scale) for x in vector] for vector, scale in zip(structure.lattice.matrix, vector_scales)]
    return structure.__class__(
        lattice=Lattice(new_matrix),
        species=structure.species,
        coords=structure.frac_coords,
        coords_are_cartesian=False,
        site_properties=structure.site_properties,
        properties=structure.properties,
    )


def generate_parameter_combinations(independent_params: list[str], scale_factors: list[float]) -> list[tuple[str, dict[str, float]]]:
    combinations: list[tuple[str, dict[str, float]]] = []
    seen: set[str] = set()
    for values in itertools.product(scale_factors, repeat=len(independent_params)):
        scale_dict = dict(zip(independent_params, values))
        label = "_".join(f"{param}_{scale_dict[param]:.{SCALE_DECIMALS}f}" for param in independent_params)
        if label in seen:
            continue
        seen.add(label)
        combinations.append((label, scale_dict))
    return combinations


def _scale_values(scales: str | list[float]) -> list[float]:
    values = parse_scale_factors(scales) if isinstance(scales, str) else [float(v) for v in scales]
    labels = {f"{value:.{SCALE_DECIMALS}f}": float(f"{value:.{SCALE_DECIMALS}f}") for value in [*values, 1.0]}
    return [labels[key] for key in sorted(labels)]


def make_interpolated_scale_factors(min_value: float, max_value: float, count: int) -> list[float]:
    lo = float(min_value)
    hi = float(max_value)
    npoints = int(count)
    if lo <= 0 or hi <= 0:
        raise ValueError("Scale factor min and max must be positive numbers.")
    if hi <= lo:
        raise ValueError("Scale factor max must be greater than min.")
    if npoints < 2:
        raise ValueError("Scale factor point count must be at least 2.")
    step = (hi - lo) / (npoints - 1)
    return [float(f"{lo + step * index:.{SCALE_DECIMALS}f}") for index in range(npoints)]


def _prepare_vasp_inputs(
    project: Project,
    workdir: Path,
    poscar_path: Path,
    queue: str | None,
    nodes: int | float | None = None,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    kspacing: float | None = None,
    fixed_kmesh: tuple[int, int, int] | None = None,
    *,
    cores: int | None = None,
) -> None:
    prepare_vasp_package(
        workdir,
        poscar_path,
        project.config,
        profile="bulk_relax_isif2",
        queue=queue,
        nodes=nodes,
        cores=cores,
        overwrite=True,
        prepare_potcar=prepare_potcar,
        prepare_lsf=prepare_lsf,
        kspacing=kspacing,
        fixed_kmesh=fixed_kmesh,
        incar_extra={"SYSTEM": workdir.name},
    )


def _kmesh_for_structure(structure: Any, kspacing: float) -> tuple[int, int, int]:
    return estimate_kmesh_for_structure(structure, kspacing)


def estimate_bulk_scan_fixed_kmesh(base_structure: Any, crystal_system: str, combos: list[tuple[str, dict[str, float]]], kspacing: float) -> tuple[int, int, int]:
    meshes = [_kmesh_for_structure(build_scaled_structure_by_params(base_structure, crystal_system, scale_dict), kspacing) for _, scale_dict in combos]
    if not meshes:
        return _kmesh_for_structure(base_structure, kspacing)
    return tuple(max(mesh[index] for mesh in meshes) for index in range(3))  # type: ignore[return-value]


def _parse_kpoints_mesh(path: Path) -> tuple[int, int, int] | None:
    if not path.is_file():
        return None
    lines = [line.strip() for line in path.read_text(encoding="utf-8", errors="ignore").splitlines() if line.strip()]
    for line in lines:
        parts = line.split()
        if len(parts) >= 3:
            try:
                values = tuple(int(float(part)) for part in parts[:3])
            except ValueError:
                continue
            if all(value >= 1 for value in values):
                return values  # type: ignore[return-value]
    return None


def check_bulk_kpoints_consistency(scan_root: str | Path) -> dict[str, Any]:
    root = Path(scan_root)
    rows: list[dict[str, Any]] = []
    meshes: dict[tuple[int, int, int], list[str]] = defaultdict(list)
    for case_dir in sorted([path for path in root.iterdir() if path.is_dir() and is_scan_dir(path)], key=lambda path: path.name):
        mesh = _parse_kpoints_mesh(case_dir / "KPOINTS")
        row = {"directory": case_dir.name, "workdir": str(case_dir), "kmesh": list(mesh) if mesh else None}
        rows.append(row)
        if mesh:
            meshes[mesh].append(case_dir.name)
    unique_meshes = [{"kmesh": list(mesh), "directories": dirs} for mesh, dirs in sorted(meshes.items())]
    return {
        "consistent": len(meshes) <= 1,
        "unique_count": len(meshes),
        "unique_meshes": unique_meshes,
        "rows": rows,
        "warning": "" if len(meshes) <= 1 else "KPOINTS meshes are not identical; EOS/energy comparison may contain k-point noise.",
    }


def generate_symmetry_bulk_scan(
    project: Project,
    source: str | Path = ".",
    scales: str | list[float] = "0.98 0.99 1.00 1.01 1.02",
    mode: str = "auto",
    symmetry_mode: str = "preserve_input",
    symprec: float = 0.01,
    queue: str | None = None,
    nodes: int | float | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    kspacing: float | None = None,
    bulk_kpoints_mode: str | None = None,
    manual_kmesh: tuple[int, int, int] | list[int] | None = None,
    *,
    cores: int | None = None,
    _source_allowed: Callable[[Path], bool] | None = None,
) -> dict[str, Any]:
    source_path = Path(source)
    if not source_path.is_absolute():
        source_path = project.root / source_path
    poscars = find_poscar_files(source_path, mode=mode, allowed=_source_allowed)
    return generate_symmetry_bulk_scan_from_poscars(
        project,
        poscars,
        scales=scales,
        lattice_basis=symmetry_mode,
        symprec=symprec,
        queue=queue,
        nodes=nodes,
        cores=cores,
        submit=submit,
        prepare_potcar=prepare_potcar,
        prepare_lsf=prepare_lsf,
        kspacing=kspacing,
        bulk_kpoints_mode=bulk_kpoints_mode,
        manual_kmesh=manual_kmesh,
    )


def generate_symmetry_bulk_scan_from_poscars(
    project: Project,
    poscars: list[str | Path],
    scales: str | list[float] = "0.98 0.99 1.00 1.01 1.02",
    lattice_basis: str = "preserve_input",
    symprec: float = 0.01,
    queue: str | None = None,
    nodes: int | float | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    kspacing: float | None = None,
    bulk_kpoints_mode: str | None = None,
    manual_kmesh: tuple[int, int, int] | list[int] | None = None,
    *,
    cores: int | None = None,
) -> dict[str, Any]:
    if submit and (not prepare_potcar or not prepare_lsf):
        raise ValueError("Submitting new bulk scans requires POTCAR assembly and LSF script generation.")
    resources = asdict(resolve_lsf_resources(project.config, queue, nodes, cores=cores)) if prepare_lsf else None
    Structure, _, Poscar, _, _ = _require_pymatgen()
    poscar_paths = [Path(path).resolve() for path in poscars]
    scale_values = _scale_values(scales)
    kpoints_mode = str(bulk_kpoints_mode or project.config.bulk_scan_kpoints_mode or BULK_KPOINTS_FIXED).strip()
    if kpoints_mode not in BULK_KPOINTS_MODES:
        raise ValueError(f"Unknown bulk KPOINTS mode: {kpoints_mode}")
    fixed_manual_kmesh = normalize_kmesh(manual_kmesh) if manual_kmesh is not None else None
    if kpoints_mode == BULK_KPOINTS_MANUAL and fixed_manual_kmesh is None:
        raise ValueError("manual_kmesh mode requires a kmesh tuple, for example (4, 4, 4).")
    profile_spacing = project.config.vasp_profiles.get("bulk_relax_isif2", {}).get("kspacing", project.config.kspacing_bulk)
    effective_kspacing = None if kpoints_mode == BULK_KPOINTS_MANUAL else float(kspacing if kspacing is not None else profile_spacing)
    all_rows: list[dict[str, Any]] = []
    roots: list[str] = []
    for poscar in poscar_paths:
        original = Structure.from_file(str(poscar))
        standardized, symm_info = prepare_bulk_scan_structure(original, lattice_basis=lattice_basis, symprec=symprec)
        fingerprint = structure_fingerprint(standardized)
        root_name = bulk_generated_dir_name(standardized, symm_info, lattice_basis)
        identity = {"source_poscar": str(poscar), "source_structure_fingerprint": fingerprint}
        root = _bulk_output_directory(project.path("generated", "bulk", root_name), "scan_info.json", identity)
        source_copy = root / "POSCAR.input"
        if source_copy != poscar:
            shutil.copy2(poscar, source_copy)
        Poscar(standardized).write_file(str(root / "POSCAR"))
        crystal_system = str(symm_info.get("crystal_system", "unknown"))
        independent = get_independent_parameters(crystal_system)
        combos = generate_parameter_combinations(independent, scale_values)
        fixed_kmesh: tuple[int, int, int] | None = None
        if kpoints_mode == BULK_KPOINTS_FIXED:
            fixed_kmesh = estimate_bulk_scan_fixed_kmesh(standardized, crystal_system, combos, float(effective_kspacing))
        elif kpoints_mode == BULK_KPOINTS_MANUAL:
            fixed_kmesh = fixed_manual_kmesh
        write_workflow_json(
            root / "scan_info.json",
            {
                **identity,
                "source_poscar_copy": source_copy,
                "generated_bulk_label": root.name,
                "symmetry": symm_info,
                "independent_parameters": independent,
                "scale_factors": scale_values,
                "kspacing": effective_kspacing,
                "bulk_kpoints_mode": kpoints_mode,
                "fixed_kmesh": list(fixed_kmesh) if fixed_kmesh else None,
                "lsf_resources": resources,
            },
        )
        created = skipped = submitted = 0
        for label, scale_dict in combos:
            workdir = root / label
            row = {"source_poscar": str(poscar), "root": str(root), "label": label, "scale_dict": scale_dict, "workdir": str(workdir)}
            if workdir.exists():
                row["status"] = "skipped_existing"
                skipped += 1
                all_rows.append(row)
                continue
            workdir.mkdir(parents=True)
            scaled = build_scaled_structure_by_params(standardized, crystal_system, scale_dict)
            out_poscar = workdir / "POSCAR"
            Poscar(scaled).write_file(str(out_poscar))
            _prepare_vasp_inputs(
                project,
                workdir,
                out_poscar,
                queue=queue,
                nodes=nodes,
                cores=cores,
                prepare_potcar=prepare_potcar,
                prepare_lsf=prepare_lsf,
                kspacing=effective_kspacing,
                fixed_kmesh=fixed_kmesh,
            )
            if fixed_kmesh is not None:
                row["fixed_kmesh"] = list(fixed_kmesh)
            row["status"] = "created"
            row["job_id"] = ""
            if submit:
                submission = submit_vasp_workdir(project, workdir, queue=queue, nodes=nodes, refresh_lsf=False, cores=cores)
                row["status"] = submission["status"]
                row["job_id"] = submission.get("job_id", "")
                row["submission"] = submission
            if row["status"] == "submitted":
                submitted += 1
            created += 1
            write_workflow_json(workdir / "workflow.json", row)
            all_rows.append(row)
        append_summary_csv(root / "summary.csv", {"source_poscar": str(poscar), "created": created, "skipped_existing": skipped, "submitted": submitted})
        roots.append(str(root))
    payload = {
        "task_type": "bulk.generate_symmetry_scan",
        "roots": roots,
        "created": sum(1 for r in all_rows if r.get("status") in {"created", "dry_run", "submitted"}),
        "kspacing": effective_kspacing,
        "bulk_kpoints_mode": kpoints_mode,
        "manual_kmesh": list(fixed_manual_kmesh) if fixed_manual_kmesh else None,
        "lsf_resources": resources,
        "rows": all_rows,
    }
    warning = _record_task_or_warning(project, "bulk.generate_symmetry_scan", "bulk_scan", "created", parameters=payload, metrics={"created": payload["created"]})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def generate_bulk_scan(
    project: Project,
    poscar: str | Path,
    scales: list[float] | str,
    output_name: str | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = False,
) -> list[dict[str, object]]:
    source = Path(poscar).resolve()
    rows = generate_symmetry_bulk_scan(
        project,
        source=source,
        scales=scales,
        mode="single",
        symmetry_mode="none",
        queue=queue,
        submit=submit,
        prepare_potcar=prepare_potcar,
    )["rows"]
    return rows  # type: ignore[return-value]


def is_scan_dir(path: Path) -> bool:
    return path.is_dir() and bool(SCAN_DIR_RE.fullmatch(path.name))


def parse_scan_label(label: str) -> dict[str, float]:
    if label.endswith("_eos_fitted"):
        label = label[: -len("_eos_fitted")]
    parts = label.split("_")
    if len(parts) % 2:
        return {}
    parsed: dict[str, float] = {}
    for index in range(0, len(parts), 2):
        try:
            parsed[parts[index]] = float(parts[index + 1])
        except ValueError:
            return {}
    return parsed


def extract_final_energy_from_oszicar(path: Path) -> float | None:
    if not path.is_file():
        return None
    matches = OSZICAR_E0_RE.findall(path.read_text(encoding="utf-8", errors="ignore"))
    return float(matches[-1]) if matches else None


def extract_final_energy_from_outcar(path: Path) -> float | None:
    if not path.is_file():
        return None
    matches = TOTEN_RE.findall(path.read_text(encoding="utf-8", errors="ignore"))
    return float(matches[-1]) if matches else None


def read_incar_value(path: Path, key: str) -> str | None:
    if not path.is_file():
        return None
    prefix = key.upper()
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        clean = line.split("#", 1)[0].split("!", 1)[0].strip()
        if "=" in clean:
            left, right = clean.split("=", 1)
            if left.strip().upper() == prefix:
                return right.strip()
    return None


def get_structure_metrics_from_poscar(poscar: Path) -> dict[str, float] | None:
    if not poscar.is_file():
        return None
    Structure, _, _, _, _ = _require_pymatgen()
    structure = Structure.from_file(str(poscar))
    a, b, c = structure.lattice.abc
    alpha, beta, gamma = structure.lattice.angles
    return {
        "a": a,
        "b": b,
        "c": c,
        "alpha": alpha,
        "beta": beta,
        "gamma": gamma,
        "volume": structure.volume,
        "num_atoms": float(len(structure)),
    }


def analyze_case_dir(case_dir: Path) -> dict[str, Any]:
    outcar = case_dir / "OUTCAR"
    oszicar = case_dir / "OSZICAR"
    incar = case_dir / "INCAR"
    result = {
        "directory": case_dir.name,
        "workdir": str(case_dir),
        "params": parse_scan_label(case_dir.name),
        "metrics": get_structure_metrics_from_poscar(case_dir / "POSCAR"),
        "status": "UNREADABLE",
        "reason": "",
        "energy": None,
        "reached_required_accuracy": False,
        "nsw": None,
        "ionic_steps": None,
        "nsw_exhausted": None,
        "ediffg": None,
    }
    if not outcar.is_file():
        result.update({"status": "MISSING_OUTCAR", "reason": "OUTCAR not found"})
        return result
    text = outcar.read_text(encoding="utf-8", errors="ignore")
    result["reached_required_accuracy"] = "reached required accuracy" in text
    nsw = read_incar_value(incar, "NSW")
    ediffg = read_incar_value(incar, "EDIFFG")
    result["nsw"] = int(float(nsw)) if nsw not in (None, "") else None
    result["ediffg"] = float(ediffg) if ediffg not in (None, "") else None
    result["ionic_steps"] = text.count("Iteration")
    result["nsw_exhausted"] = bool(result["nsw"] and result["ionic_steps"] >= result["nsw"])
    if result["reached_required_accuracy"]:
        result["status"] = "CONVERGED"
        result["reason"] = "reached required accuracy"
    elif result["nsw_exhausted"]:
        result["status"] = "NOT_CONVERGED"
        result["reason"] = "NSW exhausted"
    else:
        result["status"] = "NOT_CONVERGED"
        result["reason"] = "no clear convergence marker"
    if result["status"] == "CONVERGED":
        result["energy"] = extract_final_energy_from_oszicar(oszicar)
        if result["energy"] is None:
            result["energy"] = extract_final_energy_from_outcar(outcar)
        if result["energy"] is None:
            result["status"] = "MISSING_ENERGY"
            result["reason"] = "No E0 in OSZICAR or TOTEN in OUTCAR"
    return result


def lower_envelope_by_volume(results: list[dict[str, Any]]) -> tuple[list[float], list[float], list[dict[str, Any]]]:
    best_by_volume: dict[float, tuple[float, dict[str, Any]]] = {}
    for row in results:
        metrics = row.get("metrics")
        if row.get("status") != "CONVERGED" or row.get("energy") is None or not metrics:
            continue
        volume = round(float(metrics["volume"]), 8)
        energy = float(row["energy"])
        if volume not in best_by_volume or energy < best_by_volume[volume][0]:
            best_by_volume[volume] = (energy, row)
    volumes = sorted(best_by_volume)
    return volumes, [best_by_volume[v][0] for v in volumes], [best_by_volume[v][1] for v in volumes]


def _write_result_reports(root: Path, results: list[dict[str, Any]]) -> dict[str, Path]:
    convergence = root / "convergence_report.csv"
    lattice = root / "energy_vs_lattice_constants.csv"
    volume = root / "energy_vs_volume.csv"
    _safe_write_csv(
        convergence,
        results,
        ["directory", "status", "energy", "reason", "nsw", "ionic_steps", "nsw_exhausted", "ediffg", "reached_required_accuracy", "workdir"],
    )
    converged = [row for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None and row.get("metrics")]
    lattice_rows = [{**{"directory": row["directory"], "energy": row["energy"]}, **row["metrics"]} for row in converged]
    _safe_write_csv(lattice, lattice_rows, ["directory", "energy", "a", "b", "c", "alpha", "beta", "gamma", "volume"])
    volume_rows = sorted([{"directory": row["directory"], "volume": row["metrics"]["volume"], "energy": row["energy"]} for row in converged], key=lambda r: r["volume"])
    _safe_write_csv(volume, volume_rows, ["directory", "volume", "energy"])
    return {"convergence_csv": convergence, "energy_lattice_csv": lattice, "energy_volume_csv": volume}


def fit_birch_murnaghan(volumes: list[float], energies: list[float]) -> Any:
    _, _, _, _, EOS = _require_pymatgen()
    return EOS("birch_murnaghan").fit(volumes, energies)


def fit_eos_and_plot(root: Path, results: list[dict[str, Any]]) -> dict[str, Any]:
    volumes, energies, refs = lower_envelope_by_volume(results)
    png = root / "energy_vs_volume.png"
    pdf = root / "energy_vs_volume.pdf"
    summary = root / "eos_fit_summary.json"
    fit: dict[str, Any] = {"applicable": True, "success": False, "point_count": len(volumes), "volumes": volumes, "energies": energies, "refs": [r["directory"] for r in refs], "files": {"png": png, "pdf": pdf, "summary": summary}}
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.5, 4.8))
        if volumes:
            ax.plot(volumes, energies, marker="o", linestyle="-", label="calculated")
        if len(volumes) >= 4:
            eos_fit = fit_birch_murnaghan(volumes, energies)
            fit.update({"success": True, "v0": eos_fit.v0, "e0": eos_fit.e0, "b0": eos_fit.b0, "b0_GPa": eos_fit.b0_GPa, "b1": eos_fit.b1})
            x_min, x_max = min(volumes), max(volumes)
            grid = [x_min + (x_max - x_min) * i / 300 for i in range(301)]
            ax.plot(grid, [eos_fit.func(v) for v in grid], linestyle="--", label="Birch-Murnaghan")
            ax.axvline(eos_fit.v0, linestyle=":")
        else:
            fit["message"] = "Not enough unique volume points for EOS fitting."
        ax.set_xlabel("Volume (A^3)")
        ax.set_ylabel("Energy (eV)")
        ax.grid(True, alpha=0.3)
        ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(png, dpi=300)
        fig.savefig(pdf)
        plt.close(fig)
    except Exception as exc:
        fit["message"] = f"EOS fitting or plotting failed: {exc}"
    write_workflow_json(summary, fit)
    return fit


def _scan_fit_metadata(root: Path, results: list[dict[str, Any]]) -> tuple[str, list[str]]:
    """Return the recorded scan crystal system and independent scale variables."""
    info_path = root / "scan_info.json"
    if info_path.is_file():
        try:
            info = json.loads(info_path.read_text(encoding="utf-8"))
            crystal_system = str((info.get("symmetry") or {}).get("crystal_system") or "unknown")
            params = [str(value) for value in info.get("independent_parameters") or []]
            if params:
                return crystal_system, params
        except Exception:
            pass
    for row in results:
        params = list((row.get("params") or {}).keys())
        if params:
            fallback = "cubic" if params == ["a"] else "tetragonal" if set(params) == {"a", "c"} else "orthorhombic" if set(params) == {"a", "b", "c"} else "unknown"
            return fallback, sorted(str(value) for value in params)
    return "unknown", []


def _quadratic_design(values: Any) -> tuple[Any, list[str]]:
    import numpy as np

    array = np.asarray(values, dtype=float)
    dimension = int(array.shape[1])
    columns = [np.ones(len(array), dtype=float)]
    names = ["constant"]
    for index in range(dimension):
        columns.append(array[:, index])
        names.append(f"x{index + 1}")
    for index in range(dimension):
        columns.append(array[:, index] ** 2)
        names.append(f"x{index + 1}^2")
    for left in range(dimension):
        for right in range(left + 1, dimension):
            columns.append(array[:, left] * array[:, right])
            names.append(f"x{left + 1}*x{right + 1}")
    return np.column_stack(columns), names


def _quadratic_hessian(coefficients: Any, dimension: int) -> Any:
    import numpy as np

    result = np.zeros((dimension, dimension), dtype=float)
    offset = 1 + dimension
    for index in range(dimension):
        result[index, index] = 2.0 * float(coefficients[offset + index])
    cross = offset + dimension
    for left in range(dimension):
        for right in range(left + 1, dimension):
            result[left, right] = result[right, left] = float(coefficients[cross])
            cross += 1
    return result


def _response_lattice_metrics(root: Path, best: dict[str, Any], crystal_system: str, optimum: dict[str, float]) -> dict[str, float]:
    Structure, _, _, _, _ = _require_pymatgen()
    source = root / "POSCAR"
    if source.is_file():
        base = Structure.from_file(str(source))
        fitted = build_scaled_structure_by_params(base, crystal_system, optimum)
        a, b, c = fitted.lattice.abc
        alpha, beta, gamma = fitted.lattice.angles
        return {"a": a, "b": b, "c": c, "alpha": alpha, "beta": beta, "gamma": gamma, "volume": fitted.volume}
    metrics = best.get("metrics") or {}
    params = best.get("params") or {}
    result = {key: float(metrics.get(key, 0.0)) for key in ("a", "b", "c", "alpha", "beta", "gamma", "volume")}
    for key in ("a", "b", "c"):
        if key in optimum and key in params:
            result[key] *= float(optimum[key]) / float(params[key])
    return result


def _plot_volume_diagnostic(root: Path, results: list[dict[str, Any]]) -> dict[str, Path]:
    png = root / "energy_vs_volume.png"
    pdf = root / "energy_vs_volume.pdf"
    rows = [row for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None and row.get("metrics")]
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.8, 4.9))
        ax.scatter([float(row["metrics"]["volume"]) for row in rows], [float(row["energy"]) for row in rows], label="calculated shapes")
        ax.set_xlabel("Volume (A^3)")
        ax.set_ylabel("Energy (eV)")
        ax.set_title("Diagnostic only: volume does not uniquely define lattice shape")
        ax.grid(True, alpha=0.3)
        ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(png, dpi=300)
        fig.savefig(pdf)
        plt.close(fig)
    except Exception:
        pass
    return {"png": png, "pdf": pdf}


def fit_lattice_response_and_plot(
    root: Path,
    results: list[dict[str, Any]],
    independent_parameters: list[str],
    crystal_system: str,
) -> dict[str, Any]:
    """Fit and plot a local full-quadratic E(lattice-scale) response surface."""
    import numpy as np

    params = [str(value) for value in independent_parameters]
    dimension = len(params)
    summary = root / "lattice_response_fit_summary.json"
    png = root / "energy_response_surface.png"
    pdf = root / "energy_response_surface.pdf"
    fit: dict[str, Any] = {
        "applicable": dimension in {2, 3},
        "success": False,
        "reliable": False,
        "method": f"local_quadratic_{dimension}d",
        "crystal_system": crystal_system,
        "independent_parameters": params,
        "files": {"png": png, "pdf": pdf, "summary": summary},
        "warnings": [],
    }
    rows = [
        row for row in results
        if row.get("status") == "CONVERGED"
        and row.get("energy") is not None
        and row.get("metrics")
        and all(key in (row.get("params") or {}) for key in params)
    ]
    fit["point_count"] = len(rows)
    if dimension not in {2, 3} or not rows:
        fit["message"] = "A multidimensional response fit requires two or three independent scan parameters."
        write_workflow_json(summary, fit)
        return fit

    best = min(rows, key=lambda row: float(row["energy"]))
    unique = {key: sorted({float(row["params"][key]) for row in rows}) for key in params}
    selected_values: dict[str, list[float]] = {}
    for key in params:
        center = float(best["params"][key])
        selected_values[key] = sorted(sorted(unique[key], key=lambda value: (abs(value - center), value))[:3])
    local = [row for row in rows if all(float(row["params"][key]) in selected_values[key] for key in params)]
    needed = 1 + 2 * dimension + dimension * (dimension - 1) // 2
    local_x = np.asarray([[float(row["params"][key]) - 1.0 for key in params] for row in local], dtype=float)
    design, coefficient_names = _quadratic_design(local_x) if len(local) else (np.empty((0, needed)), [])
    if len(local) < needed or np.linalg.matrix_rank(design) < needed:
        local = rows
        local_x = np.asarray([[float(row["params"][key]) - 1.0 for key in params] for row in local], dtype=float)
        design, coefficient_names = _quadratic_design(local_x)
        fit["warnings"].append("The nearest 3-level neighborhood was incomplete; the fit used all converged scan points.")
    fit["fit_point_count"] = len(local)
    if len(local) < needed or np.linalg.matrix_rank(design) < needed:
        fit["message"] = f"Insufficient full-rank data for a {dimension}D quadratic response fit (need at least {needed} independent points)."
        write_workflow_json(summary, fit)
        return fit

    atom_count = max(1.0, float((best.get("metrics") or {}).get("num_atoms", 1.0)))
    minimum_total = min(float(row["energy"]) for row in rows)
    target = np.asarray([(float(row["energy"]) - minimum_total) * 1000.0 / atom_count for row in local], dtype=float)
    coefficients, _, _, _ = np.linalg.lstsq(design, target, rcond=None)
    prediction = design @ coefficients
    residual = target - prediction
    rmse = float(np.sqrt(np.mean(residual**2)))
    span = float(max(target) - min(target)) if len(target) else 0.0
    sse = float(np.sum(residual**2))
    centered = target - float(np.mean(target))
    sst = float(np.sum(centered**2))
    r_squared = 1.0 - sse / sst if sst > 0 else 1.0
    condition = float(np.linalg.cond(design))
    hessian = _quadratic_hessian(coefficients, dimension)
    eigenvalues = np.linalg.eigvalsh(hessian)
    positive_definite = bool(np.all(eigenvalues > 0.0))
    stationary = None
    if positive_definite:
        stationary = np.linalg.solve(hessian, -coefficients[1 : 1 + dimension])
    optimum = {key: float(stationary[index] + 1.0) for index, key in enumerate(params)} if stationary is not None else {}
    bounds = {key: [min(unique[key]), max(unique[key])] for key in params}
    steps = {key: min((right - left for left, right in zip(unique[key], unique[key][1:])), default=0.0) for key in params}
    in_range = bool(optimum) and all(bounds[key][0] <= optimum[key] <= bounds[key][1] for key in params)
    interior = in_range and all(
        optimum[key] >= bounds[key][0] + 0.5 * steps[key] and optimum[key] <= bounds[key][1] - 0.5 * steps[key]
        for key in params if steps[key] > 0
    )
    rmse_limit = max(1.0, 0.10 * span)
    reliable = bool(positive_definite and interior and condition < 1.0e8 and rmse <= rmse_limit)
    covariance = None
    degrees = len(target) - needed
    if degrees > 0:
        covariance = np.linalg.pinv(design.T @ design) * (sse / degrees)
    fit.update(
        {
            "success": True,
            "reliable": reliable,
            "coefficient_names": coefficient_names,
            "coefficients": [float(value) for value in coefficients],
            "energy_unit": "meV/atom relative to the calculated minimum",
            "rmse_meV_per_atom": rmse,
            "rmse_limit_meV_per_atom": rmse_limit,
            "r_squared": float(r_squared),
            "condition_number": condition,
            "hessian": hessian.tolist(),
            "hessian_eigenvalues": eigenvalues.tolist(),
            "positive_definite": positive_definite,
            "covariance": covariance.tolist() if covariance is not None else None,
            "parameter_bounds": bounds,
            "selected_parameter_levels": selected_values,
            "optimum_in_range": in_range,
            "optimum_interior": interior,
            "optimum_scales": optimum,
            "best_calculated_directory": best["directory"],
            "best_calculated_scales": best.get("params") or {},
        }
    )
    if optimum:
        fit["optimum_lattice"] = _response_lattice_metrics(root, best, crystal_system, optimum)
        optimum_x = np.asarray([[optimum[key] - 1.0 for key in params]])
        optimum_design, _ = _quadratic_design(optimum_x)
        fit["optimum_delta_energy_meV_per_atom"] = float(optimum_design[0] @ coefficients)
        fit["optimum_energy_eV"] = minimum_total + float(fit["optimum_delta_energy_meV_per_atom"]) * atom_count / 1000.0
    if not positive_definite:
        fit["warnings"].append("The fitted Hessian is not positive definite; no local minimum is established.")
    if optimum and not interior:
        fit["warnings"].append("The fitted stationary point is outside or too close to the scan boundary.")
    if condition >= 1.0e8:
        fit["warnings"].append("The quadratic design matrix is ill-conditioned.")
    if rmse > rmse_limit:
        fit["warnings"].append("The response-surface residual is too large for a reliable fitted lattice.")

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        all_x = np.asarray([[float(row["metrics"][key]) for key in params] for row in rows], dtype=float)
        all_e = np.asarray([(float(row["energy"]) - minimum_total) * 1000.0 / atom_count for row in rows])
        best_lattice = [float(best["metrics"][key]) for key in params]
        optimum_lattice = [float((fit.get("optimum_lattice") or {}).get(key, 0.0)) for key in params]
        if dimension == 2:
            fig = plt.figure(figsize=(12.0, 5.0))
            ax = fig.add_subplot(1, 2, 1)
            ax3 = fig.add_subplot(1, 2, 2, projection="3d")
            gx = np.linspace(min(unique[params[0]]), max(unique[params[0]]), 100)
            gy = np.linspace(min(unique[params[1]]), max(unique[params[1]]), 100)
            sx, sy = np.meshgrid(gx, gy)
            grid_design, _ = _quadratic_design(np.column_stack((sx.ravel() - 1.0, sy.ravel() - 1.0)))
            surface = (grid_design @ coefficients).reshape(sx.shape)
            # Plot in physical lattice constants, while fitting remains in scale space.
            bx = float(best["metrics"][params[0]]) / float(best["params"][params[0]])
            by = float(best["metrics"][params[1]]) / float(best["params"][params[1]])
            lx, ly = sx * bx, sy * by
            contour = ax.contourf(lx, ly, surface, levels=24, cmap="viridis")
            ax.scatter(all_x[:, 0], all_x[:, 1], c=all_e, cmap="viridis", edgecolors="black", s=28)
            ax.scatter(*best_lattice, marker="x", color="white", s=90, linewidths=2, label="calculated minimum")
            if reliable:
                ax.scatter(*optimum_lattice, marker="*", color="red", s=130, label="fitted optimum")
            fig.colorbar(contour, ax=ax, label="Delta E (meV/atom)")
            ax.set_xlabel(f"{params[0]} (A)")
            ax.set_ylabel(f"{params[1]} (A)")
            ax.legend(loc="best")
            ax3.plot_surface(lx, ly, surface, cmap="viridis", alpha=0.65, linewidth=0)
            ax3.scatter(all_x[:, 0], all_x[:, 1], all_e, c=all_e, cmap="viridis", edgecolors="black")
            ax3.set_xlabel(f"{params[0]} (A)")
            ax3.set_ylabel(f"{params[1]} (A)")
            ax3.set_zlabel("Delta E (meV/atom)")
        else:
            fig = plt.figure(figsize=(12.0, 10.0))
            ax3 = fig.add_subplot(2, 2, 1, projection="3d")
            scatter = ax3.scatter(all_x[:, 0], all_x[:, 1], all_x[:, 2], c=all_e, cmap="viridis", s=35)
            ax3.scatter(*best_lattice, marker="x", color="black", s=90, linewidths=2)
            if reliable:
                ax3.scatter(*optimum_lattice, marker="*", color="red", s=150)
            ax3.set_xlabel(f"{params[0]} (A)")
            ax3.set_ylabel(f"{params[1]} (A)")
            ax3.set_zlabel(f"{params[2]} (A)")
            fig.colorbar(scatter, ax=ax3, label="Delta E (meV/atom)", shrink=0.65)
            base_lengths = [float(best["metrics"][key]) / float(best["params"][key]) for key in params]
            for plot_index, (left, right, omitted) in enumerate(((0, 1, 2), (0, 2, 1), (1, 2, 0)), start=2):
                ax = fig.add_subplot(2, 2, plot_index)
                gl = np.linspace(min(unique[params[left]]), max(unique[params[left]]), 70)
                gr = np.linspace(min(unique[params[right]]), max(unique[params[right]]), 70)
                sl, sr = np.meshgrid(gl, gr)
                points = np.zeros((sl.size, 3), dtype=float)
                points[:, left] = sl.ravel() - 1.0
                points[:, right] = sr.ravel() - 1.0
                # Analytically minimize the quadratic over the omitted scale and clip to sampled bounds.
                linear = float(coefficients[1 + omitted])
                cross_term = np.zeros(sl.size)
                cross_offset = 1 + 2 * dimension
                cross_index = cross_offset
                for first in range(dimension):
                    for second in range(first + 1, dimension):
                        if omitted == first:
                            cross_term += float(coefficients[cross_index]) * points[:, second]
                        elif omitted == second:
                            cross_term += float(coefficients[cross_index]) * points[:, first]
                        cross_index += 1
                denominator = 2.0 * float(coefficients[1 + dimension + omitted])
                omitted_x = -(linear + cross_term) / denominator if denominator > 0 else np.zeros(sl.size)
                omitted_x = np.clip(omitted_x, bounds[params[omitted]][0] - 1.0, bounds[params[omitted]][1] - 1.0)
                points[:, omitted] = omitted_x
                grid_design, _ = _quadratic_design(points)
                energy = (grid_design @ coefficients).reshape(sl.shape)
                contour = ax.contourf(sl * base_lengths[left], sr * base_lengths[right], energy, levels=20, cmap="viridis")
                ax.scatter(all_x[:, left], all_x[:, right], c=all_e, cmap="viridis", edgecolors="black", s=16)
                ax.scatter(best_lattice[left], best_lattice[right], marker="x", color="white", s=70, linewidths=2)
                if reliable:
                    ax.scatter(optimum_lattice[left], optimum_lattice[right], marker="*", color="red", s=100)
                ax.set_xlabel(f"{params[left]} (A)")
                ax.set_ylabel(f"{params[right]} (A)")
                ax.set_title(f"minimum over {params[omitted]}")
                fig.colorbar(contour, ax=ax, label="Delta E (meV/atom)")
        fig.suptitle(f"{crystal_system} lattice-energy response; fitted optimum=" + ("reliable" if reliable else "not reliable"))
        fig.tight_layout()
        fig.savefig(png, dpi=300)
        fig.savefig(pdf)
        plt.close(fig)
    except Exception as exc:
        fit["warnings"].append(f"Response-surface plotting failed: {exc}")
    write_workflow_json(summary, fit)
    return fit


def analyze_bulk_scan_results(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    scan_root = Path(root).resolve() if root else project.path("generated", "bulk")
    if not scan_root.exists():
        raise FileNotFoundError(f"Bulk scan root not found: {scan_root}")
    roots = [scan_root] if any(is_scan_dir(p) for p in scan_root.iterdir() if p.is_dir()) else [p for p in scan_root.iterdir() if p.is_dir()]
    analyses = []
    for root_dir in sorted(roots):
        case_dirs = sorted([p for p in root_dir.iterdir() if is_scan_dir(p)], key=lambda p: p.name)
        results = [analyze_case_dir(case) for case in case_dirs]
        files = _write_result_reports(root_dir, results)
        crystal_system, independent_parameters = _scan_fit_metadata(root_dir, results)
        lattice_response_fit: dict[str, Any] = {"applicable": False, "success": False, "reliable": False}
        if len(independent_parameters) == 1:
            eos = fit_eos_and_plot(root_dir, results)
            if independent_parameters == ["iso"]:
                eos["interpretation"] = "Isotropic volume optimization at fixed lattice shape; independent lattice ratios and angles are not optimized."
        else:
            diagnostic_files = _plot_volume_diagnostic(root_dir, results)
            eos = {
                "applicable": False,
                "success": False,
                "point_count": sum(1 for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None),
                "message": "Birch-Murnaghan EOS is not applicable to a multidimensional lattice-shape scan; volume does not uniquely identify a/b/c.",
                "files": diagnostic_files,
            }
            lattice_response_fit = fit_lattice_response_and_plot(root_dir, results, independent_parameters, crystal_system)
        kpoints = check_bulk_kpoints_consistency(root_dir)
        payload = {
            "root": root_dir,
            "case_count": len(case_dirs),
            "converged_count": sum(1 for r in results if r["status"] == "CONVERGED"),
            "crystal_system": crystal_system,
            "independent_parameters": independent_parameters,
            "files": files,
            "eos": eos,
            "lattice_response_fit": lattice_response_fit,
            "kpoints": kpoints,
            "results": results,
        }
        write_workflow_json(root_dir / "bulk_analysis.json", payload)
        analyses.append(payload)
    out = project.path("analysis", "bulk_scan_results.json")
    payload = {"task_type": "bulk.analyze", "scan_root": scan_root, "analyses": analyses}
    write_workflow_json(out, payload)
    warning = _record_task_or_warning(project, "bulk.analyze", scan_root.name, "analyzed", input_path=scan_root, output_path=out, metrics={"root_count": len(analyses)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def analyze_bulk(project: Project, root: str | Path | None = None) -> dict[str, object]:
    return analyze_bulk_scan_results(project, root=root)


def best_calculated_result(results: list[dict[str, Any]]) -> dict[str, Any] | None:
    converged = [row for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None]
    return min(converged, key=lambda row: float(row["energy"])) if converged else None


def _converged_with_energy_and_volume(results: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for row in results:
        metrics = row.get("metrics") or {}
        if row.get("status") == "CONVERGED" and row.get("energy") is not None and metrics.get("volume") is not None:
            rows.append(row)
    return rows


def classify_best_volume_position(results: list[dict[str, Any]]) -> dict[str, Any]:
    rows = sorted(_converged_with_energy_and_volume(results), key=lambda row: float((row.get("metrics") or {}).get("volume", 0.0)))
    best = best_calculated_result(rows)
    payload: dict[str, Any] = {
        "best": best,
        "volume_rank": None,
        "volume_count": len(rows),
        "has_lower_volume": False,
        "has_higher_volume": False,
        "is_boundary": False,
        "extension_side": None,
        "neighbor": None,
    }
    if best is None or not rows:
        return payload
    best_workdir = str(best.get("workdir", ""))
    index = next((i for i, row in enumerate(rows) if str(row.get("workdir", "")) == best_workdir), None)
    if index is None:
        return payload
    has_lower = index > 0
    has_higher = index < len(rows) - 1
    is_boundary = len(rows) >= 2 and (not has_lower or not has_higher)
    neighbor = None
    side = None
    if is_boundary and not has_lower:
        side = "lower_volume"
        neighbor = rows[index + 1] if index + 1 < len(rows) else None
    elif is_boundary and not has_higher:
        side = "higher_volume"
        neighbor = rows[index - 1] if index - 1 >= 0 else None
    payload.update(
        {
            "volume_rank": index + 1,
            "has_lower_volume": has_lower,
            "has_higher_volume": has_higher,
            "is_boundary": is_boundary,
            "extension_side": side,
            "neighbor": neighbor,
        }
    )
    return payload


def _analysis_roots(scan_root: Path) -> list[Path]:
    if any(is_scan_dir(p) for p in scan_root.iterdir() if p.is_dir()):
        return [scan_root]
    return [p for p in scan_root.iterdir() if p.is_dir()]


def _bulk_scan_system_summary(system_root: Path) -> dict[str, Any]:
    case_dirs = sorted([p for p in system_root.iterdir() if p.is_dir() and is_scan_dir(p)], key=lambda path: path.name) if system_root.exists() else []
    summary: dict[str, Any] = {
        "name": system_root.name,
        "root": str(system_root),
        "case_count": len(case_dirs),
        "analysis_missing": True,
        "analysis_error": "",
        "converged_count": 0,
        "best_directory": "",
        "best_energy": None,
        "boundary_risk": False,
        "boundary_side": "",
        "eos_success": False,
    }
    analysis_file = system_root / "bulk_analysis.json"
    if not analysis_file.is_file():
        return summary
    try:
        analysis = json.loads(analysis_file.read_text(encoding="utf-8"))
        results = list(analysis.get("results", []))
        response = analysis.get("lattice_response_fit") or {}
        position = classify_best_parameter_boundaries(results) if response.get("applicable") else classify_best_volume_position(results)
        best = position.get("best") or {}
        eos = analysis.get("eos") or {}
        summary.update(
            {
                "analysis_missing": False,
                "converged_count": int(analysis.get("converged_count", 0)),
                "best_directory": str(best.get("directory") or ""),
                "best_energy": best.get("energy"),
                "boundary_risk": bool(position.get("is_boundary")),
                "boundary_side": str(position.get("extension_side") or position.get("boundaries") or ""),
                "eos_success": bool(eos.get("success")),
                "response_fit_reliable": bool(response.get("reliable")),
            }
        )
    except Exception as exc:
        summary["analysis_error"] = str(exc)
    return summary


def discover_bulk_scan_systems(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    scan_root = Path(root).resolve() if root else project.path("generated", "bulk")
    if not scan_root.exists():
        return {"task_type": "bulk.discover_scan_systems", "scan_root": str(scan_root), "systems": [], "message": "Bulk scan root not found."}
    if any(is_scan_dir(p) for p in scan_root.iterdir() if p.is_dir()):
        systems = [_bulk_scan_system_summary(scan_root)]
    else:
        systems = [
            _bulk_scan_system_summary(path)
            for path in sorted(scan_root.iterdir())
            if path.is_dir() and (any(is_scan_dir(child) for child in path.iterdir() if child.is_dir()) or (path / "bulk_analysis.json").is_file())
        ]
    return {"task_type": "bulk.discover_scan_systems", "scan_root": str(scan_root), "systems": systems}


def load_or_analyze_bulk_scan_results(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    scan_root = Path(root).resolve() if root else project.path("generated", "bulk")
    if not scan_root.exists():
        raise FileNotFoundError(f"Bulk scan root not found: {scan_root}")
    roots = sorted(_analysis_roots(scan_root))
    analyses: list[dict[str, Any]] = []
    for root_dir in roots:
        analysis_file = root_dir / "bulk_analysis.json"
        if not analysis_file.is_file():
            return analyze_bulk_scan_results(project, root=scan_root)
        try:
            analyses.append(json.loads(analysis_file.read_text(encoding="utf-8")))
        except Exception:
            return analyze_bulk_scan_results(project, root=scan_root)
    return {"task_type": "bulk.analyze", "scan_root": scan_root, "analyses": analyses, "source": "cached"}


def _scan_label_from_params(params: dict[str, float]) -> str:
    return "_".join(f"{key}_{float(params[key]):.{SCALE_DECIMALS}f}" for key in sorted(params))


def _params_for_eos_fitted(best: dict[str, Any], isotropic_scale: float) -> dict[str, float]:
    params = best.get("params") or {}
    if params:
        return {str(key): round(float(value) * isotropic_scale, SCALE_DECIMALS) for key, value in params.items()}
    return {"iso": round(isotropic_scale, SCALE_DECIMALS)}


def _analysis_fitted_structure(root_dir: Path, item: dict[str, Any], best: dict[str, Any], base: Any, crystal_system: str) -> tuple[Any, dict[str, float], str, dict[str, Any]] | None:
    """Build the reliable fitted structure without conflating shape and volume."""
    response = item.get("lattice_response_fit") or {}
    if response.get("success") and response.get("reliable") and response.get("optimum_scales"):
        params = {str(key): float(value) for key, value in response["optimum_scales"].items()}
        return build_scaled_structure_by_params(base, crystal_system, params), params, "response_surface_fitted", response
    eos = item.get("eos") or {}
    if eos.get("success") and best.get("metrics"):
        best_dir = Path(best["workdir"])
        Structure, _, _, _, _ = _require_pymatgen()
        source = Structure.from_file(str(best_dir / "POSCAR"))
        scale = (float(eos["v0"]) / float(best["metrics"]["volume"])) ** (1.0 / 3.0)
        params = _params_for_eos_fitted(best, scale)
        return build_scaled_structure_by_params(source, "unknown", {"iso": scale}), params, "eos_fitted", eos
    return None


def _copy_previous_vasp_inputs(source_dir: Path, target_dir: Path) -> dict[str, str]:
    copied: dict[str, str] = {}
    for name in ("INCAR", "KPOINTS", "POTCAR"):
        source = source_dir / name
        if source.is_file():
            shutil.copy2(source, target_dir / name)
            copied[name] = str(source)
    return copied


def _optimized_bulk_cell_suffix(cell_type: str) -> str:
    normalized = cell_type.lower()
    if normalized == "primitive_cell+conventional_cell":
        return "primitive_conventional"
    if normalized == "primitive_cell":
        return "primitive"
    if normalized == "conventional_cell":
        return "conventional"
    return "unknown"


def _optimized_bulk_safe_token(value: object, default: str = "unknown") -> str:
    text = str(value or default).strip().replace(" ", "")
    text = re.sub(r"[^A-Za-z0-9+\-.]", "", text)
    return text or default


def _optimized_bulk_library_dir(project: Project, structure: Any, symprec: float = 0.01) -> tuple[Path, dict[str, Any]]:
    info = analyze_structure_object(structure, symprec=symprec)
    formula = _optimized_bulk_safe_token(info.get("reduced_formula") or info.get("formula"), "formula")
    sg_symbol = _optimized_bulk_safe_token(info.get("space_group_symbol"), "SG")
    sg_number = _optimized_bulk_safe_token(info.get("space_group_number"), "0")
    cell_suffix = _optimized_bulk_cell_suffix(str(info.get("cell_type_estimate", "unknown")))
    label = f"{formula}-{sg_symbol}-{sg_number}-{cell_suffix}"
    return project.path("inputs", "bulk", f"opt_{label}"), info


def _copy_optimized_bulk_related_files(source_dir: Path, target_dir: Path, method: str) -> dict[str, str]:
    copied: dict[str, str] = {}
    for name in ("INCAR", "KPOINTS", "POTCAR"):
        source = source_dir / name
        if source.is_file():
            shutil.copy2(source, target_dir / name)
            copied[name] = str(source)
    if method == "best_calculated":
        for name in ("CONTCAR", "OUTCAR", "OSZICAR"):
            source = source_dir / name
            if source.is_file():
                shutil.copy2(source, target_dir / name)
                copied[name] = str(source)
    return copied


def _crystal_system_for_root(root_dir: Path, base: Any, params: dict[str, float]) -> str:
    scan_info = root_dir / "scan_info.json"
    if scan_info.is_file():
        try:
            data = json.loads(scan_info.read_text(encoding="utf-8"))
            crystal_system = str(data.get("symmetry", {}).get("crystal_system", "unknown"))
            if crystal_system:
                return crystal_system
        except Exception:
            pass
    keys = set(params)
    if keys == {"a"}:
        return "cubic"
    if keys == {"a", "c"}:
        return "tetragonal"
    if keys == {"a", "b", "c"}:
        return "orthorhombic"
    try:
        return str(analyze_structure_object(base).get("crystal_system", "unknown"))
    except Exception:
        return "unknown"


def _low_energy_converged(results: list[dict[str, Any]], count: int) -> list[dict[str, Any]]:
    converged = [row for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None and row.get("metrics")]
    return sorted(converged, key=lambda row: float(row["energy"]))[: max(1, int(count))]


def _ordered_refinement_path(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    if not rows:
        return []
    key_sets = [set((row.get("params") or {}).keys()) for row in rows]
    single_key = len(key_sets[0]) == 1 and all(keys == key_sets[0] for keys in key_sets)
    if single_key:
        key = next(iter(key_sets[0]))
        return sorted(rows, key=lambda row: float((row.get("params") or {}).get(key, 0.0)))
    return sorted(rows, key=lambda row: float((row.get("metrics") or {}).get("volume", 0.0)))


def _interpolated_scale_points(
    path_rows: list[dict[str, Any]], insertions_per_segment: int, *, decimals: int = SCALE_DECIMALS,
) -> list[dict[str, Any]]:
    points: list[dict[str, Any]] = []
    n_insert = max(0, int(insertions_per_segment))
    if len(path_rows) < 2 or n_insert < 1:
        return points
    for left, right in zip(path_rows, path_rows[1:]):
        left_params = {str(k): float(v) for k, v in (left.get("params") or {}).items()}
        right_params = {str(k): float(v) for k, v in (right.get("params") or {}).items()}
        keys = sorted(set(left_params) & set(right_params))
        if not keys:
            continue
        for index in range(1, n_insert + 1):
            fraction = index / (n_insert + 1)
            params = {
                key: round(left_params[key] + (right_params[key] - left_params[key]) * fraction, decimals)
                for key in keys
            }
            source = left if fraction <= 0.5 else right
            points.append({"scale_dict": params, "left": left, "right": right, "fraction": fraction, "copy_from": source})
    return points


def _scale_parameter_steps(
    results: list[dict[str, Any]], best_params: dict[str, float], default_step: float = 0.01,
    *, decimals: int = SCALE_DECIMALS,
) -> tuple[dict[str, float], list[str]]:
    steps: dict[str, float] = {}
    fallback: list[str] = []
    for key in sorted(best_params):
        values = sorted(
            {
                round(float((row.get("params") or {}).get(key)), decimals)
                for row in results
                if row.get("status") == "CONVERGED"
                and row.get("energy") is not None
                and key in (row.get("params") or {})
            }
        )
        diffs = [round(abs(right - left), decimals) for left, right in zip(values, values[1:]) if abs(right - left) > 10 ** (-decimals)]
        if diffs:
            steps[key] = min(diffs)
        else:
            steps[key] = round(float(default_step), decimals)
            fallback.append(key)
    return steps, fallback


def _boundary_extension_scale_points(
    classification: dict[str, Any], count: int, results: list[dict[str, Any]] | None = None,
    *, decimals: int = SCALE_DECIMALS,
) -> list[dict[str, Any]]:
    n_points = max(0, int(count))
    if n_points < 1 or not classification.get("is_boundary"):
        return []
    best = classification.get("best") or {}
    neighbor = classification.get("neighbor") or {}
    best_params = {str(k): float(v) for k, v in (best.get("params") or {}).items()}
    if not best_params:
        return []
    step_sizes, fallback_keys = _scale_parameter_steps(results or [], best_params, decimals=decimals)
    direction = -1.0 if classification.get("extension_side") == "lower_volume" else 1.0
    points: list[dict[str, Any]] = []
    for index in range(1, n_points + 1):
        params = {
            key: round(best_params[key] + direction * step_sizes[key] * index, decimals)
            for key in sorted(best_params)
        }
        if any(value <= 0 for value in params.values()):
            continue
        points.append(
            {
                "scale_dict": params,
                "best": best,
                "neighbor": neighbor,
                "step_index": index,
                "side": classification.get("extension_side"),
                "step_sizes": step_sizes,
                "step_fallback_keys": fallback_keys,
                "copy_from": best,
            }
        )
    return points


def classify_best_parameter_boundaries(results: list[dict[str, Any]]) -> dict[str, Any]:
    best = best_calculated_result(results)
    boundaries: dict[str, str] = {}
    if not best:
        return {"best": None, "boundaries": boundaries, "is_boundary": False}
    best_params = {str(key): float(value) for key, value in (best.get("params") or {}).items()}
    for key, value in best_params.items():
        values = sorted({float(row["params"][key]) for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None and key in (row.get("params") or {})})
        if len(values) >= 2 and value == values[0]:
            boundaries[key] = "lower"
        elif len(values) >= 2 and value == values[-1]:
            boundaries[key] = "higher"
    return {"best": best, "boundaries": boundaries, "is_boundary": bool(boundaries)}


def _multidimensional_refinement_points(
    results: list[dict[str, Any]], center: dict[str, float], insertions: int, boundary_count: int,
    *, decimals: int = SCALE_DECIMALS,
) -> list[dict[str, Any]]:
    """Return deterministic one-axis-at-a-time refinement/extension points."""
    points: list[dict[str, Any]] = []
    best = best_calculated_result(results)
    if not best or not center:
        return points
    steps, fallback = _scale_parameter_steps(results, center, decimals=decimals)
    existing = {
        tuple(round(float((row.get("params") or {}).get(key, -999.0)), decimals) for key in sorted(center))
        for row in results
    }
    for key in sorted(center):
        values = sorted({float(row["params"][key]) for row in results if row.get("status") == "CONVERGED" and row.get("energy") is not None and key in (row.get("params") or {})})
        for side in (-1.0, 1.0):
            neighbors = [value for value in values if (value - center[key]) * side > 1.0e-10]
            if neighbors and insertions > 0:
                neighbor = min(neighbors, key=lambda value: abs(value - center[key]))
                for index in range(1, int(insertions) + 1):
                    fraction = index / (int(insertions) + 1)
                    params = {**center, key: round(center[key] + (neighbor - center[key]) * fraction, decimals)}
                    signature = tuple(params[name] for name in sorted(center))
                    if signature not in existing:
                        points.append({"scale_dict": params, "method": "response_surface_axis_refinement", "axis": key, "side": "lower" if side < 0 else "higher", "copy_from": best, "step_fallback_keys": fallback})
                        existing.add(signature)
            at_boundary = values and ((side < 0 and center[key] <= values[0]) or (side > 0 and center[key] >= values[-1]))
            if at_boundary:
                for index in range(1, int(boundary_count) + 1):
                    params = {**center, key: round(center[key] + side * steps[key] * index, decimals)}
                    signature = tuple(params[name] for name in sorted(center))
                    if params[key] > 0 and signature not in existing:
                        points.append({"scale_dict": params, "method": "parameter_boundary_extension", "axis": key, "side": "lower" if side < 0 else "higher", "copy_from": best, "step_fallback_keys": fallback})
                        existing.add(signature)
    return points


def optimize_bulk_lattice_from_analysis(
    project: Project,
    root: str | Path | None = None,
    low_energy_point_count: int = 5,
    insertions_per_segment: int = 1,
    boundary_extension_count: int = 0,
) -> dict[str, Any]:
    Structure, _, Poscar, _, _ = _require_pymatgen()
    analysis = load_or_analyze_bulk_scan_results(project, root=root)
    outputs: list[dict[str, Any]] = []
    all_rows: list[dict[str, Any]] = []
    for item in analysis["analyses"]:
        root_dir = Path(item["root"])
        best = best_calculated_result(item.get("results", []))
        row: dict[str, Any] = {
            "root": str(root_dir),
            "best_calculated": best,
            "best_volume_position": classify_best_volume_position(item.get("results", [])),
            "eos_fitted": None,
            "response_surface_fitted": None,
            "boundary_extension_created": 0,
            "boundary_extension_skipped": 0,
            "refinement_created": 0,
            "refinement_skipped": 0,
        }
        if best:
            source_poscar = root_dir / "POSCAR"
            if not source_poscar.is_file():
                source_poscar = Path(best["workdir"]) / "POSCAR"
            base = Structure.from_file(str(source_poscar))
            base_params = best.get("params") or {"iso": 1.0}
            crystal_system = _crystal_system_for_root(root_dir, base, {str(k): float(v) for k, v in base_params.items()})
            multidimensional = len(base_params) > 1

            fitted_result = _analysis_fitted_structure(root_dir, item, best, base, crystal_system)
            if fitted_result is not None:
                best_dir = Path(best["workdir"])
                fitted, fitted_params, fitted_method, fitted_analysis = fitted_result
                suffix = "response_fitted" if fitted_method == "response_surface_fitted" else "eos_fitted"
                label = f"{_scan_label_from_params(fitted_params)}_{suffix}"
                workdir = root_dir / label
                eos_row: dict[str, Any] = {
                    "root": str(root_dir),
                    "label": label,
                    "scale_dict": fitted_params,
                    "workdir": str(workdir),
                    "method": fitted_method,
                    "source_workdir": str(best_dir),
                    "fit": fitted_analysis,
                }
                if workdir.exists():
                    eos_row["status"] = "skipped_existing"
                else:
                    workdir.mkdir(parents=True)
                    poscar = workdir / "POSCAR"
                    Poscar(fitted).write_file(str(poscar))
                    copied = _copy_previous_vasp_inputs(best_dir, workdir)
                    metrics = get_structure_metrics_from_poscar(poscar)
                    eos_row.update({"status": "created", "copied_inputs_from": copied, "metrics": metrics})
                    write_workflow_json(workdir / "optimized_info.json", eos_row)
                    write_workflow_json(workdir / "workflow.json", eos_row)
                row[fitted_method] = str(workdir / "POSCAR")
                all_rows.append(eos_row)

            for point in _boundary_extension_scale_points(row["best_volume_position"], 0 if multidimensional else boundary_extension_count, item.get("results", [])):
                scale_dict = point["scale_dict"]
                label = _scan_label_from_params(scale_dict)
                workdir = root_dir / label
                copy_from = Path(point["copy_from"]["workdir"])
                boundary_row: dict[str, Any] = {
                    "root": str(root_dir),
                    "label": label,
                    "scale_dict": scale_dict,
                    "workdir": str(workdir),
                    "method": "boundary_volume_extension",
                    "side": point.get("side"),
                    "step_index": point.get("step_index"),
                    "best": point["best"]["directory"],
                    "neighbor": point["neighbor"]["directory"],
                    "copy_inputs_from": str(copy_from),
                    "step_sizes": point.get("step_sizes", {}),
                    "step_fallback_keys": point.get("step_fallback_keys", []),
                }
                if workdir.exists():
                    boundary_row["status"] = "skipped_existing"
                    row["boundary_extension_skipped"] += 1
                    all_rows.append(boundary_row)
                    continue
                workdir.mkdir(parents=True)
                structure = build_scaled_structure_by_params(base, crystal_system, scale_dict)
                poscar = workdir / "POSCAR"
                Poscar(structure).write_file(str(poscar))
                copied = _copy_previous_vasp_inputs(copy_from, workdir)
                metrics = get_structure_metrics_from_poscar(poscar)
                boundary_row.update({"status": "created", "copied_inputs_from": copied, "metrics": metrics})
                write_workflow_json(workdir / "workflow.json", boundary_row)
                row["boundary_extension_created"] += 1
                all_rows.append(boundary_row)

            selected = _ordered_refinement_path(_low_energy_converged(item.get("results", []), low_energy_point_count))
            for point in _interpolated_scale_points(selected, 0 if multidimensional else insertions_per_segment):
                scale_dict = point["scale_dict"]
                label = _scan_label_from_params(scale_dict)
                workdir = root_dir / label
                copy_from = Path(point["copy_from"]["workdir"])
                refine_row: dict[str, Any] = {
                    "root": str(root_dir),
                    "label": label,
                    "scale_dict": scale_dict,
                    "workdir": str(workdir),
                    "method": "low_energy_linear_interpolation",
                    "left": point["left"]["directory"],
                    "right": point["right"]["directory"],
                    "fraction": point["fraction"],
                    "copy_inputs_from": str(copy_from),
                }
                if workdir.exists():
                    refine_row["status"] = "skipped_existing"
                    row["refinement_skipped"] += 1
                    all_rows.append(refine_row)
                    continue
                workdir.mkdir(parents=True)
                structure = build_scaled_structure_by_params(base, crystal_system, scale_dict)
                poscar = workdir / "POSCAR"
                Poscar(structure).write_file(str(poscar))
                copied = _copy_previous_vasp_inputs(copy_from, workdir)
                metrics = get_structure_metrics_from_poscar(poscar)
                refine_row.update({"status": "created", "copied_inputs_from": copied, "metrics": metrics})
                write_workflow_json(workdir / "workflow.json", refine_row)
                row["refinement_created"] += 1
                all_rows.append(refine_row)

            if multidimensional:
                response = item.get("lattice_response_fit") or {}
                center = response.get("optimum_scales") if response.get("reliable") else best.get("params")
                for point in _multidimensional_refinement_points(item.get("results", []), {str(k): float(v) for k, v in (center or {}).items()}, insertions_per_segment, boundary_extension_count):
                    scale_dict = point["scale_dict"]
                    label = _scan_label_from_params(scale_dict)
                    workdir = root_dir / label
                    copy_from = Path(point["copy_from"]["workdir"])
                    refine_row = {
                        "root": str(root_dir),
                        "label": label,
                        "scale_dict": scale_dict,
                        "workdir": str(workdir),
                        "method": point["method"],
                        "axis": point["axis"],
                        "side": point["side"],
                        "copy_inputs_from": str(copy_from),
                    }
                    if workdir.exists():
                        refine_row["status"] = "skipped_existing"
                        row["refinement_skipped"] += 1
                        all_rows.append(refine_row)
                        continue
                    workdir.mkdir(parents=True)
                    structure = build_scaled_structure_by_params(base, crystal_system, scale_dict)
                    poscar = workdir / "POSCAR"
                    Poscar(structure).write_file(str(poscar))
                    copied = _copy_previous_vasp_inputs(copy_from, workdir)
                    refine_row.update({"status": "created", "copied_inputs_from": copied, "metrics": get_structure_metrics_from_poscar(poscar)})
                    write_workflow_json(workdir / "workflow.json", refine_row)
                    row["refinement_created"] += 1
                    all_rows.append(refine_row)
        outputs.append(row)
        write_workflow_json(root_dir / "lattice_optimization_plan.json", {"root": str(root_dir), "settings": {"low_energy_point_count": low_energy_point_count, "insertions_per_segment": insertions_per_segment, "boundary_extension_count": boundary_extension_count}, "rows": [r for r in all_rows if r.get("root") == str(root_dir)]})
        _safe_write_csv(
            root_dir / "lattice_optimization_summary.csv",
            [r for r in all_rows if r.get("root") == str(root_dir)],
            ["root", "label", "method", "status", "workdir", "scale_dict", "source_workdir", "copy_inputs_from", "left", "right", "fraction", "side", "step_index", "best", "neighbor", "step_sizes", "step_fallback_keys"],
        )
    payload = {
        "task_type": "bulk.lattice_optimization",
        "analysis_source": analysis.get("source", "fresh"),
        "settings": {"low_energy_point_count": low_energy_point_count, "insertions_per_segment": insertions_per_segment, "boundary_extension_count": boundary_extension_count},
        "outputs": outputs,
        "rows": all_rows,
        "created": sum(1 for row in all_rows if row.get("status") == "created"),
    }
    warning = _record_task_or_warning(project, "bulk.lattice_optimization", "lattice_optimization", "created", parameters=payload, metrics={"created": payload["created"]})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def _lattice_optimization_counts(root_dir: Path) -> dict[str, int]:
    path = root_dir / "lattice_optimization_summary.csv"
    counts = {"refinement_created": 0, "refinement_skipped": 0, "eos_fitted_created": 0, "eos_fitted_skipped": 0, "response_fitted_created": 0, "response_fitted_skipped": 0, "boundary_created": 0, "boundary_skipped": 0}
    if not path.is_file():
        return counts
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                method = row.get("method", "")
                status = row.get("status", "")
                if method == "eos_fitted" and status == "created":
                    counts["eos_fitted_created"] += 1
                elif method == "eos_fitted" and status.startswith("skipped"):
                    counts["eos_fitted_skipped"] += 1
                elif method == "response_surface_fitted" and status == "created":
                    counts["response_fitted_created"] += 1
                elif method == "response_surface_fitted" and status.startswith("skipped"):
                    counts["response_fitted_skipped"] += 1
                elif method in {"low_energy_linear_interpolation", "response_surface_axis_refinement"} and status == "created":
                    counts["refinement_created"] += 1
                elif method in {"low_energy_linear_interpolation", "response_surface_axis_refinement"} and status.startswith("skipped"):
                    counts["refinement_skipped"] += 1
                elif method in {"boundary_volume_extension", "parameter_boundary_extension"} and status == "created":
                    counts["boundary_created"] += 1
                elif method in {"boundary_volume_extension", "parameter_boundary_extension"} and status.startswith("skipped"):
                    counts["boundary_skipped"] += 1
    except Exception:
        return counts
    return counts


def _first_eos_fitted_poscar(root_dir: Path) -> str | None:
    for poscar in [*sorted(root_dir.glob("*_response_fitted/POSCAR")), *sorted(root_dir.glob("*_eos_fitted/POSCAR"))]:
        return str(poscar)
    return None


def discover_optimized_bulk_poscars(project: Project) -> dict[str, Any]:
    root = project.path("inputs", "bulk")
    records: list[dict[str, Any]] = []
    for directory in sorted(root.glob("opt_*")) if root.is_dir() else []:
        poscar = directory / "POSCAR"
        if not directory.is_dir() or not poscar.is_file():
            continue
        manifest_path = directory / "optimized_bulk_manifest.json"
        manifest: dict[str, Any] = {}
        if manifest_path.is_file():
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except Exception:
                manifest = {}
        structure_info = manifest.get("structure_info") if isinstance(manifest.get("structure_info"), dict) else {}
        if not structure_info:
            try:
                Structure, *_ = _require_pymatgen()
                structure_info = analyze_structure_object(Structure.from_file(str(poscar)))
            except Exception as exc:
                structure_info = {"symmetry_warning": str(exc)}
        records.append(
            {
                "directory": str(directory),
                "poscar": str(poscar),
                "manifest": str(manifest_path) if manifest_path.is_file() else "",
                "formula": structure_info.get("reduced_formula") or structure_info.get("formula") or "",
                "space_group_symbol": structure_info.get("space_group_symbol", ""),
                "space_group_number": structure_info.get("space_group_number", ""),
                "crystal_system": structure_info.get("crystal_system", ""),
                "cell_type_estimate": structure_info.get("cell_type_estimate", ""),
                "method": manifest.get("method", ""),
                "source_scan_root": manifest.get("source_scan_root", ""),
                "source_workdir": manifest.get("source_workdir", ""),
                "boundary_risk": manifest.get("boundary_risk", False),
            }
        )
    return {"task_type": "bulk.discover_optimized_inputs", "root": str(root), "records": records, "count": len(records)}


def _status_counts(results: list[dict[str, Any]]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in results:
        status = str(row.get("status", "UNKNOWN"))
        counts[status] = counts.get(status, 0) + 1
    return counts


def summarize_bulk_workflow(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    scan_root = Path(root).resolve() if root else project.path("generated", "bulk")
    report = project.path("analysis", "bulk_workflow_summary.json")
    if not scan_root.exists():
        payload = {"task_type": "bulk.workflow_summary", "scan_root": str(scan_root), "roots": [],
                   "report": str(report), "message": "Bulk scan root not found."}
        write_workflow_json(report, payload)
        return payload
    roots = sorted(_analysis_roots(scan_root))
    summaries: list[dict[str, Any]] = []
    for root_dir in roots:
        case_dirs = sorted([p for p in root_dir.iterdir() if is_scan_dir(p)], key=lambda p: p.name)
        summary: dict[str, Any] = {
            "root": str(root_dir),
            "case_count": len(case_dirs),
            "analysis_missing": True,
            "status_counts": {},
            "best_calculated": None,
            "eos": None,
            "lattice_response_fit": None,
            "eos_fitted_poscar": _first_eos_fitted_poscar(root_dir),
            "lattice_optimization": _lattice_optimization_counts(root_dir),
        }
        analysis_file = root_dir / "bulk_analysis.json"
        if analysis_file.is_file():
            try:
                analysis = json.loads(analysis_file.read_text(encoding="utf-8"))
                results = list(analysis.get("results", []))
                best = best_calculated_result(results)
                eos = analysis.get("eos", {})
                response = analysis.get("lattice_response_fit") or {}
                summary.update(
                    {
                        "analysis_missing": False,
                        "converged_count": int(analysis.get("converged_count", 0)),
                        "status_counts": _status_counts(results),
                        "best_calculated": best,
                        "eos": {
                            "success": bool(eos.get("success")),
                            "v0": eos.get("v0"),
                            "e0": eos.get("e0"),
                            "b0_GPa": eos.get("b0_GPa"),
                            "message": eos.get("message", ""),
                        },
                        "lattice_response_fit": {
                            "applicable": bool(response.get("applicable")),
                            "success": bool(response.get("success")),
                            "reliable": bool(response.get("reliable")),
                            "method": response.get("method", ""),
                            "rmse_meV_per_atom": response.get("rmse_meV_per_atom"),
                            "optimum_lattice": response.get("optimum_lattice"),
                            "message": response.get("message", ""),
                        },
                    }
                )
            except Exception as exc:
                summary["analysis_error"] = str(exc)
        summaries.append(summary)
    payload = {"task_type": "bulk.workflow_summary", "scan_root": str(scan_root), "roots": summaries,
               "report": str(report)}
    write_workflow_json(report, payload)
    return payload


def export_optimized_bulk(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    Structure, _, Poscar, _, _ = _require_pymatgen()
    analysis = analyze_bulk_scan_results(project, root=root)
    outputs = []
    for item in analysis["analyses"]:
        root_dir = Path(item["root"])
        opt_root = root_dir / "optimized_bulk"
        opt_root.mkdir(exist_ok=True)
        best = best_calculated_result(item["results"])
        row: dict[str, Any] = {"root": str(root_dir), "best_calculated": None, "eos_fitted": None}
        if best:
            src = Path(best["workdir"]) / "POSCAR"
            dest = opt_root / "best_calculated" / "POSCAR"
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)
            write_workflow_json(dest.parent / "optimized_info.json", {"source": best, "method": "best_calculated"})
            row["best_calculated"] = str(dest)
        if best:
            source_poscar = root_dir / "POSCAR"
            if not source_poscar.is_file():
                source_poscar = Path(best["workdir"]) / "POSCAR"
            base = Structure.from_file(str(source_poscar))
            crystal_system = _crystal_system_for_root(root_dir, base, {str(k): float(v) for k, v in (best.get("params") or {}).items()})
            fitted_result = _analysis_fitted_structure(root_dir, item, best, base, crystal_system)
        else:
            fitted_result = None
        if fitted_result is not None:
            fitted, fitted_params, fitted_method, fitted_analysis = fitted_result
            dest = opt_root / fitted_method / "POSCAR"
            dest.parent.mkdir(parents=True, exist_ok=True)
            Poscar(fitted).write_file(str(dest))
            write_workflow_json(dest.parent / "optimized_info.json", {"source": best, "method": fitted_method, "scale_dict": fitted_params, "fit": fitted_analysis})
            row[fitted_method] = str(dest)
        outputs.append(row)
    payload = {"task_type": "bulk.optimized_export", "outputs": outputs}
    warning = _record_task_or_warning(project, "bulk.optimized_export", "optimized_bulk", "created", parameters=payload, metrics={"count": len(outputs)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def export_optimized_bulk_to_inputs(
    project: Project,
    root: str | Path | None = None,
    prefer: str = "eos_fitted",
    allow_boundary_export: bool = True,
    overwrite: bool = True,
    symprec: float = 0.01,
    archive_to_library: bool = False,
    archive_root: str | Path | None = None,
) -> dict[str, Any]:
    Structure, _, Poscar, _, _ = _require_pymatgen()
    analysis = load_or_analyze_bulk_scan_results(project, root=root)
    outputs: list[dict[str, Any]] = []
    for item in analysis.get("analyses", []):
        root_dir = Path(str(item.get("root")))
        results = list(item.get("results", []))
        best = best_calculated_result(results)
        response = item.get("lattice_response_fit") or {}
        position = classify_best_parameter_boundaries(results) if response.get("applicable") else classify_best_volume_position(results)
        eos = item.get("eos") or {}
        row: dict[str, Any] = {
            "source_scan_root": str(root_dir),
            "method": "",
            "status": "",
            "destination_dir": "",
            "poscar": "",
            "manifest": "",
            "boundary_risk": bool(position.get("is_boundary")),
            "boundary_side": position.get("extension_side") or position.get("boundaries") or "",
            "best_calculated": best,
        }
        if not best:
            row["status"] = "skipped_no_converged_best"
            outputs.append(row)
            continue
        if row["boundary_risk"] and not allow_boundary_export:
            row["status"] = "skipped_boundary_risk"
            outputs.append(row)
            continue

        best_dir = Path(str(best.get("workdir")))
        best_poscar = best_dir / "POSCAR"
        if not best_poscar.is_file():
            row["status"] = "skipped_missing_best_poscar"
            outputs.append(row)
            continue

        method = "best_calculated"
        source_structure = Structure.from_file(str(best_poscar))
        export_structure = source_structure
        eos_scale: float | None = None
        fitted_params: dict[str, float] | None = None
        fitted_analysis: dict[str, Any] = {}
        if prefer == "eos_fitted":
            base_poscar = root_dir / "POSCAR"
            base = Structure.from_file(str(base_poscar)) if base_poscar.is_file() else source_structure
            crystal_system = _crystal_system_for_root(root_dir, base, {str(k): float(v) for k, v in (best.get("params") or {}).items()})
            fitted_result = _analysis_fitted_structure(root_dir, item, best, base, crystal_system)
            if fitted_result is not None:
                export_structure, fitted_params, method, fitted_analysis = fitted_result
                if method == "eos_fitted" and eos.get("success") and best.get("metrics"):
                    eos_scale = (float(eos["v0"]) / float(best["metrics"]["volume"])) ** (1.0 / 3.0)

        base, structure_info = _optimized_bulk_library_dir(project, export_structure, symprec=symprec)
        dest_dir = _bulk_output_directory(base, "optimized_bulk_manifest.json",
                                          {"source_scan_root": str(root_dir)})
        dest_poscar = dest_dir / "POSCAR"
        manifest_path = dest_dir / "optimized_bulk_manifest.json"
        if dest_poscar.exists() and not overwrite:
            try:
                existing = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                existing = {}
            row.update(method=existing.get("method", ""), status="skipped_existing", destination_dir=str(dest_dir),
                       poscar=str(dest_poscar), manifest=str(manifest_path) if manifest_path.is_file() else "",
                       structure_info=analyze_structure_object(Structure.from_file(str(dest_poscar)), symprec=symprec),
                       copied_files={})
            outputs.append(row)
            continue
        status = "updated" if dest_poscar.exists() else "exported"
        Poscar(export_structure).write_file(str(dest_poscar))
        copied = _copy_optimized_bulk_related_files(best_dir, dest_dir, method)
        manifest = {
            "task_type": "bulk.optimized_input_export",
            "method": method,
            "source_scan_root": str(root_dir),
            "source_workdir": str(best_dir),
            "source_poscar": str(best_poscar),
            "destination_dir": str(dest_dir),
            "poscar": str(dest_poscar),
            "best_calculated": best,
            "boundary_risk": row["boundary_risk"],
            "boundary_side": row["boundary_side"],
            "eos": eos if method == "eos_fitted" else {},
            "isotropic_scale_from_best": eos_scale,
            "lattice_response_fit": fitted_analysis if method == "response_surface_fitted" else {},
            "fitted_scale_dict": fitted_params,
            "copied_files": copied,
            "structure_info": structure_info,
        }
        if archive_to_library:
            from .bulk_archive import archive_bulk_calculation
            try:
                archive = archive_bulk_calculation(best_dir, root_dir, source_structure,
                    archive_root=archive_root, local_export_method=method, symprec=symprec)
            except (OSError, ValueError) as exc:
                archive = {"status": "failed", "error": str(exc), "source_workdir": str(best_dir)}
            row["library_archive"] = archive
            manifest["library_archive"] = archive
        info_path = dest_dir / "optimized_info.json"
        write_workflow_json(manifest_path, manifest)
        write_workflow_json(info_path, manifest)
        row.update(
            {
                "method": method,
                "status": status,
                "destination_dir": str(dest_dir),
                "poscar": str(dest_poscar),
                "manifest": str(manifest_path),
                "copied_files": copied,
                "structure_info": structure_info,
            }
        )
        outputs.append(row)
    payload = {
        "task_type": "bulk.optimized_input_export",
        "analysis_source": analysis.get("source", "fresh"),
        "prefer": prefer,
        "allow_boundary_export": allow_boundary_export,
        "outputs": outputs,
        "exported": sum(1 for row in outputs if row.get("status") in {"exported", "updated"}),
        "skipped": sum(1 for row in outputs if str(row.get("status", "")).startswith("skipped")),
    }
    write_workflow_json(project.path("inputs", "bulk", "optimized_bulk_exports.json"), payload)
    warning = _record_task_or_warning(project, "bulk.optimized_input_export", "optimized_bulk_inputs", "created", parameters=payload, metrics={"exported": payload["exported"]})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def generate_refinement_scan_points(
    project: Project,
    root: str | Path | None = None,
    span: float = 0.01,
    step: float = 0.005,
    queue: str | None = None,
    prepare_potcar: bool = True,
    *,
    nodes: int | float | None = None,
    cores: int | None = None,
) -> dict[str, Any]:
    resources = asdict(resolve_lsf_resources(project.config, queue, nodes, cores=cores))
    Structure, _, Poscar, _, _ = _require_pymatgen()
    analysis = analyze_bulk_scan_results(project, root=root)
    created_rows: list[dict[str, Any]] = []
    for item in analysis["analyses"]:
        root_dir = Path(item["root"])
        best = best_calculated_result(item["results"])
        if not best:
            continue
        params = best.get("params") or {"iso": 1.0}
        values: dict[str, list[float]] = {}
        for key, center in params.items():
            n = int(round((2 * span) / step))
            values[key] = [round(float(center) - span + i * step, SCALE_DECIMALS) for i in range(n + 1)]
        labels: list[tuple[str, dict[str, float]]] = []
        for combo in itertools.product(*[values[key] for key in values]):
            scale_dict = dict(zip(values.keys(), combo))
            labels.append(("_".join(f"{k}_{v:.{SCALE_DECIMALS}f}" for k, v in scale_dict.items()), scale_dict))
        source_poscar = root_dir / "POSCAR"
        if not source_poscar.is_file():
            source_poscar = Path(best["workdir"]) / "POSCAR"
        base = Structure.from_file(str(source_poscar))
        crystal_system = "unknown"
        scan_info = root_dir / "scan_info.json"
        if scan_info.is_file():
            try:
                import json

                data = json.loads(scan_info.read_text(encoding="utf-8"))
                crystal_system = str(data.get("symmetry", {}).get("crystal_system", "unknown"))
            except Exception:
                crystal_system = "unknown"
        if crystal_system == "unknown":
            keys = set(params)
            if keys == {"a"}:
                crystal_system = "cubic"
            elif keys == {"a", "c"}:
                crystal_system = "tetragonal"
            elif keys == {"a", "b", "c"}:
                crystal_system = "orthorhombic"
            elif keys == {"iso"}:
                crystal_system = "unknown"
        if crystal_system == "unknown" and source_poscar.is_file():
            try:
                crystal_system = str(analyze_structure_object(base).get("crystal_system", "unknown"))
            except Exception:
                crystal_system = "unknown"
        for label, scale_dict in labels:
            workdir = root_dir / label
            row = {"root": str(root_dir), "label": label, "scale_dict": scale_dict, "workdir": str(workdir)}
            if workdir.exists():
                row["status"] = "skipped_existing"
                created_rows.append(row)
                continue
            workdir.mkdir(parents=True)
            structure = build_scaled_structure_by_params(base, crystal_system, scale_dict)
            poscar = workdir / "POSCAR"
            Poscar(structure).write_file(str(poscar))
            _prepare_vasp_inputs(project, workdir, poscar, queue=queue, nodes=nodes, cores=cores, prepare_potcar=prepare_potcar)
            row["status"] = "created"
            created_rows.append(row)
    result = {"task_type": "bulk.refinement_generate", "rows": created_rows,
              "created": sum(1 for row in created_rows if row.get("status") == "created"), "lsf_resources": resources}
    warning = _record_task_or_warning(project, "bulk.refinement_generate", "refinement", "created", parameters=result, metrics={"created": result["created"]})
    if warning:
        result["task_record_warning"] = warning
    return result


def copy_legacy_bulk_script(project: Project) -> Path:
    source = project.root / "bulk_vasp_symm_scan_modified_v4_scale3.py"
    if not source.exists():
        raise FileNotFoundError(source)
    dest = project.path(".swf", "legacy_baseline", source.name)
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, dest)
    return dest
