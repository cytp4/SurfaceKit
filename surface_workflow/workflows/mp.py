from __future__ import annotations

import csv
import hashlib
import os
import re
import shutil
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any

from ..parsing import clean_formula_string, generate_nonempty_subsets, parse_elements
from ..project import Project
from ..summary import write_workflow_json


MP_CREDENTIAL_DIRECTORY = ".surfacekit-credentials"
QUERY_MODE_COMBINATIONS = "combinations"
QUERY_MODE_FULL_SYSTEM = "full-system"
QUERY_MODES = {QUERY_MODE_COMBINATIONS, QUERY_MODE_FULL_SYSTEM}


SUMMARY_FIELDS = [
    "group",
    "query_chemsys",
    "input_elements",
    "material_id",
    "formula",
    "elements_in_material",
    "num_elements_in_material",
    "energy_above_hull",
    "is_stable",
    "nsites",
    "poscar_filename",
    "save_directory",
    "poscar_num_atoms",
    "poscar_elements",
    "poscar_num_elements",
    "poscar_composition",
    "poscar_formula_full",
    "poscar_formula_reduced",
    "lattice_a",
    "lattice_b",
    "lattice_c",
    "angle_alpha",
    "angle_beta",
    "angle_gamma",
    "cell_volume",
    "space_group_symbol",
    "space_group_number",
    "crystal_system",
    "lattice_type",
    "primitive_num_atoms",
    "primitive_formula_reduced",
    "conventional_num_atoms",
    "conventional_formula_reduced",
    "poscar_cell_type_estimate",
    "is_primitive_cell_estimate",
    "is_conventional_cell_estimate",
    "supercell_multiplier_vs_primitive",
    "symmetry_warning",
]


def mp_api_key_path(project: Project) -> Path:
    """Per-user credential path, outside the project and keyed by its location."""
    identity = hashlib.sha256(os.fsencode(os.path.normcase(str(project.root.resolve())))).hexdigest()
    return Path.home() / MP_CREDENTIAL_DIRECTORY / "mp" / identity


def format_energy_dir(energy_max: float, num_sites_max: int) -> str:
    return f"eah_{float(energy_max):.2f}_nsites_{int(num_sites_max)}"


def sanitize_filename_token(text: object, fallback: str = "unknown") -> str:
    token = re.sub(r"[^A-Za-z0-9+\-.]+", "", str(text).strip().replace(" ", ""))
    return token or fallback


def cell_type_suffix(record: dict[str, object]) -> str:
    cell_type = str(record.get("poscar_cell_type_estimate", "")).lower()
    if cell_type == "primitive_cell+conventional_cell":
        return "primitive_conventional"
    if cell_type == "primitive_cell":
        return "primitive"
    if cell_type == "conventional_cell":
        return "conventional"
    return "unknown"


def build_mp_poscar_filename(group_name: str, material_id: str, formula: str, structure_info: dict[str, object]) -> str:
    sg_symbol = sanitize_filename_token(structure_info.get("space_group_symbol", "unknown"))
    sg_number = sanitize_filename_token(structure_info.get("space_group_number", "unknown"))
    suffix = cell_type_suffix(structure_info)
    return f"POSCAR_{group_name}_{material_id}_{clean_formula_string(formula)}_{sg_symbol}_{sg_number}_{suffix}"


def _resolve_scan_root(project: Project, root: str | Path) -> Path:
    base = Path(root).expanduser()
    if not base.is_absolute():
        base = project.root / base
    return base.resolve()


def _mp_scan_roots(project: Project, root: str | Path | None = None, include_legacy: bool = True) -> list[Path]:
    roots: list[Path] = []
    if root is not None:
        roots.append(_resolve_scan_root(project, root))
    else:
        roots.append(project.mp_library_root)
        if include_legacy:
            roots.append(project.path("inputs"))
    return roots


def _poscar_files_under(directory: Path, recursive: bool = True) -> list[Path]:
    if not directory.exists():
        return []
    iterator = directory.rglob("POSCAR*") if recursive else directory.glob("POSCAR*")
    return sorted(path for path in iterator if path.is_file())


def _directory_modified_time(paths: list[Path], fallback: Path) -> float:
    if paths:
        return max(path.stat().st_mtime for path in paths)
    try:
        return fallback.stat().st_mtime
    except OSError:
        return 0.0


def _infer_mp_output_directory(leaf_dir: Path, scan_root: Path) -> Path:
    current = leaf_dir
    while True:
        if (current / "materials_summary.json").is_file():
            return current
        if current == scan_root or current.parent == current:
            break
        current = current.parent

    if leaf_dir.name.endswith("_only") and leaf_dir.parent != leaf_dir:
        return leaf_dir.parent
    return leaf_dir


def list_mp_poscar_leaf_directories(
    project: Project,
    root: str | Path | None = None,
    include_legacy: bool = True,
) -> list[dict[str, object]]:
    roots = _mp_scan_roots(project, root=root, include_legacy=include_legacy)
    rows: list[dict[str, object]] = []
    seen: set[Path] = set()
    for base in roots:
        if not base.exists():
            continue
        dirs = {path.parent for path in base.rglob("POSCAR*") if path.is_file()}
        for directory in dirs:
            resolved = directory.resolve()
            if resolved in seen:
                continue
            seen.add(resolved)
            poscars = sorted(path for path in directory.glob("POSCAR*") if path.is_file())
            if not poscars:
                continue
            mtime = max(path.stat().st_mtime for path in poscars)
            rows.append(
                {
                    "directory": str(directory),
                    "poscar_count": len(poscars),
                    "modified_time": mtime,
                    "poscars": [str(path) for path in poscars],
                }
            )
    return sorted(rows, key=lambda row: (-float(row["modified_time"]), str(row["directory"])))


def list_mp_poscar_directories(project: Project, root: str | Path | None = None, include_legacy: bool = True) -> list[dict[str, object]]:
    return list_mp_poscar_leaf_directories(project, root=root, include_legacy=include_legacy)


def list_mp_output_directories(
    project: Project,
    root: str | Path | None = None,
    include_legacy: bool = True,
) -> list[dict[str, object]]:
    roots = _mp_scan_roots(project, root=root, include_legacy=include_legacy)
    rows_by_dir: dict[Path, dict[str, object]] = {}
    for base in roots:
        if not base.exists():
            continue

        explicit_roots = {path.parent.resolve() for path in base.rglob("materials_summary.json") if path.is_file()}
        for directory in explicit_roots:
            poscars = _poscar_files_under(directory, recursive=True)
            rows_by_dir[directory] = {
                "directory": str(directory),
                "poscar_count": len(poscars),
                "leaf_directory_count": len({path.parent.resolve() for path in poscars}),
                "modified_time": _directory_modified_time(poscars, directory),
                "has_materials_summary": True,
                "poscars": [str(path) for path in poscars],
            }

        leaf_dirs = {path.parent.resolve() for path in base.rglob("POSCAR*") if path.is_file()}
        for leaf_dir in leaf_dirs:
            output_dir = _infer_mp_output_directory(leaf_dir, base).resolve()
            if output_dir in rows_by_dir:
                continue
            poscars = _poscar_files_under(output_dir, recursive=True)
            if not poscars:
                continue
            rows_by_dir[output_dir] = {
                "directory": str(output_dir),
                "poscar_count": len(poscars),
                "leaf_directory_count": len({path.parent.resolve() for path in poscars}),
                "modified_time": _directory_modified_time(poscars, output_dir),
                "has_materials_summary": (output_dir / "materials_summary.json").is_file(),
                "poscars": [str(path) for path in poscars],
            }

    return sorted(rows_by_dir.values(), key=lambda row: (-float(row["modified_time"]), str(row["directory"])))


def mp_library_status(project: Project) -> dict[str, object]:
    root = project.mp_library_root
    old_inputs = project.path("inputs")
    library_poscars = list(root.rglob("POSCAR*")) if root.exists() else []
    legacy_poscars = list(old_inputs.rglob("POSCAR*")) if old_inputs.exists() else []
    latest = find_latest_mp_output_dir(project)
    output_directories = list_mp_output_directories(project, root=root, include_legacy=False)
    leaf_directories = list_mp_poscar_leaf_directories(project, root=root, include_legacy=False)
    warnings = []
    if not root.exists():
        warnings.append("MP library path does not exist. Check [directories].mp_library in workflow.toml.")
    elif not library_poscars:
        warnings.append("No POSCAR* files were found under the MP library path.")
    return {
        "material_library": project.material_library_root,
        "mp_library_config_value": str(project.config.mp_library),
        "mp_library": root,
        "mp_library_exists": root.exists(),
        "mp_library_poscar_count": sum(1 for path in library_poscars if path.is_file()),
        "mp_output_directory_count": len(output_directories),
        "mp_output_directories": [
            {
                "directory": row["directory"],
                "poscar_count": row["poscar_count"],
                "leaf_directory_count": row["leaf_directory_count"],
                "modified_time": row["modified_time"],
                "has_materials_summary": row["has_materials_summary"],
            }
            for row in output_directories
        ],
        "mp_poscar_leaf_directory_count": len(leaf_directories),
        "mp_library_poscar_directories": [
            {
                "directory": row["directory"],
                "poscar_count": row["poscar_count"],
                "modified_time": row["modified_time"],
            }
            for row in leaf_directories
        ],
        "legacy_inputs": old_inputs,
        "legacy_inputs_poscar_count": sum(1 for path in legacy_poscars if path.is_file()),
        "latest_mp_output_dir": latest or "",
        "warnings": warnings,
    }


def default_mp_output_dir(
    project: Project,
    elements: list[str],
    query_mode: str,
    energy_max: float,
    num_sites_max: int,
    output_name: str | None = None,
) -> Path:
    root = project.mp_library_root
    if output_name:
        requested = Path(output_name).expanduser()
        if requested.is_absolute():
            return requested
        return root / requested
    return root / "-".join(elements) / normalize_query_mode(query_mode) / format_energy_dir(energy_max, num_sites_max)


def _credential_path(project: Project, *, create: bool = False) -> Path:
    path = mp_api_key_path(project)
    for directory in (path.parent.parent, path.parent):
        if directory.is_symlink():
            raise ValueError("MP credential storage cannot be a symbolic link.")
        if create:
            directory.mkdir(mode=0o700, exist_ok=True)
        if directory.exists() and os.name != "nt":
            info = directory.stat()
            if info.st_uid != os.getuid() or info.st_mode & 0o077:
                raise ValueError("MP credential storage must be private to the current OS user (0700).")
    if path.is_symlink():
        raise ValueError("MP credential file cannot be a symbolic link.")
    if path.exists() and os.name != "nt":
        info = path.stat()
        if info.st_uid != os.getuid() or info.st_mode & 0o077:
            raise ValueError("MP credential file must be private to the current OS user (0600).")
    return path


def get_mp_api_key(project: Project) -> tuple[str | None, str | None]:
    path = _credential_path(project)
    try:
        stored = path.read_text(encoding="utf-8").strip()
    except FileNotFoundError:
        return None, None
    if os.name == "nt":
        from ..web.desktop import protect
        stored = protect(stored, decrypt=True)
    return (stored, "project-user-store") if stored else (None, None)


def get_mp_api_status(project: Project) -> dict[str, object]:
    key, source = get_mp_api_key(project)
    return {"configured": bool(key), "source": source or ""}


def save_mp_api_key(project: Project, api_key: str) -> dict[str, object]:
    key = api_key.strip() if isinstance(api_key, str) else ""
    if not re.fullmatch(r"[A-Za-z0-9_-]{8,256}", key):
        raise ValueError("请填写有效的 Materials Project API 密钥。")
    path = _credential_path(project, create=True)
    if os.name == "nt":
        from ..web.desktop import protect
        key = protect(key)
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(key + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            handle.close()
            temporary.unlink(missing_ok=True)
            raise
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return {"status": "saved"}


def clear_mp_api_key(project: Project) -> None:
    _credential_path(project).unlink(missing_ok=True)


def validate_energy_max(value: float) -> float:
    energy = float(value)
    if not 0 <= energy <= 0.5:
        raise ValueError("energy_above_hull e_max must be between 0 and 0.5.")
    return energy


def validate_num_sites_max(value: int) -> int:
    nsites = int(value)
    if not 1 <= nsites <= 200:
        raise ValueError("num_sites max must be between 1 and 200.")
    return nsites


def normalize_query_mode(query_mode: str) -> str:
    mode = query_mode.strip().lower().replace("_", "-")
    aliases = {
        "combination": QUERY_MODE_COMBINATIONS,
        "combinations": QUERY_MODE_COMBINATIONS,
        "subsets": QUERY_MODE_COMBINATIONS,
        "all-subsets": QUERY_MODE_COMBINATIONS,
        "full": QUERY_MODE_FULL_SYSTEM,
        "full-system": QUERY_MODE_FULL_SYSTEM,
        "all-elements": QUERY_MODE_FULL_SYSTEM,
    }
    normalized = aliases.get(mode, mode)
    if normalized not in QUERY_MODES:
        raise ValueError(f"Unknown MP query mode: {query_mode}")
    return normalized


def make_group_name(elements: tuple[str, ...]) -> str:
    return f"{'-'.join(elements)}_only"


def build_query_groups(elements: list[str], query_mode: str) -> list[dict[str, object]]:
    mode = normalize_query_mode(query_mode)
    combos = generate_nonempty_subsets(elements) if mode == QUERY_MODE_COMBINATIONS else [tuple(elements)]
    groups = []
    for combo in combos:
        groups.append(
            {
                "elements": list(combo),
                "group": make_group_name(combo),
                "chemsys": "-".join(combo),
                "exact_element_set": list(combo),
            }
        )
    return groups


def fmt_float(value: Any, ndigits: int = 10) -> str:
    try:
        if value is None:
            return ""
        return f"{float(value):.{ndigits}f}"
    except Exception:
        return str(value)


def composition_as_element_count_string(structure: Structure) -> str:
    parts = []
    for element, amount in sorted(structure.composition.get_el_amt_dict().items()):
        if abs(amount - int(amount)) < 1e-8:
            amount_text = str(int(amount))
        else:
            amount_text = fmt_float(amount, 6)
        parts.append(f"{element}:{amount_text}")
    return "; ".join(parts)


def element_list_string(structure: Structure) -> str:
    return ",".join(str(el) for el in structure.composition.elements)


def get_symmetry_data(structure: Structure, symprec: float = 0.01) -> dict[str, Any]:
    try:
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

        analyzer = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
        primitive = analyzer.get_primitive_standard_structure()
        conventional = analyzer.get_conventional_standard_structure()
        return {
            "space_group_symbol": analyzer.get_space_group_symbol(),
            "space_group_number": analyzer.get_space_group_number(),
            "crystal_system": analyzer.get_crystal_system(),
            "lattice_type": analyzer.get_lattice_type(),
            "primitive_structure": primitive,
            "conventional_structure": conventional,
            "symmetry_warning": "",
        }
    except Exception as exc:
        return {
            "space_group_symbol": "unknown",
            "space_group_number": "unknown",
            "crystal_system": "unknown",
            "lattice_type": "unknown",
            "primitive_structure": None,
            "conventional_structure": None,
            "symmetry_warning": f"symmetry analysis failed: {exc}",
        }


def estimate_poscar_cell_type(
    poscar_natoms: int,
    primitive_natoms: int | str,
    conventional_natoms: int | str,
) -> tuple[str, bool, bool, int | str]:
    if primitive_natoms in (None, "", 0) or conventional_natoms in (None, "", 0):
        return "unknown", False, False, ""
    try:
        poscar_n = int(poscar_natoms)
        primitive_n = int(primitive_natoms)
        conventional_n = int(conventional_natoms)
    except Exception:
        return "unknown", False, False, ""

    multiplier: int | str = ""
    if primitive_n > 0 and poscar_n % primitive_n == 0:
        multiplier = poscar_n // primitive_n

    is_primitive = poscar_n == primitive_n
    is_conventional = poscar_n == conventional_n
    if is_primitive and is_conventional:
        return "primitive_cell+conventional_cell", True, True, multiplier
    if is_primitive:
        return "primitive_cell", True, False, multiplier
    if is_conventional:
        return "conventional_cell", False, True, multiplier
    if isinstance(multiplier, int) and multiplier > 1:
        return f"supercell_or_nonprimitive_cell_{multiplier}x_primitive", False, False, multiplier
    return "nonstandard_or_unknown_cell", False, False, multiplier


def analyze_structure(structure: Structure, symprec: float = 0.01) -> dict[str, object]:
    lattice = structure.lattice
    a, b, c = lattice.abc
    alpha, beta, gamma = lattice.angles

    symm = get_symmetry_data(structure, symprec=symprec)
    primitive = symm["primitive_structure"]
    conventional = symm["conventional_structure"]
    primitive_natoms = len(primitive) if primitive is not None else ""
    conventional_natoms = len(conventional) if conventional is not None else ""
    primitive_formula = primitive.composition.reduced_formula if primitive is not None else ""
    conventional_formula = conventional.composition.reduced_formula if conventional is not None else ""
    cell_type, is_primitive, is_conventional, multiplier = estimate_poscar_cell_type(
        len(structure), primitive_natoms, conventional_natoms
    )

    return {
        "poscar_num_atoms": len(structure),
        "poscar_elements": element_list_string(structure),
        "poscar_num_elements": len(structure.composition.elements),
        "poscar_composition": composition_as_element_count_string(structure),
        "poscar_formula_full": structure.composition.formula.replace(" ", ""),
        "poscar_formula_reduced": structure.composition.reduced_formula,
        "lattice_a": fmt_float(a),
        "lattice_b": fmt_float(b),
        "lattice_c": fmt_float(c),
        "angle_alpha": fmt_float(alpha),
        "angle_beta": fmt_float(beta),
        "angle_gamma": fmt_float(gamma),
        "cell_volume": fmt_float(structure.volume),
        "space_group_symbol": symm["space_group_symbol"],
        "space_group_number": symm["space_group_number"],
        "crystal_system": symm["crystal_system"],
        "lattice_type": symm["lattice_type"],
        "primitive_num_atoms": primitive_natoms,
        "primitive_formula_reduced": primitive_formula,
        "conventional_num_atoms": conventional_natoms,
        "conventional_formula_reduced": conventional_formula,
        "poscar_cell_type_estimate": cell_type,
        "is_primitive_cell_estimate": is_primitive,
        "is_conventional_cell_estimate": is_conventional,
        "supercell_multiplier_vs_primitive": multiplier,
        "symmetry_warning": symm["symmetry_warning"],
    }


def create_mp_download_plan(
    project: Project,
    elements: str,
    energy_max: float,
    num_sites_max: int,
    query_mode: str = QUERY_MODE_COMBINATIONS,
) -> dict[str, object]:
    parsed = parse_elements(elements)
    energy = validate_energy_max(energy_max)
    nsites = validate_num_sites_max(num_sites_max)
    mode = normalize_query_mode(query_mode)
    groups = build_query_groups(parsed, mode)
    out = project.path("inputs", "mp_download_plan.json")
    payload = {
        "task_type": "mp.download",
        "status": "planned",
        "elements": parsed,
        "query_mode": mode,
        "energy_above_hull_min": 0.0,
        "energy_above_hull_max": energy,
        "num_sites_min": 1,
        "num_sites_max": nsites,
        "query_groups": groups,
    }
    write_workflow_json(out, payload)
    warning = _record_task_or_warning(project, "mp.download", "-".join(parsed), "planned", output_path=out, parameters=payload)
    if warning:
        payload["task_record_warning"] = warning
    return payload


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


def _record_from_structure(
    structure: Structure,
    group: str,
    chemsys: str,
    input_elements: list[str],
    material_id: str = "",
    formula: str = "",
    energy_above_hull: Any = "",
    is_stable: Any = "",
    nsites: Any = "",
    poscar_path: Path | None = None,
) -> dict[str, object]:
    record: dict[str, object] = {
        "group": group,
        "query_chemsys": chemsys,
        "input_elements": ",".join(input_elements),
        "material_id": material_id,
        "formula": formula or structure.composition.reduced_formula,
        "elements_in_material": element_list_string(structure),
        "num_elements_in_material": len(structure.composition.elements),
        "energy_above_hull": energy_above_hull,
        "is_stable": is_stable,
        "nsites": nsites or len(structure),
        "poscar_filename": poscar_path.name if poscar_path is not None else "",
        "save_directory": str(poscar_path.parent) if poscar_path is not None else "",
    }
    record.update(analyze_structure(structure))
    return record


def _write_csv(path: Path, records: list[dict[str, object]], fieldnames: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for record in records:
            writer.writerow(record)
    return path


def write_readable_summary_txt(records: list[dict[str, object]], path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for index, record in enumerate(records, start=1):
            fh.write("=" * 88 + "\n")
            fh.write(f"POSCAR record {index}: {record.get('poscar_filename', '')}\n")
            fh.write("=" * 88 + "\n")
            for key in SUMMARY_FIELDS:
                fh.write(f"{key:36}: {record.get(key, '')}\n")
            fh.write("\n")
    return path


def write_readable_summary_csv(records: list[dict[str, object]], path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        for index, record in enumerate(records, start=1):
            writer.writerow([f"POSCAR record {index}", record.get("poscar_filename", "")])
            writer.writerow(["Field", "Value"])
            for key in SUMMARY_FIELDS:
                writer.writerow([key, record.get(key, "")])
            writer.writerow([])
    return path


def _write_count_csv(path: Path, key_name: str, counts: Counter[str]) -> Path:
    rows = [{key_name: key, "count": count} for key, count in sorted(counts.items(), key=lambda x: (-x[1], x[0]))]
    return _write_csv(path, rows, [key_name, "count"])


def _write_mp_outputs(outdir: Path, records: list[dict[str, object]], query_groups: list[dict[str, object]]) -> dict[str, object]:
    records = sorted(
        records,
        key=lambda r: (
            int(r.get("num_elements_in_material") or 0),
            str(r.get("group", "")),
            str(r.get("formula", "")),
            str(r.get("material_id", "")),
            str(r.get("poscar_filename", "")),
        ),
    )
    table_csv = _write_csv(outdir / "materials_summary_table.csv", records, SUMMARY_FIELDS)
    readable_csv = write_readable_summary_csv(records, outdir / "materials_summary.csv")
    readable_txt = write_readable_summary_txt(records, outdir / "materials_summary_readable.txt")

    group_counts = Counter(str(record.get("group", "unknown")) for record in records)
    group_rows = [
        {"group": str(group["group"]), "count": group_counts.get(str(group["group"]), 0)}
        for group in query_groups
    ]
    group_counts_csv = _write_csv(outdir / "group_counts.csv", group_rows, ["group", "count"])

    space_group_counts = Counter(
        f"{record.get('space_group_symbol', 'unknown')} ({record.get('space_group_number', 'unknown')})"
        for record in records
    )
    space_group_counts_csv = _write_count_csv(outdir / "space_group_counts.csv", "space_group", space_group_counts)

    cell_type_counts = Counter(str(record.get("poscar_cell_type_estimate", "unknown")) for record in records)
    cell_type_counts_csv = _write_count_csv(outdir / "poscar_cell_type_counts.csv", "poscar_cell_type_estimate", cell_type_counts)

    metrics = {
        "total_poscars": len(records),
        "primitive_cell_count": sum(1 for record in records if record.get("is_primitive_cell_estimate") is True),
        "conventional_cell_count": sum(1 for record in records if record.get("is_conventional_cell_estimate") is True),
        "space_group_counts": dict(space_group_counts),
        "cell_type_counts": dict(cell_type_counts),
    }
    summary_json = write_workflow_json(
        outdir / "materials_summary.json",
        {
            "metrics": metrics,
            "files": {
                "materials_summary_table_csv": table_csv,
                "materials_summary_csv": readable_csv,
                "materials_summary_readable_txt": readable_txt,
                "group_counts_csv": group_counts_csv,
                "space_group_counts_csv": space_group_counts_csv,
                "poscar_cell_type_counts_csv": cell_type_counts_csv,
            },
            "records": records,
        },
    )
    return {
        "output_dir": outdir,
        "records": records,
        "metrics": metrics,
        "files": {
            "summary_json": summary_json,
            "materials_summary_table_csv": table_csv,
            "materials_summary_csv": readable_csv,
            "materials_summary_readable_txt": readable_txt,
            "group_counts_csv": group_counts_csv,
            "space_group_counts_csv": space_group_counts_csv,
            "poscar_cell_type_counts_csv": cell_type_counts_csv,
        },
    }


def download_mp_poscars(
    project: Project,
    elements: str,
    energy_max: float = 0.2,
    num_sites_max: int = 200,
    query_mode: str = QUERY_MODE_COMBINATIONS,
    output_name: str | None = None,
) -> dict[str, object]:
    api_key, source = get_mp_api_key(project)
    if not api_key:
        raise RuntimeError("当前项目尚未设置 Materials Project API 密钥。请先在结构输入中单独设置。")
    try:
        from mp_api.client import MPRester
    except ModuleNotFoundError as exc:
        raise RuntimeError("mp-api is not installed. Install it with: python -m pip install mp-api") from exc
    try:
        import pymatgen  # noqa: F401
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is not installed. Install it with: python -m pip install pymatgen") from exc

    parsed = parse_elements(elements)
    energy = validate_energy_max(energy_max)
    nsites = validate_num_sites_max(num_sites_max)
    mode = normalize_query_mode(query_mode)
    groups = build_query_groups(parsed, mode)
    outdir = default_mp_output_dir(project, parsed, mode, energy, nsites, output_name=output_name)
    outdir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, object]] = []
    saved_material_ids: set[str] = set()

    with MPRester(api_key) as mpr:
        for group in groups:
            group_name = str(group["group"])
            chemsys = str(group["chemsys"])
            exact_elements = set(str(x) for x in group["exact_element_set"])
            group_dir = outdir / group_name
            group_dir.mkdir(parents=True, exist_ok=True)
            docs = mpr.materials.summary.search(
                chemsys=chemsys,
                energy_above_hull=(0.0, energy),
                num_sites=(1, nsites),
                fields=[
                    "material_id",
                    "formula_pretty",
                    "energy_above_hull",
                    "is_stable",
                    "nsites",
                    "structure",
                ],
            )
            for doc in docs:
                material_id = str(doc.material_id)
                if material_id in saved_material_ids:
                    continue
                structure = doc.structure
                species_set = {str(el) for el in structure.composition.elements}
                if species_set != exact_elements:
                    continue
                formula = str(doc.formula_pretty)
                structure_info = analyze_structure(structure)
                poscar_name = build_mp_poscar_filename(group_name, material_id, formula, structure_info)
                poscar_path = group_dir / poscar_name
                structure.to(filename=str(poscar_path), fmt="poscar")
                records.append(
                    _record_from_structure(
                        structure,
                        group=group_name,
                        chemsys=chemsys,
                        input_elements=parsed,
                        material_id=material_id,
                        formula=formula,
                        energy_above_hull=doc.energy_above_hull,
                        is_stable=doc.is_stable,
                        nsites=doc.nsites,
                        poscar_path=poscar_path,
                    )
                )
                saved_material_ids.add(material_id)

    outputs = _write_mp_outputs(outdir, records, groups)
    payload = {
        "task_type": "mp.download",
        "status": "downloaded",
        "elements": parsed,
        "query_mode": mode,
        "energy_above_hull_max": energy,
        "num_sites_max": nsites,
        "api_key_source": source,
        "output_dir": outputs["output_dir"],
        "metrics": outputs["metrics"],
        "files": outputs["files"],
    }
    warning = _record_task_or_warning(
        project,
        "mp.download",
        "-".join(parsed),
        "downloaded",
        output_path=outdir,
        parameters=payload,
        metrics=outputs["metrics"],
    )
    if warning:
        payload["task_record_warning"] = warning
    return payload


def find_latest_mp_output_dir(project: Project) -> Path | None:
    candidates: list[Path] = []
    library = project.mp_library_root
    if library.exists():
        candidates.extend(path.parent for path in library.rglob("materials_summary.json") if path.is_file())
    inputs = project.path("inputs")
    if inputs.exists():
        candidates.extend(path.parent for path in inputs.rglob("materials_summary.json") if path.is_file())
        candidates.extend(p for p in inputs.iterdir() if p.is_dir() and p.name.startswith("mp_"))
    if not candidates:
        return None
    unique = sorted(set(candidates), key=lambda p: str(p))
    return max(unique, key=lambda p: p.stat().st_mtime)


def summarize_downloaded_poscars(project: Project, source_dir: str | Path | None = None) -> dict[str, object]:
    try:
        from pymatgen.core import Structure
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is not installed. Install it with: python -m pip install pymatgen") from exc

    root = Path(source_dir) if source_dir else find_latest_mp_output_dir(project)
    if root is None:
        root = project.path("inputs")
    if not root.is_absolute():
        root = project.root / root
    if not root.exists():
        raise FileNotFoundError(f"POSCAR source directory not found: {root}")

    poscar_paths = sorted(path for path in root.rglob("POSCAR*") if path.is_file())
    records = []
    for poscar_path in poscar_paths:
        try:
            structure = Structure.from_file(str(poscar_path))
            records.append(
                _record_from_structure(
                    structure,
                    group=poscar_path.parent.name,
                    chemsys="",
                    input_elements=[],
                    poscar_path=poscar_path,
                )
            )
        except Exception as exc:
            records.append(
                {
                    "group": poscar_path.parent.name,
                    "poscar_filename": poscar_path.name,
                    "save_directory": str(poscar_path.parent),
                    "symmetry_warning": f"POSCAR read/analyze failed: {exc}",
                    "poscar_cell_type_estimate": "unknown",
                    "is_primitive_cell_estimate": False,
                    "is_conventional_cell_estimate": False,
                }
            )

    outdir = project.path("analysis", f"mp_poscar_summary_{root.name}")
    groups = [{"group": group} for group in sorted({str(record.get("group", "unknown")) for record in records})]
    outputs = _write_mp_outputs(outdir, records, groups)
    payload = {
        "task_type": "mp.summarize_poscars",
        "status": "analyzed",
        "source_dir": root,
        "output_dir": outputs["output_dir"],
        "metrics": outputs["metrics"],
        "files": outputs["files"],
    }
    warning = _record_task_or_warning(
        project,
        "mp.summarize_poscars",
        root.name,
        "analyzed",
        input_path=root,
        output_path=outdir,
        parameters=payload,
        metrics=outputs["metrics"],
    )
    if warning:
        payload["task_record_warning"] = warning
    return payload


def _unique_destination(path: Path) -> Path:
    if not path.exists():
        return path
    stem = path.stem
    suffix = path.suffix
    for index in range(2, 10000):
        candidate = path.with_name(f"{stem}_{index}{suffix}")
        if not candidate.exists():
            return candidate
    raise RuntimeError(f"Cannot find a unique destination for {path}")


def import_mp_poscars_to_project(
    project: Project,
    source_dir: str | Path | None = None,
    mode: str = "copy",
    limit: int | None = None,
    poscar_files: list[str | Path] | None = None,
) -> dict[str, object]:
    """Import MP POSCAR files into the current project as copies or references."""
    try:
        from pymatgen.core import Structure
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is not installed. Install it with: python -m pip install pymatgen") from exc

    source = Path(source_dir).expanduser() if source_dir else find_latest_mp_output_dir(project)
    if source is None and not poscar_files:
        source = project.mp_library_root
    if source is not None and not source.is_absolute():
        source = project.root / source
    if source is not None and not source.exists():
        raise FileNotFoundError(f"MP POSCAR source directory not found: {source}")

    import_mode = mode.strip().lower()
    if import_mode not in {"copy", "reference"}:
        raise ValueError("Import mode must be 'copy' or 'reference'.")

    if poscar_files is not None:
        poscars = []
        for raw in poscar_files:
            path = Path(raw).expanduser()
            if not path.is_absolute():
                path = project.root / path
            if not path.is_file():
                raise FileNotFoundError(f"POSCAR file not found: {path}")
            poscars.append(path)
        poscars = sorted(poscars)
    else:
        assert source is not None
        poscars = sorted(path for path in source.rglob("POSCAR*") if path.is_file())
    if limit is not None:
        poscars = poscars[: max(0, int(limit))]

    target_root = project.path("inputs", "bulk", "from_mp")
    target_root.mkdir(parents=True, exist_ok=True)
    records: list[dict[str, object]] = []
    for poscar in poscars:
        record: dict[str, object] = {
            "source": str(poscar),
            "source_relative_to_library": "",
            "mode": import_mode,
        }
        try:
            record["source_relative_to_library"] = str(poscar.relative_to(project.mp_library_root))
        except ValueError:
            pass
        try:
            structure = Structure.from_file(str(poscar))
            record.update(
                _record_from_structure(
                    structure,
                    group=poscar.parent.name,
                    chemsys="",
                    input_elements=[],
                    poscar_path=poscar,
                )
            )
        except Exception as exc:
            record.update(
                {
                    "poscar_filename": poscar.name,
                    "save_directory": str(poscar.parent),
                    "symmetry_warning": f"POSCAR read/analyze failed: {exc}",
                    "poscar_cell_type_estimate": "unknown",
                    "is_primitive_cell_estimate": False,
                    "is_conventional_cell_estimate": False,
                }
            )
        if import_mode == "copy":
            target = _unique_destination(target_root / poscar.name)
            shutil.copy2(poscar, target)
            record["target"] = str(target)
        records.append(record)

    manifest = write_workflow_json(
        target_root / ("mp_poscar_imports.json" if import_mode == "copy" else "mp_poscar_references.json"),
        {
            "task_type": "mp.import_poscars",
            "mode": import_mode,
            "source_dir": source,
            "selected_files": poscars,
            "target_dir": target_root,
            "count": len(records),
            "records": records,
        },
    )
    payload = {
        "task_type": "mp.import_poscars",
        "status": "imported",
        "mode": import_mode,
        "source_dir": source,
        "selected_files": poscars,
        "target_dir": target_root,
        "count": len(records),
        "manifest": manifest,
        "records": records,
    }
    warning = _record_task_or_warning(
        project,
        "mp.import_poscars",
        source.name if source is not None else "selected_poscars",
        "imported",
        input_path=source,
        output_path=target_root,
        parameters=payload,
        metrics={"count": len(records), "mode": import_mode},
    )
    if warning:
        payload["task_record_warning"] = warning
    return payload
