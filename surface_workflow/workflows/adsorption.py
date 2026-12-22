from __future__ import annotations

import csv
import itertools
import json
import math
import random
import re
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..parsing import parse_miller_index
from ..project import Project
from ..scheduler import make_scheduler
from ..summary import write_workflow_json
from ..vasp import prepare_vasp_package, validate_vacuum_axis_for_structure, write_kpoints
from .bulk import structure_fingerprint
from .surface import (
    DEFAULT_SYMPREC,
    apply_surface_supercell_2d_matrix,
    assert_supercell_matches_preview,
    check_surface_primitive_xy,
    classify_surface_2d_lattice,
    convert_hex_matrix_from_canonical_60_to_current_basis,
    format_supercell_dir_label,
    generate_surface_slabs,
    get_poscar_element_order,
    matrix_label,
    matrix_to_list,
    orthogonalize_slab_cell_and_set_vacuum,
    preview_surface_supercell,
    reorder_structure_by_element_and_z,
    resolve_named_supercell,
    resolve_project_path,
    standardize_bulk_structure,
    surface_cell_metrics,
    validate_matrix2d,
    write_layer_visualization_files,
)
from .surface_prerelax import load_external_calculator_spec, pre_relax_boundary_candidate


ADSORPTION_OPERATIONS = ("surface_adsorption", "substitution", "embedding")
SINGLE_ATOM_OPERATIONS = ("surface_adsorption", "substitution")


@dataclass(frozen=True)
class DomainAdsorptionRecipe:
    """One symmetry-preserving adsorption recipe for an ideal registry domain."""

    site_type: str = "top"
    coverage: str = "off"
    target_count: int | None = None


@dataclass(frozen=True)
class CollectiveAdsorptionRecipe:
    """Coverage requests for one or more equivalent adsorption-site families."""

    site_types: tuple[str, ...] = ("top",)
    coverage_templates: tuple[str, ...] = ()
    repeat_cells: tuple[tuple[int, int], ...] = ()
    coverage_values: tuple[float, ...] = ()
    coverage_range: tuple[float, float, float] | None = None


class InfeasibleDomainAdsorptionError(ValueError):
    """Structured strict-C3 recipe failure used by CLI and interactive menus."""

    def __init__(
        self,
        message: str,
        *,
        region: str,
        recipe: DomainAdsorptionRecipe,
        feasible_counts: list[int] | None = None,
        suggestions: list[dict[str, Any]] | None = None,
    ) -> None:
        super().__init__(message)
        self.region = str(region)
        self.recipe = recipe
        self.feasible_counts = list(feasible_counts or [])
        self.suggestions = list(suggestions or [])


def _require_pymatgen_adsorption() -> tuple[Any, Any, Any, Any, Any, Any]:
    try:
        try:
            from pymatgen.core.adsorption import AdsorbateSiteFinder
        except ModuleNotFoundError:  # pragma: no cover - older pymatgen
            from pymatgen.analysis.adsorption import AdsorbateSiteFinder
        from pymatgen.core import Element, Molecule, Structure
        from pymatgen.io.cif import CifWriter
        from pymatgen.io.vasp import Poscar
        from pymatgen.io.xyz import XYZ
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen adsorption tools are required. Install pymatgen with adsorption support.") from exc
    return AdsorbateSiteFinder, Element, Molecule, Structure, CifWriter, Poscar, XYZ, SpacegroupAnalyzer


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


def sanitize_token(text: Any) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9+\-.]+", "_", str(text).strip())
    return cleaned.strip("_") or "item"


def _surface_source_metadata(poscar: Path) -> dict[str, Any]:
    """Read canonical slab provenance without assuming a directory name."""
    workflow = poscar.parent / "workflow.json"
    if not workflow.is_file():
        return {}
    try:
        payload = json.loads(workflow.read_text(encoding="utf-8"))
    except Exception:
        return {}
    return payload if isinstance(payload, dict) else {}


def _short_structure_identity(structure: Any) -> str:
    return structure_fingerprint(structure)[:8]


def normalize_element(symbol: str) -> str:
    _, Element, *_ = _require_pymatgen_adsorption()
    token = symbol.strip()
    if not token:
        raise ValueError("Element symbol cannot be empty.")
    element = Element(token[0].upper() + token[1:].lower())
    return str(element.symbol)


def parse_adsorbate_elements(text: str, n_atoms: int) -> list[str]:
    tokens = [tok for tok in re.split(r"[\s,;]+", text.strip()) if tok]
    if not tokens:
        raise ValueError("No adsorbate element was provided.")
    elements = [normalize_element(tok) for tok in tokens]
    if len(elements) == 1:
        return elements * n_atoms
    if len(elements) == n_atoms:
        return elements
    raise ValueError(f"Please provide either 1 element or {n_atoms} elements.")


def parse_operation_choices(text: str, n_atoms: int = 1) -> list[str]:
    aliases = {
        "1": "surface_adsorption",
        "surface": "surface_adsorption",
        "adsorption": "surface_adsorption",
        "ontop": "surface_adsorption",
        "2": "substitution",
        "replace": "substitution",
        "substitute": "substitution",
        "3": "embedding",
        "embed": "embedding",
        "4": "all_operations",
        "all": "all_operations",
        "all_operations": "all_operations",
    }
    raw = text.strip() or "surface_adsorption"
    tokens = [tok for tok in re.split(r"[\s,;]+", raw) if tok]
    operations = [aliases.get(tok.lower(), tok.lower()) for tok in tokens]
    bad = [op for op in operations if op not in {*ADSORPTION_OPERATIONS, "all_operations"}]
    if bad:
        raise ValueError(f"Unknown adsorption operation(s): {bad}")
    if len(operations) == 1:
        return operations * n_atoms
    if len(operations) == n_atoms:
        return operations
    raise ValueError(f"Please provide either 1 operation or {n_atoms} operations.")


def expand_operation_choice(operation: str) -> list[str]:
    return list(ADSORPTION_OPERATIONS) if operation == "all_operations" else [operation]


def parse_single_atom_operation_choices(text: str) -> list[str]:
    aliases = {
        "1": "surface_adsorption",
        "surface": "surface_adsorption",
        "adsorption": "surface_adsorption",
        "ontop": "surface_adsorption",
        "2": "substitution",
        "replace": "substitution",
        "substitute": "substitution",
        "3": "all_single_operations",
        "all": "all_single_operations",
        "all_operations": "all_single_operations",
        "all_single_operations": "all_single_operations",
    }
    raw = text.strip() or "surface_adsorption"
    tokens = [tok for tok in re.split(r"[\s,;]+", raw) if tok]
    operations = [aliases.get(tok.lower(), tok.lower()) for tok in tokens]
    bad = [op for op in operations if op not in {*SINGLE_ATOM_OPERATIONS, "all_single_operations"}]
    if bad:
        raise ValueError(
            "Unknown single-atom operation(s): "
            f"{bad}. Use 1=surface adsorption, 2=substitution, or 3=both."
        )
    expanded: list[str] = []
    for op in operations:
        expanded.extend(SINGLE_ATOM_OPERATIONS if op == "all_single_operations" else (op,))
    return list(dict.fromkeys(expanded))


def parse_integrated_single_atom_operation_choices(text: str) -> list[str]:
    """Parse the interactive 05->01 operation list without changing the legacy API parser."""
    aliases = {
        "1": "surface_adsorption",
        "surface": "surface_adsorption",
        "surface_adsorption": "surface_adsorption",
        "adsorption": "surface_adsorption",
        "2": "substitution",
        "substitution": "substitution",
        "substitute": "substitution",
        "replace": "substitution",
        "3": "top_second_embedding",
        "embedding": "top_second_embedding",
        "embedded": "top_second_embedding",
        "top_second": "top_second_embedding",
        "top_second_embedding": "top_second_embedding",
    }
    raw = text.strip() or "1"
    if raw.lower() in {"all", "all_operations"}:
        return ["surface_adsorption", "substitution", "top_second_embedding"]
    operations: list[str] = []
    for token in re.split(r"[\s,;]+", raw):
        if not token:
            continue
        operation = aliases.get(token.lower())
        if operation is None:
            raise ValueError(
                f"Unknown integrated single-atom operation: {token}. "
                "Use 1=surface adsorption, 2=substitution, 3=top-second embedding, or all."
            )
        if operation not in operations:
            operations.append(operation)
    if not operations:
        raise ValueError("Select at least one operation: 1, 2, 3, or all.")
    return operations


def find_slab_poscar(source: str | Path, slab_name: str | None = None) -> Path:
    path = Path(source).resolve()
    if path.is_file():
        return path
    if not path.is_dir():
        raise FileNotFoundError(f"Slab source not found: {path}")
    if slab_name:
        raw = slab_name.strip()
        filename = raw if raw.upper().startswith("POSCAR") else f"POSCAR{raw}"
        candidate = path / filename
        if candidate.is_file():
            return candidate
        raise FileNotFoundError(f"Named slab POSCAR not found: {candidate}")
    poscar = path / "POSCAR"
    if poscar.is_file():
        return poscar
    files = sorted(p for p in path.iterdir() if p.is_file() and p.name.upper().startswith("POSCAR"))
    if len(files) == 1:
        return files[0]
    if not files:
        raise FileNotFoundError(f"No POSCAR* slab file found in {path}")
    raise ValueError(f"Multiple POSCAR* files found in {path}; specify slab_name or source file.")


def resolve_slab_supercell_info(
    slab: Any,
    mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
) -> dict[str, Any]:
    normalized = (mode or "none").lower()
    if normalized in {"none", "no", "1x1"}:
        return {"enabled": False, "mode": "none", "label": "1x1", "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "determinant": 1}
    if normalized == "diagonal":
        if diagonal is None:
            raise ValueError("diagonal supercell mode requires n1,n2.")
        n1, n2 = int(diagonal[0]), int(diagonal[1])
        matrix, det = validate_matrix2d([[n1, 0], [0, n2]])
        return {
            "enabled": True,
            "mode": "diagonal",
            "label": f"{n1}x{n2}",
            "matrix2d": matrix,
            "standard_matrix2d": matrix,
            "input_matrix2d": matrix,
            "input_convention": "current_basis_direct (diagonal)",
            "determinant": det,
            "surface_lattice": classify_surface_2d_lattice(slab),
            "preview": preview_surface_supercell(slab, matrix, matrix, convention="current_basis_direct (diagonal)"),
        }
    if normalized == "named_surface_cell":
        if not named_choice:
            raise ValueError("named_surface_cell requires --named or an interactive choice.")
        return resolve_named_supercell(slab, named_choice)
    if normalized == "matrix2d":
        if matrix2d is None:
            raise ValueError("matrix2d supercell mode requires a matrix.")
        lattice_info = classify_surface_2d_lattice(slab)
        standard = np.array(matrix2d, dtype=int)
        applied = convert_hex_matrix_from_canonical_60_to_current_basis(standard, lattice_info["angle_tag"] if lattice_info["type"] == "hexagonal-like" else None)
        applied, det = validate_matrix2d(applied)
        convention = "canonical_hex_60" if lattice_info["type"] == "hexagonal-like" else "current_basis_direct"
        if lattice_info["type"] == "hexagonal-like" and lattice_info["angle_tag"] == "120":
            convention = "canonical_hex_60 -> current 120 basis"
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
            "preview": preview_surface_supercell(slab, standard, applied, convention=convention),
        }
    raise ValueError(f"Unknown supercell mode: {mode}")


def build_slab_mode_cases(
    project: Project,
    source: str | Path = ".",
    slab_name: str | None = None,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_info: dict[str, Any] | None = None,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    adsorption_source_metadata: dict[str, Any] | None = None,
    selective_dynamics_policy: str = "bottom_layers",
    prepare_base_package: bool = True,
    slab_output_root: str | Path | None = None,
    preserve_slab_geometry: bool = False,
    case_element_order: list[str] | None = None,
) -> list[dict[str, Any]]:
    _, _, _, Structure, _, Poscar, *_ = _require_pymatgen_adsorption()
    sd_policy = str(selective_dynamics_policy).strip().lower()
    if sd_policy not in {"bottom_layers", "preserve_source"}:
        raise ValueError("selective_dynamics_policy must be bottom_layers or preserve_source.")
    source_path = resolve_project_path(project, source)
    poscar = find_slab_poscar(source_path, slab_name=slab_name)
    source_poscar = Poscar.from_file(str(poscar), check_for_potcar=False)
    structure = source_poscar.structure
    source_selective = (
        [list(map(bool, values)) for values in source_poscar.selective_dynamics]
        if source_poscar.selective_dynamics is not None
        else None
    )
    element_order = case_element_order or get_poscar_element_order(poscar)
    if preserve_slab_geometry:
        validate_vacuum_axis_for_structure(structure, "c")
        if np.any(np.abs(structure.lattice.matrix[:2, 2]) > 1e-6):
            raise ValueError("The selected slab must have its a/b plane in Cartesian xy. Use a SurfaceKit slab with vacuum along c.")
        slab = structure.copy()
    else:
        slab = orthogonalize_slab_cell_and_set_vacuum(structure, vacuum_thickness=project.config.vacuum_thickness, bottom_surface_z=project.config.bottom_surface_z)
    if supercell_info is None:
        supercell_info = resolve_slab_supercell_info(slab, mode=supercell_mode, diagonal=diagonal, matrix2d=matrix2d, named_choice=named_choice)
    assert_supercell_matches_preview(slab, supercell_info["matrix2d"], supercell_info.get("preview"))
    if sd_policy == "preserve_source" and source_selective is not None:
        slab.add_site_property("_surfacekit_selective_dynamics", source_selective)
    if preserve_slab_geometry:
        matrix = np.eye(3, dtype=int)
        matrix[:2, :2] = supercell_info['matrix2d']
        if not np.array_equal(matrix, np.eye(3, dtype=int)):
            slab.make_supercell(matrix, to_unit_cell=False)
    else:
        slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
    preserved_selective = None
    if sd_policy == "preserve_source" and source_selective is not None:
        preserved_selective = [
            list(map(bool, values))
            for values in slab.site_properties["_surfacekit_selective_dynamics"]
        ]
        slab.remove_site_property("_surfacekit_selective_dynamics")
    if not preserve_slab_geometry:
        slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=project.config.vacuum_thickness, bottom_surface_z=project.config.bottom_surface_z)
    primitive_ok, primitive_note = check_surface_primitive_xy(slab)
    source_metadata = _surface_source_metadata(poscar)
    material_formula = sanitize_token(structure.composition.reduced_formula)
    detected_layers = get_layer_info(structure)["n_layers"]
    surface_hkl = sanitize_token(source_metadata.get("surface_hkl", "")) if source_metadata.get("surface_hkl") else ""
    termination = source_metadata.get("termination_index", "")
    if surface_hkl:
        slab_label = f"{material_formula}_{surface_hkl}"
        if str(termination).strip():
            slab_label += f"_term{sanitize_token(termination)}"
        slab_label += f"_{detected_layers}L"
    else:
        slab_label = f"{material_formula}_slab_{detected_layers}L_{_short_structure_identity(structure)[:6]}"
    output_root = resolve_project_path(project, slab_output_root) if slab_output_root else project.path("generated", "adsorption", "slab_mode")
    workdir = output_root / slab_label / format_supercell_dir_label(supercell_info)
    clean_workdir = workdir / "clean_slab"
    surface_check = build_surface_cell_check(structure, slab, supercell_info["matrix2d"])
    if prepare_base_package:
        prepare_adsorption_output_package(
            project,
            clean_workdir,
            slab,
            element_order,
            fixed_bottom_layers=fixed_bottom_layers,
            kspacing=kspacing,
            queue=queue,
            submit=submit,
            prepare_potcar=prepare_potcar,
            prepare_lsf=prepare_lsf,
            selective_dynamics_override=preserved_selective,
            selective_dynamics_policy=sd_policy,
            info={
            "task_type": "adsorption.base_slab",
            "mode": "slab_mode",
            "source_poscar": str(poscar),
            "material_formula": structure.composition.reduced_formula,
            "surface_hkl": source_metadata.get("surface_hkl", ""),
            "termination_index": source_metadata.get("termination_index", ""),
            "detected_layers": detected_layers,
            "adsorption_parent_workdir": str(workdir),
            "clean_slab_workdir": str(clean_workdir),
            **(adsorption_source_metadata or {}),
            "supercell": serialize_supercell_info(supercell_info),
            "surface_cell_check": surface_check,
            "primitive_surface_check": primitive_ok,
            "primitive_surface_note": primitive_note,
            "selective_dynamics_policy": sd_policy,
            "source_selective_dynamics_present": source_selective is not None,
            "source_selective_dynamics_fixed_atoms": (
                sum(not all(values) for values in source_selective) if source_selective is not None else 0
            ),
            "source_selective_dynamics_free_atoms": (
                sum(all(values) for values in source_selective) if source_selective is not None else 0
            ),
            },
        )
    return [
        {
            "mode": "slab_mode",
            "label": poscar.stem,
            "source_poscar": poscar,
            "workdir": workdir,
            "clean_slab_workdir": clean_workdir,
            "structure": slab,
            "element_order": element_order,
            "supercell": supercell_info,
            "surface_cell_check": surface_check,
            "adsorption_source_metadata": adsorption_source_metadata or {},
            "selective_dynamics_policy": sd_policy,
            "source_selective_dynamics_present": source_selective is not None,
            "selective_dynamics": preserved_selective,
        }
    ]


def build_bulk_mode_cases(
    project: Project,
    source: str | Path = "POSCAR",
    max_miller: int = 3,
    surfaces: str = "111",
    layers: str = "6",
    terminations: str = "all",
    symprec: float = DEFAULT_SYMPREC,
    supercell_mode: str = "none",
    diagonal: tuple[int, int] | None = None,
    matrix2d: Any | None = None,
    named_choice: str | None = None,
    supercell_resolver: Any | None = None,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    adsorption_source_metadata: dict[str, Any] | None = None,
    surface_plans: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    _, _, _, Structure, *_ = _require_pymatgen_adsorption()
    root = project.path("generated", "adsorption", "bulk_mode_surfaces")
    if surface_plans:
        rows: list[dict[str, Any]] = []
        first = True
        for plan in surface_plans:
            payload = generate_surface_slabs(
                project,
                poscar=source,
                max_miller=int(plan.get("max_miller", max_miller)),
                surfaces=plan.get("surfaces", surfaces),
                layers=str(plan.get("layers", layers)),
                terminations=str(plan.get("terminations", terminations)),
                symprec=symprec,
                supercell_mode=str(plan.get("supercell_mode", supercell_mode)),
                diagonal=plan.get("diagonal", diagonal),
                matrix2d=plan.get("matrix2d", matrix2d),
                named_choice=plan.get("named_choice", named_choice),
                supercell_resolver=plan.get("supercell_resolver", supercell_resolver),
                fixed_bottom_layers=fixed_bottom_layers,
                slab_generation_cell=str(plan.get("slab_generation_cell", "primitive")),
                kspacing=kspacing,
                queue=queue,
                submit=submit,
                prepare_potcar=prepare_potcar,
                prepare_lsf=prepare_lsf,
                bulk_source_metadata=adsorption_source_metadata,
                output_root=root,
                reset_summary=first,
            )
            first = False
            rows.extend(payload.get("rows", []))
        payload = {"rows": rows}
    else:
        payload = generate_surface_slabs(
            project,
            poscar=source,
            max_miller=max_miller,
            surfaces=surfaces,
            layers=layers,
            terminations=terminations,
            symprec=symprec,
            supercell_mode=supercell_mode,
            diagonal=diagonal,
            matrix2d=matrix2d,
            named_choice=named_choice,
            supercell_resolver=supercell_resolver,
            fixed_bottom_layers=fixed_bottom_layers,
            kspacing=kspacing,
            queue=queue,
            submit=submit,
            prepare_potcar=prepare_potcar,
            prepare_lsf=prepare_lsf,
            bulk_source_metadata=adsorption_source_metadata,
            output_root=root,
        )
    cases: list[dict[str, Any]] = []
    for row in payload.get("rows", []):
        workdir = Path(str(row.get("workdir", "")))
        poscar = workdir / "POSCAR"
        if not poscar.is_file():
            continue
        structure = Structure.from_file(str(poscar))
        source_poscar = resolve_project_path(project, source)
        cases.append(
            {
                "mode": "bulk_mode",
                "label": f"surface_{row.get('surface_hkl')}_term_{row.get('termination_index')}_{row.get('requested_layers')}_layers",
                "source_poscar": source_poscar,
                "workdir": workdir,
                "structure": structure,
                "element_order": get_poscar_element_order(poscar),
                "surface_row": row,
                "adsorption_source_metadata": adsorption_source_metadata or {},
            }
        )
    return cases


def build_base_slab_cases(project: Project, mode: str = "slab", **kwargs: Any) -> list[dict[str, Any]]:
    normalized = mode.lower().replace("-", "_")
    if normalized in {"slab", "slab_mode"}:
        for key in ("max_miller", "surfaces", "layers", "terminations", "symprec"):
            kwargs.pop(key, None)
        return build_slab_mode_cases(project, **kwargs)
    if normalized in {"bulk", "bulk_mode"}:
        kwargs.pop("prepare_base_package", None)
        policy = str(kwargs.pop("selective_dynamics_policy", "bottom_layers")).strip().lower()
        if policy != "bottom_layers":
            raise ValueError("preserve_source Selective Dynamics is available only in slab mode.")
        kwargs.pop("slab_name", None)
        return build_bulk_mode_cases(project, **kwargs)
    raise ValueError("mode must be slab/slab_mode or bulk/bulk_mode.")


def build_surface_cell_check(reference: Any, target: Any, matrix2d: Any) -> dict[str, Any]:
    ref_metrics = surface_cell_metrics(reference)
    target_metrics = surface_cell_metrics(target)
    matrix, det = validate_matrix2d(matrix2d)
    ratio = target_metrics["area"] / ref_metrics["area"] if ref_metrics["area"] > 1e-12 else None
    return {
        "reference": {**ref_metrics, **classify_surface_2d_lattice(reference)},
        "target": {**target_metrics, **classify_surface_2d_lattice(target)},
        "matrix2d": matrix_to_list(matrix),
        "determinant": det,
        "area_ratio": ratio,
    }


def serialize_supercell_info(info: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in info.items():
        if isinstance(value, np.ndarray):
            out[key] = matrix_to_list(value) if value.shape == (2, 2) else value.tolist()
        else:
            out[key] = value
    return out


def get_layer_info(structure: Any, z_tol: float = 0.35) -> dict[str, Any]:
    # POSCAR ordering is not a height ordering (especially after supercells or
    # boundary edits). Keep this correction local to adsorption workflows.
    ordered = sorted(range(len(structure)), key=lambda i: float(structure[i].coords[2]))
    atom_to_layer: dict[int, int] = {}
    n_layers = 0
    previous_z = None
    for index in ordered:
        z = float(structure[index].coords[2])
        if previous_z is None or z - previous_z > z_tol:
            n_layers += 1
        atom_to_layer[index] = n_layers
        previous_z = z
    layer_to_indices: dict[int, list[int]] = {}
    for idx, layer in atom_to_layer.items():
        layer_to_indices.setdefault(layer, []).append(idx)
    layer_mean_z = {layer: float(np.mean([structure[i].coords[2] for i in indices])) for layer, indices in layer_to_indices.items()}
    top_layer = n_layers if n_layers >= 1 else None
    second_layer = n_layers - 1 if n_layers >= 2 else None
    third_layer = n_layers - 2 if n_layers >= 3 else None
    return {
        "atom_to_layer": atom_to_layer,
        "n_layers": n_layers,
        "layer_to_indices": layer_to_indices,
        "layer_mean_z": layer_mean_z,
        "top_layer": top_layer,
        "second_layer": second_layer,
        "third_layer": third_layer,
        "top_indices": layer_to_indices.get(top_layer, []),
        "second_indices": layer_to_indices.get(second_layer, []),
        "third_indices": layer_to_indices.get(third_layer, []),
    }


def get_surface_layers_by_z(structure: Any, z_tol: float = 0.35) -> dict[str, Any]:
    """Return slab layers with explicit top-to-bottom labels.

    Layer indices from get_layer_info increase with Cartesian z, so
    the first surface layer in the adsorption workflow is the largest-z group.
    """
    info = get_layer_info(structure, z_tol=z_tol)
    layers = sorted(info["layer_to_indices"], key=lambda layer: float(info["layer_mean_z"][layer]), reverse=True)
    named: dict[str, Any] = {**info, "layers_top_to_bottom": layers}
    for offset, label in enumerate(("first", "second", "third"), start=0):
        layer = layers[offset] if len(layers) > offset else None
        named[f"{label}_layer"] = layer
        named[f"{label}_indices"] = list(info["layer_to_indices"].get(layer, [])) if layer is not None else []
        named[f"{label}_layer_z"] = float(info["layer_mean_z"][layer]) if layer is not None else None
    return named


def _registry_hollow_layers(slab: Any, provenance: list[str]) -> dict[str, Any]:
    """A raised seam atom is still surface material, not a new substrate layer."""
    layers = get_layer_info(slab)
    lower = [indices for indices in layers["layer_to_indices"].values()
             if all(provenance[i] == "deeper_layer" for i in indices)]
    return {
        "top_indices": _boundary_top_indices(provenance),
        "second_indices": lower[-1] if lower else [],
        "third_indices": lower[-2] if len(lower) > 1 else [],
    }


def top_surface_z_info(slab: Any) -> dict[str, Any]:
    layer_info = get_surface_layers_by_z(slab)
    top_indices = list(layer_info.get("first_indices", []))
    if not top_indices:
        raise ValueError("The slab has no identifiable top surface layer.")
    top_z_values = [float(slab[idx].coords[2]) for idx in top_indices]
    return {
        "top_layer": layer_info.get("first_layer"),
        "top_indices": [idx + 1 for idx in top_indices],
        "top_layer_z": float(np.mean(top_z_values)),
        "top_layer_max_z": float(max(top_z_values)),
    }


def surface_site_neighbor_count(raw_site_type: str | None) -> int:
    label = (raw_site_type or "").lower()
    if label == "ontop":
        return 1
    if label == "bridge":
        return 2
    return 3


def compute_nearest_top_bond_metrics(slab: Any, cart_coord: Any, substrate_elements: list[str] | None = None, max_count: int = 4) -> dict[str, Any]:
    layer_info = get_surface_layers_by_z(slab)
    allowed = set(substrate_elements or [])
    top_indices = [
        idx
        for idx in layer_info.get("first_indices", [])
        if not allowed or slab[idx].specie.symbol in allowed
    ]
    if not top_indices:
        return {"nearest_top_bond_A": None, "nearest_top_dxy_A": None, "nearest_top_element": ""}
    frac = np.array(slab.lattice.get_fractional_coords(cart_coord), dtype=float)
    cart = np.array(cart_coord, dtype=float)
    distances: list[dict[str, Any]] = []
    for idx in top_indices:
        site = slab[idx]
        dxy = periodic_xy_distance_cart(slab, frac, np.array(site.frac_coords, dtype=float))
        dz = float(cart[2] - site.coords[2])
        dist = math.sqrt(dxy * dxy + dz * dz)
        distances.append({"distance": float(dist), "dxy": float(dxy), "index": idx, "element": site.specie.symbol})
    distances.sort(key=lambda item: (item["distance"], item["dxy"], item["index"]))
    nearest = distances[:max_count]
    out = {
        "nearest_top_bond_A": nearest[0]["distance"],
        "nearest_top_dxy_A": nearest[0]["dxy"],
        "nearest_top_element": nearest[0]["element"],
        "nearest_top_index_1based": int(nearest[0]["index"]) + 1,
    }
    if len(nearest) > 1:
        out["nearest_top_bonds_A"] = [float(item["distance"]) for item in nearest]
    return out


def compute_surface_adsorbate_z_from_height(slab: Any, height: float) -> float:
    top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    return top_z + max(float(height), 1e-4)


def surface_adsorption_target_with_z(
    slab: Any,
    target: dict[str, Any],
    adsorbate_z: float,
    status: str = "above_top_surface",
) -> dict[str, Any]:
    info = top_surface_z_info(slab)
    cart = np.array(target["cart_coord"], dtype=float)
    cart[2] = float(adsorbate_z)
    if cart[2] <= float(info["top_layer_max_z"]) + 1e-6:
        cart[2] = float(info["top_layer_max_z"]) + 1e-4
        status = "above_top_surface_fallback"
    frac = slab.lattice.get_fractional_coords(cart)
    out = dict(target)
    out["cart_coord"] = cart.tolist()
    out["frac_coord"] = [float(frac[0]), float(frac[1]), float(frac[2])]
    out["top_layer_z"] = float(info["top_layer_z"])
    out["top_layer_max_z"] = float(info["top_layer_max_z"])
    out["adsorbate_z"] = float(cart[2])
    out["z_clearance_A"] = float(cart[2] - info["top_layer_max_z"])
    out["coordinate_validation_status"] = status
    return out


def compute_surface_adsorbate_z_from_reference_bond(
    slab: Any,
    target: dict[str, Any],
    reference_info: dict[str, Any],
    fallback_height: float,
) -> tuple[float, dict[str, Any]]:
    bond = float(reference_info.get("bond_target_A", reference_info["bond_mean_A"]))
    substrate_elements = [str(x) for x in reference_info.get("substrate_elements", [])]
    neighbor_count = surface_site_neighbor_count(str(target.get("raw_site_type", target.get("site_label", ""))))
    neighbors = nearest_surface_neighbors_for_target(slab, target, substrate_elements, max_count=neighbor_count)
    top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    if not neighbors:
        return compute_surface_adsorbate_z_from_height(slab, fallback_height), {
            "height_warning": "No matching first-layer surface atoms were found; manual adsorption height was used.",
            "reference_bond_A": bond,
        }
    dxy_values = [float(item["dxy_A"]) for item in neighbors]
    if all(bond > dxy for dxy in dxy_values):
        if len(neighbors) == 1:
            height = math.sqrt(max(bond * bond - dxy_values[0] * dxy_values[0], 0.0))
            z_value = float(np.array(neighbors[0]["coords"], dtype=float)[2] + height)
        else:
            lo = top_z + 1e-4
            hi = top_z + max(2.5 * bond, float(fallback_height), 4.0)
            best_error = 1e99
            z_value = lo
            for candidate_z in np.linspace(lo, hi, 600):
                distances = [
                    math.sqrt(dxy * dxy + (float(candidate_z) - float(np.array(neighbor["coords"], dtype=float)[2])) ** 2)
                    for dxy, neighbor in zip(dxy_values, neighbors)
                ]
                error = float(math.sqrt(np.mean([(distance - bond) ** 2 for distance in distances])))
                if error < best_error:
                    best_error = error
                    z_value = float(candidate_z)
    else:
        z_value = compute_surface_adsorbate_z_from_height(slab, fallback_height)
    if z_value <= top_z + 1e-6:
        z_value = compute_surface_adsorbate_z_from_height(slab, fallback_height)
    cart = np.array(target["cart_coord"], dtype=float)
    cart[2] = z_value
    metrics = compute_nearest_top_bond_metrics(slab, cart, substrate_elements=substrate_elements, max_count=max(1, neighbor_count))
    nearest_bonds = metrics.get("nearest_top_bonds_A") or [metrics.get("nearest_top_bond_A")]
    usable = [float(value) for value in nearest_bonds if value is not None]
    rms = float(math.sqrt(np.mean([(value - bond) ** 2 for value in usable]))) if usable else None
    metrics.update(
        {
            "reference_bond_A": bond,
            "reference_bond_error_A": abs(float(metrics["nearest_top_bond_A"]) - bond) if metrics.get("nearest_top_bond_A") is not None else None,
            "reference_bond_rms_error_A": rms,
            "nearest_surface_neighbor_count": len(neighbors),
        }
    )
    if any(bond <= dxy for dxy in dxy_values):
        metrics["height_warning"] = "Reference bond is shorter than one or more lateral first-layer distances; manual adsorption height fallback was used."
    return z_value, metrics


def validate_reference_surface_bond_distance(target: dict[str, Any], reference_info: dict[str, Any] | None, min_ratio: float = 0.85) -> tuple[bool, dict[str, Any]]:
    if not reference_info or not reference_info.get("valid"):
        return True, {}
    bond = float(reference_info.get("bond_target_A", reference_info.get("bond_mean_A", 0.0)))
    nearest = target.get("nearest_top_bond_A")
    if bond <= 1e-12 or nearest is None:
        return True, {}
    threshold = max(0.2, float(min_ratio) * bond)
    distance = float(nearest)
    payload = {
        "reference_bond_A": bond,
        "min_allowed_adsorbate_surface_bond_A": threshold,
        "nearest_top_bond_A": distance,
        "bond_distance_validation_status": "reasonable_adsorbate_surface_distance" if distance >= threshold else "too_close_to_top_surface",
    }
    return distance >= threshold, payload


def sanitize_surface_adsorption_target_above_top(
    slab: Any,
    target: dict[str, Any],
    min_clearance: float = 2.0,
) -> dict[str, Any]:
    info = top_surface_z_info(slab)
    top_z = float(info["top_layer_max_z"])
    clearance = max(float(min_clearance), 1e-4)
    cart = np.array(target["cart_coord"], dtype=float)
    warning = ""
    if float(cart[2]) <= top_z + 1e-6 or float(cart[2] - top_z) < clearance:
        if float(cart[2]) <= top_z + 1e-6:
            warning = "Adsorbate z was not above the top surface; it was moved above the top layer."
        else:
            warning = "Adsorbate z clearance was smaller than the requested clearance; it was moved upward."
        cart[2] = top_z + clearance
    frac = slab.lattice.get_fractional_coords(cart)
    out = dict(target)
    out["cart_coord"] = cart.tolist()
    out["frac_coord"] = [float(frac[0]), float(frac[1]), float(frac[2])]
    out["top_layer_z"] = float(info["top_layer_z"])
    out["top_layer_max_z"] = top_z
    out["adsorbate_z"] = float(cart[2])
    out["z_clearance_A"] = float(cart[2] - top_z)
    out["coordinate_validation_status"] = "above_top_surface"
    if warning:
        out["coordinate_validation_warning"] = warning
    return out


def validate_surface_adsorption_target(slab: Any, target: dict[str, Any]) -> tuple[bool, dict[str, Any]]:
    info = top_surface_z_info(slab)
    cart = np.array(target["cart_coord"], dtype=float)
    top_z = float(info["top_layer_max_z"])
    clearance = float(cart[2] - top_z)
    return clearance > 1e-6, {
        "top_layer_z": float(info["top_layer_z"]),
        "top_layer_max_z": top_z,
        "adsorbate_z": float(cart[2]),
        "z_clearance_A": clearance,
        "coordinate_validation_status": "above_top_surface" if clearance > 1e-6 else "invalid_not_above_top_surface",
    }


def validate_interlayer_embedding_target(slab: Any, target: dict[str, Any], layer_pair: str) -> tuple[bool, dict[str, Any]]:
    layer_info = get_surface_layers_by_z(slab)
    upper, lower, _, pair_label = layer_pair_indices(layer_info, layer_pair)
    upper_z = float(np.mean([slab[idx].coords[2] for idx in upper]))
    lower_z = float(np.mean([slab[idx].coords[2] for idx in lower]))
    hi = max(upper_z, lower_z)
    lo = min(upper_z, lower_z)
    embedded_z = float(np.array(target["cart_coord"], dtype=float)[2])
    ok = lo + 1e-6 < embedded_z < hi - 1e-6
    return ok, {
        "layer_pair": pair_label,
        "upper_layer_z": upper_z,
        "lower_layer_z": lower_z,
        "embedded_z": embedded_z,
        "layer_pair_validation_status": "inside_selected_layer_interval" if ok else "invalid_outside_selected_layer_interval",
    }


def get_equivalent_groups(structure: Any, symprec: float) -> list[list[int]]:
    *_, SpacegroupAnalyzer = _require_pymatgen_adsorption()
    try:
        symm = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5).get_symmetrized_structure()
        groups = [sorted(list(group)) for group in symm.equivalent_indices]
        return groups or [[i] for i in range(len(structure.sites))]
    except Exception:
        return [[i] for i in range(len(structure.sites))]


def get_inequivalent_indices_in_target_layer(structure: Any, target_indices: list[int], symprec: float) -> list[int]:
    target_set = set(target_indices)
    reps: list[int] = []
    for group in get_equivalent_groups(structure, symprec=symprec):
        inside = sorted(i for i in group if i in target_set)
        if inside:
            reps.append(inside[0])
    return sorted(set(reps), key=lambda i: (structure[i].specie.symbol, structure[i].coords[2], i))


def periodic_xy_distance_cart(structure: Any, frac_a: Any, frac_b: Any) -> float:
    du = float(frac_a[0] - frac_b[0])
    dv = float(frac_a[1] - frac_b[1])
    du -= round(du)
    dv -= round(dv)
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    return float(np.linalg.norm(du * a_vec + dv * b_vec))


def periodic_xy_vector_cart(structure: Any, frac_a: Any, frac_b: Any) -> np.ndarray:
    du = float(frac_b[0] - frac_a[0])
    dv = float(frac_b[1] - frac_a[1])
    du -= round(du)
    dv -= round(dv)
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    vec = du * a_vec + dv * b_vec
    return np.array([float(vec[0]), float(vec[1]), 0.0], dtype=float)


def angle_degrees(vec_a: Any, vec_b: Any) -> float:
    left = np.array(vec_a, dtype=float)
    right = np.array(vec_b, dtype=float)
    denom = float(np.linalg.norm(left) * np.linalg.norm(right))
    if denom <= 1e-12:
        return 0.0
    cos_value = float(np.dot(left, right) / denom)
    cos_value = max(-1.0, min(1.0, cos_value))
    return float(math.degrees(math.acos(cos_value)))


def structure_distance_vector(structure: Any, center_index: int, neighbor_index: int) -> tuple[float, np.ndarray]:
    center = structure[center_index]
    neighbor = structure[neighbor_index]
    try:
        distance, image = center.distance_and_image(neighbor)
        frac_vec = np.array(neighbor.frac_coords, dtype=float) + np.array(image, dtype=float) - np.array(center.frac_coords, dtype=float)
        vector = np.array(structure.lattice.get_cartesian_coords(frac_vec), dtype=float)
        return float(distance), vector
    except Exception:
        vector = np.array(neighbor.coords, dtype=float) - np.array(center.coords, dtype=float)
        return float(np.linalg.norm(vector)), vector


def substrate_elements_from_slab(slab: Any) -> list[str]:
    layer_info = get_surface_layers_by_z(slab)
    indices = [*layer_info.get("first_indices", []), *layer_info.get("second_indices", [])]
    elements = sorted({slab[idx].specie.symbol for idx in indices})
    return elements or sorted({site.specie.symbol for site in slab.sites})


def analyze_reference_bond_geometry(
    reference_poscars: list[str | Path],
    adsorbate_element: str,
    substrate_elements: list[str],
    shell_factor: float = 1.25,
) -> dict[str, Any]:
    _, _, _, Structure, *_ = _require_pymatgen_adsorption()
    adsorbate = normalize_element(adsorbate_element)
    substrates = sorted({normalize_element(symbol) for symbol in substrate_elements if symbol})
    records: list[dict[str, Any]] = []
    bond_lengths: list[float] = []
    angles: list[float] = []
    warnings: list[str] = []
    for raw_path in reference_poscars:
        path = Path(raw_path).expanduser().resolve()
        try:
            structure = Structure.from_file(str(path))
        except Exception as exc:
            warnings.append(f"{path}: {exc}")
            continue
        ads_indices = [idx for idx, site in enumerate(structure.sites) if site.specie.symbol == adsorbate]
        sub_indices = [idx for idx, site in enumerate(structure.sites) if site.specie.symbol in substrates]
        if not ads_indices or not sub_indices:
            continue
        local_lengths: list[float] = []
        local_angles: list[float] = []
        for ads_idx in ads_indices:
            neighbor_records: list[tuple[float, np.ndarray, int]] = []
            for sub_idx in sub_indices:
                if sub_idx == ads_idx:
                    continue
                distance, vector = structure_distance_vector(structure, ads_idx, sub_idx)
                if distance > 0.2:
                    neighbor_records.append((distance, vector, sub_idx))
            if not neighbor_records:
                continue
            neighbor_records.sort(key=lambda item: item[0])
            nearest = neighbor_records[0][0]
            shell = [item for item in neighbor_records if item[0] <= nearest * shell_factor + 1e-8]
            local_lengths.extend(float(item[0]) for item in shell)
            for left, right in itertools.combinations(shell, 2):
                local_angles.append(angle_degrees(left[1], right[1]))
        if local_lengths:
            bond_lengths.extend(local_lengths)
            angles.extend(local_angles)
            records.append(
                {
                    "poscar": str(path),
                    "bond_count": len(local_lengths),
                    "angle_count": len(local_angles),
                    "min_bond_A": min(local_lengths),
                    "max_bond_A": max(local_lengths),
                    "mean_bond_A": float(np.mean(local_lengths)),
                }
            )
    payload: dict[str, Any] = {
        "height_mode": "reference_bond",
        "reference_poscars": [str(Path(path).expanduser().resolve()) for path in reference_poscars],
        "adsorbate_element": adsorbate,
        "substrate_elements": substrates,
        "element_pairs": [f"{adsorbate}-{symbol}" for symbol in substrates],
        "records": records,
        "warnings": warnings,
        "valid": bool(bond_lengths),
    }
    if bond_lengths:
        payload.update(
            {
                "bond_count": len(bond_lengths),
                "bond_min_A": float(min(bond_lengths)),
                "bond_max_A": float(max(bond_lengths)),
                "bond_mean_A": float(np.mean(bond_lengths)),
                "bond_target_A": float(np.mean(bond_lengths)),
                "bond_target_policy": "mean_reference_bond_length",
            }
        )
    if angles:
        payload.update(
            {
                "angle_count": len(angles),
                "angle_min_deg": float(min(angles)),
                "angle_max_deg": float(max(angles)),
                "angle_mean_deg": float(np.mean(angles)),
            }
        )
    else:
        payload["angle_warning"] = "No substrate-adsorbate-substrate angle samples were found."
    if not bond_lengths:
        payload["warning"] = "No matching reference bonds were found; manual adsorption height was used."
    return payload


def _nearest_projected_layer_images(structure: Any, point: Any, indices: list[int]) -> np.ndarray:
    """Local layer images in the actual a/b plane, including small/skew cells."""
    if not indices:
        return np.empty((0, 3))
    basis = np.asarray(structure.lattice.matrix[:2], dtype=float)
    inverse = np.linalg.pinv(basis)
    area = float(np.linalg.norm(np.cross(*basis)))
    radius = 1.6 * np.sqrt(area / len(indices))
    delta = np.asarray([structure[i].coords for i in indices]) - np.asarray(point)
    uv = delta @ inverse
    uv -= np.round(uv)
    limits = np.ceil(radius * np.linalg.norm(inverse, axis=0)).astype(int) + 1
    images = np.asarray([
        (uv + [i, j]) @ basis
        for i in range(-limits[0], limits[0] + 1)
        for j in range(-limits[1], limits[1] + 1)
    ]).reshape(-1, 3)
    distances = np.linalg.norm(images, axis=1)
    return images[np.argsort(distances)[:3]]


def _is_projected_threefold(images: np.ndarray, tolerance: float) -> bool:
    if len(images) != 3:
        return False
    sides = np.asarray([np.linalg.norm(images[i] - images[j]) for i, j in ((0, 1), (1, 2), (2, 0))])
    spacing = float(np.mean(sides))
    return bool(spacing > 1e-8 and np.ptp(sides) < 0.15 * spacing
                and np.linalg.norm(np.mean(images, axis=0)) < min(tolerance, 0.22 * spacing))


def classify_hollow_site(structure: Any, cart_coord: Any, layer_info: dict[str, Any], xy_tol: float = 0.65) -> str:
    """Classify actual local stacking, never a pre-slip registry or nearest layer.

    Hcp has a second-layer atom below; fcc-type has a second-layer threefold
    void below. Third-layer alignment alone is not valid after a stacking slip
    (nor on an ABAB surface). Ambiguous/non-threefold sites remain generic.
    """
    top = _nearest_projected_layer_images(structure, cart_coord, list(layer_info.get("top_indices", [])))
    if not _is_projected_threefold(top, xy_tol):
        return "hollow"
    second = _nearest_projected_layer_images(structure, cart_coord, list(layer_info.get("second_indices", [])))
    if not len(second):
        return "hollow"
    if np.linalg.norm(second[0]) < xy_tol:
        return "hcp_hollow"
    return "fcc_hollow" if _is_projected_threefold(second, xy_tol) else "hollow"


def normalize_site_label(site_type: str, cart_coord: Any, structure: Any, layer_info: dict[str, Any]) -> str:
    return classify_hollow_site(structure, cart_coord, layer_info) if site_type == "hollow" else site_type


def build_adsorbate_molecule(elements: list[str], coords: list[list[float]]) -> Any:
    _, _, Molecule, *_ = _require_pymatgen_adsorption()
    return Molecule(elements, coords)


def enumerate_surface_adsorption_targets(slab: Any, adsorption_height: float = 2.0) -> list[dict[str, Any]]:
    AdsorbateSiteFinder, *_ = _require_pymatgen_adsorption()
    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=adsorption_height,
        put_inside=True,
        symm_reduce=0.01,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )
    layer_info = get_layer_info(slab)
    targets: list[dict[str, Any]] = []
    counter = 1
    for raw_type in ("ontop", "bridge", "hollow"):
        for coord in raw_sites.get(raw_type, []):
            cart = np.array(coord, dtype=float)
            label = normalize_site_label(raw_type, cart, slab, layer_info)
            cart[2] = compute_surface_adsorbate_z_from_height(slab, adsorption_height)
            frac = slab.lattice.get_fractional_coords(cart)
            target = {
                    "target_name": f"target_{counter:03d}_{sanitize_token(label)}",
                    "operation": "surface_adsorption",
                    "site_label": label,
                    "raw_site_type": raw_type,
                    "cart_coord": cart.tolist(),
                    "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            }
            target = surface_adsorption_target_with_z(slab, target, float(cart[2]))
            target.update(compute_nearest_top_bond_metrics(slab, target["cart_coord"], max_count=surface_site_neighbor_count(raw_type)))
            targets.append(target)
            counter += 1
    return targets


def nearest_surface_neighbors_for_target(
    slab: Any,
    target: dict[str, Any],
    substrate_elements: list[str],
    max_count: int = 4,
) -> list[dict[str, Any]]:
    layer_info = get_surface_layers_by_z(slab)
    allowed = set(substrate_elements or [])
    indices = [idx for idx in layer_info.get("first_indices", []) if not allowed or slab[idx].specie.symbol in allowed]
    frac = np.array(target.get("frac_coord") or slab.lattice.get_fractional_coords(target["cart_coord"]), dtype=float)
    neighbors: list[dict[str, Any]] = []
    for idx in indices:
        site = slab[idx]
        site_frac = np.array(site.frac_coords, dtype=float)
        xy_vec = periodic_xy_vector_cart(slab, frac, site_frac)
        dxy = float(np.linalg.norm(xy_vec[:2]))
        neighbors.append(
            {
                "index": idx,
                "element": site.specie.symbol,
                "coords": np.array(site.coords, dtype=float),
                "frac": site_frac,
                "xy_vector": xy_vec,
                "dxy_A": dxy,
            }
        )
    return sorted(neighbors, key=lambda item: (float(item["dxy_A"]), int(item["index"])))[:max_count]


def reference_bond_adjusted_target(
    slab: Any,
    target: dict[str, Any],
    reference_info: dict[str, Any],
    fallback_height: float,
) -> dict[str, Any]:
    if not reference_info.get("valid"):
        fallback = surface_adsorption_target_with_z(slab, {
            **target,
            "height_mode": "manual",
            "geometry_variant": "manual_height_fallback",
            "height_warning": reference_info.get("warning", "Reference bond information is not valid."),
        }, compute_surface_adsorbate_z_from_height(slab, fallback_height))
        fallback.update(compute_nearest_top_bond_metrics(slab, fallback["cart_coord"], max_count=surface_site_neighbor_count(str(fallback.get("raw_site_type", "")))))
        return fallback
    adjusted = dict(target)
    adjusted["height_mode"] = "reference_bond"
    adjusted["geometry_variant"] = "bond_length_matched"
    adjusted["target_name"] = f"{target.get('target_name', 'target')}_bond_length_matched"
    adjusted["site_label"] = f"{target.get('site_label', 'site')}_bond_length_matched"
    adjusted["reference_bond_info"] = reference_info
    z_value, metrics = compute_surface_adsorbate_z_from_reference_bond(slab, adjusted, reference_info, fallback_height)
    adjusted = surface_adsorption_target_with_z(slab, adjusted, z_value)
    adjusted.update(metrics)
    ok, bond_validation = validate_reference_surface_bond_distance(adjusted, reference_info)
    adjusted.update(bond_validation)
    if not ok:
        adjusted["coordinate_validation_status"] = "invalid_too_close_to_top_surface"
    adjusted["estimated_adsorption_height_A"] = float(adjusted["z_clearance_A"])
    return adjusted


def radius_guided_surface_targets(
    slab: Any,
    targets: list[dict[str, Any]],
    adsorbate_element: str,
    *,
    height_sampling_policy: str = "recommended",
) -> list[dict[str, Any]]:
    """Fit safe initial heights from covalent radii using each site's real supports."""

    substrate_elements = substrate_elements_from_slab(slab)
    output: list[dict[str, Any]] = []
    for target in targets:
        support_count = surface_site_neighbor_count(str(target.get("raw_site_type", "")))
        support = nearest_surface_neighbors_for_target(
            slab,
            target,
            substrate_elements,
            max_count=support_count,
        )
        if len(support) != support_count:
            continue
        lateral = {
            **target,
            "support_indices_1based": [int(item["index"]) + 1 for item in support],
            "height_mode": "radius_scan",
        }
        variants = _strict_height_variants(
            slab,
            [lateral],
            adsorbate_element,
            "radius_scan",
            None,
            None,
            2.0,
            height_sampling_policy=height_sampling_policy,
        )
        for variant in variants:
            variant["height_mode"] = "radius_scan"
            variant["geometry_variant"] = str(variant.get("height_variant", "radius_scan_1.00"))
            output.append(variant)
    return output


def bond_angle_guided_target(
    slab: Any,
    target: dict[str, Any],
    reference_info: dict[str, Any],
) -> dict[str, Any] | None:
    if not reference_info.get("valid") or not reference_info.get("angle_count"):
        return None
    substrate_elements = [str(x) for x in reference_info.get("substrate_elements", [])]
    neighbors = nearest_surface_neighbors_for_target(slab, target, substrate_elements, max_count=3)
    if len(neighbors) < 2:
        return None
    target_angle = float(reference_info["angle_mean_deg"])
    target_frac = np.array(target.get("frac_coord") or slab.lattice.get_fractional_coords(target["cart_coord"]), dtype=float)
    pair_options: list[tuple[float, dict[str, Any], dict[str, Any]]] = []
    for left, right in itertools.combinations(neighbors, 2):
        spread = angle_degrees(left["xy_vector"], right["xy_vector"])
        pair_options.append((abs(spread - target_angle), left, right))
    _, left, right = sorted(pair_options, key=lambda item: item[0])[0]
    top_info = top_surface_z_info(slab)
    base_z = float(top_info["top_layer_max_z"])
    bond = float(reference_info.get("bond_mean_A", 2.0))
    upper = max(0.5, min(max(2.5 * bond, 4.0), 8.0))
    heights = np.linspace(0.2, upper, 300)
    best_height = float(heights[0])
    best_error = 1e9
    for height in heights:
        target_z = base_z + float(height)
        vectors = []
        for neighbor in (left, right):
            xy_vec = periodic_xy_vector_cart(slab, target_frac, np.array(neighbor["frac"], dtype=float))
            dz = float(np.array(neighbor["coords"], dtype=float)[2] - target_z)
            vectors.append(np.array([xy_vec[0], xy_vec[1], dz], dtype=float))
        angle = angle_degrees(vectors[0], vectors[1])
        error = abs(angle - target_angle)
        if error < best_error:
            best_error = error
            best_height = float(height)
    cart = np.array(target["cart_coord"], dtype=float)
    cart[2] = base_z + best_height
    frac = slab.lattice.get_fractional_coords(cart)
    angle_target = surface_adsorption_target_with_z(
        slab,
        {
            **target,
            "target_name": f"{target.get('target_name', 'target')}_angle_guided",
            "site_label": f"{target.get('site_label', 'site')}_angle_guided",
            "cart_coord": cart.tolist(),
            "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            "height_mode": "reference_bond",
            "geometry_variant": "bond_angle_guided",
            "reference_bond_A": bond,
            "reference_angle_deg": target_angle,
            "estimated_adsorption_height_A": best_height,
            "angle_match_error_deg": float(best_error),
            "reference_bond_info": reference_info,
        },
        base_z + best_height,
    )
    angle_target.update(compute_nearest_top_bond_metrics(slab, angle_target["cart_coord"], substrate_elements=substrate_elements, max_count=2))
    angle_target["reference_bond_error_A"] = abs(float(angle_target["nearest_top_bond_A"]) - bond) if angle_target.get("nearest_top_bond_A") is not None else None
    return angle_target


def reference_guided_surface_targets(
    slab: Any,
    targets: list[dict[str, Any]],
    reference_info: dict[str, Any],
    fallback_height: float,
    generate_angle_variant: bool = False,
) -> list[dict[str, Any]]:
    guided: list[dict[str, Any]] = []
    for target in targets:
        adjusted = reference_bond_adjusted_target(slab, target, reference_info, fallback_height=fallback_height)
        guided.append(adjusted)
        if generate_angle_variant:
            angle_target = bond_angle_guided_target(slab, adjusted, reference_info)
            if angle_target is not None:
                guided.append(angle_target)
            elif reference_info.get("valid"):
                adjusted["angle_variant_warning"] = reference_info.get("angle_warning", "No bond-angle-guided variant could be generated.")
    return guided


def parse_embedding_layer_pairs(text: str) -> list[str]:
    aliases = {
        "1": "top_second",
        "top": "top_second",
        "top_second": "top_second",
        "first_second": "top_second",
        "2": "second_third",
        "second": "second_third",
        "second_third": "second_third",
        "3": "both",
        "both": "both",
        "all": "both",
    }
    raw = text.strip() or "top_second"
    pairs: list[str] = []
    for token in re.split(r"[\s,;]+", raw):
        if not token:
            continue
        value = aliases.get(token.lower(), token.lower())
        if value == "both":
            pairs.extend(["top_second", "second_third"])
        elif value in {"top_second", "second_third"}:
            pairs.append(value)
        else:
            raise ValueError("Embedding layer pair must be top_second, second_third, or both.")
    return list(dict.fromkeys(pairs))


def parse_embedding_modes(text: str) -> list[str]:
    aliases = {
        "1": "void_far",
        "void": "void_far",
        "void_far": "void_far",
        "2": "reference_bond",
        "reference": "reference_bond",
        "reference_bond": "reference_bond",
        "3": "combined",
        "combined": "combined",
        "all": "combined",
    }
    raw = text.strip() or "void_far"
    modes: list[str] = []
    for token in re.split(r"[\s,;]+", raw):
        if not token:
            continue
        value = aliases.get(token.lower(), token.lower())
        if value == "combined":
            modes.extend(["void_far", "reference_bond"])
        elif value in {"void_far", "reference_bond"}:
            modes.append(value)
        else:
            raise ValueError("Embedding mode must be void_far, reference_bond, or combined.")
    return list(dict.fromkeys(modes))


def layer_pair_indices(layer_info: dict[str, Any], layer_pair: str) -> tuple[list[int], list[int], float, str]:
    if layer_pair == "top_second":
        upper_layer = layer_info.get("first_layer", layer_info.get("top_layer"))
        lower_layer = layer_info.get("second_layer")
        label = "top_second"
    elif layer_pair == "second_third":
        upper_layer = layer_info.get("second_layer")
        lower_layer = layer_info.get("third_layer")
        label = "second_third"
    else:
        raise ValueError(f"Unknown layer pair: {layer_pair}")
    upper = list(layer_info.get("layer_to_indices", {}).get(upper_layer, []))
    lower = list(layer_info.get("layer_to_indices", {}).get(lower_layer, []))
    if not upper or not lower:
        raise ValueError(f"The slab does not have enough layers for {label}.")
    z_mid = 0.5 * (float(layer_info["layer_mean_z"][upper_layer]) + float(layer_info["layer_mean_z"][lower_layer]))
    return upper, lower, z_mid, label


def candidate_layer_distance_metrics(slab: Any, cart: Any, layer_indices: list[int]) -> dict[str, float]:
    distances = []
    frac = np.array(slab.lattice.get_fractional_coords(cart), dtype=float)
    z = float(np.array(cart, dtype=float)[2])
    for idx in layer_indices:
        site = slab[idx]
        dxy = periodic_xy_distance_cart(slab, frac, np.array(site.frac_coords, dtype=float))
        dz = z - float(site.coords[2])
        distances.append(float(math.sqrt(dxy * dxy + dz * dz)))
    if not distances:
        return {"min_distance_A": 0.0, "mean_nearest_distance_A": 0.0}
    nearest = sorted(distances)[: min(4, len(distances))]
    return {"min_distance_A": min(distances), "mean_nearest_distance_A": float(np.mean(nearest))}


def candidate_reference_score(
    slab: Any,
    cart: Any,
    layer_indices: list[int],
    reference_info: dict[str, Any] | None,
) -> dict[str, Any]:
    metrics = candidate_layer_distance_metrics(slab, cart, layer_indices)
    if not reference_info or not reference_info.get("valid"):
        return {**metrics, "reference_valid": False, "score": metrics["min_distance_A"], "warning": (reference_info or {}).get("warning", "No reference bond information.")}
    bond = float(reference_info.get("bond_mean_A", 0.0))
    frac = np.array(slab.lattice.get_fractional_coords(cart), dtype=float)
    distances: list[float] = []
    vectors: list[np.ndarray] = []
    for idx in layer_indices:
        site = slab[idx]
        dxy_vec = periodic_xy_vector_cart(slab, frac, np.array(site.frac_coords, dtype=float))
        dz = float(site.coords[2] - np.array(cart, dtype=float)[2])
        vec = np.array([dxy_vec[0], dxy_vec[1], dz], dtype=float)
        distances.append(float(np.linalg.norm(vec)))
        vectors.append(vec)
    order = np.argsort(distances)[: min(4, len(distances))]
    nearest = [distances[int(i)] for i in order]
    bond_error = abs(float(np.mean(nearest)) - bond) if nearest else 1e9
    angle_error = 0.0
    if reference_info.get("angle_count") and len(order) >= 2:
        target_angle = float(reference_info.get("angle_mean_deg", 0.0))
        angles = [angle_degrees(vectors[int(i)], vectors[int(j)]) for i, j in itertools.combinations(order, 2)]
        angle_error = min(abs(angle - target_angle) for angle in angles) / 30.0 if angles else 0.0
    score = float(metrics["min_distance_A"] - bond_error - angle_error)
    return {
        **metrics,
        "reference_valid": True,
        "reference_bond_A": bond,
        "reference_bond_error_A": float(bond_error),
        "reference_angle_error_scaled": float(angle_error),
        "score": score,
    }


def generate_interlayer_embedding_candidates(
    slab: Any,
    layer_pair: str,
    embedding_modes: list[str],
    reference_info: dict[str, Any] | None = None,
    symprec: float = DEFAULT_SYMPREC,
) -> list[dict[str, Any]]:
    layer_info = get_surface_layers_by_z(slab)
    upper, lower, z_mid, pair_label = layer_pair_indices(layer_info, layer_pair)
    layer_indices = upper + lower
    seeds = enumerate_surface_adsorption_targets(slab, adsorption_height=1.5)
    candidates: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    for seed_index, seed in enumerate(seeds, start=1):
        for mode in embedding_modes:
            cart = np.array(seed["cart_coord"], dtype=float)
            cart[2] = z_mid
            frac = slab.lattice.get_fractional_coords(cart)
            candidate_base = {
                "cart_coord": cart.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            }
            ok, validation = validate_interlayer_embedding_target(slab, candidate_base, pair_label)
            if not ok:
                continue
            if mode == "reference_bond":
                metrics = candidate_reference_score(slab, cart, layer_indices, reference_info)
                if not metrics.get("reference_valid"):
                    metrics["fallback_mode"] = "void_far"
            else:
                metrics = candidate_layer_distance_metrics(slab, cart, layer_indices)
                metrics["score"] = metrics["min_distance_A"]
            label = f"{pair_label}_{mode}_{seed.get('site_label', 'site')}"
            key = (pair_label, mode, round(float(frac[0]), 5), round(float(frac[1]), 5), round(float(frac[2]), 5))
            if key in seen:
                continue
            seen.add(key)
            candidates.append(
                {
                    "target_name": f"target_{len(candidates)+1:03d}_{sanitize_token(label)}",
                    "operation": "interlayer_embedding",
                    "site_label": label,
                    "raw_site_type": seed.get("raw_site_type"),
                    "layer_pair": pair_label,
                    "embedding_mode": mode,
                    "cart_coord": cart.tolist(),
                    "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
                    **validation,
                    "upper_layer_indices": [idx + 1 for idx in upper],
                    "lower_layer_indices": [idx + 1 for idx in lower],
                    "score": float(metrics.get("score", 0.0)),
                    "metrics": metrics,
                    "symprec": symprec,
                    "seed_index": seed_index,
                }
            )
    return sorted(candidates, key=lambda item: (-float(item.get("score", 0.0)), item["target_name"]))


def embedded_candidate_pair_distance(slab: Any, left: dict[str, Any], right: dict[str, Any]) -> float:
    return slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"])


def choose_embedding_candidate_sets(
    slab: Any,
    candidates: list[dict[str, Any]],
    n_embedded_atoms: int,
    arrangement_mode: str,
    min_distance: float,
    max_output_structures: int,
    random_seed: int = 42,
) -> list[tuple[dict[str, Any], ...]]:
    if n_embedded_atoms <= 0:
        raise ValueError("n_embedded_atoms must be at least 1.")
    if n_embedded_atoms == 1:
        return [(candidate,) for candidate in candidates[:max_output_structures]]
    pool = candidates[: min(len(candidates), 24)]
    combos: list[tuple[float, float, tuple[dict[str, Any], ...]]] = []
    for combo in itertools.combinations(pool, n_embedded_atoms):
        distances = [embedded_candidate_pair_distance(slab, left, right) for left, right in itertools.combinations(combo, 2)]
        if any(distance < min_distance for distance in distances):
            continue
        mean_distance = float(np.mean(distances)) if distances else 0.0
        score = float(sum(float(item.get("score", 0.0)) for item in combo))
        combos.append((mean_distance, score, combo))
    mode = arrangement_mode.lower()
    if mode == "random":
        rng = random.Random(random_seed)
        rng.shuffle(combos)
    elif mode == "near":
        combos.sort(key=lambda item: (item[0], -item[1]))
    elif mode == "far":
        combos.sort(key=lambda item: (-item[0], -item[1]))
    elif mode == "all_ranked":
        combos.sort(key=lambda item: (-item[1], -item[0]))
    else:
        raise ValueError("arrangement_mode must be random, near, far, or all_ranked.")
    return [combo for _, _, combo in combos[:max_output_structures]]


def build_interlayer_embedding_structure(slab: Any, element: str, targets: tuple[dict[str, Any], ...]) -> Any:
    structure = slab.copy()
    for target in targets:
        structure.append(element, np.array(target["cart_coord"], dtype=float), coords_are_cartesian=True, validate_proximity=False)
    return structure


def enumerate_embedding_targets(slab: Any) -> list[dict[str, Any]]:
    layer_info = get_surface_layers_by_z(slab)
    if not layer_info.get("second_indices"):
        raise ValueError("The slab has no identifiable second layer for embedding.")
    z_top = layer_info["layer_mean_z"][layer_info["first_layer"]]
    z_second = layer_info["layer_mean_z"][layer_info["second_layer"]]
    embed_z = 0.5 * (z_top + z_second)
    targets: list[dict[str, Any]] = []
    for counter, target in enumerate(enumerate_surface_adsorption_targets(slab, adsorption_height=1.5), start=1):
        cart = np.array(target["cart_coord"], dtype=float)
        cart[2] = embed_z
        frac = slab.lattice.get_fractional_coords(cart)
        targets.append(
            {
                **target,
                "target_name": f"target_{counter:03d}_{sanitize_token(target['site_label'])}",
                "operation": "embedding",
                "cart_coord": cart.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            }
        )
    return targets


def enumerate_substitution_targets(slab: Any, symprec: float = DEFAULT_SYMPREC) -> list[dict[str, Any]]:
    layer_info = get_surface_layers_by_z(slab)
    if not layer_info.get("first_indices"):
        raise ValueError("The slab has no identifiable first layer for substitution.")
    first_reps = get_inequivalent_indices_in_target_layer(slab, layer_info["first_indices"], symprec=symprec)
    second_reps = get_inequivalent_indices_in_target_layer(slab, layer_info.get("second_indices", []), symprec=symprec)
    targets: list[dict[str, Any]] = []
    for layer_label, indices in (("first_layer", first_reps), ("second_layer", second_reps)):
        for idx in indices:
            frac = slab[idx].frac_coords
            coord = slab[idx].coords
            targets.append(
                {
                    "target_name": f"target_{len(targets)+1:03d}_replace_{layer_label}_idx{idx+1}",
                    "operation": "substitution",
                    "site_label": f"replace_{layer_label}",
                    "raw_site_type": f"replace_{layer_label}",
                    "cart_coord": [float(coord[0]), float(coord[1]), float(coord[2])],
                    "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
                    "target_index_0based": idx,
                    "target_index_1based": idx + 1,
                    "target_layer_label": layer_label,
                    "target_layer_z": float(coord[2]),
                    "target_element": slab[idx].specie.symbol,
                }
            )
    return targets


def enumerate_operation_targets(slab: Any, operation: str, symprec: float, adsorption_height: float) -> list[dict[str, Any]]:
    if operation == "surface_adsorption":
        return enumerate_surface_adsorption_targets(slab, adsorption_height=adsorption_height)
    if operation == "substitution":
        return enumerate_substitution_targets(slab, symprec=symprec)
    if operation == "embedding":
        return enumerate_embedding_targets(slab)
    raise ValueError(f"Unknown adsorption operation: {operation}")


def build_single_atom_structure(slab: Any, element: str, target: dict[str, Any]) -> Any:
    if target["operation"] == "substitution":
        structure = slab.copy()
        structure.replace(int(target["target_index_0based"]), element)
        return structure
    if target["operation"] in {"surface_adsorption", "embedding"}:
        structure = slab.copy()
        structure.append(element, np.array(target["cart_coord"], dtype=float), coords_are_cartesian=True, validate_proximity=False)
        return structure
    raise ValueError(f"Unknown target operation: {target['operation']}")


def target_identifier(target: dict[str, Any]) -> tuple[Any, ...]:
    if target["operation"] == "substitution":
        return ("substitution", int(target["target_index_0based"]))
    frac = target.get("frac_coord", [0, 0, 0])
    return (target["operation"], target.get("site_label"), round(float(frac[0]), 6), round(float(frac[1]), 6), round(float(frac[2]), 6))


def introduced_atom_cart_coord(slab: Any, target: dict[str, Any]) -> np.ndarray:
    if target["operation"] == "substitution":
        return np.array(slab[int(target["target_index_0based"])].coords, dtype=float)
    return np.array(target["cart_coord"], dtype=float)


def slab_pair_distance_cart(slab: Any, coord1: Any, coord2: Any) -> float:
    frac1 = np.array(slab.lattice.get_fractional_coords(coord1), dtype=float)
    frac2 = np.array(slab.lattice.get_fractional_coords(coord2), dtype=float)
    dxy = periodic_xy_distance_cart(slab, frac1, frac2)
    dz = float(np.array(coord1, dtype=float)[2] - np.array(coord2, dtype=float)[2])
    return float(math.sqrt(dxy * dxy + dz * dz))


def precheck_targets(slab: Any, targets: list[dict[str, Any]], min_distance: float) -> tuple[bool, str, float | None, list[float]]:
    identifiers: set[tuple[Any, ...]] = set()
    substitution_indices: set[int] = set()
    coords: list[np.ndarray] = []
    for target in targets:
        ident = target_identifier(target)
        if ident in identifiers:
            return False, "same_target_reused", None, []
        identifiers.add(ident)
        if target["operation"] == "substitution":
            idx = int(target["target_index_0based"])
            if idx in substitution_indices:
                return False, "duplicate_substitution_index", None, []
            substitution_indices.add(idx)
        coords.append(introduced_atom_cart_coord(slab, target))
    distances: list[float] = []
    for left, right in itertools.combinations(coords, 2):
        distance = slab_pair_distance_cart(slab, left, right)
        distances.append(distance)
        if distance < min_distance:
            return False, f"pair_distance_too_short_{distance:.4f}_lt_{min_distance:.4f}", distance, distances
    return True, "", min(distances) if distances else None, distances


def build_multi_atom_structure(slab: Any, elements: list[str], targets: list[dict[str, Any]], min_distance: float) -> tuple[Any | None, str, float | None, list[float]]:
    ok, reason, representative, distances = precheck_targets(slab, targets, min_distance=min_distance)
    if not ok:
        return None, reason, representative, distances
    structure = slab.copy()
    appends: list[tuple[str, dict[str, Any]]] = []
    for element, target in zip(elements, targets):
        if target["operation"] == "substitution":
            structure.replace(int(target["target_index_0based"]), element)
        else:
            appends.append((element, target))
    for element, target in appends:
        structure.append(element, np.array(target["cart_coord"], dtype=float), coords_are_cartesian=True, validate_proximity=False)
    return structure, "", representative, distances


def cluster_distance_shells(candidates: list[dict[str, Any]], tol: float) -> list[list[dict[str, Any]]]:
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (item["pair_distance_A"], item["sort_key"]))
    shells = [[ordered[0]]]
    reference = float(ordered[0]["pair_distance_A"])
    for candidate in ordered[1:]:
        distance = float(candidate["pair_distance_A"])
        if abs(distance - reference) <= tol:
            shells[-1].append(candidate)
        else:
            shells.append([candidate])
            reference = distance
    return shells


def filter_pair_candidates(candidates: list[dict[str, Any]], mode: str = "all_valid_pairs", range_min: float | None = None, range_max: float | None = None, shell_tol: float = 0.05) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if mode == "all_valid_pairs":
        return candidates, {"mode": mode}
    if mode == "distance_range":
        lo = 0.0 if range_min is None else float(range_min)
        hi = 5.0 if range_max is None else float(range_max)
        return [c for c in candidates if lo <= float(c["pair_distance_A"]) <= hi], {"mode": mode, "range_min": lo, "range_max": hi}
    shells = cluster_distance_shells(candidates, tol=shell_tol)
    if mode == "nearest_neighbor":
        return (shells[0] if shells else []), {"mode": mode, "shell_index": 0, "available_shells": len(shells)}
    if mode == "next_nearest_neighbor":
        return (shells[1] if len(shells) > 1 else []), {"mode": mode, "shell_index": 1, "available_shells": len(shells)}
    raise ValueError(f"Unknown distance filter mode: {mode}")


def write_adsorption_structure_files(workdir: Path, structure: Any, selective_dynamics: list[list[bool]] | None = None) -> Path:
    *_, CifWriter, Poscar, XYZ, _ = _require_pymatgen_adsorption()
    workdir.mkdir(parents=True, exist_ok=True)
    poscar = workdir / "seed" / "POSCAR"
    if not poscar.is_file():
        # Backward compatibility with v0.1.6 and earlier candidate layouts.
        poscar = workdir / "POSCAR"
    Poscar(structure, selective_dynamics=selective_dynamics).write_file(str(poscar))
    CifWriter(structure).write_file(str(workdir / "adsorption.cif"))
    XYZ(structure).write_file(str(workdir / "adsorption.xyz"))
    return poscar


def write_adsorption_region_xyz(
    path: Path,
    structure: Any,
    regions: list[str],
    selective_dynamics: list[list[bool]],
) -> None:
    """Write an extended XYZ carrying region and Selective-Dynamics audit labels."""
    if len(regions) != len(structure) or len(selective_dynamics) != len(structure):
        raise ValueError("Region/Selective-Dynamics labels must match the structure atom count.")
    lattice = " ".join(f"{float(value):.10f}" for value in np.asarray(structure.lattice.matrix).ravel())
    lines = [
        str(len(structure)),
        f'Lattice="{lattice}" Properties=species:S:1:pos:R:3:region:S:1:selective:S:1 pbc="T T F"',
    ]
    for site, region, flags in zip(structure, regions, selective_dynamics):
        flag_text = "".join("T" if bool(flag) else "F" for flag in flags)
        lines.append(
            f"{site.specie.symbol} {float(site.coords[0]):.10f} {float(site.coords[1]):.10f} "
            f"{float(site.coords[2]):.10f} {sanitize_token(region)} {flag_text}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _closest_written_sites(structure: Any, element: str, targets: list[dict[str, Any]]) -> list[Any]:
    used: set[int] = set()
    matches: list[Any] = []
    for target in targets:
        target_cart = np.array(target["cart_coord"], dtype=float)
        candidates = []
        for idx, site in enumerate(structure.sites):
            if idx in used or site.specie.symbol != element:
                continue
            distance = float(np.linalg.norm(np.array(site.coords, dtype=float) - target_cart))
            candidates.append((distance, idx, site))
        if not candidates:
            raise ValueError(f"No written {element} site could be matched to adsorption target.")
        _, idx, site = sorted(candidates, key=lambda item: (item[0], item[1]))[0]
        used.add(idx)
        matches.append(site)
    return matches


def validate_written_adsorption_poscar(poscar: Path, reference_slab: Any, element: str, targets: list[dict[str, Any]]) -> dict[str, Any]:
    _, _, _, Structure, *_ = _require_pymatgen_adsorption()
    written = Structure.from_file(str(poscar))
    top_z = float(top_surface_z_info(reference_slab)["top_layer_max_z"])
    matches = _closest_written_sites(written, element, targets)
    z_values = [float(site.coords[2]) for site in matches]
    ok = all(z > top_z + 1e-6 for z in z_values)
    return {
        "written_coordinate_validation_status": "above_top_surface" if ok else "invalid_not_above_top_surface",
        "written_adsorbate_z_values": z_values,
        "written_min_z_clearance_A": float(min(z_values) - top_z) if z_values else None,
        "written_top_layer_max_z": top_z,
    }


def validate_written_interlayer_poscar(poscar: Path, reference_slab: Any, element: str, targets: list[dict[str, Any]]) -> dict[str, Any]:
    _, _, _, Structure, *_ = _require_pymatgen_adsorption()
    written = Structure.from_file(str(poscar))
    matches = _closest_written_sites(written, element, targets)
    statuses: list[str] = []
    z_values: list[float] = []
    for site, target in zip(matches, targets):
        ok, validation = validate_interlayer_embedding_target(reference_slab, {**target, "cart_coord": list(site.coords)}, str(target.get("layer_pair", "top_second")))
        statuses.append(str(validation["layer_pair_validation_status"]))
        z_values.append(float(site.coords[2]))
        if not ok:
            break
    all_ok = all(status == "inside_selected_layer_interval" for status in statuses)
    return {
        "written_layer_pair_validation_status": "inside_selected_layer_interval" if all_ok else "invalid_outside_selected_layer_interval",
        "written_embedded_z_values": z_values,
    }


def prepare_adsorption_output_package(
    project: Project,
    workdir: Path,
    structure: Any,
    element_order: list[str],
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    info: dict[str, Any] | None = None,
    validation_slab: Any | None = None,
    validation_kind: str | None = None,
    validation_element: str | None = None,
    validation_targets: list[dict[str, Any]] | None = None,
    selective_dynamics_override: list[list[bool]] | None = None,
    selective_dynamics_policy: str = "bottom_layers",
    preserve_atom_order: bool = False,
    incar_extra: dict[str, Any] | None = None,
    allow_missing_incar: bool = False,
) -> dict[str, Any]:
    scheduler = make_scheduler(project.config)
    element_order = [*element_order]
    for symbol in [site.specie.symbol for site in structure.sites]:
        if symbol not in element_order:
            element_order.append(symbol)
    sd_policy = str(selective_dynamics_policy).strip().lower()
    if sd_policy not in {"bottom_layers", "preserve_source"}:
        raise ValueError("selective_dynamics_policy must be bottom_layers or preserve_source.")
    if sd_policy == "preserve_source":
        selective = (
            [list(map(bool, values)) for values in selective_dynamics_override]
            if selective_dynamics_override is not None
            else None
        )
    else:
        if selective_dynamics_override is not None:
            selective = [list(map(bool, values)) for values in selective_dynamics_override]
        else:
            substrate = validation_slab if validation_slab is not None else structure
            layers = get_layer_info(substrate)["atom_to_layer"]
            selective = [[layers[i] > fixed_bottom_layers] * 3 for i in range(len(substrate))]
            selective.extend([[True, True, True] for _ in range(len(structure) - len(substrate))])
    if selective is not None and len(selective) != len(structure):
        raise ValueError("Selective Dynamics length must match the adsorption structure atom count.")
    if selective is not None and validation_slab is not None and validation_kind in {"surface_adsorption", "interlayer_embedding"}:
        # Bottom-layer selection must not accidentally freeze inserted atoms,
        # even when their height coincides with a selected substrate layer.
        for index in range(len(validation_slab), len(structure)):
            selective[index] = [True, True, True]
    if preserve_atom_order:
        structure_out = structure
    else:
        structure_out, selective = reorder_structure_by_element_and_z(
            structure, element_order=element_order, selective_dynamics=selective
        )
    vacuum_info = validate_vacuum_axis_for_structure(structure_out, "c")
    poscar = write_adsorption_structure_files(workdir, structure_out, selective_dynamics=selective)
    visualization_selective = selective or [[True, True, True] for _ in structure_out]
    write_layer_visualization_files(workdir, structure_out, selective_dynamics=visualization_selective)
    validation_payload: dict[str, Any] = {}
    if validation_slab is not None and validation_kind and validation_element and validation_targets:
        if validation_kind == "surface_adsorption":
            validation_payload = validate_written_adsorption_poscar(poscar, validation_slab, validation_element, validation_targets)
            if validation_payload["written_coordinate_validation_status"] != "above_top_surface":
                raise ValueError(f"Written POSCAR failed adsorption z validation: {workdir}")
        elif validation_kind == "interlayer_embedding":
            validation_payload = validate_written_interlayer_poscar(poscar, validation_slab, validation_element, validation_targets)
            if validation_payload["written_layer_pair_validation_status"] != "inside_selected_layer_interval":
                raise ValueError(f"Written POSCAR failed interlayer z validation: {workdir}")
    incar_error = None
    try:
        prepare_vasp_package(
            workdir, poscar, project.config, profile="adsorption_relax", queue=queue, overwrite=True,
            prepare_potcar=prepare_potcar, prepare_lsf=prepare_lsf, kspacing=kspacing,
            incar_extra={"SYSTEM": workdir.name, **(incar_extra or {})}, expected_vacuum_axis="c",
        )
    except FileNotFoundError as exc:
        if not allow_missing_incar or prepare_potcar or prepare_lsf or submit:
            raise
        incar_error = str(exc)
        write_kpoints(workdir, project.config, poscar, profile='adsorption_relax', kspacing=kspacing,
                      expected_vacuum_axis='c')
    submit_result = scheduler.submit(workdir) if submit else None
    payload = {
        **(info or {}),
        **validation_payload,
        "workdir": str(workdir),
        "poscar": str(poscar),
        "vacuum_axis": "c",
        "vacuum_gap_A": float(vacuum_info["vacuum_gap_A"]),
        "vacuum_gap_by_axis_A": vacuum_info["vacuum_gap_by_axis_A"],
        "vacuum_axis_source": "generated_adsorption",
        "selective_dynamics_policy": sd_policy,
        "selective_dynamics_present": selective is not None,
        "selective_dynamics_fixed_atoms": sum(not all(values) for values in selective or []),
        "selective_dynamics_free_atoms": sum(all(values) for values in selective or []),
        "submitted": bool(submit_result),
        "job_id": submit_result.job_id if submit_result else "",
    }
    if incar_error:
        payload['incar_error'] = incar_error
    write_workflow_json(workdir / "case_info.json", payload)
    return payload


def append_adsorption_summary(path: Path, row: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    exists = path.exists()
    fields = ["workdir", "parent_mode", "parent_label", "adsorbate_count", "adsorption_form", "elements", "operations", "site_label", "status"]
    with path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        if not exists:
            writer.writeheader()
        writer.writerow(row)


def generate_single_atom_adsorption(
    project: Project,
    mode: str = "slab",
    source: str | Path = ".",
    slab_name: str | None = None,
    adsorbate_element: str = "H",
    operation: str = "surface_adsorption",
    adsorption_height: float = 2.0,
    symprec: float = DEFAULT_SYMPREC,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    height_mode: str = "manual",
    reference_poscars: list[str | Path] | None = None,
    reference_bond_info: dict[str, Any] | None = None,
    generate_angle_variant: bool = False,
    height_sampling_policy: str = "recommended",
    selective_dynamics_policy: str = "bottom_layers",
    site_types: list[str] | None = None,
    substitution_layers: list[str] | None = None,
    substitution_element: str | None = None,
    **slab_kwargs: Any,
) -> dict[str, Any]:
    element = parse_adsorbate_elements(adsorbate_element, 1)[0]
    operations = parse_single_atom_operation_choices(operation)
    normalized_height_mode = (height_mode or "manual").strip().lower()
    if normalized_height_mode not in {"manual", "reference_bond", "radius_scan"}:
        raise ValueError("height_mode must be manual, reference_bond, or radius_scan.")
    normalized_sampling = str(height_sampling_policy).strip().lower()
    if normalized_sampling not in {"recommended", "scan"}:
        raise ValueError("height_sampling_policy must be recommended or scan.")
    if normalized_sampling == "scan" and normalized_height_mode != "radius_scan":
        raise ValueError("height_sampling_policy=scan is available only with height_mode=radius_scan.")
    slab_cases = build_base_slab_cases(
        project,
        mode=mode,
        source=source,
        slab_name=slab_name,
        fixed_bottom_layers=fixed_bottom_layers,
        kspacing=kspacing,
        queue=queue,
        submit=False,
        prepare_potcar=prepare_potcar,
        prepare_lsf=prepare_lsf,
        selective_dynamics_policy=selective_dynamics_policy,
        **slab_kwargs,
    )
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    summary = project.path("generated", "adsorption", "adsorption_summary.csv")
    for slab_case in slab_cases:
        slab_reference_info: dict[str, Any] | None = None
        if normalized_height_mode == "reference_bond":
            if reference_bond_info is not None:
                slab_reference_info = reference_bond_info
            elif reference_poscars:
                substrate_elements = substrate_elements_from_slab(slab_case["structure"])
                slab_reference_info = analyze_reference_bond_geometry(list(reference_poscars), element, substrate_elements)
            else:
                slab_reference_info = {
                    "height_mode": "reference_bond",
                    "valid": False,
                    "warning": "No reference POSCAR files were provided; manual adsorption height was used.",
                }
        for op in operations:
            try:
                targets = enumerate_operation_targets(slab_case["structure"], op, symprec=symprec, adsorption_height=adsorption_height)
                if op == "surface_adsorption":
                    targets = _select_adsorption_site_types(targets, site_types)
                    if normalized_height_mode == "reference_bond" and slab_reference_info is not None:
                        targets = reference_guided_surface_targets(
                            slab_case["structure"],
                            targets,
                            slab_reference_info,
                            fallback_height=adsorption_height,
                            generate_angle_variant=generate_angle_variant,
                        )
                    elif normalized_height_mode == "radius_scan":
                        targets = radius_guided_surface_targets(
                            slab_case["structure"],
                            targets,
                            element,
                            height_sampling_policy=normalized_sampling,
                        )
                elif op == "substitution":
                    targets = [target for target in targets
                               if (substitution_layers is None or target['target_layer_label'] in substitution_layers)
                               and (substitution_layers is None or target['target_element'] != element)
                               and (substitution_element is None or target['target_element'] == substitution_element)]
            except Exception as exc:
                errors.append({"parent_label": slab_case["label"], "operation": op, "error": str(exc)})
                continue
            for index, target in enumerate(targets, start=1):
                if op == "surface_adsorption":
                    ok, validation = validate_surface_adsorption_target(slab_case["structure"], target)
                    target = {**target, **validation}
                    if target.get("bond_distance_validation_status") == "too_close_to_top_surface":
                        ok = False
                        validation["coordinate_validation_status"] = "invalid_too_close_to_top_surface"
                    if not ok:
                        errors.append(
                            {
                                "parent_label": slab_case["label"],
                                "operation": op,
                                "site_label": target.get("site_label"),
                                "error": validation["coordinate_validation_status"],
                                "nearest_top_bond_A": target.get("nearest_top_bond_A"),
                                "reference_bond_A": target.get("reference_bond_A"),
                                "min_allowed_adsorbate_surface_bond_A": target.get("min_allowed_adsorbate_surface_bond_A"),
                            }
                        )
                        continue
                structure = build_single_atom_structure(slab_case["structure"], element, target)
                if op == 'surface_adsorption' and slab_kwargs.get('preserve_slab_geometry'):
                    contact = _short_new_adsorption_contact(slab_case['structure'], structure)
                    if contact:
                        errors.append({'site_label':target['site_label'], 'error':contact})
                        continue
                workdir = slab_case["workdir"] / f"single_atom_{sanitize_token(element)}_{sanitize_token(op)}" / f"case_{index:04d}_{sanitize_token(target['site_label'])}"
                info = {
                    "task_type": "adsorption.single",
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"]),
                    "parent_source_poscar": str(slab_case["source_poscar"]),
                    **slab_case.get("adsorption_source_metadata", {}),
                    "adsorbate_count": 1,
                    "adsorption_form": "single_atom",
                    "elements": [element],
                    "operations": [op],
                    "target": target,
                    "site_label": target.get("site_label"),
                    "adsorption_height_A": target.get("estimated_adsorption_height_A", adsorption_height) if op == "surface_adsorption" else None,
                    "height_mode": target.get("height_mode", normalized_height_mode if op == "surface_adsorption" else "not_applicable"),
                    "geometry_variant": target.get("geometry_variant", "standard"),
                    "top_layer_z": target.get("top_layer_z"),
                    "top_layer_max_z": target.get("top_layer_max_z"),
                    "adsorbate_z": target.get("adsorbate_z"),
                    "z_clearance_A": target.get("z_clearance_A"),
                    "coordinate_validation_status": target.get("coordinate_validation_status"),
                    "nearest_top_bond_A": target.get("nearest_top_bond_A"),
                    "nearest_top_dxy_A": target.get("nearest_top_dxy_A"),
                    "nearest_top_element": target.get("nearest_top_element"),
                    "nearest_top_index_1based": target.get("nearest_top_index_1based"),
                    "reference_bond_A": target.get("reference_bond_A"),
                    "reference_bond_error_A": target.get("reference_bond_error_A"),
                    "reference_bond_rms_error_A": target.get("reference_bond_rms_error_A"),
                    "reference_bond_info": target.get("reference_bond_info"),
                    "symprec": symprec,
                    "fixed_bottom_layers": fixed_bottom_layers,
                    "height_sampling_policy": normalized_sampling,
                    "selective_dynamics_policy": selective_dynamics_policy,
                    "status": "created",
                }
                preserved_selective = slab_case.get("selective_dynamics")
                selective_override = None
                if str(selective_dynamics_policy).strip().lower() == "preserve_source" and preserved_selective is not None:
                    selective_override = [list(map(bool, values)) for values in preserved_selective]
                    if op == "surface_adsorption":
                        selective_override.append([True, True, True])
                row = prepare_adsorption_output_package(
                    project,
                    workdir,
                    structure,
                    slab_case["element_order"],
                    fixed_bottom_layers=fixed_bottom_layers,
                    kspacing=kspacing,
                    queue=queue,
                    submit=submit,
                    prepare_potcar=prepare_potcar,
                    prepare_lsf=prepare_lsf,
                    info=info,
                    validation_slab=slab_case["structure"] if op == "surface_adsorption" else None,
                    allow_missing_incar=bool(slab_kwargs.get('preserve_slab_geometry')),
                    validation_kind="surface_adsorption" if op == "surface_adsorption" else None,
                    validation_element=element if op == "surface_adsorption" else None,
                    validation_targets=[target] if op == "surface_adsorption" else None,
                    selective_dynamics_override=selective_override,
                    selective_dynamics_policy=selective_dynamics_policy,
                )
                rows.append(row)
                append_adsorption_summary(summary, {"workdir": str(workdir), "parent_mode": slab_case["mode"], "parent_label": slab_case["label"], "adsorbate_count": 1, "adsorption_form": "single_atom", "elements": element, "operations": op, "site_label": target.get("site_label"), "status": "created"})
    payload = {"task_type": "adsorption.single", "created": len(rows), "rows": rows, "errors": errors, "summary_csv": str(summary)}
    warning = _record_task_or_warning(project, "adsorption.single", element, "created", parameters=payload, metrics={"created": len(rows), "errors": len(errors)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def _load_registry_boundary_source(
    project: Project,
    source: str | Path,
    source_structure_policy: str = "audited_poscar",
) -> dict[str, Any]:
    """Load one registry-boundary candidate without rebuilding its slab cell."""

    _, _, _, Structure, _, Poscar, *_ = _require_pymatgen_adsorption()
    policy = str(source_structure_policy).strip().lower()
    if policy not in {"audited_poscar", "auto_relaxed"}:
        raise ValueError("source_structure_policy must be audited_poscar or auto_relaxed.")
    path = resolve_project_path(project, source)
    if path.is_file() and path.name == "surface_slip_info.json":
        metadata_path = path
        workdir = path.parent
    elif path.is_dir() and (path / "surface_slip_info.json").is_file():
        metadata_path = path / "surface_slip_info.json"
        workdir = path
    else:
        raise ValueError(
            "Boundary-aware adsorption requires one surface-slip candidate workdir "
            "containing surface_slip_info.json."
        )
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    candidate = metadata.get("candidate")
    if not isinstance(candidate, dict) or not isinstance(candidate.get("provenance"), list):
        raise ValueError("surface_slip_info.json does not contain continuous-boundary provenance metadata.")
    poscar = workdir / "seed" / "POSCAR"
    if not poscar.is_file():
        # Backward compatibility with v0.1.6 and earlier candidate layouts.
        poscar = workdir / "POSCAR"
    if not poscar.is_file():
        raise FileNotFoundError(f"Boundary candidate POSCAR not found: {poscar}")
    source_poscar = Poscar.from_file(str(poscar), check_for_potcar=False)
    structure = source_poscar.structure
    provenance = [str(value) for value in candidate["provenance"]]
    if len(provenance) != len(structure):
        raise ValueError("Boundary provenance length does not match the candidate POSCAR atom count.")
    selected_path = poscar
    relaxed = False
    source_relaxation = "geometry_seed"
    warnings: list[str] = []
    def completed_contcar(directory: Path) -> Path | None:
        outcar = directory / "OUTCAR"
        contcar = directory / "CONTCAR"
        if not outcar.is_file() or not contcar.is_file() or contcar.stat().st_size <= 0:
            return None
        try:
            tail = outcar.read_text(encoding="utf-8", errors="ignore")[-200000:]
        except OSError:
            return None
        return contcar if "reached required accuracy" in tail else None

    pre_relax = metadata.get("pre_relax", {})
    files = metadata.get("files", {})
    preferred_sources: list[tuple[Path, str]] = []
    constrained_vasp = completed_contcar(workdir / "boundary_relax_constrained")
    if constrained_vasp is not None:
        preferred_sources.append((constrained_vasp, "vasp_boundary_relax_constrained"))
    if isinstance(pre_relax, dict) and pre_relax.get("status") == "completed" and isinstance(files, dict):
        constrained_path = Path(str((files.get("boundary_relax_constrained") or {}).get("POSCAR", "")))
        if not constrained_path.is_file():
            constrained_path = workdir / "boundary_relax_constrained" / "POSCAR"
        if not constrained_path.is_file():
            constrained_path = workdir / "pre_relax_constrained" / "POSCAR"
        if pre_relax.get("constrained_converged") and constrained_path.is_file():
            preferred_sources.append((constrained_path, "external_potential_boundary_constrained"))
    root_contcar = completed_contcar(workdir)
    if root_contcar is not None:
        preferred_sources.append(
            (
                root_contcar,
                "vasp_flat_constrained"
                if str(metadata.get("output_layout", "")).lower() == "flat_constrained"
                else "vasp_contcar_unconstrained",
            )
        )
    if isinstance(pre_relax, dict) and pre_relax.get("status") == "completed" and isinstance(files, dict):
        released_path = Path(str((files.get("full_release_validation") or {}).get("POSCAR", "")))
        if not released_path.is_file():
            released_path = workdir / "full_release_validation" / "POSCAR"
        if not released_path.is_file():
            released_path = workdir / "pre_relax_released" / "POSCAR"
        if (
            pre_relax.get("released_converged")
            and not pre_relax.get("domain_collapsed")
            and not pre_relax.get("core_distorted")
            and released_path.is_file()
        ):
            preferred_sources.append((released_path, "external_potential_full_release_validation"))
    for preferred_path, source_kind in (preferred_sources if policy == "auto_relaxed" else []):
        candidate_structure = Structure.from_file(str(preferred_path))
        if len(candidate_structure) != len(structure):
            warnings.append(f"Ignored {source_kind}: atom count differs from the audited seed.")
            continue
        if [site.species_string for site in candidate_structure] != [site.species_string for site in structure]:
            warnings.append(f"Ignored {source_kind}: species order differs from the audited seed.")
            continue
        structure = candidate_structure
        selected_path = preferred_path
        relaxed = True
        source_relaxation = source_kind
        break
    if not relaxed and policy == "auto_relaxed":
        warnings.append("The candidate has no validated VASP CONTCAR or usable external-potential pre-relaxation; adsorption sites use the audited initial POSCAR.")
    validate_vacuum_axis_for_structure(structure, "c")
    return {
        "workdir": workdir,
        "metadata_path": metadata_path,
        "metadata": metadata,
        "candidate": candidate,
        "structure": structure,
        "provenance": provenance,
        "structure_path": selected_path,
        "source_poscar": source_poscar,
        "source_structure_policy": policy,
        "relaxed_source": relaxed,
        "source_relaxation": source_relaxation,
        "warnings": warnings,
    }


def discover_registry_boundary_candidates(project: Project, root: str | Path | None = None) -> list[dict[str, Any]]:
    search_root = resolve_project_path(project, root) if root else project.path("generated", "surface_slip")
    if not search_root.is_dir():
        return []
    records: list[dict[str, Any]] = []
    for metadata_path in sorted(search_root.rglob("surface_slip_info.json")):
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
            candidate = metadata.get("candidate")
            if not isinstance(candidate, dict) or not isinstance(candidate.get("provenance"), list):
                continue
            records.append(
                {
                    "workdir": str(metadata_path.parent),
                    "candidate_id": candidate.get("candidate_id", metadata_path.parent.name),
                    "delta_n": candidate.get("delta_n"),
                    "direction": candidate.get("direction"),
                    "transition_width_rows": candidate.get("transition_width_rows"),
                    "metadata": str(metadata_path),
                    "has_completed_contcar": (metadata_path.parent / "CONTCAR").is_file() and (metadata_path.parent / "OUTCAR").is_file(),
                    "pre_relax_status": (metadata.get("pre_relax") or {}).get("status"),
                    "pre_relax_recommended_variant": (metadata.get("pre_relax") or {}).get("recommended_variant"),
                }
            )
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            continue
    return records


def _site_region_from_support(provenance: list[str], support: list[int]) -> tuple[str, bool]:
    labels = {provenance[index] for index in support}
    shifted_side = bool(labels & {"shifted_interior", "boundary_shifted_side", "added_cross_boundary"})
    unshifted_side = bool(labels & {"unshifted_interior", "boundary_unshifted_side", "added_cross_boundary"})
    if shifted_side and unshifted_side:
        return "cross_boundary", True
    if labels & {"boundary", "boundary_shifted_side", "boundary_unshifted_side", "added_boundary", "added_cross_boundary"}:
        return "boundary", False
    if labels == {"shifted_interior"}:
        return "shifted_interior", False
    if labels == {"unshifted_interior"}:
        return "unshifted_interior", False
    return "boundary", False


def _enumerate_registry_adsorption_sites(
    slab: Any,
    provenance: list[str],
    adsorption_height: float = 2.0,
) -> list[dict[str, Any]]:
    """Enumerate legacy global sites for explicit regional compatibility."""

    AdsorbateSiteFinder, *_ = _require_pymatgen_adsorption()
    if len(provenance) != len(slab):
        raise ValueError("provenance length must match the slab atom count.")
    top_indices = [
        index
        for index, label in enumerate(provenance)
        if label in {
            "shifted_interior", "unshifted_interior", "boundary",
            "boundary_shifted_side", "boundary_unshifted_side", "added_boundary",
            "added_cross_boundary",
        }
    ]
    if len(top_indices) < 4:
        raise ValueError("Boundary metadata contains fewer than four top-layer atoms.")
    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=adsorption_height,
        put_inside=True,
        symm_reduce=0.0,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )
    layer_info = _registry_hollow_layers(slab, provenance)
    support_count = {"ontop": 1, "bridge": 2, "hollow": 3}
    sites: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    for raw_type in ("ontop", "bridge", "hollow"):
        for coord in raw_sites.get(raw_type, []):
            cart = np.asarray(coord, dtype=float)
            frac = np.asarray(slab.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            nearest = sorted(
                (
                    periodic_xy_distance_cart(slab, frac, np.asarray(slab[index].frac_coords, dtype=float)),
                    index,
                )
                for index in top_indices
            )[: support_count[raw_type]]
            support = [int(index) for _, index in nearest]
            region, connects_both = _site_region_from_support(provenance, support)
            if region in {"shifted_interior", "unshifted_interior"}:
                site_label = normalize_site_label(raw_type, cart, slab, layer_info)
            else:
                site_label = {
                    "ontop": "local_ontop",
                    "bridge": "local_bridge",
                    "hollow": "local_threefold",
                }[raw_type]
            key = (region, raw_type, round(float(frac[0]), 5), round(float(frac[1]), 5))
            if key in seen:
                continue
            seen.add(key)
            target = surface_adsorption_target_with_z(
                slab,
                {
                    "target_name": f"target_{len(sites)+1:04d}_{sanitize_token(region)}_{sanitize_token(site_label)}",
                    "operation": "boundary_aware_adsorption",
                    "site_label": site_label,
                    "raw_site_type": raw_type,
                    "region": region,
                    "connects_both_domains": bool(connects_both or region == "cross_boundary"),
                    "support_indices_1based": [index + 1 for index in support],
                    "support_provenance": [provenance[index] for index in support],
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                },
                float(cart[2]),
            )
            sites.append(target)
    region_order = {"cross_boundary": 0, "boundary": 1, "shifted_interior": 2, "unshifted_interior": 3}
    return sorted(
        sites,
        key=lambda item: (
            region_order.get(str(item["region"]), 9),
            str(item["raw_site_type"]),
            item["target_name"],
        ),
    )


def _boundary_top_indices(provenance: list[str]) -> list[int]:
    labels = {
        "shifted_interior",
        "unshifted_interior",
        "boundary",
        "boundary_shifted_side",
        "boundary_unshifted_side",
        "added_boundary",
        "added_cross_boundary",
    }
    return [index for index, label in enumerate(provenance) if label in labels]


def _boundary_dnn(slab: Any, top_indices: list[int]) -> float:
    nearest: list[float] = []
    for left in top_indices:
        distances = [
            periodic_xy_distance_cart(slab, slab[left].frac_coords, slab[right].frac_coords)
            for right in top_indices
            if right != left
        ]
        positive = [distance for distance in distances if distance > 1e-8]
        if positive:
            nearest.append(min(positive))
    if not nearest:
        raise ValueError("Could not estimate the boundary top-layer nearest-neighbor distance.")
    return float(np.median(nearest))


def _periodic_lateral_midpoint(slab: Any, left: int, right: int) -> np.ndarray:
    start = np.asarray(slab[left].frac_coords, dtype=float)
    delta = np.asarray(slab[right].frac_coords, dtype=float) - start
    delta[0] -= round(float(delta[0]))
    delta[1] -= round(float(delta[1]))
    midpoint = start + 0.5 * delta
    midpoint[0] %= 1.0
    midpoint[1] %= 1.0
    cart = np.asarray(slab.lattice.get_cartesian_coords(midpoint), dtype=float)
    cart[2] = 0.5 * (float(slab[left].coords[2]) + float(slab[right].coords[2]))
    return cart


def _local_boundary_lateral_sites(slab: Any, provenance: list[str]) -> list[dict[str, Any]]:
    """Construct bridge/threefold sites directly from the actual domain wall."""

    try:
        from scipy.spatial import Delaunay
    except ModuleNotFoundError as exc:
        raise RuntimeError("Cross-boundary adsorption-site construction requires SciPy.") from exc
    top_indices = _boundary_top_indices(provenance)
    if len(top_indices) < 4:
        raise ValueError("Boundary metadata contains fewer than four top-layer atoms.")
    boundary_labels = {"boundary", "boundary_shifted_side", "boundary_unshifted_side", "added_boundary", "added_cross_boundary"}
    d_nn = _boundary_dnn(slab, top_indices)
    a_vec = np.asarray(slab.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(slab.lattice.matrix[1], dtype=float)
    normal = np.cross(a_vec, b_vec)
    normal /= np.linalg.norm(normal)
    e1 = a_vec / np.linalg.norm(a_vec)
    e2 = np.cross(normal, e1)
    raw: list[dict[str, Any]] = []

    for left, right in itertools.combinations(top_indices, 2):
            support = [left, right]
            region, connects_both = _site_region_from_support(provenance, support)
            if region not in {"cross_boundary", "boundary"}:
                continue
            distance = periodic_xy_distance_cart(slab, slab[left].frac_coords, slab[right].frac_coords)
            if not 0.70 * d_nn <= distance <= 1.35 * d_nn:
                continue
            if provenance[left] not in boundary_labels and provenance[right] not in boundary_labels:
                continue
            midpoint = _periodic_lateral_midpoint(slab, left, right)
            pair_vector = periodic_xy_vector_cart(slab, slab[left].frac_coords, slab[right].frac_coords)
            tangent = np.cross(normal, pair_vector)
            tangent_norm = float(np.linalg.norm(tangent))
            offsets = (0.0,) if tangent_norm <= 1e-12 else (0.0, -0.08 * d_nn, 0.08 * d_nn)
            if tangent_norm > 1e-12:
                tangent /= tangent_norm
            for offset in offsets:
                cart = midpoint + offset * tangent
                frac = np.asarray(slab.lattice.get_fractional_coords(cart), dtype=float)
                frac[0] %= 1.0
                frac[1] %= 1.0
                cart = np.asarray(slab.lattice.get_cartesian_coords(frac), dtype=float)
                cart[2] = midpoint[2]
                raw.append(
                    {
                        "site_label": "local_bridge" if abs(offset) < 1e-12 else "local_bridge_offset",
                        "raw_site_type": "bridge",
                        "lateral_offset_A": float(offset),
                        "support_indices_1based": [left + 1, right + 1],
                        "region": region,
                        "connects_both_domains": bool(connects_both),
                        "cart_coord": cart.tolist(),
                    }
                )

    replicated: list[dict[str, Any]] = []
    for index in top_indices:
        base = np.asarray(slab[index].coords, dtype=float)
        for ia in (-1, 0, 1):
            for ib in (-1, 0, 1):
                cart = base + ia * a_vec + ib * b_vec
                replicated.append(
                    {
                        "xy": np.asarray([np.dot(cart, e1), np.dot(cart, e2)], dtype=float),
                        "cart": cart,
                        "index": index,
                        "central": ia == 0 and ib == 0,
                    }
                )
    triangulation = Delaunay(np.asarray([record["xy"] for record in replicated], dtype=float))
    for simplex in triangulation.simplices:
        records = [replicated[int(value)] for value in simplex]
        support = [int(record["index"]) for record in records]
        if len(set(support)) < 3 or not any(record["central"] for record in records):
            continue
        region, connects_both = _site_region_from_support(provenance, support)
        if region not in {"cross_boundary", "boundary"}:
            continue
        if not any(provenance[index] in boundary_labels for index in support):
            continue
        edges = [
            float(np.linalg.norm(records[0]["xy"] - records[1]["xy"])),
            float(np.linalg.norm(records[1]["xy"] - records[2]["xy"])),
            float(np.linalg.norm(records[2]["xy"] - records[0]["xy"])),
        ]
        if max(edges) > 1.35 * d_nn:
            continue
        cart = np.mean(np.asarray([record["cart"] for record in records], dtype=float), axis=0)
        frac = np.asarray(slab.lattice.get_fractional_coords(cart), dtype=float)
        frac[0] %= 1.0
        frac[1] %= 1.0
        cart = np.asarray(slab.lattice.get_cartesian_coords(frac), dtype=float)
        cart[2] = float(np.mean([slab[index].coords[2] for index in support]))
        raw.append(
            {
                "site_label": "local_threefold",
                "raw_site_type": "hollow",
                "lateral_offset_A": 0.0,
                "support_indices_1based": [index + 1 for index in support],
                "region": region,
                "connects_both_domains": bool(connects_both),
                "cart_coord": cart.tolist(),
            }
        )

    sites: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    for item in raw:
        support = [int(index) - 1 for index in item["support_indices_1based"]]
        region, connects_both = _site_region_from_support(provenance, support)
        if region not in {"cross_boundary", "boundary"}:
            continue
        frac = np.asarray(slab.lattice.get_fractional_coords(item["cart_coord"]), dtype=float)
        frac[0] %= 1.0
        frac[1] %= 1.0
        key = (item["site_label"], round(float(frac[0]), 5), round(float(frac[1]), 5))
        if key in seen:
            continue
        seen.add(key)
        sites.append(
            {
                **item,
                "operation": "boundary_aware_adsorption",
                "region": region,
                "connects_both_domains": bool(connects_both),
                "support_provenance": [provenance[index] for index in support],
                "frac_coord": frac.tolist(),
                "d_nn_A": d_nn,
                "site_construction": "direct_periodic_boundary_geometry",
            }
        )
    return sites


def _covalent_radius_A(symbol: str) -> float:
    try:
        from ase.data import atomic_numbers, covalent_radii

        value = float(covalent_radii[atomic_numbers[normalize_element(symbol)]])
    except Exception:
        value = 1.0
    return value if value > 0 else 1.0


def _height_for_support_bond(slab: Any, target: dict[str, Any], bond_target_A: float) -> tuple[float, float]:
    support = [int(index) - 1 for index in target["support_indices_1based"]]
    base = np.asarray(target["cart_coord"], dtype=float)
    top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    best_z = top_z + 1e-4
    best_rms = math.inf
    for candidate_z in np.linspace(top_z + 1e-4, top_z + max(4.0, 2.0 * bond_target_A), 800):
        point = base.copy()
        point[2] = candidate_z
        distances = [slab_pair_distance_cart(slab, point, slab[index].coords) for index in support]
        rms = float(math.sqrt(np.mean([(distance - bond_target_A) ** 2 for distance in distances])))
        if rms < best_rms:
            best_rms = rms
            best_z = float(candidate_z)
    return best_z, best_rms


def _apply_boundary_height_variants(
    slab: Any,
    lateral_sites: list[dict[str, Any]],
    provenance: list[str],
    adsorbate_element: str,
    height_mode: str,
    adsorption_height: float,
    reference_info: dict[str, Any] | None,
) -> list[dict[str, Any]]:
    mode = str(height_mode).strip().lower()
    if mode not in {"manual", "reference_bond", "radius_scan"}:
        raise ValueError("height_mode must be manual, reference_bond, or radius_scan.")
    sites: list[dict[str, Any]] = []
    for lateral in lateral_sites:
        support = [int(index) - 1 for index in lateral["support_indices_1based"]]
        if mode == "manual":
            variants = [("manual", None, compute_surface_adsorbate_z_from_height(slab, adsorption_height), 0.0)]
        else:
            if mode == "reference_bond" and reference_info and reference_info.get("valid"):
                target_bond = float(reference_info.get("bond_target_A", reference_info["bond_mean_A"]))
                bond_source = "reference_bond"
                scales = (1.0,)
            else:
                substrate_radius = float(np.mean([_covalent_radius_A(slab[index].specie.symbol) for index in support]))
                target_bond = _covalent_radius_A(adsorbate_element) + substrate_radius
                bond_source = "radius_scan" if mode == "radius_scan" else "reference_fallback_radius_scan"
                scales = (0.90, 1.00, 1.10)
            variants = []
            for scale in scales:
                bond = scale * target_bond
                z_value, rms = _height_for_support_bond(slab, lateral, bond)
                variants.append((f"{bond_source}_{scale:.2f}", bond, z_value, rms))
        for variant_name, target_bond, z_value, rms in variants:
            target = surface_adsorption_target_with_z(
                slab,
                {
                    **lateral,
                    "target_name": "",
                    "height_mode": mode,
                    "height_variant": variant_name,
                    "height_source": variant_name,
                    "reference_bond_info": reference_info if mode == "reference_bond" else None,
                    "target_bond_A": target_bond,
                    "bond_target_rms_error_A": rms,
                },
                z_value,
            )
            point = np.asarray(target["cart_coord"], dtype=float)
            bonds = [slab_pair_distance_cart(slab, point, slab[index].coords) for index in support]
            all_distances = sorted(slab_pair_distance_cart(slab, point, site.coords) for site in slab)
            if all_distances and all_distances[0] < 0.65 * min(bonds):
                continue
            target["initial_support_bond_lengths_A"] = bonds
            target["initial_minimum_substrate_distance_A"] = all_distances[0] if all_distances else None
            target["geometry_screening_score"] = float(len(support) - rms - np.std(bonds))
            target["target_name"] = (
                f"target_{len(sites)+1:04d}_{sanitize_token(target['region'])}_"
                f"{sanitize_token(target['site_label'])}_{sanitize_token(variant_name)}"
            )
            sites.append(target)
    return sites


def enumerate_boundary_aware_adsorption_sites(
    slab: Any,
    provenance: list[str],
    adsorption_height: float = 2.0,
    *,
    adsorbate_element: str = "H",
    site_scope: str = "cross_boundary",
    height_mode: str = "radius_scan",
    reference_bond_info: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Enumerate auditable local boundary sites and optional domain-interior sites."""

    if len(provenance) != len(slab):
        raise ValueError("provenance length must match the slab atom count.")
    scope = str(site_scope).strip().lower()
    if scope not in {"cross_boundary", "boundary_all", "regional"}:
        raise ValueError("site_scope must be cross_boundary, boundary_all, or regional.")
    local_lateral = _local_boundary_lateral_sites(slab, provenance)
    local_sites = _apply_boundary_height_variants(
        slab,
        local_lateral,
        provenance,
        adsorbate_element,
        height_mode,
        adsorption_height,
        reference_bond_info,
    )
    if scope == "cross_boundary":
        sites = [item for item in local_sites if item["region"] == "cross_boundary"]
    elif scope == "boundary_all":
        sites = [item for item in local_sites if item["region"] in {"cross_boundary", "boundary"}]
    else:
        global_sites = _enumerate_registry_adsorption_sites(slab, provenance, adsorption_height)
        sites = local_sites + [
            item for item in global_sites if item["region"] in {"shifted_interior", "unshifted_interior"}
        ]
    return sorted(
        sites,
        key=lambda item: (
            0 if item.get("region") == "cross_boundary" else 1,
            -float(item.get("geometry_screening_score", 0.0)),
            str(item.get("site_label", "")),
            str(item.get("target_name", "")),
        ),
    )


def choose_boundary_adsorption_combinations(
    slab: Any,
    sites: list[dict[str, Any]],
    unshifted_count: int = 0,
    shifted_count: int = 0,
    boundary_count: int = 1,
    min_adsorbate_distance_A: float = 1.2,
    max_output_structures: int = 50,
    site_scope: str = "cross_boundary",
) -> list[tuple[dict[str, Any], ...]]:
    counts = {
        "unshifted_interior": int(unshifted_count),
        "shifted_interior": int(shifted_count),
        "boundary": int(boundary_count),
    }
    if any(value < 0 for value in counts.values()):
        raise ValueError("Adsorption counts must be non-negative.")
    if not any(counts.values()):
        raise ValueError("At least one adsorption count must be positive.")
    scope = str(site_scope).strip().lower()
    pools = {
        "unshifted_interior": [item for item in sites if item["region"] == "unshifted_interior"][:24],
        "shifted_interior": [item for item in sites if item["region"] == "shifted_interior"][:24],
        "boundary": [
            item
            for item in sites
            if item["region"] == "cross_boundary"
            or (scope in {"boundary_all", "regional"} and item["region"] == "boundary")
        ][:24],
    }
    choices: list[list[tuple[dict[str, Any], ...]]] = []
    for region in ("unshifted_interior", "shifted_interior", "boundary"):
        count = counts[region]
        if count > len(pools[region]):
            raise ValueError(f"Requested {count} {region} site(s), but only {len(pools[region])} are available.")
        choices.append(list(itertools.combinations(pools[region], count)))
    selected: list[tuple[dict[str, Any], ...]] = []
    for groups in itertools.product(*choices):
        combo = tuple(item for group in groups for item in group)
        valid = True
        for left, right in itertools.combinations(combo, 2):
            if slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"]) < min_adsorbate_distance_A:
                valid = False
                break
        if not valid:
            continue
        selected.append(combo)
        if len(selected) >= max_output_structures:
            break
    return selected


def _normalize_domain_recipe(value: DomainAdsorptionRecipe | dict[str, Any] | None) -> DomainAdsorptionRecipe:
    if value is None:
        return DomainAdsorptionRecipe()
    recipe = value if isinstance(value, DomainAdsorptionRecipe) else DomainAdsorptionRecipe(**value)
    site_type = str(recipe.site_type).strip().lower().replace("ontop", "top")
    coverage = str(recipe.coverage).strip().lower()
    aliases = {
        "r3": "sqrt3xsqrt3_r30",
        "sqrt3": "sqrt3xsqrt3_r30",
        "sqrt3xsqrt3": "sqrt3xsqrt3_r30",
        "one_orbit": "one_c3_orbit",
    }
    coverage = aliases.get(coverage, coverage)
    if site_type not in {"top", "bridge", "fcc_hollow", "hcp_hollow"}:
        raise ValueError("Domain site_type must be top, bridge, fcc_hollow, or hcp_hollow.")
    if coverage not in {"off", "single", "one_c3_orbit", "c3_orbit_subset", "2x2", "sqrt3xsqrt3_r30"}:
        raise ValueError(
            "Domain coverage must be off, single, one_c3_orbit, c3_orbit_subset, "
            "2x2, or sqrt3xsqrt3_R30."
        )
    target_count = None if recipe.target_count is None else int(recipe.target_count)
    if target_count is not None and target_count < 0:
        raise ValueError("Domain target_count must be non-negative.")
    if coverage == "off":
        if target_count not in {None, 0}:
            raise ValueError("Domain coverage=off requires target_count=0.")
        target_count = 0
    elif coverage == "single":
        target_count = 1 if target_count is None else target_count
        if target_count != 1:
            raise ValueError("Domain coverage=single requires exactly 1 adsorbate.")
    elif coverage == "one_c3_orbit":
        target_count = 3 if target_count is None else target_count
        if target_count != 3:
            raise ValueError("Domain coverage=one_c3_orbit requires exactly 3 adsorbates.")
    elif target_count == 0:
        raise ValueError("An enabled domain adsorption pattern requires a positive target_count.")
    return DomainAdsorptionRecipe(site_type=site_type, coverage=coverage, target_count=target_count)


def _strict_c3_context(slab: Any, provenance: list[str], metadata: dict[str, Any]) -> dict[str, Any]:
    """Load the audited C3 operation, reconstructing old flat metadata when needed."""

    from .surface_slip import _c3_mapping, _c3_rotation

    audit = metadata.get("registry_domain_analysis")
    center: np.ndarray | None = None
    if isinstance(audit, dict) and audit.get("strict_c3"):
        center_record = audit.get("c3_center") or {}
        if isinstance(center_record, dict) and center_record.get("center_cart_A") is not None:
            center = np.asarray(center_record["center_cart_A"], dtype=float)
    d_nn = float((audit or {}).get("d_nn_A") or _boundary_dnn(slab, _boundary_top_indices(provenance)))
    tolerance = max(1.0e-5, 0.03 * d_nn)
    keys = [f"{site.species_string}:{provenance[index]}" for index, site in enumerate(slab)]
    coords = [site.coords for site in slab]
    reconstructed = False
    if center is None:
        top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
        guesses: list[np.ndarray] = [
            np.asarray(site.coords, dtype=float)
            for index, site in enumerate(slab)
            if provenance[index] != "deeper_layer"
        ]
        try:
            for item in _enumerate_registry_adsorption_sites(slab, provenance, 0.05):
                if item.get("raw_site_type") == "hollow":
                    point = np.asarray(item["cart_coord"], dtype=float)
                    point[2] = top_z
                    guesses.append(point)
        except Exception:
            pass
        seen: set[tuple[float, float]] = set()
        valid: list[tuple[float, np.ndarray]] = []
        shifted = [
            np.asarray(slab[index].coords, dtype=float)
            for index, label in enumerate(provenance)
            if label in {"shifted_interior", "boundary_shifted_side"}
        ]
        for guess in guesses:
            frac = np.asarray(slab.lattice.get_fractional_coords(guess), dtype=float)
            key = (round(float(frac[0] % 1.0), 6), round(float(frac[1] % 1.0), 6))
            if key in seen:
                continue
            seen.add(key)
            try:
                _, residual = _c3_mapping(slab, coords, guess, tolerance_A=tolerance, keys=keys)
            except ValueError:
                continue
            radius = max(
                [
                    float(
                        np.linalg.norm(
                            periodic_xy_vector_cart(
                                slab,
                                slab.lattice.get_fractional_coords(guess),
                                slab.lattice.get_fractional_coords(point),
                            )
                        )
                    )
                    for point in shifted
                ]
                or [math.inf]
            )
            valid.append((radius + residual, guess))
        if not valid:
            raise ValueError(
                "Strict-C3 adsorption could not reconstruct a unique C3 center from this pre-v0.1.14 "
                "candidate. Regenerate the registry-slip candidate with SiMatKit v0.1.14."
            )
        center = min(valid, key=lambda item: item[0])[1]
        reconstructed = True
    mapping, residual = _c3_mapping(slab, coords, center, tolerance_A=tolerance, keys=keys)
    rotation = _c3_rotation(slab)
    u_raw = (audit or {}).get("basis_u_cart_A")
    v_raw = (audit or {}).get("basis_v_cart_A")
    if u_raw is None or v_raw is None:
        domain_indices = [
            index for index, label in enumerate(provenance)
            if label in {"shifted_interior", "unshifted_interior"}
        ]
        vectors: list[np.ndarray] = []
        for left, right in itertools.combinations(domain_indices, 2):
            vector = periodic_xy_vector_cart(slab, slab[left].frac_coords, slab[right].frac_coords)
            length = float(np.linalg.norm(vector))
            if 0.85 * d_nn <= length <= 1.15 * d_nn:
                vectors.extend([vector, -vector])
        if not vectors:
            raise ValueError("Could not reconstruct the triangular surface basis for strict-C3 adsorption.")
        a_vec = np.asarray(slab.lattice.matrix[0], dtype=float)
        u = max(vectors, key=lambda vector: float(np.dot(vector / np.linalg.norm(vector), a_vec / np.linalg.norm(a_vec))))
        normal = np.cross(slab.lattice.matrix[0], slab.lattice.matrix[1])
        normal /= np.linalg.norm(normal)
        choices = [
            vector for vector in vectors
            if 45.0 <= math.degrees(math.acos(np.clip(np.dot(u, vector) / (np.linalg.norm(u) * np.linalg.norm(vector)), -1, 1))) <= 75.0
        ]
        v = min(choices, key=lambda vector: abs(math.degrees(math.acos(np.clip(np.dot(u, vector) / (np.linalg.norm(u) * np.linalg.norm(vector)), -1, 1))) - 60.0))
    else:
        u, v = np.asarray(u_raw, dtype=float), np.asarray(v_raw, dtype=float)
    return {
        "center_cart_A": np.asarray(center, dtype=float),
        "rotation": np.asarray(rotation, dtype=float),
        "mapping": mapping,
        "mapping_residual_A": float(residual),
        "mapping_tolerance_A": tolerance,
        "d_nn_A": d_nn,
        "basis_u_cart_A": np.asarray(u, dtype=float),
        "basis_v_cart_A": np.asarray(v, dtype=float),
        "reconstructed_from_legacy_metadata": reconstructed,
    }


def _strict_height_variants(
    slab: Any,
    lateral_sites: list[dict[str, Any]],
    adsorbate_element: str,
    bond_length_mode: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    manual_height_A: float,
    *,
    allow_planar: bool = False,
    boundary_height_mode: str = "outward",
    height_sampling_policy: str = "recommended",
) -> list[dict[str, Any]]:
    mode = str(bond_length_mode).strip().lower()
    if mode not in {"radius_scan", "reference_bond", "manual_bond", "manual_height"}:
        raise ValueError("bond_length_mode must be radius_scan, reference_bond, manual_bond, or manual_height.")
    height_mode = str(boundary_height_mode).strip().lower()
    if height_mode not in {"planar", "outward", "both"}:
        raise ValueError("boundary_height_mode must be planar, outward, or both.")
    sampling_policy = str(height_sampling_policy).strip().lower()
    if sampling_policy not in {"recommended", "scan"}:
        raise ValueError("height_sampling_policy must be recommended or scan.")
    if sampling_policy == "scan" and mode != "radius_scan":
        raise ValueError("height_sampling_policy=scan is available only with bond_length_mode=radius_scan.")
    output: list[dict[str, Any]] = []
    top_z = float(top_surface_z_info(slab)["top_layer_max_z"])
    ads_radius = _covalent_radius_A(adsorbate_element)
    for lateral in lateral_sites:
        support = [int(index) - 1 for index in lateral["support_indices_1based"]]
        support_radius = float(np.mean([_covalent_radius_A(slab[index].specie.symbol) for index in support]))
        support_plane = np.asarray(lateral["cart_coord"], dtype=float).copy()
        support_plane[2] = float(np.mean([slab[index].coords[2] for index in support]))
        lateral_support = max(
            slab_pair_distance_cart(slab, support_plane, slab[index].coords)
            for index in support
        )
        radius_target = max(ads_radius + support_radius, 1.02 * lateral_support)
        variants: list[tuple[str, float | None, float]] = []
        if allow_planar and height_mode in {"planar", "both"}:
            variants.append(("planar_connector", None, float(np.mean([slab[index].coords[2] for index in support]))))
        if (not allow_planar) or height_mode in {"outward", "both"}:
            if mode == "manual_height":
                variants.append(("manual_height", None, top_z + float(manual_height_A)))
            else:
                if mode == "reference_bond":
                    if not reference_info or not reference_info.get("valid"):
                        raise ValueError("reference_bond requires at least one usable reference POSCAR.")
                    targets = [("reference_bond", float(reference_info.get("bond_target_A", reference_info["bond_mean_A"])))]
                elif mode == "manual_bond":
                    if manual_bond_A is None or float(manual_bond_A) <= 0:
                        raise ValueError("manual_bond requires a positive manual_bond_A.")
                    targets = [("manual_bond", float(manual_bond_A))]
                else:
                    scales = (0.95, 1.00, 1.05) if sampling_policy == "scan" else (1.00,)
                    targets = [(f"radius_scan_{scale:.2f}", scale * radius_target) for scale in scales]
                for label, target_bond in targets:
                    z_value, _ = _height_for_support_bond(slab, lateral, target_bond)
                    variants.append((label, target_bond, z_value))
        for label, target_bond, z_value in variants:
            target = surface_adsorption_target_with_z(
                slab,
                {**lateral, "height_source": label, "height_variant": label, "target_bond_A": target_bond},
                z_value,
            )
            point = np.asarray(target["cart_coord"], dtype=float)
            support_bonds = [slab_pair_distance_cart(slab, point, slab[index].coords) for index in support]
            all_distances = [slab_pair_distance_cart(slab, point, site.coords) for site in slab]
            hard_min_by_site = [
                0.80 * (ads_radius + _covalent_radius_A(site.specie.symbol))
                for site in slab
            ]
            if any(
                distance < hard_min - 1.0e-8
                for distance, hard_min in zip(all_distances, hard_min_by_site)
            ):
                continue
            if target_bond is not None:
                if any(not 0.85 * target_bond <= value <= 1.20 * target_bond for value in support_bonds):
                    continue
                rms = float(math.sqrt(np.mean([(value - target_bond) ** 2 for value in support_bonds])))
                if rms > 0.15 * target_bond:
                    continue
            else:
                rms = 0.0
            target.update(
                {
                    "initial_support_bond_lengths_A": support_bonds,
                    "initial_minimum_substrate_distance_A": min(all_distances),
                    "bond_target_rms_error_A": rms,
                    "geometry_screening_score": float(len(support) - rms - np.std(support_bonds)),
                }
            )
            output.append(target)
    return output


def _c3_site_orbits(slab: Any, sites: list[dict[str, Any]], context: dict[str, Any]) -> list[list[dict[str, Any]]]:
    center = np.asarray(context["center_cart_A"], dtype=float)
    rotation = np.asarray(context["rotation"], dtype=float)
    tolerance = float(context["mapping_tolerance_A"])
    unused = set(range(len(sites)))
    orbits: list[list[dict[str, Any]]] = []
    while unused:
        seed = min(unused)
        members = [seed]
        point = np.asarray(sites[seed]["cart_coord"], dtype=float)
        for _ in range(2):
            point = center + rotation @ (point - center)
            signature = (
                sites[seed].get("region"), sites[seed].get("raw_site_type"),
                sites[seed].get("site_label"), sites[seed].get("height_variant"),
            )
            ranked = [
                (slab_pair_distance_cart(slab, point, sites[index]["cart_coord"]), index)
                for index in unused | set(members)
                if (
                    sites[index].get("region"), sites[index].get("raw_site_type"),
                    sites[index].get("site_label"), sites[index].get("height_variant"),
                ) == signature
            ]
            if not ranked or min(ranked)[0] > tolerance:
                members = []
                break
            members.append(min(ranked)[1])
        unique = sorted(set(members))
        if len(unique) not in {1, 3}:
            unused.remove(seed)
            continue
        orbit = [dict(sites[index]) for index in unique]
        mean_z = float(np.mean([item["cart_coord"][2] for item in orbit]))
        for item in orbit:
            item["cart_coord"] = [float(item["cart_coord"][0]), float(item["cart_coord"][1]), mean_z]
            item["c3_orbit_size"] = len(orbit)
        orbits.append(orbit)
        unused -= set(unique)
    return orbits


def _feasible_c3_orbit_counts(orbits: list[list[dict[str, Any]]]) -> list[int]:
    feasible = {0}
    for orbit in orbits:
        size = len(orbit)
        feasible |= {value + size for value in tuple(feasible)}
    return sorted(feasible)


def _exact_c3_orbit_subsets(
    orbits: list[list[dict[str, Any]]],
    target_count: int,
    *,
    max_subsets: int | None = None,
) -> list[list[list[dict[str, Any]]]]:
    """Enumerate complete-orbit subsets with an exact atom count."""

    target = int(target_count)
    if target < 0:
        return []
    subsets: list[list[list[dict[str, Any]]]] = []

    def visit(index: int, remaining: int, chosen: list[list[dict[str, Any]]]) -> None:
        if max_subsets is not None and len(subsets) >= int(max_subsets):
            return
        if remaining == 0:
            subsets.append(list(chosen))
            return
        if index >= len(orbits) or remaining < 0:
            return
        remaining_capacity = sum(len(orbit) for orbit in orbits[index:])
        if remaining > remaining_capacity:
            return
        visit(index + 1, remaining, chosen)
        orbit = orbits[index]
        chosen.append(orbit)
        visit(index + 1, remaining - len(orbit), chosen)
        chosen.pop()

    visit(0, target, [])
    return subsets


def _adsorption_target_fingerprint(
    slab: Any,
    targets: list[dict[str, Any]] | tuple[dict[str, Any], ...],
    *,
    include_height: bool,
) -> tuple[Any, ...]:
    """Order-independent periodic fingerprint for exact candidate de-duplication."""

    records: list[tuple[Any, ...]] = []
    for target in targets:
        frac = np.asarray(slab.lattice.get_fractional_coords(target["cart_coord"]), dtype=float)
        records.append(
            (
                str(target.get("region", "")),
                str(target.get("site_label", target.get("raw_site_type", ""))),
                round(float(frac[0] % 1.0), 8),
                round(float(frac[1] % 1.0), 8),
                round(float(target["cart_coord"][2]), 8) if include_height else None,
            )
        )
    return tuple(sorted(records))


def _adsorption_geometry_score(slab: Any, targets: list[dict[str, Any]] | tuple[dict[str, Any], ...]) -> dict[str, Any]:
    distances = [
        slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"])
        for left, right in itertools.combinations(targets, 2)
    ]
    stable_coordinates = [
        [round(float(value), 8) for value in target["cart_coord"]]
        for target in sorted(
            targets,
            key=lambda item: (
                str(item.get("region", "")),
                str(item.get("site_label", "")),
                tuple(round(float(value), 8) for value in item["cart_coord"]),
            ),
        )
    ]
    return {
        "minimum_pair_distance_A": min(distances) if distances else None,
        "mean_pair_distance_A": float(np.mean(distances)) if distances else None,
        "stable_coordinates_A": stable_coordinates,
    }


def _geometry_sort_key(score: dict[str, Any], phase: Any = None) -> tuple[Any, ...]:
    minimum = score.get("minimum_pair_distance_A")
    mean = score.get("mean_pair_distance_A")
    return (
        -float(minimum) if minimum is not None else 0.0,
        -float(mean) if mean is not None else 0.0,
        str(phase),
        score.get("stable_coordinates_A", []),
    )


def _strict_domain_site_membership(
    item: dict[str, Any],
    provenance: list[str],
    region: str,
) -> tuple[bool, str]:
    """Accept ideal-domain sites supported by the protected interior/perimeter.

    The registry-slip perimeter and unshifted edge are protected ideal lattice
    atoms, not mutable seam atoms.  A site on the inward side may therefore use
    them as support.  Top sites on the frame and bridges running along the frame
    remain boundary sites; active/mixed seam support is always rejected.
    """

    support = [int(value) - 1 for value in item.get("support_indices_1based", [])]
    if not support:
        return False, "missing_support"
    if region == "shifted_interior":
        core_label = "shifted_interior"
        frame_label = "boundary_shifted_side"
    elif region == "unshifted_interior":
        core_label = "unshifted_interior"
        frame_label = "boundary_unshifted_side"
    else:
        return False, "not_an_ideal_domain"
    labels = [str(provenance[index]) for index in support]
    allowed = {core_label, frame_label}
    if any(label not in allowed for label in labels):
        return False, "mixed_or_active_seam_support"
    raw_type = str(item.get("raw_site_type", ""))
    if raw_type == "ontop" and labels != [core_label]:
        return False, "frame_top_is_boundary"
    if raw_type in {"bridge", "hollow"} and core_label not in labels:
        return False, "frame_only_site_is_boundary"
    return True, "ideal_domain_inward_site"


def _enumerate_ideal_domain_adsorption_sites(
    slab: Any,
    provenance: list[str],
    context: dict[str, Any],
    region: str,
) -> list[dict[str, Any]]:
    """Build ideal top/bridge/hollow sites from the audited triangular lattice."""

    if region == "shifted_interior":
        labels = {"shifted_interior", "boundary_shifted_side"}
    elif region == "unshifted_interior":
        labels = {"unshifted_interior", "boundary_unshifted_side"}
    else:
        return []
    support_indices = [index for index, label in enumerate(provenance) if label in labels]
    if not support_indices:
        return []
    u = np.asarray(context["basis_u_cart_A"], dtype=float)
    v = np.asarray(context["basis_v_cart_A"], dtype=float)
    d_nn = float(context["d_nn_A"])
    top_z = float(np.mean([slab[index].coords[2] for index in support_indices]))
    offsets = {
        "ontop": (np.zeros(3),),
        "bridge": (0.5 * u, 0.5 * v, 0.5 * (v - u)),
        "hollow": ((u + v) / 3.0, 2.0 * (u + v) / 3.0),
    }
    support_counts = {"ontop": 1, "bridge": 2, "hollow": 3}
    expected_radius = {"ontop": 0.0, "bridge": 0.5 * d_nn, "hollow": d_nn / math.sqrt(3.0)}
    output: list[dict[str, Any]] = []
    seen: set[tuple[str, float, float]] = set()
    for origin_index in support_indices:
        origin = np.asarray(slab[origin_index].coords, dtype=float)
        for raw_type, type_offsets in offsets.items():
            for offset in type_offsets:
                point = origin + np.asarray(offset, dtype=float)
                frac = np.asarray(slab.lattice.get_fractional_coords(point), dtype=float)
                frac[0] %= 1.0
                frac[1] %= 1.0
                point = np.asarray(slab.lattice.get_cartesian_coords(frac), dtype=float)
                point[2] = top_z
                key = (raw_type, round(float(frac[0]), 8), round(float(frac[1]), 8))
                if key in seen:
                    continue
                nearest = sorted(
                    (
                        periodic_xy_distance_cart(slab, frac, slab[index].frac_coords),
                        index,
                    )
                    for index in support_indices
                )[: support_counts[raw_type]]
                if len(nearest) != support_counts[raw_type]:
                    continue
                expected = expected_radius[raw_type]
                tolerance = 0.12 * d_nn
                if any(abs(float(distance) - expected) > tolerance for distance, _ in nearest):
                    continue
                support = [int(index) for _, index in nearest]
                seen.add(key)
                output.append(
                    {
                        "target_name": "",
                        "operation": "boundary_aware_adsorption",
                        "site_label": raw_type,
                        "raw_site_type": raw_type,
                        "region": region,
                        "connects_both_domains": False,
                        "support_indices_1based": [index + 1 for index in support],
                        "support_provenance": [provenance[index] for index in support],
                        "cart_coord": point.tolist(),
                        "frac_coord": frac.tolist(),
                        "site_construction": "audited_ideal_triangular_domain_lattice",
                    }
                )
    return output


def _domain_site_patterns(
    slab: Any,
    provenance: list[str],
    region: str,
    recipe: DomainAdsorptionRecipe,
    context: dict[str, Any],
    adsorbate_element: str,
    bond_length_mode: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    manual_height_A: float,
    *,
    height_sampling_policy: str = "recommended",
    max_patterns: int | None = 100,
    template_subset_policy: str = "all",
    raw_sites: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    if recipe.coverage == "off":
        return [{
            "targets": [], "region": region, "site_type": recipe.site_type, "coverage": "off",
            "phase": "off", "target_count": 0, "feasible_adsorbate_counts": [0],
            "geometry_score": _adsorption_geometry_score(slab, []),
        }]
    raw = (
        [dict(item) for item in raw_sites]
        if raw_sites is not None
        else _enumerate_ideal_domain_adsorption_sites(slab, provenance, context, region)
    )
    layers = _registry_hollow_layers(slab, provenance)
    for item in raw:
        if item.get("raw_site_type") == "hollow":
            item["site_label"] = classify_hollow_site(slab, item["cart_coord"], layers)
    label_map = {"top": "ontop", "bridge": "bridge"}
    candidates = []
    active_seam_labels = {"boundary", "added_boundary", "added_cross_boundary"}
    boundary_indices = [index for index, label in enumerate(provenance) if label in active_seam_labels]
    d_nn = float(context["d_nn_A"])
    for item in raw:
        if recipe.site_type in label_map:
            if item.get("raw_site_type") != label_map[recipe.site_type]:
                continue
        elif str(item.get("site_label")) != recipe.site_type:
            continue
        accepted, membership = _strict_domain_site_membership(item, provenance, region)
        if not accepted:
            continue
        support = [int(value) - 1 for value in item["support_indices_1based"]]
        raw_type = str(item.get("raw_site_type", ""))
        support_edges = [
            slab_pair_distance_cart(slab, slab[left].coords, slab[right].coords)
            for left, right in itertools.combinations(support, 2)
        ]
        if raw_type in {"bridge", "hollow"} and (
            not support_edges
            or min(support_edges) < 0.85 * d_nn
            or max(support_edges) > 1.15 * d_nn
        ):
            continue
        if boundary_indices:
            distance = min(
                periodic_xy_distance_cart(slab, item["frac_coord"], slab[index].frac_coords)
                for index in boundary_indices
            )
            if distance < 0.35 * d_nn:
                continue
        candidate = dict(item)
        candidate["region"] = region
        candidate["strict_domain_membership"] = membership
        candidate["support_provenance"] = [
            provenance[int(value) - 1] for value in item["support_indices_1based"]
        ]
        candidates.append(candidate)
    candidates = _strict_height_variants(
        slab, candidates, adsorbate_element, bond_length_mode, reference_info,
        manual_bond_A, manual_height_A,
        height_sampling_policy=height_sampling_policy,
    )
    orbits = _c3_site_orbits(slab, candidates, context)
    if not orbits:
        raise InfeasibleDomainAdsorptionError(
            f"No strict-C3 {recipe.site_type} adsorption orbit is available in {region}.",
            region=region, recipe=recipe,
        )
    if recipe.coverage == "single":
        selected = [orbit for orbit in orbits if len(orbit) == 1]
        if not selected:
            raise InfeasibleDomainAdsorptionError(
                f"{region} has no C3-fixed {recipe.site_type} site for single adsorption.",
                region=region, recipe=recipe,
            )
        patterns = []
        for index, orbit in enumerate(selected):
            targets = [dict(item) for item in orbit]
            for target in targets:
                target.update({"domain_coverage": "single", "coverage_phase": index})
            patterns.append(
                {"targets": targets, "region": region, "site_type": recipe.site_type,
                 "coverage": "single", "phase": index, "nominal_coverage_ML": None,
                 "actual_local_coverage": 1.0 / max(1, sum(label == region for label in provenance)),
                 "c3_orbit_count": 1, "target_count": 1, "feasible_adsorbate_counts": [1],
                 "geometry_score": _adsorption_geometry_score(slab, targets)}
            )
        return sorted(patterns, key=lambda pattern: _geometry_sort_key(pattern["geometry_score"], pattern["phase"]))
    if recipe.coverage == "one_c3_orbit":
        patterns = []
        domain_support_count = sum(label == region for label in provenance)
        for index, orbit in enumerate(orbits):
            if len(orbit) != 3:
                continue
            targets = [dict(item) for item in orbit]
            for target in targets:
                target.update({"domain_coverage": recipe.coverage, "coverage_phase": index})
            patterns.append(
                {"targets": targets, "region": region, "site_type": recipe.site_type,
                 "coverage": recipe.coverage, "phase": index, "nominal_coverage_ML": None,
                 "actual_local_coverage": 3.0 / max(1, domain_support_count),
                 "c3_orbit_count": 1, "target_count": 3, "feasible_adsorbate_counts": [3],
                 "geometry_score": _adsorption_geometry_score(slab, targets)}
            )
        if not patterns:
            raise InfeasibleDomainAdsorptionError(
                f"{region} has no complete three-site C3 {recipe.site_type} orbit.",
                region=region, recipe=recipe,
            )
        return sorted(patterns, key=lambda pattern: _geometry_sort_key(pattern["geometry_score"], pattern["phase"]))
    if recipe.coverage == "c3_orbit_subset":
        patterns: list[dict[str, Any]] = []
        feasible_counts: set[int] = set()
        domain_support_count = sum(label == region for label in provenance)
        height_families = sorted({str(orbit[0].get("height_variant", "default")) for orbit in orbits})
        search_limit = None if max_patterns is None else max(1000, int(max_patterns) * 100)
        for height_family in height_families:
            family_orbits = [
                orbit for orbit in orbits
                if str(orbit[0].get("height_variant", "default")) == height_family
            ]
            family_feasible = [value for value in _feasible_c3_orbit_counts(family_orbits) if value > 0]
            feasible_counts.update(family_feasible)
            selected_sets = _exact_c3_orbit_subsets(
                family_orbits,
                int(recipe.target_count or 0),
                max_subsets=search_limit,
            )
            for selected_orbits in selected_sets:
                targets = [dict(target) for orbit in selected_orbits for target in orbit]
                if not targets:
                    continue
                orbit_sizes = sorted(len(orbit) for orbit in selected_orbits)
                for target in targets:
                    target.update(
                        {
                            "domain_coverage": recipe.coverage,
                            "coverage_phase": [height_family, "exact_c3"],
                            "nominal_coverage_ML": None,
                        }
                    )
                patterns.append(
                    {
                        "targets": targets,
                        "region": region,
                        "site_type": recipe.site_type,
                        "coverage": recipe.coverage,
                        "phase": (height_family, "exact_c3"),
                        "target_count": recipe.target_count,
                        "feasible_adsorbate_counts": family_feasible,
                        "nominal_coverage_ML": None,
                        "actual_local_coverage": len(targets) / max(1, domain_support_count),
                        "edge_clipped_site_count": 0,
                        "c3_orbit_count": len(selected_orbits),
                        "c3_orbit_sizes": orbit_sizes,
                        "contains_c3_fixed_site": 1 in orbit_sizes,
                        "geometry_score": _adsorption_geometry_score(slab, targets),
                    }
                )
        if not patterns:
            requested = int(recipe.target_count or 0)
            raise InfeasibleDomainAdsorptionError(
                f"No exact C3-orbit {recipe.site_type} pattern in {region} can provide exactly "
                f"{requested} adsorbate(s). Feasible counts: {sorted(feasible_counts)}.",
                region=region, recipe=recipe, feasible_counts=sorted(feasible_counts),
            )
        patterns.sort(key=lambda pattern: _geometry_sort_key(pattern["geometry_score"], pattern["phase"]))
        unique: list[dict[str, Any]] = []
        seen: set[tuple[Any, ...]] = set()
        for pattern in patterns:
            fingerprint = _adsorption_target_fingerprint(slab, pattern["targets"], include_height=True)
            if fingerprint in seen:
                continue
            seen.add(fingerprint)
            unique.append(pattern)
            if max_patterns is not None and len(unique) >= int(max_patterns):
                break
        lateral_fingerprints = {
            _adsorption_target_fingerprint(slab, pattern["targets"], include_height=False)
            for pattern in unique
        }
        for pattern in unique:
            pattern["unique_lateral_configuration_count"] = len(lateral_fingerprints)
        return unique
    u = np.asarray(context["basis_u_cart_A"], dtype=float)
    v = np.asarray(context["basis_v_cart_A"], dtype=float)
    policy = str(template_subset_policy).strip().lower()
    if policy not in {"all", "best_per_phase"}:
        raise ValueError("template_subset_policy must be all or best_per_phase.")
    basis = np.column_stack((u, v))
    phases: dict[Any, list[list[dict[str, Any]]]] = {}
    phase_audits: dict[Any, dict[str, Any]] = {}
    height_families = sorted({str(orbit[0].get("height_variant", "default")) for orbit in orbits})
    for height_family in height_families:
        family_orbits = [
            orbit for orbit in orbits
            if str(orbit[0].get("height_variant", "default")) == height_family
        ]
        offset_orbits: dict[
            tuple[float, float],
            list[tuple[list[dict[str, Any]], list[np.ndarray]]],
        ] = {}
        for orbit in family_orbits:
            coefficients = [
                np.asarray(target["template_uv"], dtype=float) if "template_uv" in target else np.linalg.lstsq(
                    basis,
                    periodic_xy_vector_cart(
                        slab,
                        slab.lattice.get_fractional_coords(context["center_cart_A"]),
                        slab.lattice.get_fractional_coords(target["cart_coord"]),
                    ),
                    rcond=None,
                )[0]
                for target in orbit
            ]
            fractional_offset = np.mod(coefficients[0], 1.0)
            fractional_offset[
                (fractional_offset < 1.0e-6) | (fractional_offset > 1.0 - 1.0e-6)
            ] = 0.0
            values: list[np.ndarray] = []
            audited_orbit: list[dict[str, Any]] = []
            orbit_valid = True
            for target, coeff in zip(orbit, coefficients):
                vector = basis @ coeff if "template_uv" in target else periodic_xy_vector_cart(
                    slab,
                    slab.lattice.get_fractional_coords(context["center_cart_A"]),
                    slab.lattice.get_fractional_coords(target["cart_coord"]),
                )
                integer = np.rint(coeff - fractional_offset).astype(int)
                residual = float(np.linalg.norm(vector - basis @ (fractional_offset + integer)))
                if residual > float(context["mapping_tolerance_A"]):
                    orbit_valid = False
                audited = dict(target)
                audited["template_integer_coordinate"] = [int(integer[0]), int(integer[1])]
                audited["template_lattice_residual_A"] = residual
                audited_orbit.append(audited)
                values.append(integer)
            if orbit_valid:
                offset_key = (
                    round(float(fractional_offset[0]), 6),
                    round(float(fractional_offset[1]), 6),
                )
                offset_orbits.setdefault(offset_key, []).append((audited_orbit, values))
        phase_values = (
            [(first, second) for first in range(2) for second in range(2)]
            if recipe.coverage == "2x2" else list(range(3))
        )
        for offset_key, orbit_integer_coords in sorted(offset_orbits.items()):
            for phase_value in phase_values:
                chosen: list[list[dict[str, Any]]] = []
                for orbit, values in orbit_integer_coords:
                    if recipe.coverage == "2x2":
                        member_matches = [
                            (int(value[0]) % 2, int(value[1]) % 2) == phase_value
                            for value in values
                        ]
                    else:
                        member_matches = [int(value[0] - value[1]) % 3 == phase_value for value in values]
                    if all(member_matches):
                        chosen.append(orbit)
                if chosen:
                    phase_tail = tuple(phase_value) if isinstance(phase_value, tuple) else (phase_value,)
                    phase = (height_family, "offset", *offset_key, "phase", *phase_tail)
                    phases[phase] = chosen
                    residuals = [
                        float(target.get("template_lattice_residual_A", 0.0))
                        for orbit in chosen for target in orbit
                    ]
                    phase_audits[phase] = {
                        "adsorption_lattice_offset_uv": list(offset_key),
                        "available_site_count": sum(len(orbit) for orbit in chosen),
                        "available_orbit_sizes": sorted(len(orbit) for orbit in chosen),
                        "maximum_template_residual_A": max(residuals, default=0.0),
                    }
    patterns = []
    feasible_counts: set[int] = set()
    domain_support_count = sum(label == region for label in provenance)
    nominal = 0.25 if recipe.coverage == "2x2" else 1.0 / 3.0
    for phase, chosen in sorted(phases.items(), key=lambda item: str(item[0])):
        phase_feasible = _feasible_c3_orbit_counts(chosen)
        feasible_counts.update(value for value in phase_feasible if value > 0)
        selected_orbit_sets = (
            [chosen]
            if recipe.target_count is None
            else _exact_c3_orbit_subsets(chosen, int(recipe.target_count))
        )
        for selected_orbits in selected_orbit_sets:
            targets = [dict(target) for orbit in selected_orbits for target in orbit]
            if not targets:
                continue
            for target in targets:
                target.update(
                    {
                        "domain_coverage": recipe.coverage,
                        "coverage_phase": list(phase) if isinstance(phase, tuple) else phase,
                        "nominal_coverage_ML": nominal,
                        "actual_local_coverage": len(targets) / max(1, domain_support_count),
                        "template_phase": list(phase) if isinstance(phase, tuple) else phase,
                    }
                )
            score = _adsorption_geometry_score(slab, targets)
            orbit_sizes = sorted(len(orbit) for orbit in selected_orbits)
            template_vectors = (
                [2.0 * u, 2.0 * v]
                if recipe.coverage == "2x2"
                else [u + v, -u + 2.0 * v]
            )
            ideal_spacing = min(float(np.linalg.norm(vector)) for vector in template_vectors)
            if len(targets) > 1:
                actual_minimum = score.get("minimum_pair_distance_A")
                if actual_minimum is None or float(actual_minimum) < ideal_spacing - float(context["mapping_tolerance_A"]):
                    continue
            phase_audit = phase_audits[phase]
            patterns.append(
                {
                    "targets": targets,
                    "region": region,
                    "site_type": recipe.site_type,
                    "coverage": recipe.coverage,
                    "phase": phase,
                    "target_count": recipe.target_count,
                    "feasible_adsorbate_counts": [value for value in phase_feasible if value > 0],
                    "nominal_coverage_ML": nominal,
                    "actual_local_coverage": len(targets) / max(1, domain_support_count),
                    "nominal_unclipped_site_estimate": float(nominal * domain_support_count),
                    "edge_clipped_site_count": max(0, int(round(nominal * domain_support_count)) - len(targets)),
                    "c3_orbit_count": len(selected_orbits),
                    "c3_orbit_sizes": orbit_sizes,
                    "contains_c3_fixed_site": 1 in orbit_sizes,
                    "template_subset_policy": policy,
                    "template_lattice_vectors_A": [vector.tolist() for vector in template_vectors],
                    "template_ideal_nearest_spacing_A": ideal_spacing,
                    "template_available_site_count": int(phase_audit["available_site_count"]),
                    "template_occupied_site_count": len(targets),
                    "template_vacant_site_count": int(phase_audit["available_site_count"]) - len(targets),
                    "template_maximum_residual_A": float(phase_audit["maximum_template_residual_A"]),
                    "geometry_score": score,
                }
            )
    if not patterns:
        requested = recipe.target_count
        raise InfeasibleDomainAdsorptionError(
            f"No {recipe.coverage} {recipe.site_type} pattern in {region} can provide exactly "
            f"{requested} adsorbate(s) using complete C3 orbits. Feasible counts: {sorted(feasible_counts)}.",
            region=region, recipe=recipe, feasible_counts=sorted(feasible_counts),
        )
    patterns = sorted(patterns, key=lambda pattern: _geometry_sort_key(pattern["geometry_score"], pattern["phase"]))
    unique: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    seen_phases: set[str] = set()
    for pattern in patterns:
        fingerprint = _adsorption_target_fingerprint(slab, pattern["targets"], include_height=True)
        if fingerprint in seen:
            continue
        phase_key = json.dumps(pattern.get("phase"), sort_keys=True)
        if policy == "best_per_phase" and phase_key in seen_phases:
            continue
        seen.add(fingerprint)
        seen_phases.add(phase_key)
        unique.append(pattern)
    lateral_count = len({
        _adsorption_target_fingerprint(slab, pattern["targets"], include_height=False)
        for pattern in unique
    })
    for pattern in unique:
        pattern["unique_lateral_configuration_count"] = lateral_count
    return unique


def _domain_recipe_suggestions(
    slab: Any,
    provenance: list[str],
    region: str,
    recipe: DomainAdsorptionRecipe,
    context: dict[str, Any],
    adsorbate_element: str,
    bond_length_mode: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    manual_height_A: float,
    *,
    height_sampling_policy: str,
    raw_sites: list[dict[str, Any]] | None,
    max_suggestions: int = 8,
) -> list[dict[str, Any]]:
    """Find exact-count alternatives without silently changing the requested region."""

    target_count = int(recipe.target_count or 0)
    if target_count <= 0:
        return []
    other_sites = [site for site in ("top", "bridge", "fcc_hollow", "hcp_hollow") if site != recipe.site_type]
    other_templates = [
        coverage for coverage in ("2x2", "sqrt3xsqrt3_r30")
        if coverage != recipe.coverage
    ]
    ranked_recipes: list[tuple[int, DomainAdsorptionRecipe, str]] = []
    if recipe.coverage not in {"c3_orbit_subset", "2x2", "sqrt3xsqrt3_r30"}:
        ranked_recipes.append(
            (4, DomainAdsorptionRecipe(recipe.site_type, "c3_orbit_subset", target_count), "same site; C3 only, NOT a 2x2/sqrt(3) template")
        )
    ranked_recipes.extend(
        (2, DomainAdsorptionRecipe(recipe.site_type, coverage, target_count), "same site; alternate compatible sublattice")
        for coverage in other_templates
    )
    ranked_recipes.extend(
        (3, DomainAdsorptionRecipe(site, recipe.coverage, target_count), "alternate site; keep requested pattern")
        for site in other_sites
        if recipe.coverage not in {"single", "one_c3_orbit"}
    )
    ranked_recipes.extend(
        (4, DomainAdsorptionRecipe(site, "c3_orbit_subset", target_count), "alternate site; exact C3 only")
        for site in other_sites
    )
    suggestions: list[dict[str, Any]] = []
    seen_recipes: set[tuple[str, str, int]] = set()
    for priority, candidate_recipe, reason in ranked_recipes:
        key = (candidate_recipe.site_type, candidate_recipe.coverage, target_count)
        if key in seen_recipes:
            continue
        seen_recipes.add(key)
        try:
            patterns = _domain_site_patterns(
                slab, provenance, region, candidate_recipe, context, adsorbate_element,
                bond_length_mode, reference_info, manual_bond_A, manual_height_A,
                height_sampling_policy=height_sampling_policy,
                max_patterns=25,
                raw_sites=raw_sites,
            )
        except (ValueError, InfeasibleDomainAdsorptionError):
            continue
        lateral = {
            _adsorption_target_fingerprint(slab, pattern["targets"], include_height=False)
            for pattern in patterns
        }
        best = patterns[0]
        orbit_sizes = list(best.get("c3_orbit_sizes") or [])
        if not orbit_sizes:
            orbit_sizes = [
                int(target.get("c3_orbit_size", 0))
                for target in best.get("targets", [])
            ]
            orbit_sizes = sorted(size for index, size in enumerate(orbit_sizes) if size and size not in orbit_sizes[:index])
        suggestions.append(
            {
                "priority": priority,
                "region": region,
                "site_type": candidate_recipe.site_type,
                "coverage": candidate_recipe.coverage,
                "target_count": target_count,
                "reason": reason,
                "c3_orbit_sizes": orbit_sizes,
                "c3_orbit_composition": "+".join(str(value) for value in (best.get("c3_orbit_sizes") or [])),
                "contains_c3_fixed_site": bool(best.get("contains_c3_fixed_site", False)),
                "unique_lateral_configuration_count": len(lateral),
                "output_variant_count": len(patterns),
                "minimum_pair_distance_A": (best.get("geometry_score") or {}).get("minimum_pair_distance_A"),
            }
        )
    suggestions.sort(
        key=lambda item: (
            int(item["priority"]),
            -float(item["minimum_pair_distance_A"] or 0.0),
            str(item["site_type"]),
            str(item["coverage"]),
        )
    )
    return suggestions[: int(max_suggestions)]


def _strict_c3_adsorption_combinations(
    slab: Any,
    provenance: list[str],
    metadata: dict[str, Any],
    adsorbate_element: str,
    shifted_recipe: DomainAdsorptionRecipe,
    unshifted_recipe: DomainAdsorptionRecipe,
    boundary_orbit_count: int,
    boundary_adsorbate_count: int | None,
    boundary_height_mode: str,
    bond_length_mode: str,
    reference_info: dict[str, Any] | None,
    manual_bond_A: float | None,
    manual_height_A: float,
    min_adsorbate_distance_A: float | None,
    max_output_structures: int,
    height_sampling_policy: str,
    template_subset_policy: str,
    geometry: Any = None,
) -> tuple[list[tuple[dict[str, Any], ...]], dict[str, Any]]:
    context = _strict_c3_context(slab, provenance, metadata)
    ads_radius = _covalent_radius_A(adsorbate_element)
    minimum = float(min_adsorbate_distance_A) if min_adsorbate_distance_A is not None else max(1.2, 0.80 * 2.0 * ads_radius)
    raw_sites = geometry.domain_sites() if geometry is not None else None

    exhaustive_templates = (
        str(template_subset_policy).strip().lower() == "all"
        and any(
            recipe.coverage in {"2x2", "sqrt3xsqrt3_r30"} and recipe.target_count is not None
            for recipe in (shifted_recipe, unshifted_recipe)
        )
    )

    def prepare_domain(region: str, recipe: DomainAdsorptionRecipe) -> list[dict[str, Any]]:
        domain_context = geometry.domain_context(context, region) if geometry is not None else context
        try:
            return _domain_site_patterns(
                slab, provenance, region, recipe, domain_context, adsorbate_element,
                bond_length_mode, reference_info, manual_bond_A, manual_height_A,
                height_sampling_policy=height_sampling_policy,
                max_patterns=None if exhaustive_templates else max(25, int(max_output_structures) * 5),
                template_subset_policy=template_subset_policy,
                raw_sites=raw_sites,
            )
        except InfeasibleDomainAdsorptionError as exc:
            exc.suggestions = _domain_recipe_suggestions(
                slab, provenance, region, recipe, domain_context, adsorbate_element,
                bond_length_mode, reference_info, manual_bond_A, manual_height_A,
                height_sampling_policy=height_sampling_policy,
                raw_sites=raw_sites,
            )
            raise

    shifted_patterns = prepare_domain("shifted_interior", shifted_recipe)
    unshifted_patterns = prepare_domain("unshifted_interior", unshifted_recipe)
    exact_boundary_count = None if boundary_adsorbate_count is None else int(boundary_adsorbate_count)
    if exact_boundary_count is not None:
        if exact_boundary_count < 0 or exact_boundary_count % 3:
            raise ValueError("boundary_adsorbate_count must be a non-negative multiple of 3.")
        requested_boundary_orbits = exact_boundary_count // 3
    else:
        requested_boundary_orbits = int(boundary_orbit_count)
    boundary_orbits: list[list[dict[str, Any]]] = []
    if requested_boundary_orbits > 0:
        local = geometry.boundary_sites() if geometry is not None else _local_boundary_lateral_sites(slab, provenance)
        for item in local:
            if item.get("region") in {"cross_boundary", "boundary"}:
                item["region"] = "boundary"
        boundary_sites = _strict_height_variants(
            slab, local, adsorbate_element, bond_length_mode, reference_info,
            manual_bond_A, manual_height_A, allow_planar=True,
            boundary_height_mode=boundary_height_mode,
            height_sampling_policy=height_sampling_policy,
        )
        allowed_orbit_sizes = {3} if exact_boundary_count is not None else {1, 3}
        boundary_orbits = [orbit for orbit in _c3_site_orbits(slab, boundary_sites, context) if len(orbit) in allowed_orbit_sizes]
    combination_records: list[tuple[tuple[dict[str, Any], ...], dict[str, Any]]] = []
    combination_fingerprints: set[tuple[Any, ...]] = set()
    rejected_distance = 0
    search_limit = None if exhaustive_templates else max(1000, int(max_output_structures) * 100)
    search_truncated = False
    for shifted_pattern, unshifted_pattern in itertools.product(shifted_patterns, unshifted_patterns):
        interior = tuple(shifted_pattern["targets"] + unshifted_pattern["targets"])
        if any(
            slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"]) < minimum
            for left, right in itertools.combinations(interior, 2)
        ):
            rejected_distance += 1
            continue
        available = [
            orbit for orbit in boundary_orbits
            if all(
                slab_pair_distance_cart(slab, boundary["cart_coord"], inside["cart_coord"]) >= minimum
                for boundary in orbit for inside in interior
            )
        ]
        if requested_boundary_orbits > len(available):
            continue
        orbit_choices = itertools.combinations(available, requested_boundary_orbits)
        for chosen_orbits in orbit_choices:
            boundary_targets = tuple(target for orbit in chosen_orbits for target in orbit)
            all_targets = interior + boundary_targets
            if any(
                slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"]) < minimum
                for left, right in itertools.combinations(all_targets, 2)
            ):
                rejected_distance += 1
                continue
            score = _adsorption_geometry_score(slab, all_targets)
            score.update(
                {
                    "shifted_phase": shifted_pattern.get("phase"),
                    "unshifted_phase": unshifted_pattern.get("phase"),
                    "shifted_c3_orbit_count": shifted_pattern.get("c3_orbit_count", 0),
                    "unshifted_c3_orbit_count": unshifted_pattern.get("c3_orbit_count", 0),
                    "boundary_c3_orbit_count": len(chosen_orbits),
                    "shifted_c3_orbit_sizes": shifted_pattern.get("c3_orbit_sizes", []),
                    "unshifted_c3_orbit_sizes": unshifted_pattern.get("c3_orbit_sizes", []),
                    "shifted_contains_c3_fixed_site": shifted_pattern.get("contains_c3_fixed_site", False),
                    "unshifted_contains_c3_fixed_site": unshifted_pattern.get("contains_c3_fixed_site", False),
                    "shifted_template_audit": {
                        "coverage": shifted_pattern.get("coverage"),
                        "phase": shifted_pattern.get("phase"),
                        "lattice_vectors_A": shifted_pattern.get("template_lattice_vectors_A"),
                        "ideal_nearest_spacing_A": shifted_pattern.get("template_ideal_nearest_spacing_A"),
                        "available_site_count": shifted_pattern.get("template_available_site_count"),
                        "occupied_site_count": shifted_pattern.get("template_occupied_site_count"),
                        "vacant_site_count": shifted_pattern.get("template_vacant_site_count"),
                        "maximum_residual_A": shifted_pattern.get("template_maximum_residual_A"),
                    },
                    "unshifted_template_audit": {
                        "coverage": unshifted_pattern.get("coverage"),
                        "phase": unshifted_pattern.get("phase"),
                        "lattice_vectors_A": unshifted_pattern.get("template_lattice_vectors_A"),
                        "ideal_nearest_spacing_A": unshifted_pattern.get("template_ideal_nearest_spacing_A"),
                        "available_site_count": unshifted_pattern.get("template_available_site_count"),
                        "occupied_site_count": unshifted_pattern.get("template_occupied_site_count"),
                        "vacant_site_count": unshifted_pattern.get("template_vacant_site_count"),
                        "maximum_residual_A": unshifted_pattern.get("template_maximum_residual_A"),
                    },
                }
            )
            fingerprint = _adsorption_target_fingerprint(slab, all_targets, include_height=True)
            if fingerprint in combination_fingerprints:
                continue
            combination_fingerprints.add(fingerprint)
            combination_records.append((all_targets, score))
            if search_limit is not None and len(combination_records) >= search_limit:
                search_truncated = True
                break
        if search_truncated:
            break
    if not combination_records:
        raise ValueError("No strict-C3 adsorption combination passed region, orbit, and distance validation.")
    combination_records.sort(
        key=lambda item: _geometry_sort_key(
            item[1],
            (item[1].get("shifted_phase"), item[1].get("unshifted_phase")),
        )
    )
    selected_records = (
        combination_records
        if exhaustive_templates
        else combination_records[: int(max_output_structures)]
    )
    lateral_ids: dict[tuple[Any, ...], str] = {}
    for targets, score in selected_records:
        lateral_fingerprint = _adsorption_target_fingerprint(slab, targets, include_height=False)
        if lateral_fingerprint not in lateral_ids:
            lateral_ids[lateral_fingerprint] = f"lateral_{len(lateral_ids) + 1:04d}"
        score["lateral_configuration_id"] = lateral_ids[lateral_fingerprint]
        score["height_variants"] = sorted({str(target.get("height_variant", "")) for target in targets})
    combinations = [item[0] for item in selected_records]
    return combinations, {
        "c3_context": {
            "center_cart_A": context["center_cart_A"].tolist(),
            "mapping_residual_A": context["mapping_residual_A"],
            "legacy_metadata_reconstructed": context["reconstructed_from_legacy_metadata"],
        },
        "shifted_pattern_count": len(shifted_patterns),
        "unshifted_pattern_count": len(unshifted_patterns),
        "shifted_patterns": [
            {
                "site_type": pattern.get("site_type"), "coverage": pattern.get("coverage"),
                "phase": pattern.get("phase"), "adsorbate_count": len(pattern.get("targets", [])),
                "target_count": pattern.get("target_count"),
                "feasible_adsorbate_counts": pattern.get("feasible_adsorbate_counts", []),
                "c3_orbit_count": pattern.get("c3_orbit_count", 0),
                "c3_orbit_sizes": pattern.get("c3_orbit_sizes", []),
                "c3_orbit_composition": "+".join(str(value) for value in pattern.get("c3_orbit_sizes", [])),
                "contains_c3_fixed_site": pattern.get("contains_c3_fixed_site", False),
                "unique_lateral_configuration_count": pattern.get("unique_lateral_configuration_count"),
                "nominal_coverage_ML": pattern.get("nominal_coverage_ML"),
                "actual_local_coverage": pattern.get("actual_local_coverage", 0.0),
                "edge_clipped_site_count": pattern.get("edge_clipped_site_count", 0),
                "template_subset_policy": pattern.get("template_subset_policy"),
                "template_lattice_vectors_A": pattern.get("template_lattice_vectors_A"),
                "template_ideal_nearest_spacing_A": pattern.get("template_ideal_nearest_spacing_A"),
                "template_available_site_count": pattern.get("template_available_site_count"),
                "template_occupied_site_count": pattern.get("template_occupied_site_count"),
                "template_vacant_site_count": pattern.get("template_vacant_site_count"),
                "template_maximum_residual_A": pattern.get("template_maximum_residual_A"),
                "geometry_score": pattern.get("geometry_score"),
            }
            for pattern in shifted_patterns
        ],
        "unshifted_patterns": [
            {
                "site_type": pattern.get("site_type"), "coverage": pattern.get("coverage"),
                "phase": pattern.get("phase"), "adsorbate_count": len(pattern.get("targets", [])),
                "target_count": pattern.get("target_count"),
                "feasible_adsorbate_counts": pattern.get("feasible_adsorbate_counts", []),
                "c3_orbit_count": pattern.get("c3_orbit_count", 0),
                "c3_orbit_sizes": pattern.get("c3_orbit_sizes", []),
                "c3_orbit_composition": "+".join(str(value) for value in pattern.get("c3_orbit_sizes", [])),
                "contains_c3_fixed_site": pattern.get("contains_c3_fixed_site", False),
                "unique_lateral_configuration_count": pattern.get("unique_lateral_configuration_count"),
                "nominal_coverage_ML": pattern.get("nominal_coverage_ML"),
                "actual_local_coverage": pattern.get("actual_local_coverage", 0.0),
                "edge_clipped_site_count": pattern.get("edge_clipped_site_count", 0),
                "template_subset_policy": pattern.get("template_subset_policy"),
                "template_lattice_vectors_A": pattern.get("template_lattice_vectors_A"),
                "template_ideal_nearest_spacing_A": pattern.get("template_ideal_nearest_spacing_A"),
                "template_available_site_count": pattern.get("template_available_site_count"),
                "template_occupied_site_count": pattern.get("template_occupied_site_count"),
                "template_vacant_site_count": pattern.get("template_vacant_site_count"),
                "template_maximum_residual_A": pattern.get("template_maximum_residual_A"),
                "geometry_score": pattern.get("geometry_score"),
            }
            for pattern in unshifted_patterns
        ],
        "boundary_c3_orbit_count_available": len(boundary_orbits),
        "boundary_orbit_count_requested": requested_boundary_orbits,
        "boundary_adsorbate_count_requested": (
            exact_boundary_count
            if exact_boundary_count is not None
            else sum(len(orbit) for orbit in boundary_orbits[:requested_boundary_orbits])
        ),
        "boundary_feasible_adsorbate_counts": (
            [3 * value for value in range(len(boundary_orbits) + 1)]
            if exact_boundary_count is not None else _feasible_c3_orbit_counts(boundary_orbits)
        ),
        "minimum_adsorbate_distance_A": minimum,
        "distance_rejection_count": rejected_distance,
        "combination_search_limit": search_limit,
        "combination_search_truncated": search_truncated,
        "template_subset_policy": str(template_subset_policy).strip().lower(),
        "max_output_limit_ignored_for_exact_templates": bool(exhaustive_templates),
        "unique_lateral_configuration_count": len(lateral_ids),
        "output_variant_count": len(selected_records),
        "height_sampling_policy": height_sampling_policy,
        "combination_scores": [item[1] for item in selected_records],
    }


def generate_boundary_aware_adsorption(
    project: Project,
    source: str | Path,
    adsorbate_element: str = "H",
    unshifted_count: int = 0,
    shifted_count: int = 0,
    boundary_count: int = 1,
    adsorption_height: float = 2.0,
    site_scope: str = "cross_boundary",
    height_mode: str = "radius_scan",
    reference_poscars: list[str | Path] | None = None,
    min_adsorbate_distance_A: float | None = None,
    max_output_structures: int = 100,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = False,
    output_root: str | Path | None = None,
    preview_only: bool = False,
    calculator_factory: str | None = None,
    calculator_config: str | Path | None = None,
    pre_relax: bool | None = None,
    fmax: float | None = None,
    max_steps: int | None = None,
    shifted_recipe: DomainAdsorptionRecipe | dict[str, Any] | None = None,
    unshifted_recipe: DomainAdsorptionRecipe | dict[str, Any] | None = None,
    boundary_orbit_count: int | None = None,
    boundary_adsorbate_count: int | None = None,
    boundary_height_mode: str = "both",
    symmetry_policy: str = "strict_c3",
    source_structure_policy: str = "audited_poscar",
    bond_length_mode: str | None = None,
    manual_bond_A: float | None = None,
    height_sampling_policy: str = "recommended",
    template_subset_policy: str = "all",
    allow_large_output: bool = False,
    large_output_threshold: int = 100,
    prepared_plan: dict[str, Any] | None = None,
    return_prepared_plan: bool = False,
    adsorption_mode: str = "regional",
    junction_spacing_ratios: tuple[float, float] = (0.9 * math.sqrt(3), 2.2),
    _source_adapter: Any = None,
) -> dict[str, Any]:
    if adsorption_mode not in {"regional", "coordinated_r3"}:
        raise ValueError("adsorption_mode must be regional or coordinated_r3")
    loaded = (
        prepared_plan["loaded"]
        if prepared_plan is not None
        else (_source_adapter(project, source) if _source_adapter is not None else
              _load_registry_boundary_source(project, source, source_structure_policy=source_structure_policy))
    )
    slab = loaded["structure"]
    element = parse_adsorbate_elements(adsorbate_element, 1)[0]
    effective_factory = str(calculator_factory if calculator_factory is not None else project.config.surface_slip_calculator_factory).strip()
    effective_config = calculator_config if calculator_config is not None else project.config.surface_slip_calculator_kwargs_file
    effective_pre_relax = bool(project.config.surface_slip_pre_relax if pre_relax is None else pre_relax) and bool(effective_factory)
    effective_fmax = float(fmax if fmax is not None else project.config.surface_slip_fmax)
    effective_max_steps = int(max_steps if max_steps is not None else project.config.surface_slip_max_steps)
    strict_recipe_mode = (
        adsorption_mode == "coordinated_r3"
        or
        shifted_recipe is not None
        or unshifted_recipe is not None
        or boundary_orbit_count is not None
        or boundary_adsorbate_count is not None
    )
    normalized_symmetry = str(symmetry_policy).strip().lower()
    if normalized_symmetry not in {"strict_c3", "legacy"}:
        raise ValueError("symmetry_policy must be strict_c3 or legacy.")
    if strict_recipe_mode and normalized_symmetry != "strict_c3":
        raise ValueError("Domain adsorption recipes require symmetry_policy=strict_c3.")
    requested_site_scope = str(site_scope).strip().lower()
    effective_site_scope = requested_site_scope
    if requested_site_scope == "cross_boundary" and (int(unshifted_count) > 0 or int(shifted_count) > 0):
        effective_site_scope = "regional"
        loaded["warnings"].append(
            "Interior adsorption counts were requested, so site_scope was expanded from cross_boundary to regional."
        )
    normalized_height_mode = str(height_mode).strip().lower()
    effective_bond_mode = str(bond_length_mode or normalized_height_mode).strip().lower()
    if effective_bond_mode == "manual":
        effective_bond_mode = "manual_height"
    normalized_height_sampling = str(height_sampling_policy).strip().lower()
    if normalized_height_sampling not in {"recommended", "scan"}:
        raise ValueError("height_sampling_policy must be recommended or scan.")
    if normalized_height_sampling == "scan" and effective_bond_mode != "radius_scan":
        raise ValueError("height_sampling_policy=scan requires bond_length_mode=radius_scan.")
    normalized_subset_policy = str(template_subset_policy).strip().lower()
    if normalized_subset_policy not in {"all", "best_per_phase"}:
        raise ValueError("template_subset_policy must be all or best_per_phase.")
    output_threshold = int(large_output_threshold)
    if output_threshold <= 0:
        raise ValueError("large_output_threshold must be a positive integer.")
    reference_info: dict[str, Any] | None = None
    if effective_bond_mode == "reference_bond":
        if not reference_poscars:
            raise ValueError("height_mode=reference_bond requires at least one reference POSCAR.")
        reference_info = analyze_reference_bond_geometry(
            list(reference_poscars),
            element,
            substrate_elements_from_slab(slab),
        )
        if not reference_info.get("valid"):
            if strict_recipe_mode:
                raise ValueError("No usable adsorbate-support bond was found in the reference POSCAR file(s).")
            loaded["warnings"].append("No usable reference bond was found; radius-scan candidates were generated instead.")
    strict_audit: dict[str, Any] | None = None
    if adsorption_mode == "coordinated_r3":
        if source_structure_policy != "audited_poscar":
            raise ValueError("Coordinated adsorption requires audited_poscar; substrate is never relaxed.")
        effective_pre_relax = False
        source_sd = loaded['source_poscar'].selective_dynamics
        from .surface_slip import _c3_mapping
        context = _strict_c3_context(slab, loaded['provenance'], loaded['metadata'])
        _c3_mapping(slab, slab.cart_coords, context['center_cart_A'], tolerance_A=1e-5,
            keys=[f"{site.species_string}:{tuple(source_sd[i]) if source_sd is not None else 'free'}"
                  for i,site in enumerate(slab)])
        if prepared_plan is not None:
            combos, sites, strict_audit = (prepared_plan[key] for key in ("combos", "sites", "strict_audit"))
        else:
            from .adsorption_coordinated import coordinated_combinations
            combos, strict_audit = coordinated_combinations(
                slab, loaded["provenance"], loaded["metadata"], element, effective_bond_mode,
                reference_info, manual_bond_A, adsorption_height, min_adsorbate_distance_A,
                normalized_height_sampling, junction_spacing_ratios,
                geometry=loaded.get("geometry"),
            )
            sites = [target for combo in combos for target in combo]
        effective_site_scope = "coordinated_r3"
        requested_region_counts = {region: None for region in ("shifted_interior", "unshifted_interior", "boundary")}
    elif strict_recipe_mode:
        if any(int(value) != default for value, default in (
            (unshifted_count, 0), (shifted_count, 0), (boundary_count, 1)
        )):
            raise ValueError(
                "New domain recipes cannot be mixed with Legacy shifted/unshifted/boundary counts."
            )
        shifted = _normalize_domain_recipe(shifted_recipe)
        unshifted = _normalize_domain_recipe(unshifted_recipe)
        if boundary_orbit_count is not None and boundary_adsorbate_count is not None:
            raise ValueError("Use either boundary_orbit_count or boundary_adsorbate_count, not both.")
        requested_boundary_orbits = int(boundary_orbit_count or 0)
        if requested_boundary_orbits < 0:
            raise ValueError("boundary_orbit_count must be non-negative.")
        requested_boundary_adsorbates = (
            None if boundary_adsorbate_count is None else int(boundary_adsorbate_count)
        )
        if requested_boundary_adsorbates is not None and (
            requested_boundary_adsorbates < 0 or requested_boundary_adsorbates % 3
        ):
            raise ValueError("boundary_adsorbate_count must be a non-negative multiple of 3.")
        if (
            shifted.coverage == unshifted.coverage == "off"
            and requested_boundary_orbits == 0
            and int(requested_boundary_adsorbates or 0) == 0
        ):
            raise ValueError("At least one strict-C3 adsorption region must be enabled.")
        if prepared_plan is not None:
            combos = prepared_plan["combos"]
            sites = prepared_plan["sites"]
            strict_audit = prepared_plan["strict_audit"]
        else:
            combos, strict_audit = _strict_c3_adsorption_combinations(
                slab,
                loaded["provenance"],
                loaded["metadata"],
                element,
                shifted,
                unshifted,
                requested_boundary_orbits,
                requested_boundary_adsorbates,
                boundary_height_mode,
                effective_bond_mode,
                reference_info,
                manual_bond_A,
                adsorption_height,
                min_adsorbate_distance_A,
                max_output_structures,
                normalized_height_sampling,
                normalized_subset_policy,
                geometry=loaded.get("geometry"),
            )
            sites_by_key: dict[str, dict[str, Any]] = {}
            for combo in combos:
                for item in combo:
                    key = json.dumps(
                        [item.get("region"), item.get("site_label"), [round(float(x), 7) for x in item["cart_coord"]]],
                        sort_keys=True,
                    )
                    sites_by_key[key] = item
            sites = list(sites_by_key.values())
        effective_site_scope = "strict_c3_regional"
        requested_region_counts = {
            "unshifted_interior": int(unshifted.target_count or 0),
            "shifted_interior": int(shifted.target_count or 0),
            "boundary": int((strict_audit or {}).get("boundary_adsorbate_count_requested") or 0),
        }
    else:
        sites = enumerate_boundary_aware_adsorption_sites(
            slab,
            loaded["provenance"],
            adsorption_height,
            adsorbate_element=element,
            site_scope=effective_site_scope,
            height_mode=normalized_height_mode,
            reference_bond_info=reference_info,
        )
        combos = choose_boundary_adsorption_combinations(
            slab,
            sites,
            unshifted_count=unshifted_count,
            shifted_count=shifted_count,
            boundary_count=boundary_count,
            min_adsorbate_distance_A=float(min_adsorbate_distance_A or 1.2),
            max_output_structures=max_output_structures,
            site_scope=effective_site_scope,
        )
        requested_region_counts = {
            "unshifted_interior": int(unshifted_count),
            "shifted_interior": int(shifted_count),
            "boundary": int(boundary_count),
        }
    if loaded.get("geometry") is not None and strict_audit is not None:
        strict_audit["source_geometry"] = "compressed_triangle_pair"
        strict_audit["compressed_domain_audit"] = loaded["geometry"].audit
    payload: dict[str, Any] = {
        "task_type": "adsorption.boundary_aware",
        "adsorption_mode": adsorption_mode,
        "status": "preview" if preview_only else "created",
        "source_workdir": str(loaded["workdir"]),
        "source_structure": str(loaded["structure_path"]),
        "relaxed_source": bool(loaded["relaxed_source"]),
        "source_coupling_mode": loaded.get("source_relaxation", "geometry_seed"),
        "warnings": list(loaded["warnings"]),
        "adsorbate_element": element,
        "requested_site_scope": requested_site_scope,
        "site_scope": effective_site_scope,
        "height_mode": normalized_height_mode,
        "bond_length_mode": effective_bond_mode,
        "height_sampling_policy": normalized_height_sampling,
        "height_sampling_scales": [0.95, 1.0, 1.05] if normalized_height_sampling == "scan" else [1.0],
        "template_subset_policy": normalized_subset_policy if strict_recipe_mode else None,
        "large_output_threshold": output_threshold,
        "large_output_confirmation_required": len(combos) > output_threshold,
        "large_output_authorized": bool(allow_large_output),
        "symmetry_policy": normalized_symmetry if strict_recipe_mode else "legacy",
        "source_structure_policy": str(source_structure_policy),
        "shifted_recipe": asdict(_normalize_domain_recipe(shifted_recipe)) if strict_recipe_mode else None,
        "unshifted_recipe": asdict(_normalize_domain_recipe(unshifted_recipe)) if strict_recipe_mode else None,
        "boundary_orbit_count": int(boundary_orbit_count or 0) if strict_recipe_mode else None,
        "boundary_adsorbate_count": (
            int(boundary_adsorbate_count) if strict_recipe_mode and boundary_adsorbate_count is not None else None
        ),
        "boundary_height_mode": boundary_height_mode if strict_recipe_mode else None,
        "strict_c3_audit": strict_audit,
        "reference_bond_info": reference_info,
        "job_submitted": False,
        "lsf_created": False,
        "calculator_configured": bool(effective_factory),
        "pre_relax_requested": bool(effective_pre_relax),
        "pre_relax_estimate": {"candidate_relaxations": 2 * len(combos)},
        "counts": requested_region_counts,
        "requested_adsorbate_counts": requested_region_counts,
        "site_count": len(sites),
        "combination_count": len(combos),
        "unique_lateral_configuration_count": (
            int((strict_audit or {}).get("unique_lateral_configuration_count", len(combos)))
            if strict_recipe_mode else len(combos)
        ),
        "output_variant_count": len(combos),
        "estimated_output_disk_MiB": round(1.0 * len(combos), 1),
        "sites": sites,
        "thermodynamic_comparison_note": (
            "Geometry scores are not stability predictions. Compare equal-composition relaxed energies directly; "
            "different adsorbate counts require an adsorbate chemical potential."
        ),
    }
    if preview_only:
        if return_prepared_plan:
            payload["_prepared_plan"] = {
                "loaded": loaded,
                "combos": combos,
                "sites": sites,
                "strict_audit": strict_audit,
            }
        return payload
    if len(combos) > output_threshold and not bool(allow_large_output):
        raise ValueError(
            f"The strict template search produced {len(combos)} output structures, above the "
            f"large-output threshold {output_threshold}. Preview the complete count first, then "
            "set allow_large_output=True (CLI: --allow-large-output) to write every structure."
        )
    if not combos:
        raise ValueError("No boundary-aware adsorption combination passed the distance filter.")
    root = resolve_project_path(project, output_root) if output_root else project.path("generated", "adsorption", "boundary_aware")
    candidate_id = str(loaded["candidate"].get("candidate_id", loaded["workdir"].name))
    base = root / sanitize_token(candidate_id) / sanitize_token(element)
    rows: list[dict[str, Any]] = []
    element_order = get_poscar_element_order(Path(loaded["structure_path"]))
    calculator_spec = None
    if effective_pre_relax:
        try:
            calculator_spec = load_external_calculator_spec(effective_factory, effective_config)
        except Exception as exc:
            payload["warnings"].append(f"External calculator could not be loaded; adsorption seeds were retained: {exc}")
    for index, combo in enumerate(combos, start=1):
        structure = slab.copy()
        if "selective_dynamics" in structure.site_properties:
            # The complete, audited flag array is supplied explicitly to Poscar below.
            # Removing the partial site property before appending adsorbates avoids
            # pymatgen filling their missing values with None.
            structure.remove_site_property("selective_dynamics")
        for target in combo:
            structure.append(element, target["cart_coord"], coords_are_cartesian=True, validate_proximity=False)
        slab_coordinate_max_deviation = max(
            [float(np.linalg.norm(np.asarray(structure[index].coords) - np.asarray(slab[index].coords)))
             for index in range(len(slab))]
            or [0.0]
        )
        if slab_coordinate_max_deviation > 1.0e-10:
            raise RuntimeError("Strict adsorption construction changed an audited slab coordinate.")
        final_c3_residual: float | None = None
        if strict_recipe_mode:
            from .surface_slip import _c3_mapping

            center = np.asarray(strict_audit["c3_context"]["center_cart_A"], dtype=float)
            source_selective = loaded["source_poscar"].selective_dynamics or [[True, True, True]] * len(slab)
            c3_keys = [
                f"{site.species_string}:{loaded['provenance'][site_index]}:"
                + "".join("T" if bool(flag) else "F" for flag in source_selective[site_index])
                for site_index, site in enumerate(slab)
            ]
            c3_keys.extend(
                f"{element}:ads:{target.get('region')}:{target.get('site_label')}:"
                f"{target.get('height_variant')}:TTT"
                for target in combo
            )
            _, final_c3_residual = _c3_mapping(
                structure,
                [site.coords for site in structure],
                center,
                tolerance_A=max(
                    1.0e-5,
                    0.03 * float(_boundary_dnn(slab, _boundary_top_indices(loaded["provenance"]))),
                ),
                keys=c3_keys,
            )
        workdir = base / f"case_{index:04d}"
        region_counts = Counter(str(target.get("region")) for target in combo)
        combination_score = (
            ((strict_audit or {}).get("combination_scores") or [{}])[index - 1]
            if strict_recipe_mode else _adsorption_geometry_score(slab, combo)
        )
        info = {
            "task_type": "adsorption.boundary_aware.case",
            "adsorption_mode": adsorption_mode,
            "source_surface_slip_info": str(loaded["metadata_path"]),
            "source_structure": str(loaded["structure_path"]),
            "relaxed_source": bool(loaded["relaxed_source"]),
            "source_coupling_mode": loaded.get("source_relaxation", "geometry_seed"),
            "adsorbate_element": element,
            "adsorbate_count": len(combo),
            "requested_adsorbate_counts": requested_region_counts,
            "region_counts": {
                "shifted_interior": int(region_counts.get("shifted_interior", 0)),
                "unshifted_interior": int(region_counts.get("unshifted_interior", 0)),
                "boundary": int(region_counts.get("boundary", 0)),
            },
            "adsorption_geometry_score": combination_score,
            "candidate_family": combination_score.get("candidate_family", "regional"),
            "combination_index": index,
            "template_subset_policy": normalized_subset_policy,
            "shifted_template_audit": combination_score.get("shifted_template_audit"),
            "unshifted_template_audit": combination_score.get("unshifted_template_audit"),
            "lateral_configuration_id": combination_score.get("lateral_configuration_id"),
            "height_variants": combination_score.get("height_variants", []),
            "c3_orbit_composition": {
                "shifted_interior": combination_score.get("shifted_c3_orbit_sizes", []),
                "unshifted_interior": combination_score.get("unshifted_c3_orbit_sizes", []),
                "boundary": [3] * int(combination_score.get("boundary_c3_orbit_count", 0)),
            },
            "targets": list(combo),
            "regions": [target["region"] for target in combo],
            "cross_boundary_site_count": sum(bool(target.get("connects_both_domains")) for target in combo),
            "requested_site_scope": requested_site_scope,
            "site_scope": effective_site_scope,
            "height_mode": normalized_height_mode,
            "bond_length_mode": effective_bond_mode,
            "height_sampling_policy": normalized_height_sampling,
            "height_sampling_scales": [0.95, 1.0, 1.05] if normalized_height_sampling == "scan" else [1.0],
            "symmetry_policy": normalized_symmetry if strict_recipe_mode else "legacy",
            "strict_c3_audit": strict_audit,
            "final_c3_mapping_residual_A": final_c3_residual,
            "slab_coordinates_unchanged": slab_coordinate_max_deviation <= 1.0e-10,
            "slab_coordinate_max_deviation_A": slab_coordinate_max_deviation,
            "job_submitted": False,
            "lsf_created": False,
            "status": "created",
        }
        strict_selective = None
        if loaded["source_poscar"].selective_dynamics is not None:
            strict_selective = (
                [list(map(bool, values)) for values in loaded["source_poscar"].selective_dynamics]
                + [[True, True, True] for _ in combo]
            )
        row = prepare_adsorption_output_package(
            project,
            workdir,
            structure,
            element_order,
            fixed_bottom_layers=fixed_bottom_layers,
            kspacing=kspacing,
            queue=None,
            submit=False,
            prepare_potcar=prepare_potcar,
            prepare_lsf=False,
            info=info,
            selective_dynamics_override=strict_selective,
            selective_dynamics_policy="preserve_source",
            preserve_atom_order=bool(strict_recipe_mode),
            incar_extra=(
                {
                    "ISYM": 2,
                    "LDIPOL": True,
                    "IDIPOL": 3,
                    "DIPOL": (
                        "0.5 0.5 "
                        + f"{0.5 * (min(float(site.frac_coords[2]) for site in slab) + max(float(site.frac_coords[2]) for site in slab)):.8f}"
                    ),
                }
                if strict_recipe_mode else None
            ),
        )
        if strict_recipe_mode:
            region_xyz = workdir / "adsorption_regions.xyz"
            write_adsorption_region_xyz(
                region_xyz,
                structure,
                list(loaded["provenance"]) + [f"adsorbate_{target['region']}" for target in combo],
                strict_selective or [[True, True, True] for _ in structure],
            )
            row["adsorption_region_XYZ"] = str(region_xyz)
        pre_relax_info: dict[str, Any] = {
            "status": "not_requested" if not effective_pre_relax else "unavailable",
            "recommended_variant": "seed",
        }
        if effective_pre_relax and calculator_spec is not None:
            try:
                candidate_meta = loaded["candidate"]
                direction = int(candidate_meta.get("direction", 1))
                shift = list(candidate_meta.get("geometry_metrics", {}).get("shift_vector_cart_A", [0.0, 0.0, 0.0]))
                slips = [[0.0, 0.0, 0.0] for _ in range(3)]
                slips[direction - 1] = shift
                combined_provenance = list(loaded["provenance"]) + ["adsorbate"] * len(combo)
                result = pre_relax_boundary_candidate(
                    structure,
                    combined_provenance,
                    {"slip_vectors_cart_A": slips},
                    direction,
                    calculator_spec,
                    workdir / "pre_relax_logs",
                    fmax=effective_fmax,
                    max_steps=effective_max_steps,
                )
                constrained_structure = result.pop("constrained_structure")
                released_structure = result.pop("released_structure")
                variant_files: dict[str, Any] = {}
                from pymatgen.io.cif import CifWriter
                from pymatgen.io.vasp import Poscar
                from pymatgen.io.xyz import XYZ

                for variant_name, variant_structure in (
                    ("pre_relax_constrained", constrained_structure),
                    ("pre_relax_released", released_structure),
                ):
                    variant_dir = workdir / variant_name
                    variant_dir.mkdir(parents=True, exist_ok=True)
                    variant_poscar = variant_dir / "POSCAR"
                    selective = strict_selective
                    if "selective_dynamics" in variant_structure.site_properties:
                        variant_structure.remove_site_property("selective_dynamics")
                    Poscar(variant_structure, selective_dynamics=selective, sort_structure=False).write_file(str(variant_poscar))
                    CifWriter(variant_structure).write_file(str(variant_dir / "adsorption.cif"))
                    XYZ(variant_structure).write_file(str(variant_dir / "adsorption.xyz"))
                    written = prepare_vasp_package(
                        variant_dir,
                        variant_poscar,
                        project.config,
                        profile="adsorption_relax",
                        overwrite=True,
                        prepare_potcar=prepare_potcar,
                        prepare_lsf=False,
                        kspacing=kspacing,
                        expected_vacuum_axis="c",
                    )
                    variant_files[variant_name] = {"POSCAR": str(variant_poscar), **written}
                recommended = (
                    "pre_relax_released"
                    if result.get("released_converged") and not result.get("domain_collapsed")
                    else ("pre_relax_constrained" if result.get("constrained_converged") else "seed")
                )
                pre_relax_info = {
                    "status": "completed",
                    "recommended_variant": recommended,
                    "files": variant_files,
                    **result,
                }
            except Exception as exc:
                pre_relax_info = {
                    "status": "failed",
                    "recommended_variant": "seed",
                    "error": str(exc),
                    "calculator": calculator_spec.identity,
                }
        row.update(
            {
                "pre_relax": pre_relax_info,
                "pre_relax_status": pre_relax_info.get("status"),
                "recommended_variant": pre_relax_info.get("recommended_variant"),
                "released_energy_eV": pre_relax_info.get("released_energy_eV", ""),
                "domain_collapsed": pre_relax_info.get("domain_collapsed", ""),
            }
        )
        write_workflow_json(workdir / "case_info.json", row)
        from .adsorption_boundary_batch import write_adsorption_top_view
        row.update(write_adsorption_top_view(workdir, loaded))
        write_workflow_json(workdir / "case_info.json", row)
        rows.append(row)
    summary = base / "boundary_adsorption_summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "workdir", "adsorbate_count", "requested_adsorbate_counts", "region_counts", "candidate_family",
            "adsorption_geometry_score", "lateral_configuration_id", "height_variants",
            "combination_index", "template_subset_policy", "shifted_template_audit", "unshifted_template_audit",
            "c3_orbit_composition", "height_sampling_policy", "regions", "cross_boundary_site_count", "status",
            "pre_relax_status", "recommended_variant", "released_energy_eV", "domain_collapsed",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    payload.update({"rows": rows, "summary_csv": str(summary), "output_root": str(base)})
    write_workflow_json(base / "boundary_adsorption_info.json", payload)
    return payload


def parse_collective_site_types(text: str) -> list[str]:
    """Parse a friendly multi-selection of independent adsorption-site families."""

    aliases = {
        "1": "top", "top": "top", "ontop": "top",
        "2": "bridge", "bridge": "bridge",
        "3": "fcc_hollow", "fcc": "fcc_hollow", "fcc_hollow": "fcc_hollow",
        "4": "hcp_hollow", "hcp": "hcp_hollow", "hcp_hollow": "hcp_hollow",
    }
    raw = str(text).strip().lower() or "all"
    if raw == "all":
        return ["top", "bridge", "fcc_hollow", "hcp_hollow"]
    values: list[str] = []
    for token in re.split(r"[\s,;]+", raw):
        value = aliases.get(token)
        if value is None:
            raise ValueError(f"Unknown adsorption site type: {token}. Use 1, 2, 3, 4, or all.")
        if value not in values:
            values.append(value)
    if not values:
        raise ValueError("Select at least one adsorption site type.")
    return values


def parse_coverage_value(value: str | float | int) -> float:
    """Parse decimal, fraction, or percentage coverage into 0 < theta <= 1."""

    if isinstance(value, (float, int)):
        theta = float(value)
    else:
        token = str(value).strip().lower().replace("ml", "")
        if token.endswith("%"):
            theta = float(token[:-1]) / 100.0
        elif "/" in token:
            numerator, denominator = token.split("/", 1)
            theta = float(numerator) / float(denominator)
        else:
            theta = float(token)
    if not 0.0 < theta <= 1.0:
        raise ValueError(f"Coverage must satisfy 0 < theta <= 1; received {value!r}.")
    return theta


def parse_coverage_values(text: str) -> list[float]:
    values = [parse_coverage_value(token) for token in re.split(r"[\s,;]+", str(text).strip()) if token]
    if not values:
        raise ValueError("Enter at least one coverage value.")
    return list(dict.fromkeys(round(value, 12) for value in values))


def _matrix2d_from_metadata(value: Any) -> np.ndarray | None:
    if value is None or (isinstance(value, str) and value == ""):
        return None
    if isinstance(value, (list, tuple, np.ndarray)):
        array = np.asarray(value, dtype=float)
    else:
        numbers = [float(item) for item in re.findall(r"[-+]?\d+(?:\.\d+)?", str(value))]
        if len(numbers) != 4:
            return None
        array = np.asarray(numbers, dtype=float).reshape(2, 2)
    if array.shape != (2, 2) or abs(float(np.linalg.det(array))) < 0.5:
        return None
    rounded = np.rint(array).astype(int)
    return rounded if np.max(np.abs(array - rounded)) < 1.0e-6 else None


def _translation_maps_surface(slab: Any, delta: np.ndarray, indices: list[int], tolerance_A: float) -> bool:
    by_key: dict[tuple[str, int], list[int]] = {}
    layer_info = get_surface_layers_by_z(slab)
    atom_to_layer = layer_info["atom_to_layer"]
    for index in indices:
        by_key.setdefault((slab[index].specie.symbol, int(atom_to_layer[index])), []).append(index)
    for index in indices:
        target = np.asarray(slab[index].frac_coords, dtype=float).copy()
        target[:2] += delta[:2]
        candidates = by_key[(slab[index].specie.symbol, int(atom_to_layer[index]))]
        if min(periodic_xy_distance_cart(slab, target, slab[item].frac_coords) for item in candidates) > tolerance_A:
            return False
    return True


def infer_surface_primitive_matrix(slab: Any, *, tolerance_A: float = 0.08) -> dict[str, Any]:
    """Recover the integer 2-D supercell matrix from real surface translations.

    Only translations that map the first three atomic layers, including species,
    onto themselves are accepted.  This intentionally rejects reconstructed slabs.
    """

    layers = get_surface_layers_by_z(slab)
    top = list(layers.get("first_indices", []))
    indices = list(itertools.chain.from_iterable(
        layers.get(f"{name}_indices", []) for name in ("first", "second", "third")
    ))
    if not top or not indices:
        raise ValueError("Cannot identify the top surface layer and its in-plane translations.")
    anchor = top[0]
    candidates: list[np.ndarray] = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
    for other in top:
        if slab[other].specie.symbol != slab[anchor].specie.symbol:
            continue
        raw = np.asarray(slab[other].frac_coords[:2], dtype=float) - np.asarray(slab[anchor].frac_coords[:2], dtype=float)
        for image in itertools.product((-1, 0, 1), repeat=2):
            delta = raw + np.asarray(image, dtype=float)
            if np.linalg.norm(delta) < 1.0e-8:
                continue
            if _translation_maps_surface(slab, delta, indices, tolerance_A):
                candidates.append(delta)
    unique: list[np.ndarray] = []
    for delta in candidates:
        if not any(np.linalg.norm(delta - old) < 1.0e-7 for old in unique):
            unique.append(delta)
    valid: list[tuple[int, float, float, np.ndarray]] = []
    a_vec = np.asarray(slab.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(slab.lattice.matrix[1], dtype=float)
    lattice_kind = str(classify_surface_2d_lattice(slab).get("type", "general"))
    for left, right in itertools.combinations(unique, 2):
        primitive_fractional = np.vstack([left, right])
        determinant = abs(float(np.linalg.det(primitive_fractional)))
        if determinant < 1.0e-8:
            continue
        matrix = np.linalg.inv(primitive_fractional)
        rounded = np.rint(matrix).astype(int)
        if np.max(np.abs(matrix - rounded)) > 2.0e-5:
            continue
        cell_count = abs(int(round(np.linalg.det(rounded))))
        if cell_count < 1:
            continue
        cart_left = left[0] * a_vec + left[1] * b_vec
        cart_right = right[0] * a_vec + right[1] * b_vec
        angle = angle_degrees(cart_left, cart_right)
        ideal_angle = 60.0 if lattice_kind == "hexagonal-like" else 90.0
        angle_error = min(abs(angle - ideal_angle), abs(angle - (180.0 - ideal_angle)))
        metric_score = float(np.linalg.norm(cart_left) + np.linalg.norm(cart_right) + 0.05 * angle_error)
        valid.append((cell_count, metric_score, determinant, rounded))
    if not valid:
        raise ValueError(
            "The minimum 1x1 surface cell could not be recovered from two-dimensional translations. "
            "Use a regular unreconstructed slab or supply SurfaceKit slab provenance."
        )
    # The primitive translation pair has the largest supercell determinant.
    cell_count, _, _, matrix = min(valid, key=lambda item: (-item[0], item[1], item[2]))
    return {
        "matrix2d": matrix,
        "n_1x1": int(cell_count),
        "source": "surface_translation_symmetry",
        "mapping_tolerance_A": float(tolerance_A),
    }


def _collective_surface_cell(slab_case: dict[str, Any]) -> dict[str, Any]:
    source_metadata = _surface_source_metadata(Path(slab_case["source_poscar"]))
    source_matrix = _matrix2d_from_metadata(
        source_metadata.get("supercell_matrix2d") or source_metadata.get("standard_supercell_matrix2d")
    )
    applied_matrix = _matrix2d_from_metadata((slab_case.get("supercell") or {}).get("matrix2d"))
    if source_matrix is not None:
        matrix = (applied_matrix if applied_matrix is not None else np.eye(2, dtype=int)) @ source_matrix
        return {
            "matrix2d": np.asarray(matrix, dtype=int),
            "n_1x1": abs(int(round(np.linalg.det(matrix)))),
            "source": "surfacekit_provenance",
        }
    inferred = infer_surface_primitive_matrix(slab_case["structure"])
    return inferred


def enumerate_full_surface_adsorption_targets(slab: Any, adsorption_height: float = 2.0) -> list[dict[str, Any]]:
    """Enumerate the unreduced periodic adsorption-site pool."""

    AdsorbateSiteFinder, *_ = _require_pymatgen_adsorption()
    raw_sites = AdsorbateSiteFinder(slab).find_adsorption_sites(
        distance=adsorption_height,
        put_inside=True,
        symm_reduce=0.0,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )
    layer_info = get_layer_info(slab)
    targets: list[dict[str, Any]] = []
    seen: set[tuple[str, int, int]] = set()
    for raw_type in ("ontop", "bridge", "hollow"):
        for coord in raw_sites.get(raw_type, []):
            cart = np.asarray(coord, dtype=float)
            label = normalize_site_label(raw_type, cart, slab, layer_info)
            label = "top" if label == "ontop" else label
            cart[2] = compute_surface_adsorbate_z_from_height(slab, adsorption_height)
            frac = np.asarray(slab.lattice.get_fractional_coords(cart), dtype=float)
            frac[:2] %= 1.0
            key = (label, int(round(frac[0] * 1.0e7)), int(round(frac[1] * 1.0e7)))
            if key in seen:
                continue
            seen.add(key)
            support_count = surface_site_neighbor_count(raw_type)
            support = nearest_surface_neighbors_for_target(
                slab,
                {"cart_coord": cart.tolist(), "frac_coord": frac.tolist()},
                substrate_elements_from_slab(slab),
                max_count=support_count,
            )
            target = surface_adsorption_target_with_z(
                slab,
                {
                    "target_name": f"collective_{len(targets) + 1:04d}_{label}",
                    "operation": "surface_adsorption",
                    "site_label": label,
                    "raw_site_type": raw_type,
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                    "support_indices_1based": [int(item["index"]) + 1 for item in support],
                },
                float(cart[2]),
            )
            targets.append(target)
    return targets


def _collective_site_families(slab: Any, targets: list[dict[str, Any]], matrix: np.ndarray,
                              relaxed_tolerance: float = 0.0) -> list[list[dict[str, Any]]]:
    """Split one site label into translation-related basis/orientation families."""

    if relaxed_tolerance > 0:
        basis = np.linalg.solve(matrix, slab.lattice.matrix[:2])
        families: list[tuple[np.ndarray, list[dict[str, Any]]]] = []
        for target in targets:
            primitive = np.asarray(target['frac_coord'][:2]) @ matrix
            for origin, group in families:
                delta = primitive - origin
                integer = np.rint(delta)
                if np.linalg.norm((delta - integer) @ basis) <= relaxed_tolerance:
                    break
            else:
                origin, group, integer = primitive, [], np.zeros(2)
                families.append((origin, group))
            group.append(dict(target, primitive_coordinate=primitive.tolist(), primitive_integer=integer.astype(int).tolist()))
        return [sorted(group, key=lambda item: tuple(item['primitive_integer'])) for _, group in families]

    groups: dict[tuple[int, int], list[dict[str, Any]]] = {}
    for target in targets:
        frac = np.asarray(target["frac_coord"][:2], dtype=float)
        primitive = frac @ matrix
        offset = primitive - np.floor(primitive + 1.0e-7)
        key = (int(round((offset[0] % 1.0) * 1.0e5)), int(round((offset[1] % 1.0) * 1.0e5)))
        item = dict(target)
        item["primitive_coordinate"] = primitive.tolist()
        item["primitive_integer"] = np.rint(primitive - offset).astype(int).tolist()
        groups.setdefault(key, []).append(item)
    return [sorted(group, key=lambda item: tuple(item["primitive_integer"])) for _, group in sorted(groups.items())]


def _deduplicate_site_families_by_surface_symmetry(
    slab: Any,
    families: list[list[dict[str, Any]]],
    tolerance_A: float = 0.08,
) -> list[list[dict[str, Any]]]:
    """Keep one representative of site families related by real slab symmetry."""

    if len(families) < 2:
        return families
    *_, SpacegroupAnalyzer = _require_pymatgen_adsorption()
    try:
        operations = SpacegroupAnalyzer(slab, symprec=0.05, angle_tolerance=5).get_symmetry_operations(cartesian=False)
    except Exception:
        return families
    kept: list[list[dict[str, Any]]] = []
    for family in families:
        representative = family[0]
        equivalent = False
        for previous in kept:
            for operation in operations:
                rotation = np.asarray(operation.rotation_matrix, dtype=float)
                if rotation[2, 2] < 0.5 or np.max(np.abs(rotation[2, :2])) > 1.0e-6:
                    continue
                transformed = operation.operate(np.asarray(representative["frac_coord"], dtype=float))
                if min(periodic_xy_distance_cart(slab, transformed, target["frac_coord"]) for target in previous) <= tolerance_A:
                    equivalent = True
                    break
            if equivalent:
                break
        if not equivalent:
            kept.append(family)
    return kept


def _template_phase_key(
    integer: tuple[int, int], template: str, repeat: tuple[int, int] | None, hex_basis_angle: str = "60",
) -> int | tuple[int, int]:
    i, j = integer
    if template == "sqrt3xsqrt3_R30":
        return int((i + j if hex_basis_angle == "120" else i - j) % 3)
    m, n = repeat if repeat is not None else (2, 2)
    return int(i % m), int(j % n)


def _minimum_adsorbate_distance(slab: Any, targets: list[dict[str, Any]]) -> float | None:
    if len(targets) < 2:
        return None
    return min(
        slab_pair_distance_cart(slab, left["cart_coord"], right["cart_coord"])
        for left, right in itertools.combinations(targets, 2)
    )


def _occupancy_fingerprint(targets: list[dict[str, Any]]) -> str:
    points = sorted(
        (round(float(item["frac_coord"][0]) % 1.0, 8), round(float(item["frac_coord"][1]) % 1.0, 8))
        for item in targets
    )
    return "|".join(f"{x:.8f},{y:.8f}" for x, y in points)


def _collective_symmetry(slab, selective):
    """Substrate operations preserving its exposed face, chemistry and fixed flags."""
    import spglib

    labels = {}
    species = []
    for index, site in enumerate(slab):
        key = (site.species_string, tuple(selective[index]) if selective is not None else ())
        species.append(labels.setdefault(key, len(labels) + 1))
    operations = spglib.get_symmetry((slab.lattice.matrix, slab.frac_coords, species), symprec=1e-4)
    if operations is None:
        return [(np.eye(3, dtype=int), np.zeros(3))]
    fixed_masks = {tuple(flags) for flags in selective} if selective is not None else set()
    return [(rotation.T, translation) for rotation, translation in zip(operations["rotations"], operations["translations"])
            if tuple(rotation[2]) == (0, 0, 1) and abs(translation[2] - round(translation[2])) < 1e-7
            and all(all(flags[i] == flags[j] for i, j in zip(*np.nonzero(rotation))) for flags in fixed_masks)]


def _collective_geometry_key(slab, targets, operations):
    positions = np.asarray([target["cart_coord"] for target in targets]) @ np.linalg.inv(slab.lattice.matrix)
    best = None
    for rotation, translation in operations:
        points = np.rint((positions @ rotation + translation) * 100_000).astype(int)
        points %= 100_000
        order = np.lexsort((points[:, 2], points[:, 1], points[:, 0]))
        key = tuple(points[order].ravel())
        if best is None or key < best:
            best = key
    return best


def _strict_template_patterns(
    slab: Any,
    family: list[dict[str, Any]],
    matrix: np.ndarray,
    template: str,
    repeat: tuple[int, int] | None,
    *,
    match_surface_metric: bool = False,
) -> list[dict[str, Any]]:
    hex_basis_angle = "60"
    if template == "sqrt3xsqrt3_R30":
        if match_surface_metric:
            primitive_a, primitive_b = np.linalg.solve(matrix, np.asarray(slab.lattice.matrix[:2]))
            lengths = np.linalg.norm([primitive_a, primitive_b], axis=1)
            angle = angle_degrees(primitive_a, primitive_b)
            if abs(lengths[0] - lengths[1]) / max(lengths) >= 0.03 or min(abs(angle - 60), abs(angle - 120)) >= 3:
                return []
            hex_basis_angle = "120" if angle > 90 else "60"
        template_matrix = convert_hex_matrix_from_canonical_60_to_current_basis([[1, 1], [-1, 2]], hex_basis_angle)
    else:
        template_matrix = np.diag(repeat if repeat is not None else (2, 2)).astype(int)
    inclusion = matrix @ np.linalg.inv(template_matrix)
    if np.max(np.abs(inclusion - np.rint(inclusion))) > 1.0e-7:
        return []
    determinant = abs(int(round(np.linalg.det(template_matrix))))
    expected = abs(int(round(np.linalg.det(matrix)))) // determinant
    phases: dict[Any, list[dict[str, Any]]] = {}
    for target in family:
        integer = tuple(int(value) for value in target["primitive_integer"])
        phase = _template_phase_key(integer, template, repeat, hex_basis_angle)
        phases.setdefault(phase, []).append(target)
    patterns: list[dict[str, Any]] = []
    seen: set[str] = set()
    for phase, sites in sorted(phases.items(), key=lambda item: str(item[0])):
        if len(sites) != expected:
            continue
        fingerprint = _occupancy_fingerprint(sites)
        if fingerprint in seen:
            continue
        seen.add(fingerprint)
        patterns.append(
            {
                "targets": sites,
                "phase": phase,
                "fingerprint": fingerprint,
                "strict_template": True,
                "template_matrix2d": template_matrix.tolist(),
                "template": template,
                "symmetry_status": "periodic_template",
            }
        )
    # On an unreconstructed periodic substrate, complete phases related by one
    # primitive substrate translation are the same physical configuration.
    # Keep one canonical representative; distinct bridge orientations remain
    # separate because they are split into different site families above.
    return patterns[:1]


def _greedy_disperse(slab: Any, family: list[dict[str, Any]], count: int, seeds: int = 12) -> list[dict[str, Any]]:
    if count < 1 or count > len(family):
        return []
    results: list[dict[str, Any]] = []
    seen: set[str] = set()
    for seed in range(min(len(family), max(1, seeds))):
        chosen = [seed]
        remaining = set(range(len(family))) - {seed}
        while len(chosen) < count:
            best = max(
                remaining,
                key=lambda candidate: (
                    min(slab_pair_distance_cart(slab, family[candidate]["cart_coord"], family[item]["cart_coord"]) for item in chosen),
                    -candidate,
                ),
            )
            chosen.append(best)
            remaining.remove(best)
        targets = [family[index] for index in sorted(chosen)]
        fingerprint = _occupancy_fingerprint(targets)
        if fingerprint in seen:
            continue
        seen.add(fingerprint)
        results.append(
            {
                "targets": targets,
                "phase": None,
                "fingerprint": fingerprint,
                "strict_template": False,
                "template_matrix2d": None,
                "template": "coverage_fallback",
                "symmetry_status": "symmetry_broken",
            }
        )
    return results


def _surface_symmetry_orbit_patterns(
    slab: Any,
    family: list[dict[str, Any]],
    count: int,
    limit: int,
    tolerance_A: float = 0.08,
) -> list[dict[str, Any]]:
    """Return a few exact-count occupations made from complete surface-point-group orbits."""

    *_, SpacegroupAnalyzer = _require_pymatgen_adsorption()
    try:
        operations = SpacegroupAnalyzer(slab, symprec=0.05, angle_tolerance=5).get_symmetry_operations(cartesian=False)
    except Exception:
        return []
    parent = list(range(len(family)))

    def root(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        a, b = root(left), root(right)
        if a != b:
            parent[max(a, b)] = min(a, b)

    useful_ops = 0
    for operation in operations:
        rotation = np.asarray(operation.rotation_matrix, dtype=float)
        if rotation[2, 2] < 0.5 or np.max(np.abs(rotation[2, :2])) > 1.0e-6:
            continue
        useful_ops += 1
        for index, target in enumerate(family):
            transformed = operation.operate(np.asarray(target["frac_coord"], dtype=float))
            ranked = [
                (periodic_xy_distance_cart(slab, transformed, candidate["frac_coord"]), other)
                for other, candidate in enumerate(family)
            ]
            distance, other = min(ranked)
            if distance <= tolerance_A:
                union(index, other)
    if useful_ops <= 1:
        return []
    grouped: dict[int, list[int]] = {}
    for index in range(len(family)):
        grouped.setdefault(root(index), []).append(index)
    orbits = sorted(grouped.values(), key=lambda values: (len(values), values))
    if max(map(len, orbits), default=1) <= 1:
        return []
    solutions: list[list[int]] = []

    def search(position: int, selected: list[int], total: int) -> None:
        if len(solutions) >= max(1, limit) * 4 or total > count:
            return
        if total == count:
            solutions.append([item for orbit_index in selected for item in orbits[orbit_index]])
            return
        for orbit_index in range(position, len(orbits)):
            search(orbit_index + 1, selected + [orbit_index], total + len(orbits[orbit_index]))

    search(0, [], 0)
    patterns: list[dict[str, Any]] = []
    for indices in solutions:
        targets = [family[index] for index in sorted(indices)]
        patterns.append(
            {
                "targets": targets,
                "phase": None,
                "fingerprint": _occupancy_fingerprint(targets),
                "strict_template": False,
                "template_matrix2d": None,
                "template": "coverage_fallback",
                "symmetry_status": "surface_point_group_preserved",
            }
        )
    patterns.sort(key=lambda item: (-float(_minimum_adsorbate_distance(slab, item["targets"]) or 1.0e9), item["fingerprint"]))
    return patterns[:max(1, limit)]


def _collective_coverage_requests(
    coverage_templates: Any,
    repeat_cells: Any,
    coverage_values: Any,
    coverage_range: tuple[float, float, float] | None,
) -> list[dict[str, Any]]:
    requests: list[dict[str, Any]] = []
    if not coverage_templates and not repeat_cells and not coverage_values and coverage_range is None:
        coverage_templates = ("2x2", "sqrt3xsqrt3_R30")
    for raw in coverage_templates or []:
        token = str(raw).strip().lower().replace("√", "sqrt").replace("×", "x")
        if token in {"2x2", "0.25", "1/4"}:
            requests.append({"label": "2x2", "theta": 0.25, "template": "2x2", "repeat": (2, 2)})
        elif token in {"sqrt3xsqrt3_r30", "sqrt3xsqrt3-r30", "r3", "1/3"}:
            requests.append({"label": "sqrt3xsqrt3_R30", "theta": 1.0 / 3.0, "template": "sqrt3xsqrt3_R30", "repeat": None})
        else:
            raise ValueError(f"Unknown collective coverage template: {raw}")
    for repeat in repeat_cells or []:
        m, n = int(repeat[0]), int(repeat[1])
        if m < 1 or n < 1:
            raise ValueError("m x n repeat-cell values must be positive integers.")
        requests.append({"label": f"{m}x{n}", "theta": 1.0 / (m * n), "template": "mxn", "repeat": (m, n)})
    values = [parse_coverage_value(value) for value in coverage_values or []]
    if coverage_range is not None:
        start, stop, step = map(float, coverage_range)
        if step <= 0 or start <= 0 or stop > 1 or start > stop:
            raise ValueError("coverage_range requires 0 < minimum <= maximum <= 1 and step > 0.")
        current = start
        while current <= stop + 1.0e-12:
            values.append(parse_coverage_value(current))
            current += step
    for theta in values:
        if abs(theta - 0.25) < 1.0e-10:
            requests.append({"label": "0.25", "theta": theta, "template": "2x2", "repeat": (2, 2)})
        elif abs(theta - 1.0 / 3.0) < 1.0e-10:
            requests.append({"label": "1over3", "theta": theta, "template": "sqrt3xsqrt3_R30", "repeat": None})
        else:
            requests.append({"label": f"theta_{theta:.6f}", "theta": theta, "template": None, "repeat": None})
    unique: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    for request in requests:
        key = (round(float(request["theta"]), 12), request["template"], request["repeat"])
        if key not in seen:
            seen.add(key)
            unique.append(request)
    if not unique:
        raise ValueError("At least one collective coverage template or value is required.")
    return unique


def _collective_height_targets(
    slab: Any,
    targets: list[dict[str, Any]],
    element: str,
    height_mode: str,
    adsorption_height: float,
    height_sampling_policy: str,
    reference_info: dict[str, Any] | None,
) -> list[list[dict[str, Any]]]:
    mode = str(height_mode).strip().lower()
    if mode == "radius_scan":
        variants_by_site = [radius_guided_surface_targets(slab, [target], element, height_sampling_policy=height_sampling_policy) for target in targets]
    elif mode == "reference_bond":
        if not reference_info:
            raise ValueError("reference_bond height mode requires usable reference POSCAR data.")
        variants_by_site = [[reference_bond_adjusted_target(slab, target, reference_info, adsorption_height)] for target in targets]
    elif mode == "manual":
        variants_by_site = [[surface_adsorption_target_with_z(slab, target, compute_surface_adsorbate_z_from_height(slab, adsorption_height))] for target in targets]
    else:
        raise ValueError("height_mode must be radius_scan, manual, or reference_bond.")
    if any(not variants for variants in variants_by_site):
        return []
    variant_count = min(len(variants) for variants in variants_by_site)
    return [[variants_by_site[index][variant] for index in range(len(targets))] for variant in range(variant_count)]


def generate_collective_adsorption(
    project: Project,
    mode: str = "slab",
    source: str | Path = ".",
    adsorbate_element: str = "H",
    site_types: list[str] | tuple[str, ...] | str = ("top",),
    coverage_templates: list[str] | tuple[str, ...] | None = None,
    repeat_cells: list[tuple[int, int]] | tuple[tuple[int, int], ...] | None = None,
    coverage_values: list[float | str] | tuple[float | str, ...] | None = None,
    coverage_range: tuple[float, float, float] | None = None,
    phases: str = "all_inequivalent",
    fallback_candidates_per_group: int = 6,
    height_mode: str = "radius_scan",
    adsorption_height: float = 2.0,
    height_sampling_policy: str = "recommended",
    reference_poscars: list[str | Path] | None = None,
    selective_dynamics_policy: str = "preserve_source",
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = False,
    preview_only: bool = False,
    allow_large_output: bool = False,
    large_output_threshold: int = 100,
    output_root: str | Path | None = None,
    prepare_base_package: bool = True,
    **slab_kwargs: Any,
) -> dict[str, Any]:
    """Generate multi-adsorbate coverage structures on one regular periodic slab."""

    if submit or prepare_lsf:
        raise ValueError("Collective adsorption only writes VASP inputs; create LSF files and submit through module 08.")
    if phases != "all_inequivalent":
        raise ValueError("Only phases=all_inequivalent is supported by the collective workflow.")
    if str(mode).lower().replace("-", "_") in {"bulk", "bulk_mode"}:
        selective_dynamics_policy = "bottom_layers"
    element = normalize_element(adsorbate_element)
    requested_sites = parse_collective_site_types(site_types) if isinstance(site_types, str) else parse_collective_site_types(" ".join(site_types))
    requests = _collective_coverage_requests(coverage_templates, repeat_cells, coverage_values, coverage_range)
    slab_cases = build_base_slab_cases(
        project,
        mode=mode,
        source=source,
        fixed_bottom_layers=fixed_bottom_layers,
        kspacing=kspacing,
        queue=queue,
        submit=False,
        prepare_potcar=prepare_potcar,
        prepare_lsf=False,
        selective_dynamics_policy=selective_dynamics_policy,
        prepare_base_package=prepare_base_package and not preview_only,
        **slab_kwargs,
    )
    planned: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    equivalent_candidates_skipped = 0
    for slab_case in slab_cases:
        slab = slab_case["structure"]
        operations = _collective_symmetry(slab, slab_case.get("selective_dynamics")) if slab_kwargs.get("preserve_slab_geometry") else None
        seen_geometry = set()
        source_metadata = _surface_source_metadata(Path(slab_case["source_poscar"]))
        if (slab_case.get("adsorption_source_metadata") or {}).get("adsorption_source_type") == "registry_slip" or source_metadata.get("task_type", "").startswith("surface_slip"):
            raise ValueError("Registry-slip/reconstructed slabs belong in 05 -> 03 Boundary-aware adsorption.")
        cell = _collective_surface_cell(slab_case)
        matrix = np.asarray(cell["matrix2d"], dtype=int)
        n_1x1 = int(cell["n_1x1"])
        full_targets = enumerate_full_surface_adsorption_targets(slab, adsorption_height=adsorption_height)
        reference_info = None
        if str(height_mode).lower() == "reference_bond":
            if not reference_poscars:
                raise ValueError("reference_bond height mode requires one or more reference_poscars.")
            reference_info = analyze_reference_bond_geometry(reference_poscars, element, substrate_elements_from_slab(slab))
        for site_type in requested_sites:
            matching = [target for target in full_targets if target["site_label"] == site_type]
            if not matching:
                errors.append({"site_type": site_type, "error": "No reliable adsorption sites of this type were found."})
                continue
            families = _deduplicate_site_families_by_surface_symmetry(
                slab, _collective_site_families(slab, matching, matrix,
                    relaxed_tolerance=0.08 if slab_kwargs.get('preserve_slab_geometry') else 0.0)
            )
            for request in requests:
                strict_patterns: list[dict[str, Any]] = []
                if request["template"] is not None:
                    for family_index, family in enumerate(families, start=1):
                        for pattern in _strict_template_patterns(
                            slab, family, matrix, request["template"], request["repeat"],
                            match_surface_metric=bool(slab_kwargs.get("preserve_slab_geometry")),
                        ):
                            pattern["site_family"] = family_index
                            strict_patterns.append(pattern)
                patterns = strict_patterns
                mode = "strict_periodic_template"
                fallback_reason = ""
                if not patterns:
                    mode = "maximum_separation_fallback"
                    fallback_reason = "The requested template is not an integer sublattice of the substrate supercell." if request["template"] else "A numerical coverage was requested."
                    target_count = max(1, min(n_1x1, int(math.floor(float(request["theta"]) * n_1x1 + 0.5))))
                    fallback: list[dict[str, Any]] = []
                    for family_index, family in enumerate(families, start=1):
                        symmetric = _surface_symmetry_orbit_patterns(
                            slab, family, target_count, max(1, int(fallback_candidates_per_group))
                        )
                        dispersed = _greedy_disperse(
                            slab, family, target_count, seeds=max(12, fallback_candidates_per_group * 2)
                        )
                        for pattern in [*symmetric, *dispersed]:
                            pattern["site_family"] = family_index
                            fallback.append(pattern)
                    unique_fallback: dict[str, dict[str, Any]] = {}
                    for pattern in fallback:
                        existing = unique_fallback.get(pattern["fingerprint"])
                        if existing is None or pattern["symmetry_status"] == "surface_point_group_preserved":
                            unique_fallback[pattern["fingerprint"]] = pattern
                    patterns = sorted(
                        unique_fallback.values(),
                        key=lambda item: (
                            item["symmetry_status"] != "surface_point_group_preserved",
                            -float(_minimum_adsorbate_distance(slab, item["targets"]) or 1.0e9),
                            item["fingerprint"],
                        ),
                    )
                    if operations is None:
                        patterns = patterns[:max(1, int(fallback_candidates_per_group))]
                accepted_patterns = 0
                for pattern in patterns:
                    height_variants = _collective_height_targets(
                        slab, pattern["targets"], element, height_mode, adsorption_height,
                        height_sampling_policy, reference_info,
                    )
                    accepted = False
                    for height_index, targets in enumerate(height_variants, start=1):
                        if operations is not None:
                            key = _collective_geometry_key(slab, targets, operations)
                            if key in seen_geometry:
                                equivalent_candidates_skipped += 1
                                continue
                            seen_geometry.add(key)
                        accepted = True
                        planned.append(
                            {
                                "slab_case": slab_case,
                                "targets": targets,
                                "site_type": site_type,
                                "request": request,
                                "mode": mode,
                                "fallback_reason": fallback_reason,
                                "phase": pattern["phase"],
                                "site_family": pattern["site_family"],
                                "template_matrix2d": pattern["template_matrix2d"],
                                "occupancy_fingerprint": pattern["fingerprint"],
                                "symmetry_status": pattern["symmetry_status"],
                                "height_variant_index": height_index,
                                "n_1x1": n_1x1,
                                "surface_cell": cell,
                            }
                        )
                    accepted_patterns += int(accepted)
                    if mode == "maximum_separation_fallback" and accepted_patterns >= max(1, int(fallback_candidates_per_group)):
                        break
    preview_groups: list[dict[str, Any]] = []
    for key, group in itertools.groupby(
        sorted(planned, key=lambda item: (item["site_type"], float(item["request"]["theta"]), item["mode"])),
        key=lambda item: (item["site_type"], item["request"]["label"], item["mode"]),
    ):
        values = list(group)
        preview_groups.append(
            {
                "site_type": key[0], "coverage_request": key[1], "generation_mode": key[2],
                "candidate_count": len(values), "adsorbate_count": len(values[0]["targets"]),
                "actual_coverage": len(values[0]["targets"]) / values[0]["n_1x1"],
                "fallback_reason": values[0]["fallback_reason"],
            }
        )
    payload: dict[str, Any] = {
        "task_type": "adsorption.collective",
        "source": str(source),
        "adsorbate_element": element,
        "site_types": requested_sites,
        "coverage_requests": requests,
        "candidate_count": len(planned),
        "equivalent_candidates_skipped": equivalent_candidates_skipped,
        "preview_groups": preview_groups,
        "estimated_disk_MiB": round(len(planned) * 0.15, 2),
        "errors": errors,
        "job_submitted": False,
        "lsf_created": False,
    }
    if preview_only:
        return payload
    if len(planned) > int(large_output_threshold) and not allow_large_output:
        raise ValueError(
            f"Collective adsorption would write {len(planned)} structures, above the safety threshold "
            f"{large_output_threshold}. Preview first and explicitly allow large output."
        )
    base = resolve_project_path(project, output_root) if output_root else project.path("generated", "adsorption", "collective")
    base.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    for index, item in enumerate(planned, start=1):
        slab_case = item["slab_case"]
        targets = item["targets"]
        structure = slab_case["structure"].copy()
        for target in targets:
            structure.append(element, target["cart_coord"], coords_are_cartesian=True, validate_proximity=False)
        label = sanitize_token(item["request"]["label"])
        workdir = base / sanitize_token(slab_case["workdir"].parent.name) / f"{index:04d}_{item['site_type']}_{label}_{item['mode']}"
        selective = slab_case.get("selective_dynamics")
        selective_override = None
        if str(selective_dynamics_policy).lower() == "preserve_source" and selective is not None:
            selective_override = [list(map(bool, values)) for values in selective] + [[True, True, True] for _ in targets]
        row_info = {
            "task_type": "adsorption.collective",
            "parent_source_poscar": str(slab_case["source_poscar"]),
            "site_type": item["site_type"],
            "requested_coverage": float(item["request"]["theta"]),
            "actual_coverage": len(targets) / item["n_1x1"],
            "n_1x1": item["n_1x1"],
            "adsorbate_count": len(targets),
            "adsorbate_element": element,
            "coverage_label": item["request"]["label"],
            "generation_mode": item["mode"],
            "fallback_reason": item["fallback_reason"],
            "substrate_supercell_matrix2d": np.asarray(item["surface_cell"]["matrix2d"], dtype=int).tolist(),
            "surface_cell_source": item["surface_cell"]["source"],
            "template_matrix2d": item["template_matrix2d"],
            "template_phase": item["phase"],
            "site_family": item["site_family"],
            "occupancy_fingerprint": item["occupancy_fingerprint"],
            "point_group_status": item["symmetry_status"],
            "minimum_adsorbate_distance_A": _minimum_adsorbate_distance(slab_case["structure"], targets),
            "height_mode": height_mode,
            "height_sources": sorted({str(target.get("height_source", height_mode)) for target in targets}),
            "slab_coordinates_unchanged": True,
            "status": "created",
            "job_submitted": False,
            "lsf_created": False,
        }
        row = prepare_adsorption_output_package(
            project, workdir, structure, slab_case["element_order"],
            fixed_bottom_layers=fixed_bottom_layers, kspacing=kspacing,
            submit=False, prepare_potcar=prepare_potcar, prepare_lsf=False,
            info=row_info,
            validation_slab=slab_case["structure"],
            validation_kind="surface_adsorption",
            selective_dynamics_override=selective_override,
            selective_dynamics_policy=selective_dynamics_policy,
            preserve_atom_order=not bool(slab_kwargs.get('case_element_order')),
            allow_missing_incar=bool(slab_kwargs.get('preserve_slab_geometry')),
        )
        rows.append(row)
    summary_path = base / "collective_adsorption_summary.csv"
    if rows:
        fields = [
            "workdir", "parent_source_poscar", "site_type", "coverage_label", "requested_coverage",
            "actual_coverage", "n_1x1", "adsorbate_count", "generation_mode", "template_phase",
            "point_group_status", "minimum_adsorbate_distance_A", "height_mode", "status",
        ]
        with summary_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    payload.update({"created": len(rows), "rows": rows, "output_root": str(base), "summary_csv": str(summary_path)})
    write_workflow_json(base / "collective_adsorption_info.json", payload)
    warning = _record_task_or_warning(project, "adsorption.collective", element, "created", parameters={k: v for k, v in payload.items() if k != "rows"}, metrics={"created": len(rows), "errors": len(errors)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def generate_interlayer_embedding(
    project: Project,
    mode: str = "slab",
    source: str | Path = ".",
    slab_name: str | None = None,
    embedded_element: str = "H",
    layer_pair: str = "top_second",
    embedding_mode: str = "void_far",
    n_embedded_atoms: int = 1,
    arrangement_mode: str = "all_ranked",
    min_embedded_embedded_dist: float = 1.0,
    max_output_structures: int = 50,
    random_seed: int = 42,
    symprec: float = DEFAULT_SYMPREC,
    reference_poscars: list[str | Path] | None = None,
    reference_bond_info: dict[str, Any] | None = None,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    selective_dynamics_policy: str = "bottom_layers",
    **slab_kwargs: Any,
) -> dict[str, Any]:
    element = parse_adsorbate_elements(embedded_element, 1)[0]
    layer_pairs = parse_embedding_layer_pairs(layer_pair)
    modes = parse_embedding_modes(embedding_mode)
    n_atoms = int(n_embedded_atoms)
    max_outputs = int(max_output_structures)
    slab_cases = build_base_slab_cases(
        project,
        mode=mode,
        source=source,
        slab_name=slab_name,
        fixed_bottom_layers=fixed_bottom_layers,
        kspacing=kspacing,
        queue=queue,
        submit=False,
        prepare_potcar=prepare_potcar,
        prepare_lsf=prepare_lsf,
        selective_dynamics_policy=selective_dynamics_policy,
        **slab_kwargs,
    )
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    summary = project.path("generated", "adsorption", "adsorption_summary.csv")
    for slab_case in slab_cases:
        reference_info: dict[str, Any] | None = None
        if "reference_bond" in modes:
            if reference_bond_info is not None:
                reference_info = reference_bond_info
            elif reference_poscars:
                substrate_elements = substrate_elements_from_slab(slab_case["structure"])
                reference_info = analyze_reference_bond_geometry(list(reference_poscars), element, substrate_elements)
            else:
                reference_info = {
                    "height_mode": "reference_bond",
                    "valid": False,
                    "warning": "No reference POSCAR files were provided; void_far scoring was used.",
                }
        for pair in layer_pairs:
            try:
                candidates = generate_interlayer_embedding_candidates(
                    slab_case["structure"],
                    pair,
                    modes,
                    reference_info=reference_info,
                    symprec=symprec,
                )
                candidate_sets = choose_embedding_candidate_sets(
                    slab_case["structure"],
                    candidates,
                    n_atoms,
                    arrangement_mode=arrangement_mode,
                    min_distance=float(min_embedded_embedded_dist),
                    max_output_structures=max_outputs,
                    random_seed=int(random_seed),
                )
            except Exception as exc:
                errors.append({"parent_label": slab_case["label"], "layer_pair": pair, "error": str(exc)})
                continue
            for index, targets in enumerate(candidate_sets, start=1):
                validated_targets: list[dict[str, Any]] = []
                invalid = False
                for target in targets:
                    ok, validation = validate_interlayer_embedding_target(slab_case["structure"], target, pair)
                    checked = {**target, **validation}
                    if not ok:
                        errors.append({"parent_label": slab_case["label"], "layer_pair": pair, "site_label": target.get("site_label"), "error": validation["layer_pair_validation_status"]})
                        invalid = True
                        break
                    validated_targets.append(checked)
                if invalid:
                    continue
                targets = tuple(validated_targets)
                structure = build_interlayer_embedding_structure(slab_case["structure"], element, targets)
                mode_labels = "_".join(sorted({str(target.get("embedding_mode", "embedding")) for target in targets}))
                site_labels = "_".join(sanitize_token(target.get("site_label", "site")) for target in targets)
                workdir = (
                    slab_case["workdir"]
                    / f"interlayer_embedding_{sanitize_token(element)}_{sanitize_token(pair)}"
                    / f"case_{index:04d}_{sanitize_token(mode_labels)}_{sanitize_token(site_labels)}"
                )
                pair_distances = [
                    embedded_candidate_pair_distance(slab_case["structure"], left, right)
                    for left, right in itertools.combinations(targets, 2)
                ]
                info = {
                    "task_type": "adsorption.interlayer_embedding",
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"]),
                    "parent_source_poscar": str(slab_case["source_poscar"]),
                    **slab_case.get("adsorption_source_metadata", {}),
                    "adsorbate_count": n_atoms,
                    "adsorption_form": "interlayer_embedding",
                    "elements": [element] * n_atoms,
                    "operations": ["interlayer_embedding"],
                    "layer_pair": pair,
                    "embedding_modes": modes,
                    "arrangement_mode": arrangement_mode,
                    "targets": list(targets),
                    "site_label": ";".join(str(target.get("site_label", "")) for target in targets),
                    "upper_layer_z": targets[0].get("upper_layer_z") if targets else None,
                    "lower_layer_z": targets[0].get("lower_layer_z") if targets else None,
                    "embedded_z": targets[0].get("embedded_z") if targets else None,
                    "layer_pair_validation_status": "inside_selected_layer_interval" if all(target.get("layer_pair_validation_status") == "inside_selected_layer_interval" for target in targets) else "invalid_outside_selected_layer_interval",
                    "min_embedded_embedded_dist_A": min_embedded_embedded_dist,
                    "embedded_pair_distances_A": pair_distances,
                    "reference_bond_info": reference_info,
                    "symprec": symprec,
                    "fixed_bottom_layers": fixed_bottom_layers,
                    "selective_dynamics_policy": selective_dynamics_policy,
                    "status": "created",
                }
                selective_override = None
                preserved_selective = slab_case.get("selective_dynamics")
                if str(selective_dynamics_policy).strip().lower() == "preserve_source" and preserved_selective is not None:
                    selective_override = [list(map(bool, values)) for values in preserved_selective]
                    selective_override.extend([[True, True, True] for _ in targets])
                row = prepare_adsorption_output_package(
                    project,
                    workdir,
                    structure,
                    slab_case["element_order"],
                    fixed_bottom_layers=fixed_bottom_layers,
                    kspacing=kspacing,
                    queue=queue,
                    submit=submit,
                    prepare_potcar=prepare_potcar,
                    prepare_lsf=prepare_lsf,
                    info=info,
                    validation_slab=slab_case["structure"],
                    validation_kind="interlayer_embedding",
                    allow_missing_incar=bool(slab_kwargs.get('preserve_slab_geometry')),
                    validation_element=element,
                    validation_targets=list(targets),
                    selective_dynamics_override=selective_override,
                    selective_dynamics_policy=selective_dynamics_policy,
                )
                rows.append(row)
                append_adsorption_summary(
                    summary,
                    {
                        "workdir": str(workdir),
                        "parent_mode": slab_case["mode"],
                        "parent_label": slab_case["label"],
                        "adsorbate_count": n_atoms,
                        "adsorption_form": "interlayer_embedding",
                        "elements": element,
                        "operations": "interlayer_embedding",
                        "site_label": info["site_label"],
                        "status": "created",
                    },
                )
    payload = {"task_type": "adsorption.interlayer_embedding", "created": len(rows), "rows": rows, "errors": errors, "summary_csv": str(summary)}
    warning = _record_task_or_warning(project, "adsorption.interlayer_embedding", element, "created", parameters=payload, metrics={"created": len(rows), "errors": len(errors)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def _select_adsorption_site_types(targets, site_types):
    if site_types is None:
        return targets
    return [target for target in targets if
            ('top' if target['site_label'] == 'ontop' else target['site_label']) in site_types
            or ('hollow' in site_types and target['raw_site_type'] == 'hollow')]


def _short_new_adsorption_contact(slab, candidate):
    substrate = len(slab)
    radii = np.asarray([_covalent_radius_A(site.specie.symbol) for site in candidate])
    distances = candidate.lattice.get_all_distances(candidate.frac_coords[substrate:], candidate.frac_coords)
    minimum = 0.8 * (radii[substrate:, None] + radii[None, :])
    np.fill_diagonal(distances[:, substrate:], np.inf)
    contacts = np.argwhere(distances < minimum - 1e-7)
    if len(contacts):
        i, j = contacts[0]
        return f'最短接触 {distances[i, j]:.3f} Å，低于共价半径和的 0.80 倍（{minimum[i, j]:.3f} Å）。'
    return None


def generate_dimer_records(slab: Any, element1: str, element2: str, adsorption_height: float, bond_length: float, orientations: list[str], include_swapped: bool, tilt_angle: float, site_types: list[str] | None = None) -> list[dict[str, Any]]:
    AdsorbateSiteFinder, *_ = _require_pymatgen_adsorption()
    asf = AdsorbateSiteFinder(slab)
    targets = _select_adsorption_site_types(enumerate_surface_adsorption_targets(slab, adsorption_height=adsorption_height), site_types)
    orders = [(element1, element2, False)]
    if include_swapped and element1 != element2:
        orders.append((element2, element1, True))
    records: list[dict[str, Any]] = []
    for lower, upper, swapped in orders:
        for orientation in orientations:
            if orientation == "vertical":
                coords = [[0, 0, 0], [0, 0, bond_length]]
            elif orientation == "flat":
                coords = [[0, 0, 0], [bond_length, 0, 0]]
            elif orientation == "tilted":
                theta = math.radians(tilt_angle)
                coords = [[0, 0, 0], [bond_length * math.sin(theta), 0, bond_length * math.cos(theta)]]
            else:
                raise ValueError(f"Unknown dimer orientation: {orientation}")
            molecule = build_adsorbate_molecule([lower, upper], coords)
            for target in targets:
                structure = asf.add_adsorbate(molecule, np.array(target["cart_coord"], dtype=float))
                records.append(
                    {
                        "case_name": f"case_{len(records)+1:04d}_{sanitize_token(target['site_label'])}_{sanitize_token(lower)}-{sanitize_token(upper)}_{orientation}",
                        "structure": structure,
                        "target": target,
                        "lower_element": lower,
                        "upper_element": upper,
                        "orientation": orientation,
                        "tilt_angle_deg": tilt_angle if orientation == "tilted" else None,
                        "bond_length_A": bond_length,
                        "swapped_order": swapped,
                    }
                )
    return records


def generate_two_atom_adsorption(
    project: Project,
    mode: str = "slab",
    source: str | Path = ".",
    slab_name: str | None = None,
    adsorbate_elements: str = "H",
    adsorption_form: str = "separate",
    operation: str = "surface_adsorption",
    adsorption_height: float = 2.0,
    symprec: float = DEFAULT_SYMPREC,
    min_distance: float = 1.0,
    distance_filter: str = "all_valid_pairs",
    distance_min: float | None = None,
    distance_max: float | None = None,
    shell_tol: float = 0.05,
    bond_length: float = 1.5,
    orientations: str = "vertical",
    include_swapped_order: bool = False,
    tilt_angle: float = 45.0,
    fixed_bottom_layers: int = 0,
    kspacing: float | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_potcar: bool = True,
    prepare_lsf: bool = True,
    site_types: list[str] | None = None,
    height_mode: str = "manual",
    height_sampling_policy: str = "recommended",
    reference_poscars: list[str | Path] | None = None,
    **slab_kwargs: Any,
) -> dict[str, Any]:
    elements = parse_adsorbate_elements(adsorbate_elements, 2)
    sd_policy = str(slab_kwargs.get("selective_dynamics_policy", "bottom_layers")).strip().lower()
    slab_cases = build_base_slab_cases(project, mode=mode, source=source, slab_name=slab_name, fixed_bottom_layers=fixed_bottom_layers, kspacing=kspacing, queue=queue, submit=False, prepare_potcar=prepare_potcar, prepare_lsf=prepare_lsf, **slab_kwargs)
    rows: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    summary = project.path("generated", "adsorption", "adsorption_summary.csv")
    form = adsorption_form.lower()
    for slab_case in slab_cases:
        def output_flags(structure: Any) -> list[list[bool]] | None:
            flags = slab_case.get("selective_dynamics")
            if sd_policy != "preserve_source" or flags is None:
                return None
            return ([list(map(bool, values)) for values in flags]
                    + [[True, True, True] for _ in range(len(structure) - len(slab_case["structure"]))])

        if form == "dimer":
            orientation_values = [tok for tok in re.split(r"[\s,;]+", orientations.strip()) if tok]
            if orientations.strip().lower() == "all":
                orientation_values = ["flat", "vertical", "tilted"]
            for record in generate_dimer_records(slab_case["structure"], elements[0], elements[1], adsorption_height, bond_length, orientation_values, include_swapped_order, tilt_angle, site_types):
                if slab_kwargs.get('preserve_slab_geometry'):
                    contact = _short_new_adsorption_contact(slab_case['structure'], record['structure'])
                    if contact:
                        errors.append({'site_label':record['target']['site_label'], 'error':contact})
                        continue
                workdir = slab_case["workdir"] / f"two_atoms_dimer_{sanitize_token(elements[0])}_{sanitize_token(elements[1])}" / record["case_name"]
                info = {
                    "task_type": "adsorption.two",
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"]),
                    "parent_source_poscar": str(slab_case["source_poscar"]),
                    **slab_case.get("adsorption_source_metadata", {}),
                    "adsorbate_count": 2,
                    "adsorption_form": "dimer",
                    "elements": elements,
                    "target": record["target"],
                    "lower_element": record["lower_element"],
                    "upper_element": record["upper_element"],
                    "orientation": record["orientation"],
                    "bond_length_A": record["bond_length_A"],
                    "status": "created",
                }
                row = prepare_adsorption_output_package(project, workdir, record["structure"], slab_case["element_order"], fixed_bottom_layers=fixed_bottom_layers, kspacing=kspacing, queue=queue, submit=submit, prepare_potcar=prepare_potcar, prepare_lsf=prepare_lsf, info=info,
                    selective_dynamics_policy=sd_policy, selective_dynamics_override=output_flags(record["structure"]),
                    validation_slab=slab_case["structure"], validation_kind="surface_adsorption",
                    allow_missing_incar=bool(slab_kwargs.get('preserve_slab_geometry')))
                rows.append(row)
                append_adsorption_summary(summary, {"workdir": str(workdir), "parent_mode": slab_case["mode"], "parent_label": slab_case["label"], "adsorbate_count": 2, "adsorption_form": "dimer", "elements": " ".join(elements), "operations": "dimer", "site_label": record["target"].get("site_label"), "status": "created"})
            continue
        operation_choices = parse_operation_choices(operation, 2)
        combos = list(itertools.product(*(expand_operation_choice(op) for op in operation_choices)))
        slab = slab_case["structure"]
        references = {}
        if height_mode == "reference_bond" and any("surface_adsorption" in combo for combo in combos):
            if not reference_poscars:
                raise ValueError("reference_bond height mode requires one or more reference_poscars.")
            for element in dict.fromkeys(elements):
                references[element] = analyze_reference_bond_geometry(
                    reference_poscars, element, substrate_elements_from_slab(slab),
                )
        for combo in combos:
            target_lists: list[list[dict[str, Any]]] = []
            for element, op in zip(elements, combo):
                try:
                    targets = enumerate_operation_targets(slab, op, symprec=symprec, adsorption_height=adsorption_height)
                    if op == "surface_adsorption":
                        targets = _select_adsorption_site_types(targets, site_types)
                        if height_mode != "manual":
                            targets = [variant[0] for target in targets for variant in _collective_height_targets(
                                slab, [target], element, height_mode, adsorption_height,
                                height_sampling_policy, references.get(element),
                            )]
                    target_lists.append(targets)
                except Exception as exc:
                    errors.append({"parent_label": slab_case["label"], "operation": op, "error": str(exc)})
                    target_lists.append([])
            candidates: list[dict[str, Any]] = []
            seen: set[tuple[Any, ...]] = set()
            for target_pair in itertools.product(*target_lists):
                key = tuple(sorted((target_identifier(target_pair[0]), target_identifier(target_pair[1]))))
                if elements[0] == elements[1] and combo[0] == combo[1] and key in seen:
                    continue
                seen.add(key)
                ok, _, rep_distance, distances = precheck_targets(slab_case["structure"], list(target_pair), min_distance=min_distance)
                if not ok:
                    continue
                candidates.append({"targets": list(target_pair), "pair_distance_A": float(rep_distance or 0.0), "pairwise_distances_A": distances, "sort_key": key})
            selected, filter_meta = filter_pair_candidates(candidates, mode=distance_filter, range_min=distance_min, range_max=distance_max, shell_tol=shell_tol)
            for index, candidate in enumerate(selected, start=1):
                structure, reason, rep_distance, distances = build_multi_atom_structure(slab_case["structure"], elements, candidate["targets"], min_distance=min_distance)
                if structure is None:
                    errors.append({"parent_label": slab_case["label"], "reason": reason})
                    continue
                if slab_kwargs.get('preserve_slab_geometry'):
                    contact = _short_new_adsorption_contact(slab_case['structure'], structure)
                    if contact:
                        errors.append({'error':contact})
                        continue
                tags = "__".join(f"a{i+1}_{sanitize_token(elements[i])}_{sanitize_token(candidate['targets'][i]['site_label'])}" for i in range(2))
                workdir = slab_case["workdir"] / f"two_atoms_separate_{sanitize_token(elements[0])}_{sanitize_token(elements[1])}" / f"case_{index:04d}_{tags}"
                info = {
                    "task_type": "adsorption.two",
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"]),
                    "parent_source_poscar": str(slab_case["source_poscar"]),
                    **slab_case.get("adsorption_source_metadata", {}),
                    "adsorbate_count": 2,
                    "adsorption_form": "separate",
                    "elements": elements,
                    "operations": list(combo),
                    "targets": candidate["targets"],
                    "representative_distance_A": rep_distance,
                    "pairwise_distances_A": distances,
                    "minimum_pair_distance_A": min_distance,
                    "height_mode": height_mode,
                    "adsorption_heights_A": [target.get("estimated_adsorption_height_A", adsorption_height)
                                             if op == "surface_adsorption" else None
                                             for op, target in zip(combo, candidate["targets"])],
                    "distance_filter": filter_meta,
                    "status": "created",
                }
                row = prepare_adsorption_output_package(project, workdir, structure, slab_case["element_order"], fixed_bottom_layers=fixed_bottom_layers, kspacing=kspacing, queue=queue, submit=submit, prepare_potcar=prepare_potcar, prepare_lsf=prepare_lsf, info=info,
                    selective_dynamics_policy=sd_policy, selective_dynamics_override=output_flags(structure),
                    validation_slab=slab_case["structure"], validation_kind="surface_adsorption",
                    allow_missing_incar=bool(slab_kwargs.get('preserve_slab_geometry')))
                rows.append(row)
                append_adsorption_summary(summary, {"workdir": str(workdir), "parent_mode": slab_case["mode"], "parent_label": slab_case["label"], "adsorbate_count": 2, "adsorption_form": "separate", "elements": " ".join(elements), "operations": " ".join(combo), "site_label": tags, "status": "created"})
    payload = {"task_type": "adsorption.two", "created": len(rows), "rows": rows, "errors": errors, "summary_csv": str(summary)}
    warning = _record_task_or_warning(project, "adsorption.two", "-".join(elements), "created", parameters=payload, metrics={"created": len(rows), "errors": len(errors)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def create_adsorption_placeholder(project: Project, name: str, note: str) -> dict[str, Any]:
    outdir = project.path("generated", "adsorption", f"TODO_{sanitize_token(name)}")
    outdir.mkdir(parents=True, exist_ok=True)
    payload = {"task_type": "adsorption.placeholder", "name": name, "status": "placeholder_only", "note": note, "workdir": str(outdir)}
    write_workflow_json(outdir / "placeholder.json", payload)
    return payload


def summarize_adsorption_outputs(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    base = resolve_project_path(project, root, default=project.path("generated", "adsorption")) if root else project.path("generated", "adsorption")
    poscars = sorted(str(path) for path in base.glob("**/POSCAR")) if base.is_dir() else []
    case_infos = sorted(str(path) for path in base.glob("**/case_info.json")) if base.is_dir() else []
    summary_csv = base / "adsorption_summary.csv"
    rows: list[dict[str, str]] = []
    if summary_csv.is_file():
        with summary_csv.open("r", newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
    by_form = Counter(row.get("adsorption_form", "") for row in rows)
    payload = {"task_type": "adsorption.summarize", "root": str(base), "poscar_count": len(poscars), "case_info_count": len(case_infos), "summary_csv": str(summary_csv) if summary_csv.is_file() else "", "by_form": dict(by_form), "poscars": poscars}
    write_workflow_json(base / "adsorption_summary.json", payload)
    return payload


def generate_adsorption_placeholder(project: Project, surface_poscar: str | Path, adsorbates: str) -> dict[str, object]:
    return create_adsorption_placeholder(project, "legacy_generate", f"Legacy placeholder kept for compatibility. Requested surface_poscar={surface_poscar}, adsorbates={adsorbates}")
