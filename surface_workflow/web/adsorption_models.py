"""Build one reviewed batch from an existing slab using the adsorption workflows."""
from __future__ import annotations

import hashlib
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from typing import Literal
from uuid import uuid4

from ase.data import atomic_numbers, covalent_radii
from pymatgen.io.vasp import Poscar

from ..project import Project
from ..summary import write_workflow_json
from ..vasp import build_potcar, read_poscar_elements
from ..workflows.adsorption import (
    generate_collective_adsorption, generate_interlayer_embedding, generate_single_atom_adsorption,
    generate_two_atom_adsorption, parse_adsorbate_elements, write_adsorption_structure_files,
    resolve_slab_supercell_info, serialize_supercell_info,
)
from ..workflows.surface import reorder_structure_by_element_and_z, resolve_project_path, write_layer_visualization_files
from .files import check_public_parts


def finalize_species_groups(project, output, rows, species_order, prepare_potcar):
    """Build each distinct POTCAR once and copy identical bytes to matching cases."""
    groups = {}
    for row in rows:
        poscar = Path(row['poscar'])
        actual = read_poscar_elements(poscar)
        ordered = tuple(symbol for symbol in species_order if symbol in actual)
        if set(ordered) != set(actual):
            raise ValueError('吸附候选出现未声明的元素，请检查来源和生成记录。')
        if tuple(actual) != ordered:
            parsed = Poscar.from_file(str(poscar), check_for_potcar=False)
            structure, flags = reorder_structure_by_element_and_z(parsed.structure, list(ordered), parsed.selective_dynamics)
            write_adsorption_structure_files(poscar.parent, structure, selective_dynamics=flags)
            write_layer_visualization_files(poscar.parent, structure, flags or [[True] * 3 for _ in structure])
        groups.setdefault(ordered, []).append(row)

    report = []
    if not groups:
        return report
    with TemporaryDirectory(prefix='.potcar-', dir=output) as stage:
        for order, matching in groups.items():
            potcar = None
            digest = None
            issue = None
            if prepare_potcar:
                try:
                    potcar = build_potcar(stage, matching[0]['poscar'], project.config)
                    digest = hashlib.sha256(potcar.read_bytes()).hexdigest()
                except (ValueError, OSError) as exc:
                    potcar, issue = None, str(exc)
            group = f'P{len(report) + 1:02d}'
            status = 'assembled' if potcar else 'unavailable' if prepare_potcar else 'not_requested'
            for row in matching:
                folder = Path(row['workdir'])
                if potcar:
                    shutil.copyfile(potcar, folder / 'POTCAR')
                row.update(species_order=list(order), potcar_group=group, potcar_status=status, potcar_sha256=digest)
                write_workflow_json(folder / 'case_info.json', row)
            report.append(dict(id=group, species_order=list(order), cases=len(matching),
                               status=status, sha256=digest, error=issue))
    return report


def generate_adsorption_models(
    project: Project, source: str | Path,
    model: Literal['single', 'collective', 'pair', 'dimer', 'substitution', 'interstitial'] = 'single',
    adsorbate_element: str = 'H', second_element: str | None = None,
    site_types: list[Literal['top', 'bridge', 'fcc_hollow', 'hcp_hollow', 'hollow']] | None = None,
    height_mode: Literal['radius_scan', 'manual', 'reference_bond'] = 'radius_scan',
    adsorption_height: float = 2.0, height_sampling_policy: Literal['recommended', 'scan'] = 'recommended',
    reference_poscars: list[str | Path] | None = None,
    coverage_templates: list[Literal['2x2', 'sqrt3xsqrt3_R30']] | None = None,
    coverage_values: list[float | str] | None = None, repeat_cells: list[tuple[int, int]] | None = None,
    coverage_range: tuple[float, float, float] | None = None, allow_large_output: bool = False,
    substitution_layers: list[Literal['first_layer', 'second_layer']] | None = None,
    substitution_element: str | None = None, min_distance: float | None = None,
    bond_length: float = 1.5, orientations: list[Literal['vertical', 'flat', 'tilted']] | None = None,
    tilt_angle: float = 45.0, include_swapped_order: bool = False,
    selective_dynamics_policy: Literal['preserve_source', 'bottom_layers'] = 'preserve_source',
    fixed_bottom_layers: int = 0, supercell: tuple[int, int] | None = None, prepare_potcar: bool = True,
    supercell_mode: Literal['none', 'diagonal', 'matrix2d', 'named_surface_cell'] = 'none',
    diagonal: tuple[int, int] | None = None,
    matrix2d: tuple[tuple[int, int], tuple[int, int]] | None = None,
    named_choice: str | None = None,
) -> dict:
    """Generate separate adsorption candidates on a selected POSCAR or CONTCAR slab."""
    slab = resolve_project_path(project, source).resolve()
    check_public_parts(slab.parts)
    if not slab.is_file() or not (slab.name.upper().startswith(('POSCAR', 'CONTCAR')) or slab.suffix.lower() == '.vasp'):
        raise ValueError('请选择一个表面 POSCAR 或 CONTCAR 文件。')
    elements = parse_adsorbate_elements(adsorbate_element, 1)
    if model in ('pair', 'dimer'):
        elements += parse_adsorbate_elements(second_element or elements[0], 1)
    if min_distance is None:
        min_distance = (0.70 * sum(float(covalent_radii[atomic_numbers[element]]) for element in elements)
                        if model == 'pair' else 1.0)
    if model in ('single', 'collective', 'pair') and height_mode == 'reference_bond' and not reference_poscars:
        raise ValueError('参考键长模式需要至少一个已知吸附几何的 POSCAR 或 CONTCAR。')
    if adsorption_height <= 0 or min_distance <= 0 or bond_length <= 0 or not 0 < tilt_angle < 90:
        raise ValueError('高度、间距和键长须大于零，倾角须在 0° 与 90° 之间。')
    if fixed_bottom_layers < 0 or (supercell and not all(1 <= value <= 20 for value in supercell)):
        raise ValueError('固定底层数须非负，扩胞倍数须为 1–20。')
    if model == 'collective' and site_types and 'hollow' in site_types:
        raise ValueError('集体吸附请选择一种确定的等价 hollow 类型。')

    if supercell is not None:
        if supercell_mode != 'none' or any(value is not None for value in (diagonal, matrix2d, named_choice)):
            raise ValueError('请只使用一套衬底超胞参数。')
        supercell_mode, diagonal = 'diagonal', supercell
    if supercell_mode == 'diagonal' and (diagonal is None or len(diagonal) != 2 or min(diagonal) < 1):
        raise ValueError('沿 a、b 的超胞复制倍数须为正整数。')
    source_structure = Poscar.from_file(str(slab), check_for_potcar=False).structure
    supercell_info = resolve_slab_supercell_info(
        source_structure, mode=supercell_mode, diagonal=diagonal, matrix2d=matrix2d, named_choice=named_choice,
    )
    substrate = dict(
        supercell=serialize_supercell_info(supercell_info),
        atom_count=len(source_structure) * supercell_info['determinant'],
        selective_dynamics_policy=selective_dynamics_policy,
        fixed_bottom_layers=fixed_bottom_layers if selective_dynamics_policy == 'bottom_layers' else None,
    )
    order = list(dict.fromkeys(read_poscar_elements(slab) + elements))
    batch = f'{model}_{uuid4().hex[:12]}'
    output = project.path('generated', 'adsorption', 'models', batch).resolve()
    if not output.is_relative_to(project.root):
        output = (project.root / 'adsorption_models' / batch).resolve()
        if not output.is_relative_to(project.root):
            raise ValueError('吸附构型的编辑输出目录必须位于当前项目中。')
    common = dict(project=project, mode='slab', source=slab, selective_dynamics_policy=selective_dynamics_policy,
                  fixed_bottom_layers=fixed_bottom_layers, supercell_info=supercell_info,
                  preserve_slab_geometry=True, slab_output_root=output, case_element_order=order,
                  prepare_base_package=False, prepare_potcar=False, prepare_lsf=False, submit=False)
    heights = dict(height_mode=height_mode, adsorption_height=adsorption_height,
                   height_sampling_policy=height_sampling_policy, reference_poscars=reference_poscars)
    if model in ('single', 'substitution'):
        result = generate_single_atom_adsorption(**common, **heights, adsorbate_element=elements[0],
            operation='substitution' if model == 'substitution' else 'surface_adsorption', site_types=site_types,
            substitution_layers=substitution_layers or ['first_layer', 'second_layer'], substitution_element=substitution_element)
    elif model == 'collective':
        result = generate_collective_adsorption(**common, **heights, adsorbate_element=elements[0],
            site_types=site_types or ['top'], coverage_templates=coverage_templates or
            (['2x2'] if not (repeat_cells or coverage_values or coverage_range) else None), repeat_cells=repeat_cells,
            coverage_values=coverage_values, coverage_range=coverage_range, allow_large_output=allow_large_output,
            output_root=output)
    elif model in ('pair', 'dimer'):
        result = generate_two_atom_adsorption(**common, adsorbate_elements=' '.join(elements),
            adsorption_form='dimer' if model == 'dimer' else 'separate', site_types=site_types,
            **heights, orientations=' '.join(orientations or ['vertical']),
            bond_length=bond_length, tilt_angle=tilt_angle, include_swapped_order=include_swapped_order,
            min_distance=min_distance)
    else:
        result = generate_interlayer_embedding(**common, embedded_element=elements[0], layer_pair='top_second',
            embedding_mode='void_far', n_embedded_atoms=1, max_output_structures=3)
    rows = result['rows']
    for row in rows:
        row['substrate'] = substrate
    groups = finalize_species_groups(project, output, rows, order, prepare_potcar)
    payload = dict(result, task_type='adsorption.web_models', model=model, source=str(slab), output_root=str(output),
                   fixed_bottom_layers=fixed_bottom_layers, substrate=substrate, potcar_groups=groups, rows=rows)
    output.mkdir(parents=True, exist_ok=True)
    write_workflow_json(output / 'adsorption_models.json', payload)
    return payload
