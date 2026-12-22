"""Plan and append new VASP points to an existing, analyzed bulk scan."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import tempfile
from dataclasses import asdict
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from ..project import Project
from ..scheduler import resolve_lsf_resources
from ..summary import write_workflow_json
from ..vasp import build_potcar, write_kpoints, write_lsf_script
from . import bulk
from .jobs import submit_vasp_workdirs

FOLLOWUP_DECIMALS = 6


class LatticePoint(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    lengths: dict[Literal['a', 'b', 'c'], float]
    origin: Literal['manual', 'fit', 'refinement', 'boundary'] = 'manual'


class FollowupSelection(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    points: list[LatticePoint] = Field(default_factory=list, max_length=100)
    strategy: Literal['manual', 'optimize', 'refine'] = 'manual'
    low_energy_point_count: int = Field(default=5, ge=2, le=20)
    insertions_per_segment: int = Field(default=1, ge=0, le=5)
    boundary_extension_count: int = Field(default=1, ge=0, le=5)
    span: float = Field(default=.01, ge=.000001, le=.25)
    step: float = Field(default=.005, ge=.000001, le=.25)


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding='utf-8'))


def _signature(lattice) -> tuple[float, ...]:
    return tuple(round(float(x), 5) for x in lattice.parameters)


def _scan_context(root: Path):
    _, _, Poscar, _, _ = bulk._require_pymatgen()
    report = root / 'bulk_analysis.json'
    if not report.is_file():
        raise ValueError('请先对这个扫描目录运行 EOS 拟合与扫描分析。')
    analysis = _read_json(report)
    existing = {p.name: p for p in root.iterdir()
                if not p.is_symlink() and (bulk.is_scan_dir(p) or p.name.endswith('_response_fitted') and p.is_dir())}
    rows = [{**row, 'workdir': str(existing[row['directory']])} for row in analysis['results']
            if row.get('directory') in existing]
    crystal, parameters = bulk._scan_fit_metadata(root, rows)
    if not parameters or parameters != bulk.get_independent_parameters(crystal):
        raise ValueError('无法识别这个扫描的独立晶格参数，请检查 scan_info.json。')
    seeds = [row for row in bulk._low_energy_converged(rows, len(rows)) if set(row.get('params') or {}) == set(parameters)
             and not row['directory'].endswith('_fitted') and (Path(row['workdir']) / 'POSCAR').is_file()]
    if not seeds:
        raise ValueError('追加算例至少需要一个有 POSCAR 和能量的已收敛原始扫描点。')
    best = seeds[0]
    source = Path(best['workdir']) / 'POSCAR'
    sample = Poscar.from_file(source).structure
    original = root / 'POSCAR'
    base = (Poscar.from_file(original).structure if original.is_file()
            else bulk.build_scaled_structure_by_params(sample, crystal, {k: 1 / v for k, v in best['params'].items()}))
    if (base.species != sample.species
        or _signature(bulk.build_scaled_structure_by_params(base, crystal, best['params']).lattice) != _signature(sample.lattice)):
        raise ValueError('基准 POSCAR 和扫描标签对应的晶格不一致，无法可靠追加。')
    template = next((Path(row['workdir']) for row in seeds
                     if all((Path(row['workdir']) / name).is_file() for name in ('INCAR', 'KPOINTS'))), None)
    if template is None:
        raise ValueError('已收敛的原始算例中缺少可继承的 INCAR 或 KPOINTS。')
    info = _read_json(root / 'scan_info.json') if (root / 'scan_info.json').is_file() else {}
    return analysis, existing, rows, crystal, parameters, base, best, template, info, original if original.is_file() else source


def _lengths(lattice) -> dict[str, float]:
    return dict(zip('abc', map(float, lattice.abc)))


def _axis_groups(base, axis_scales, symprec):
    _, _, _, SpacegroupAnalyzer, _ = bulk._require_pymatgen()
    analyzer = SpacegroupAnalyzer(base, symprec=symprec)
    rotations = [op.rotation_matrix for op in analyzer.get_symmetry_operations(cartesian=False)]
    groups = [{i} for i in range(3)]
    # A diagonal strain commutes with a fractional rotation when axes
    # coupled by a nonzero rotation entry share the same scale.
    for i in range(3):
        for j in range(i+1, 3):
            if axis_scales[i] == axis_scales[j] or any(abs(r[i,j]) > .5 or abs(r[j,i]) > .5 for r in rotations):
                left = next(group for group in groups if i in group)
                right = next(group for group in groups if j in group)
                if left is not right:
                    left.update(right)
                    groups.remove(right)
    return [tuple('abc'[i] for i in sorted(group)) for group in groups]


def _fitted_scales(analysis, best, rows):
    response = analysis.get('lattice_response_fit') or {}
    if response.get('reliable') and response.get('optimum_scales'):
        return response['optimum_scales']
    eos = analysis.get('eos') or {}
    volumes = [row['metrics']['volume'] for row in rows if row['status'] == 'CONVERGED' and row.get('metrics')]
    if len(best['params']) == 1 and eos.get('success') and volumes and min(volumes) <= eos['v0'] <= max(volumes):
        return {key: value * (eos['v0'] / best['metrics']['volume']) ** (1 / 3) for key, value in best['params'].items()}
    return None


def _suggested_scales(selection, rows, best, center):
    if selection.strategy == 'optimize' and best:
        if len(center) == 1:
            chosen = bulk._ordered_refinement_path(bulk._low_energy_converged(rows, selection.low_energy_point_count))
            for point in bulk._interpolated_scale_points(chosen, selection.insertions_per_segment, decimals=FOLLOWUP_DECIMALS):
                yield point['scale_dict'], 'refinement'
            for point in bulk._boundary_extension_scale_points(
                bulk.classify_best_volume_position(rows), selection.boundary_extension_count, rows, decimals=FOLLOWUP_DECIMALS,
            ):
                yield point['scale_dict'], 'boundary'
        else:
            for point in bulk._multidimensional_refinement_points(
                rows, center, selection.insertions_per_segment, 0, decimals=FOLLOWUP_DECIMALS,
            ):
                yield point['scale_dict'], 'refinement'
            for point in bulk._multidimensional_refinement_points(
                rows, best['params'], 0, selection.boundary_extension_count, decimals=FOLLOWUP_DECIMALS,
            ):
                yield point['scale_dict'], 'boundary'
    elif selection.strategy == 'refine':
        if selection.step > selection.span:
            raise ValueError('加密步长须小于或等于半幅。')
        count = math.floor(selection.span / selection.step + 1e-9)
        if 2 * count * len(center) + 1 > 100:
            raise ValueError('本轮超过 100 个候选点，请增大步长或减小半幅。')
        yield center, 'refinement'
        for key in center:
            for index in range(-count, count + 1):
                if index:
                    yield {**center, key: center[key] + index * selection.step}, 'refinement'


def _label(scales: dict[str, float]) -> str:
    def text(scale):
        before, after = f'{scale:.{FOLLOWUP_DECIMALS}f}'.split('.')
        return before + '.' + after.rstrip('0').ljust(3, '0')

    return '_'.join(f'{key}_{text(value)}' for key, value in sorted(scales.items()))


def _plan(root: Path, selection: FollowupSelection):
    analysis, existing, rows, crystal, parameters, base, best, template, info, reference = _scan_context(root)
    ref = _lengths(base.lattice)
    scale_keys = bulk.lattice_scale_axes(crystal, parameters == ['iso'])
    axis_groups = _axis_groups(base, scale_keys, float((info.get('symmetry') or {}).get('symprec') or .01))
    axes = [group[0] for group in axis_groups]
    basis = dict(zip('abc', scale_keys))

    def expand(scales):
        return {basis[axis]: scales[group[0]] for group in axis_groups for axis in group}

    def compatible(scales):
        return all(len({round(scales[basis[axis]], FOLLOWUP_DECIMALS) for axis in group}) == 1
                   for group in axis_groups)

    def controls(scales):
        return {axis: scales[basis[axis]] for axis in axes}

    planning_rows = [{**row, 'params': controls(row['params'])} for row in rows
                     if set(row.get('params') or {}) == set(parameters) and compatible(row['params'])]
    reduced = len(axes) < len(parameters)
    fitted_original = None if reduced else _fitted_scales(analysis, best, rows)
    fitted = controls(fitted_original) if fitted_original else None
    symmetric_best = bulk.best_calculated_result(planning_rows)
    center = fitted or (symmetric_best['params'] if symmetric_best else dict.fromkeys(axes, 1.0))
    sources = []
    for point in selection.points:
        values = {}
        for group in axis_groups:
            fractions = [point.lengths[axis] / ref[axis] for axis in group if axis in point.lengths]
            if not fractions:
                raise ValueError('每个新增点都须填写当前扫描的独立晶格常数。')
            if not all(math.isclose(value, fractions[0], rel_tol=1e-6) for value in fractions):
                raise ValueError('等价晶轴必须使用同一个缩放比例。')
            values[group[0]] = fractions[0]
        sources.append((point.origin, values))
    if selection.strategy == 'optimize' and fitted:
        sources.append(('fit', fitted))
    sources += [(origin, scales) for scales, origin in _suggested_scales(selection, planning_rows, symmetric_best, center)]
    if len(sources) > 100:
        raise ValueError('每轮最多预览 100 个候选点，请缩小加密范围。')

    _, _, Poscar, _, _ = bulk._require_pymatgen()
    occupied = {}
    if sources:
        for name, folder in existing.items():
            poscar = folder / 'POSCAR'
            if poscar.is_file():
                occupied[_signature(Poscar.from_file(poscar).structure.lattice)] = name
    candidates = []
    for origin, requested in sources:
        scales = {key: round(float(value), FOLLOWUP_DECIMALS) for key, value in expand(requested).items()}
        if any(value <= 0 or not math.isfinite(value) for value in scales.values()):
            raise ValueError('晶格常数必须为正数且能表示为有效扫描倍数。')
        lattice = bulk.build_scaled_structure_by_params(base, crystal, scales).lattice
        label = _label(scales)
        target = root / label
        duplicate = occupied.get(_signature(lattice))
        status = 'existing' if duplicate or target.exists() or target.is_symlink() else 'ready'
        occupied.setdefault(_signature(lattice), label)
        candidates.append({'label': label, 'workdir': str(target), 'scale_dict': scales, 'lengths': _lengths(lattice),
                           'volume': float(lattice.volume), 'status': status, 'duplicate': duplicate, 'origin': origin})
    kspacing = float(info.get('kspacing') or 0) if info.get('bulk_kpoints_mode') == bulk.BULK_KPOINTS_PER_STRUCTURE else 0
    if info.get('bulk_kpoints_mode') == bulk.BULK_KPOINTS_PER_STRUCTURE and not kspacing > 0:
        raise ValueError('此扫描按 K 点间距生成网格，但 scan_info.json 中没有有效间距。')
    potcar = (template / 'POTCAR').is_file()
    result = {'root': str(root), 'axes': axes, 'axis_groups': axis_groups, 'parameters': parameters, 'crystal_system': crystal,
              'symmetry_reduced_parameters': reduced,
              'reference_lengths': ref, 'center_lengths': _lengths(bulk.build_scaled_structure_by_params(base, crystal, expand(center)).lattice),
              'fitted_lengths': _lengths(bulk.build_scaled_structure_by_params(base, crystal, expand(fitted)).lattice) if fitted else None,
              'template': str(template), 'template_has_potcar': potcar, 'kspacing': kspacing,
              'boundary': bulk.classify_best_parameter_boundaries(planning_rows)['boundaries'],
              'rows': candidates, 'ready': sum(row['status'] == 'ready' for row in candidates)}
    if sources:
        files = [root / 'bulk_analysis.json', reference, template / 'INCAR', template / 'KPOINTS']
        if potcar:
            files.append(template / 'POTCAR')
        result['plan_id'] = hashlib.sha256(json.dumps([
            result, [hashlib.sha256(path.read_bytes()).hexdigest() for path in files],
        ], sort_keys=True).encode()).hexdigest()
    return result, base


def preview_bulk_followup(root: str | Path, selection: FollowupSelection) -> dict:
    return _plan(Path(root).resolve(), selection)[0]


def append_bulk_followup(
    project: Project, root: str | Path, selection: FollowupSelection, plan_id: str,
    queue: str | None = None, nodes: float | None = None, cores: int | None = None,
    prepare_potcar: bool = False, prepare_lsf: bool = True, submit: bool = False,
) -> dict:
    """Append reviewed lattice points to the original bulk scan directory."""
    folder = Path(root).resolve()
    plan, base = _plan(folder, selection)
    if plan.get('plan_id') != plan_id:
        raise ValueError('扫描数据或已有目录发生变化，请重新预览新增点。')
    if submit and (not prepare_lsf or not (plan['template_has_potcar'] or prepare_potcar)):
        raise ValueError('提交前需要完整 POTCAR 和 LSF 脚本。')
    _, _, Poscar, _, _ = bulk._require_pymatgen()
    resources = resolve_lsf_resources(project.config, queue, nodes, cores=cores) if prepare_lsf else None
    template = Path(plan['template'])
    for row in plan['rows']:
        if row['status'] != 'ready':
            continue
        target = folder / row['label']
        try:
            with tempfile.TemporaryDirectory(prefix='.bulk-point-', dir=folder) as scratch:
                staged = Path(scratch)
                poscar = staged / 'POSCAR'
                structure = bulk.build_scaled_structure_by_params(base, plan['crystal_system'], row['scale_dict'])
                Poscar(structure).write_file(str(poscar))
                bulk._copy_previous_vasp_inputs(template, staged)
                if plan['kspacing']:
                    write_kpoints(staged, project.config, poscar, profile='bulk_relax_isif2',
                                  kspacing=plan['kspacing'], fixed_kmesh=bulk._kmesh_for_structure(structure, plan['kspacing']),
                                  overwrite=True)
                if prepare_potcar and not (staged / 'POTCAR').is_file():
                    build_potcar(staged, poscar, project.config)
                if prepare_lsf:
                    write_lsf_script(staged, project.config, queue=queue, nodes=nodes, cores=cores)
                write_workflow_json(staged / 'workflow.json',
                                    {**row, 'status': 'created', 'template': str(template), 'plan_id': plan_id})
                if target.exists() or target.is_symlink():
                    row['status'] = 'existing'
                    continue
                staged.rename(target)
                row.update(status='created', input_complete=(target / 'POTCAR').is_file(),
                           lsf_prepared=(target / 'vasp.lsf').is_file())
        except (OSError, ValueError, RuntimeError) as exc:
            row.update(status='existing' if target.exists() else 'generation_failed', error=str(exc))
    created = [row for row in plan['rows'] if row['status'] == 'created']
    if submit and created:
        batch = submit_vasp_workdirs(project, [row['workdir'] for row in created], queue=queue,
                                     nodes=nodes, cores=cores, refresh_lsf=False)
        outcomes = {row['workdir']: row for row in [*batch['submitted'], *batch['skipped']]}
        for row in created:
            row['submission'] = outcomes.get(row['workdir'])
    result = {'task_type': 'bulk.followup', 'root': str(folder), 'rows': plan['rows'],
              'created': len(created),
              'lsf_resources': asdict(resources) if resources else None}
    return result
