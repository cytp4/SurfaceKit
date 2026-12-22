"""Pure, reproducible slab and adsorbate candidates for the research workspace."""

from __future__ import annotations

import hashlib
import json
import math
from typing import Annotated, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, model_validator

from .. import symmetry2d as plane
from ..vasp import analyze_vacuum_axis_for_structure
from ..workflows import adsorption, surface
from ..workflows.results import EV_A2_TO_J_M2, _bulk_scale_for_surface
from . import research_symmetry, research_cluster
from .research_bulk import encode_cell, has_extra_data, read_cell

Axis = Annotated[int, Field(ge=-12, le=12)]
Repeat = Annotated[int, Field(ge=1, le=10)]
Fraction = Annotated[float, Field(ge=0, le=1)]


class ModelSpec(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    kind: Literal['slab', 'layers', 'vacuum', 'sites', 'symmetry', 'patterns', 'cluster', 'supported']
    cluster: research_cluster.Cluster | None = None
    pattern: research_symmetry.Pattern | None = None
    hkl: tuple[Axis, Axis, Axis] = (1, 1, 1)
    basis: Literal['conventional', 'input'] = 'conventional'
    layers: int = Field(default=4, ge=2, le=64)
    fixed: int = Field(default=2, ge=0, le=63)
    vacuum: float = Field(default=12, ge=6, le=100)
    repeat: tuple[Repeat, Repeat] = (2, 2)
    termination: int = Field(default=1, ge=1)
    values: list[float] = Field(default_factory=list, max_length=16)
    element: str = Field(default='P', min_length=1, max_length=3)
    height: float = Field(default=2, gt=0, le=30)
    scope: Literal['all', 'top', 'layers'] = 'all'
    depth: int = Field(default=2, ge=1, le=64)
    tolerance: float = Field(default=0.05, gt=0, le=0.5)
    seed: tuple[Fraction, Fraction] = (0.0, 0.0)
    group: str = Field(default='', max_length=12)
    minimum: float = Field(default=1.5, gt=0, le=10)

    @model_validator(mode='before')
    @classmethod
    def default_cluster_clearance(cls, data):
        if isinstance(data, dict) and data.get('kind') in ('cluster', 'supported') and 'vacuum' not in data:
            return {**data, 'vacuum': 15}
        return data


def composition(cell):
    return {el.symbol: int(n) for el, n in cell.composition.items()}


def checksum(raw):
    return hashlib.sha256(raw).hexdigest()


def area(cell):
    return float(np.linalg.norm(np.cross(*cell.lattice.matrix[:2])))


def check_slab(cell):
    lat = cell.lattice.matrix
    if (
        np.max(np.abs(lat[:2, 2])) > 1e-6
        or np.max(np.abs(lat[2, :2])) > 1e-6
        or lat[2, 2] <= 0
        or np.linalg.det(lat) <= 0
    ):
        raise ValueError('请使用 a、b 在 xy 平面且 c 沿 +z 的表面结构。')
    try:
        vacuum = analyze_vacuum_axis_for_structure(cell)
    except ValueError as exc:
        raise ValueError('未识别出清晰的真空层，请先切割表面或核对真空厚度。') from exc
    if vacuum['vacuum_axis'] != 2 or not math.isclose(
        lat[2, 2] - np.ptp(cell.cart_coords[:, 2]), vacuum['vacuum_gap_A'], abs_tol=1e-5
    ):
        raise ValueError('请将完整薄膜放在同一晶胞内，真空沿 c 轴跨越晶胞边界。')


def _candidate(cell, title, point, **meta):
    if len(cell) > 4096:
        raise ValueError('单个预览超过 4096 个原子，请减小扩胞或层数。')
    raw = encode_cell(cell)
    z = cell.cart_coords[:, 2]
    flags = cell.site_properties.get('selective_dynamics')
    row = dict(
        title=title,
        point=point,
        atoms=len(cell),
        formula=cell.composition.formula.replace(' ', ''),
        area=area(cell),
        gap=float(cell.lattice.c - np.ptp(z)),
        thickness=float(np.ptp(z)),
        layers=surface.assign_layer_indices_by_z(cell)[1],
        composition=composition(cell),
        fixed=sum(not any(v) for v in flags) if flags is not None else 0,
        digest=checksum(raw),
        **meta,
    )
    return row, raw


def _series(spec):
    if len(spec.values) < 3 or sorted(set(spec.values)) != spec.values:
        raise ValueError('扫描需要 3 至 16 个严格递增的数值。')
    return spec.values


def _slabs(cell, order, spec):
    if math.gcd(*spec.hkl) != 1:
        raise ValueError('请填写互质的非零晶面指数，例如 1 1 1 或 1 0 0。')
    try:
        analyze_vacuum_axis_for_structure(cell)
    except ValueError:
        pass
    else:
        raise ValueError('输入似乎已有真空层，请选择切面前的体相版本。')
    if spec.basis == 'conventional':
        cell, _, _ = surface.standardize_bulk_structure(cell)
    counts = [spec.layers] if spec.kind == 'slab' else _series(spec)
    if any(not float(n).is_integer() or not 2 <= n <= 64 or n <= spec.fixed for n in counts):
        raise ValueError('层数须为 2 至 64 的整数，并至少保留一个可弛豫层。')
    terms = surface.get_termination_candidates(cell, spec.hkl, vacuum=spec.vacuum)
    if spec.termination > len(terms):
        raise ValueError('该晶面没有所选终止面，请重新选择。')
    term = terms[spec.termination - 1]
    a, b = spec.repeat
    models = []
    for n in map(int, counts):
        try:
            cut = surface.make_single_slab(cell, spec.hkl, n, term['shift'], spec.vacuum)
        except surface.SlabLayerCountError as exc:
            raise ValueError(f'当前终止面无法精确构造 {n} 层，请调整层数。') from exc
        if len(cut) * a * b > 4096:
            raise ValueError('扩胞后超过 4096 个原子，请减小层数或扩胞倍数。')
        cut = surface.apply_surface_supercell_2d_matrix(cut, [[a, 0], [0, b]])
        cut = surface.orthogonalize_slab_cell_and_set_vacuum(cut, spec.vacuum, spec.vacuum / 2)
        flags = surface.get_selective_dynamics_flags(cut, spec.fixed)
        cut, flags = surface.reorder_structure_by_element_and_z(cut, order, flags)
        if spec.fixed:
            cut.add_site_property('selective_dynamics', flags)
        if surface.assign_layer_indices_by_z(cut)[1] != n:
            raise ValueError('扩胞后层数不符，请核对晶面与终止面。')
        title = '(' + ' '.join(map(str, spec.hkl)) + f') · T{spec.termination} · {n} 层 · {a}×{b}'
        models.append(
            _candidate(
                cut,
                title,
                n,
                shift=term['shift'],
                top=surface.get_surface_layer_formula(cut),
                bottom=surface.get_surface_layer_formula(cut, 'bottom'),
            )
        )
    return dict(terms=terms), models


def _gaps(cell, spec):
    from pymatgen.core import Structure

    models = []
    for gap in _series(spec):
        if not 6 <= gap <= 100:
            raise ValueError('真空厚度需在 6 至 100 Å 之间。')
        coords = cell.cart_coords.copy()
        coords[:, 2] += gap / 2 - min(coords[:, 2])
        lattice = cell.lattice.matrix.copy()
        lattice[2, 2] = float(np.ptp(coords[:, 2])) + gap
        out = Structure(
            lattice, cell.species, coords, coords_are_cartesian=True, site_properties=cell.site_properties
        )
        models.append(_candidate(out, f'真空 {gap:g} Å', gap))
    return {}, models


def _decorate(cell, element, positions, spec, title, point):
    top = float(max(cell.cart_coords[:, 2]))
    z = top + spec.height
    if z >= cell.lattice.c or cell.lattice.c - np.ptp(cell.cart_coords[:, 2]) - spec.height < 5:
        raise ValueError('吸附高度超出晶胞或剩余真空不足 5 Å，请增加真空厚度。')
    candidate = cell.copy()
    flags = 'selective_dynamics' in cell.site_properties
    # Include copies of the new atom in neighbouring cells, even for a single seed.
    distance = min(cell.lattice.get_lll_reduced_lattice().abc)
    for xy in positions:
        frac = [float(x % 1) for x in xy] + [z / cell.lattice.c]
        distance = min(
            distance, float(candidate.lattice.get_all_distances([frac], candidate.frac_coords).min())
        )
        candidate.append(element, frac, properties={'selective_dynamics': [True] * 3} if flags else None)
    # Same-element adsorption must not split a POSCAR species into two groups.
    order = list(dict.fromkeys(s.specie.symbol for s in candidate))
    candidate = candidate.get_sorted_structure(key=lambda site: order.index(site.specie.symbol))
    reason = '' if distance >= spec.minimum else f'最近距离 {distance:.3f} Å 小于设定下限。'
    return _candidate(
        candidate,
        title,
        point,
        positions=positions,
        added=len(positions),
        distance=distance,
        blocked=reason,
    )


def _sites(cell, element, spec):
    names = {
        'ontop': '顶位',
        'bridge': '桥位',
        'fcc_hollow': 'FCC 三重空心位',
        'hcp_hollow': 'HCP 三重空心位',
        'hollow': '空心位',
    }
    targets = adsorption.enumerate_surface_adsorption_targets(cell, spec.height)
    # Keep the site family order stable when lattice optimization changes finder order.
    order = {label: i for i, label in enumerate(names)}
    targets.sort(key=lambda t: (order.get(t['site_label'], len(order)), t['frac_coord'][:2]))
    models = []
    for i, t in enumerate(targets, 1):
        label = names.get(t['site_label'], t['site_label'])
        xy = [float(x % 1) for x in t['frac_coord'][:2]]
        models.append(_decorate(cell, element, [xy], spec, f'{element} · {label} {i:02d}', i))
    if not models:
        raise ValueError('未找到吸附位点，请检查表面结构。')
    return {}, models


def _symmetry(cell, element, spec):
    report = plane.analyze_structure(
        cell,
        scope=spec.scope,
        top_layers=spec.depth,
        xy_tolerance_A=spec.tolerance,
        z_tolerance_A=spec.tolerance,
    )
    group = spec.group or report['recommended_group']
    if group not in report['confirmed_groups']:
        raise ValueError('所选平面群不在当前结构的验证结果中，请重新识别。')
    row = next(r for r in report['candidate_results'] if r['group'] == group)
    ops = plane.transform_ops_for_result(group, row, report['lattice']['angle_tag'])
    positions = plane.unique_orbit(spec.seed, ops)
    info = dict(
        group=group,
        groups=report['confirmed_groups'],
        recommended=report['recommended_group'],
        operations=len(ops),
        selected=len(report['selection']['indices']),
        residual=float(row['max_residual_A']),
        polygon=plane.compact_asu_polygon(cell.lattice, ops),
    )
    return info, [_decorate(cell, element, positions, spec, f'{group} · {len(positions)} 个 {element}', 1)]


def generate(raw, spec, source_raw=None):
    doc, cell = read_cell(raw)
    if has_extra_data(doc):
        raise ValueError('请先核对输入中的非零速度或附加数据，使用纯结构进行建模。')
    order = [g['symbol'] for g in doc.groups]
    if spec.kind in ('cluster', 'supported'):
        info, models = research_cluster.generate(cell, spec, source_raw)
    elif spec.kind in ('slab', 'layers'):
        if doc.selective and any(not all(a.flags) for a in doc.ordered()):
            raise ValueError('体相包含固定自由度，切面会改变原子对应关系，请先在分支中核对约束。')
        info, models = _slabs(cell, order, spec)
    else:
        check_slab(cell)
        if spec.kind == 'patterns':
            info, models = research_symmetry.generate(cell, spec)
        elif spec.kind == 'vacuum':
            info, models = _gaps(cell, spec)
        else:
            try:
                element = adsorption.normalize_element(spec.element)
            except (KeyError, ValueError) as exc:
                raise ValueError('请输入有效的吸附元素符号。') from exc
            info, models = (_sites if spec.kind == 'sites' else _symmetry)(cell, element, spec)
            info['element'] = element
    fingerprint = checksum(
        json.dumps(
            [checksum(raw), spec.model_dump(), [m['digest'] for m, _ in models]], sort_keys=True
        ).encode()
    )
    return dict(**info, fingerprint=fingerprint, rows=[m for m, _ in models]), [b for _, b in models]


def scene(raw):
    doc, cell = read_cell(raw)
    return dict(
        cell=cell.lattice.matrix.tolist(),
        sites=[
            [s.specie.symbol, *map(float, s.coords), bool(a.flags and not any(a.flags))]
            for s, a in zip(cell, doc.ordered())
        ],
    )


def bulk_reference(v):
    ref = v.get('reference')
    if not ref or ref.get('composition'):
        return ref
    # 0.2.4 stored the full, unreduced formula and atom count.
    import re

    parts = re.findall(r'([A-Z][a-z]?)([0-9]*)', ref.get('formula', ''))
    counts = {el: int(n or 1) for el, n in parts}
    if (
        not counts
        or len(counts) != len(parts)
        or sum(counts.values()) != ref.get('atoms')
        or min(counts.values()) < 1
        or ''.join(el + n for el, n in parts) != ref['formula']
    ):
        return None
    return dict(ref, composition=counts)


def surface_energy(cell, energy, ref, incar, guide):
    if not ref or not ref.get('composition'):
        return dict(reason='未关联可核验的体相参考能。请从保存体相静态参考能的版本切面。')
    if _bulk_scale_for_surface(ref['composition'], composition(cell))[0] is None:
        return dict(reason='元素配比与体相不同，不能直接计算双面平均表面能。')
    if ref['potcar'] != [r['sha256'] for r in guide['rows']]:
        return dict(reason='赝势与体相参考不同，未计算表面能。')

    def value(text, key):
        return next(
            (
                line.partition('=')[2].strip()
                for line in text.splitlines()
                if line.partition('=')[0].strip() == key
            ),
            None,
        )

    if not value(incar, 'ENCUT') or value(ref['incar'], 'ENCUT') != value(incar, 'ENCUT'):
        return dict(reason='ENCUT 与体相参考不一致。')
    for key in ('ISPIN', 'GGA', 'METAGGA', 'LDAU', 'LDAUU', 'LHFCALC', 'IVDW'):
        if value(incar, key) != value(ref['incar'], key):
            return dict(reason=f'{key} 与体相参考不一致，未计算表面能。')
    differences = [
        key
        for key in ('ISMEAR', 'SIGMA', 'LREAL', 'PREC', 'EDIFF')
        if value(incar, key) != value(ref['incar'], key)
    ]
    gamma = (energy - len(cell) * ref['per_atom']) / (2 * area(cell))
    result = dict(gamma=gamma * EV_A2_TO_J_M2, area=area(cell), bulk_run=ref['run'])
    if differences:
        result['warning'] = '、'.join(differences) + ' 与体相参考不同，请核对能量可比性。'
    return result


def select(info, raws, req):
    if info['fingerprint'] != req.model_digest:
        raise ValueError('候选结构已变化，请重新预览。')
    if not req.choices or len(set(req.choices)) != len(req.choices) or max(req.choices) >= len(raws):
        raise ValueError('请选择有效且不重复的候选。')
    selected = []
    for i in sorted(req.choices):
        row = info['rows'][i]
        if row.get('blocked'):
            raise ValueError(row['blocked'])
        selected.append((row, raws[i]))
    return selected


def save_models(root, records, task, v, req, info, raws):
    import uuid
    from .research import _snapshot

    if req.expected != task['revision']:
        raise ValueError('研究记录已在其他窗口更新，请刷新。')
    selected = select(info, raws, req)
    if not req.branches and len(selected) != 1:
        raise ValueError('保存为版本时只能选择一个候选。')
    created = []
    for row, raw in selected:
        dest = task
        if req.branches:
            ident = uuid.uuid4().hex
            dest = dict(
                id=ident,
                parent=task['id'],
                name=row['title'],
                note='',
                status='active',
                favorite=False,
                revision=0,
                versions=[],
            )
            records[ident] = dest
        _snapshot(
            root,
            dest,
            edited=raw,
            previous=v,
            event='model',
            origin=dict(id=task['id'], version=v['number']),
        )
        new = dest['versions'][-1]
        new.update(
            title=row['title'],
            model_kind=(
                'adsorption'
                if req.spec.kind in ('sites', 'symmetry', 'patterns')
                or (req.spec.kind == 'vacuum' and v.get('model_kind') == 'adsorption')
                else 'surface'
            ),
            model_info=dict(
                spec=req.spec.model_dump(),
                source_digest=v['digest'],
                row=row,
                group=info.get('group'),
                element=info.get('element'),
                fingerprint=info['fingerprint'],
            ),
        )
        if req.spec.kind in ('cluster', 'supported'):
            new['cluster_settings'] = dict(spec=req.spec.model_dump(), shape=row['shape'])
            new['model_kind'] = 'cluster' if req.spec.kind == 'cluster' else 'adsorption'
            if req.spec.kind == 'cluster':
                new.update(reference=None, surface_point=None, pattern_settings=None)
        if req.spec.kind == 'patterns':
            new['pattern_settings'] = dict(spec=req.spec.model_dump(), source_digest=v['digest'])
            new['model_info']['analysis'] = {
                k: info[k]
                for k in (
                    'parent',
                    'group',
                    'orientation',
                    'origin',
                    'fraction',
                    'operations',
                    'operation_version',
                    'stats',
                    'top_count',
                )
                if k in info
            }
        dest.update(revision=dest['revision'] + 1, updated=new['created'])
        if req.branches:
            dest.update(created=new['created'])
            created.append(dest)
    return dict(item=task, branches=created)


def analyze_series(record, energies, tolerance):
    kind = record['spec']['kind']
    rows = []
    previous = None
    streak = 0
    for case, (_, energy) in zip(record['cases'], energies):
        value = delta = None
        if energy is not None:
            if kind == 'layers' and record.get('bulk'):
                value = (
                    (energy - case['atoms'] * record['bulk']['per_atom'])
                    * EV_A2_TO_J_M2
                    / (2 * case['area'])
                )
            elif kind == 'vacuum':
                value = energy * EV_A2_TO_J_M2 / (2 * case['area'])
            elif kind in ('sites', 'patterns'):
                value = energy
        if previous is not None and value is not None and kind not in ('sites', 'patterns'):
            delta = abs(value - previous) * 1000
        previous = value
        passed = delta is not None and (delta <= tolerance or math.isclose(delta, tolerance, abs_tol=1e-9))
        streak = streak + 1 if passed else 0
        rows.append(
            dict(
                point=case['point'],
                energy=energy,
                delta=delta,
                passed=passed,
                gamma=value if kind == 'layers' else None,
            )
        )
    complete = all(r['energy'] is not None for r in rows)
    if kind in ('sites', 'patterns') and complete:
        best = min(r['energy'] for r in rows)
        for row in rows:
            row['relative'] = row['energy'] - best
            if record.get('clean') and record.get('chemical') is not None:
                row['adsorption'] = row['energy'] - record['clean']['energy'] - record['chemical']
    return dict(
        rows=rows,
        complete=complete,
        tolerance=tolerance,
        converged=complete and streak >= 2,
        recommended=rows[-1 - streak]['point'] if complete and streak >= 2 else None,
    )
