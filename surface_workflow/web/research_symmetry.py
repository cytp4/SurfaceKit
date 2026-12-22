"""Version-bound wallpaper analysis and finite occupation searches, with no project writes."""

from __future__ import annotations
import hashlib
import json
import math
from typing import Annotated, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field
from .. import symmetry2d as plane
from ..workflows import adsorption, symmetry as classic

Unit = Annotated[float, Field(ge=0, le=1)]
Symbol = Annotated[str, Field(pattern=r'^[A-Z][a-z]?$')]
Count = Annotated[int, Field(ge=1, le=48)]
FAMILIES = {
    'top': '顶位',
    'bridge': '桥位',
    'fcc_hollow': 'FCC 空心位',
    'hcp_hollow': 'HCP 空心位',
    'hollow': '空心位',
}
SPECIAL = {
    'rotation_center': '旋转中心',
    'mirror_line': '镜线',
    'glide_line': '滑移线',
    'asu_boundary': '单元边界',
}


class Pattern(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    mode: Literal['surface', 'direct'] = 'surface'
    subgroup: str = Field(default='', max_length=12)
    internal: bool = False
    z_tolerance: float = Field(default=0.05, gt=0, le=0.5)
    layer_tolerance: float = Field(default=0.2, gt=0, le=1)
    elements: list[Symbol] = Field(default_factory=list, max_length=24)
    pool: Literal['physical', 'grid', 'special', 'custom'] = 'physical'
    families: list[str] = Field(default_factory=lambda: list(FAMILIES), max_length=5)
    spacing: float = Field(default=2, ge=0.3, le=50)
    seeds: list[tuple[Unit, Unit]] = Field(default_factory=list, max_length=64)
    allowed: list[Annotated[str, Field(pattern='^[a-f0-9]{16}$')]] = Field(
        default_factory=list, max_length=256
    )
    composition: dict[Symbol, Count] = Field(default_factory=lambda: {'P': 1}, min_length=1, max_length=5)
    heights: dict[Symbol, Annotated[float, Field(gt=0, le=30)]] = Field(default_factory=dict, max_length=5)
    occupancy: Literal['atoms', 'orbit'] = 'atoms'
    pair_minimum: float = Field(default=1.8, gt=0, le=20)
    limit: int = Field(default=12, ge=1, le=48)
    dedup: bool = True


def _context(cell, spec):
    p = spec.pattern
    if not p:
        raise ValueError('缺少对称性与吸附设置。')
    if len(cell) > 4096:
        raise ValueError('超过 4096 个衬底原子，请先使用较小晶胞分析。')
    if p.mode == 'direct':
        ops = plane.input_cell_operations('p1', cell.lattice)
        return (
            dict(group='p1', origin=[0, 0], operations=1, polygon=[[0, 0], [1, 0], [1, 1], [0, 1]]),
            ops,
            None,
        )
    if set(p.elements) - {s.specie.symbol for s in cell}:
        raise ValueError('分析元素不在当前结构中，请重新选择。')
    args = dict(
        scope=spec.scope,
        top_layers=spec.depth,
        elements=p.elements,
        xy_tolerance_A=spec.tolerance,
        z_tolerance_A=p.z_tolerance,
        layer_tolerance_A=p.layer_tolerance,
    )
    try:
        report = plane.analyze_structure(cell, **args)
    except ValueError as exc:
        raise ValueError('无法识别平面群，请核对所选层和元素。') from exc
    parent = spec.group or report['recommended_group']
    if parent not in report['confirmed_groups']:
        raise ValueError('当前结构未验证所选母群，请切回自动识别。')
    row = next(r for r in report['candidate_results'] if r['group'] == parent)
    origin = row['origin_frac']
    subs = plane.same_cell_subgroups(parent, cell.lattice, origin, row['orientation_name'])
    group = p.subgroup or parent
    sub = next((r for r in subs if r['group'] == group), None)
    if not sub:
        raise ValueError('当前母群与原点下没有此同晶胞子群。')
    orient = sub['basis_orientation']
    translations = report['translation_cosets'] if p.internal else [[0.0, 0.0]]
    embedding = dict(
        origin_frac=origin,
        translation_cosets=translations,
        orientation=dict(plane.equivalent_basis_orientations(cell.lattice))[orient],
    )
    ops = plane.transform_ops_for_result(group, embedding, report['lattice']['angle_tag'])
    if len(ops) > 384:
        raise ValueError('内部平移过多，请使用输入晶胞周期或更小的晶胞。')
    audit = plane.validate_operation_set(cell, ops, **args)
    if not audit['confirmed']:
        raise ValueError('目标子群未能通过当前原子层验证。')
    polygon = plane.compact_asu_polygon(cell.lattice, ops)
    fraction = plane.polygon_area(polygon)
    if not math.isclose(fraction * len(ops), 1, abs_tol=1e-5):
        raise ValueError('不对称单元面积校验失败，请调整周期或容差。')
    info = dict(
        parent=parent,
        group=group,
        groups=report['confirmed_groups'],
        recommended=report['recommended_group'],
        subgroups=subs,
        origin=origin,
        orientation=orient,
        operations=len(ops),
        selected=len(report['selection']['indices']),
        translations=report['translation_cosets'],
        residual=audit['max_residual_A'],
        rms=audit['rms_residual_A'],
        polygon=polygon,
        fragments=plane.asu_display_fragments(polygon),
        fraction=fraction,
        lattice=report['lattice'],
        operation_version=report['operation_set_version'],
        checks=[
            dict(group=r['group'], confirmed=r['confirmed'], count=r['operation_count'])
            for r in report['candidate_results']
        ],
        symbols=plane.symmetry_elements(ops),
        transforms=[dict(name=o.name, matrix=o.M.tolist(), offset=o.t.tolist()) for o in ops],
    )
    return info, ops, report


def _uv(xy):
    return tuple(round(float(v) % 1, 8) % 1 for v in xy[:2])


def _pool(cell, spec, info, ops):
    p = spec.pattern
    if p.pool == 'physical':
        if not p.families or set(p.families) - FAMILIES.keys():
            raise ValueError('请至少选择一种有效的物理位点。')
        targets = adsorption.enumerate_full_surface_adsorption_targets(cell, spec.height)
        seeds = [
            (FAMILIES[t['site_label']], _uv(t['frac_coord']))
            for t in targets
            if t['site_label'] in p.families
        ]
    elif p.pool == 'custom':
        if not p.seeds:
            raise ValueError('请逐行输入 u 和 v。')
        seeds = [('自定义', _uv(v)) for v in p.seeds]
    else:
        if cell.lattice.a * cell.lattice.b / p.spacing**2 > 1024:
            raise ValueError('网格太密，请增加间距。')
        if p.pool == 'grid':
            grid, details = classic._lattice_aligned_grid(
                cell.lattice, p.spacing, info['origin'], plane.lattice_geometry(cell.lattice)['family']
            )
            info['grid'] = details['grid_divisions']
            seeds = [('网格', _uv(r['frac_coord'])) for r in grid]
        else:
            rows = plane.fixed_spacing_special_points(cell.lattice, info['polygon'], ops, p.spacing)
            seeds = [(SPECIAL[r['position_class']], _uv(r['frac_coord'])) for r in rows]
    if len(seeds) > 1024:
        raise ValueError('原始位点超过 1024 个，请缩小晶胞或筛选类型。')
    pool = []
    used = set()
    by_family = {}
    for family, xy in seeds:
        by_family.setdefault(family, []).append(xy)
    rejected = 0
    for family, xy in sorted(seeds):
        if tuple(round(v, 6) % 1 for v in xy) in used:
            continue
        points = sorted(set(_uv(v) for v in plane.unique_orbit(xy, ops)))
        if p.pool == 'physical':
            # Never silently turn an FCC hollow into an HCP site on the opposite stack.
            dist = plane._periodic_xy_distance_matrix(cell.lattice, points, by_family[family])
            if np.max(dist.min(axis=1)) > spec.tolerance:
                rejected += 1
                continue
        used.update(tuple(round(v, 6) % 1 for v in uv) for uv in points)
        key = hashlib.sha256(json.dumps([family, points]).encode()).hexdigest()[:16]
        pool.append(dict(key=key, family=family, xy=xy, points=points, size=len(points)))
    if len(pool) > 256:
        raise ValueError('候选轨道超过 256 组，请调整间距或筛选类型。')
    info.update(pool=pool, rejected=rejected, seed_count=len(seeds))
    return pool


def inspect(raw, spec, include_pool=False):
    from .research_models import read_cell, check_slab, scene

    _, cell = read_cell(raw)
    check_slab(cell)
    info, ops, _ = _context(cell, spec)
    if include_pool:
        _pool(cell, spec, info, ops)
        if set(spec.pattern.allowed) - {r['key'] for r in info['pool']}:
            raise ValueError('所选轨道已变化，请更新候选点。')
    info['scene'] = scene(raw)
    return info


def _dedup_ops(cell, report, spec):
    p = spec.pattern
    identity = plane.input_cell_operations('p1', cell.lattice)
    if not p.dedup:
        return identity
    # Deduplication always refers to the whole substrate. Respect layer-dependent constraints.
    flags = cell.site_properties.get('selective_dynamics')
    if flags is not None:
        layers = plane.surface_atom_selection(cell, 'all')['layers']
        if any(len({tuple(flags[i]) for i in layer}) > 1 for layer in layers) or any(
            len(set(f)) > 1 for f in flags
        ):
            return identity
    if not report or spec.scope != 'all' or p.elements or spec.tolerance > 1e-4 or p.z_tolerance > 1e-4:
        report = plane.analyze_structure(cell, scope='all', xy_tolerance_A=1e-4, z_tolerance_A=1e-4)
    return plane.transform_ops_for_result(
        report['recommended_group'], report['recommended_result'], report['lattice']['angle_tag']
    )


def _assignments(pool, composition, orbit, stats):
    labels = list(composition)

    # Same-species choices are strictly increasing. Different species can exchange sites.
    def visit(k, remaining, start, taken):
        stats['nodes'] += 1
        if stats['nodes'] > 30000:
            stats['truncated'] = True
            return
        if not remaining:
            if k + 1 == len(labels):
                yield taken
            else:
                yield from visit(k + 1, composition[labels[k + 1]], 0, taken)
            return
        for i in range(start, len(pool)):
            if stats['truncated']:
                return
            need = pool[i]['size']
            if i not in taken and ((orbit and need <= 48) or need <= remaining):
                yield from visit(k, 0 if orbit else remaining - need, i + 1, {**taken, i: labels[k]})

    yield from visit(0, composition[labels[0]], 0, {})


def generate(cell, spec):
    from .research_models import _candidate

    info, ops, report = _context(cell, spec)
    p = spec.pattern
    if p.occupancy == 'orbit' and (len(p.composition) != 1 or list(p.composition.values()) != [1]):
        raise ValueError('单轨道模式只接受一种元素，数量由等价位点决定。')
    from pymatgen.core import Element

    if any(not Element.is_valid_symbol(s) for s in p.composition) or sum(p.composition.values()) > 48:
        raise ValueError('请核对元素符号，新增原子总数不能超过 48。')
    if p.heights.keys() - p.composition.keys():
        raise ValueError('单独设置高度的元素必须参与吸附。')
    top = float(max(cell.cart_coords[:, 2]))
    heights = {el: p.heights.get(el, spec.height) for el in p.composition}
    z = top + max(heights.values())
    if z >= cell.lattice.c or cell.lattice.c - np.ptp(cell.cart_coords[:, 2]) - max(heights.values()) < 5:
        raise ValueError('放置高度超出晶胞或剩余真空不足 5 Å。')
    pool = _pool(cell, spec, info, ops)
    if p.allowed:
        selected = set(p.allowed)
        if selected - {r['key'] for r in pool}:
            raise ValueError('候选点已变化，请重新选择。')
        pool = [r for r in pool if r['key'] in selected]
    if p.occupancy == 'orbit' and any(r['size'] > 48 for r in pool):
        raise ValueError('存在超过 48 个点的轨道，请先筛选轨道或降低对称性。')
    if not pool:
        raise ValueError('没有匹配的位点，请调整位点类型、子群或周期。')
    dedup = _dedup_ops(cell, report, spec)
    stats = dict(nodes=0, tried=0, too_close=0, duplicates=0, truncated=False, dedup_ops=len(dedup))
    models = []
    seen = set()
    top_count = len(
        plane.surface_atom_selection(cell, 'top', layer_tolerance_A=p.layer_tolerance)['indices']
    )
    self_distance = min(cell.lattice.get_lll_reduced_lattice().abc)
    # Use the POSCAR lattice metric for all adsorbate and substrate distances.
    for chosen in _assignments(pool, p.composition, p.occupancy == 'orbit', stats):
        if len(models) >= p.limit or stats['tried'] >= 3000:
            stats['truncated'] = True
            break
        stats['tried'] += 1
        pairs = [
            (el, xy)
            for el in p.composition
            for i, label in chosen.items()
            if el == label
            for xy in pool[i]['points']
        ]
        elements = [s for s, _ in pairs]
        positions = [xy for _, xy in pairs]
        frac = [[u, v, (top + heights[el]) / cell.lattice.c] for el, (u, v) in pairs]
        slab_d = float(cell.lattice.get_all_distances(frac, cell.frac_coords).min())
        pair = cell.lattice.get_all_distances(frac, frac)
        np.fill_diagonal(pair, self_distance)
        pair_d = float(pair.min())
        if pair_d + 1e-8 < p.pair_minimum or slab_d + 1e-8 < spec.minimum:
            stats['too_close'] += 1
            continue
        key = classic._canonical_decoration_fingerprint(
            cell.lattice, [dict(frac_coord=f) for f in frac], elements, dedup, fractional_digits=6
        )
        if key in seen:
            stats['duplicates'] += 1
            continue
        seen.add(key)
        out = cell.copy()
        props = {'selective_dynamics': [True] * 3} if 'selective_dynamics' in cell.site_properties else None
        for el, f in zip(elements, frac):
            out.append(el, f, properties=props)
        order = list(dict.fromkeys(s.specie.symbol for s in out))
        out = out.get_sorted_structure(key=lambda s: order.index(s.specie.symbol))
        formula = ''.join(el + str(elements.count(el)) for el in p.composition)
        n = len(models) + 1
        title = f"{formula} · {info['group'] if p.mode=='surface' else '吸附'} · {n:02d}"
        models.append(
            _candidate(
                out,
                title,
                n,
                positions=positions,
                labels=elements,
                heights=heights,
                added=len(pairs),
                coverage=len(pairs) / top_count,
                orbit_keys=list(pool[i]['key'] for i in chosen),
                distance=min(slab_d, pair_d),
                slab_distance=slab_d,
                pair_distance=pair_d,
            )
        )
    if not models:
        if stats['truncated']:
            raise ValueError('达到搜索上限，尚未找到构型。请缩小位点范围。')
        if not stats['tried']:
            raise ValueError('当前轨道的原子数与目标不符。请调整数量、降低对称性或采用单轨道模式。')
        raise ValueError('所有组合都未通过间距检查，请核对高度与距离限制。')
    info.update(stats=stats, element=' / '.join(p.composition), top_count=top_count)
    return info, models
