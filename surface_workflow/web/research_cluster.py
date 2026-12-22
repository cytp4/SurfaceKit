"""Small ideal cluster seeds and rigid placement on a saved slab. No job or project I/O."""

from __future__ import annotations

from typing import Literal
import math

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from .research_bulk import encode_cell, has_extra_data, read_cell


class Source(BaseModel):
    model_config = ConfigDict(extra='forbid')
    task: str = Field(pattern='^[a-f0-9]{32}$')
    version: int = Field(ge=1)
    digest: str = Field(pattern='^[a-f0-9]{64}$')


class Cluster(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    count: int = Field(default=4, ge=2, le=6)
    shape: Literal['all', 'chain', 'ring', 'solid'] = 'all'
    edge: float = Field(default=2.2, ge=0.5, le=5)
    angle: float = Field(default=0, ge=-360, le=360)
    source: Source | None = None


def shapes(n):
    result = {'chain': '二聚体' if n == 2 else '直链'}
    if n >= 3:
        result['ring'] = {3: '正三角形', 4: '正方形', 5: '正五边形', 6: '正六边形'}[n]
    if n >= 4:
        result['solid'] = {4: '正四面体', 5: '三角双锥', 6: '正八面体'}[n]
    return result


def geometry(n, shape, edge):
    """Unit edges. For a tetrahedron a triangular face is parallel to the substrate."""
    if shape not in shapes(n):
        raise ValueError('原子数与几何构型不匹配，请重新选择。')
    if shape == 'chain':
        xyz = np.zeros((n, 3))
        xyz[:, 0] = np.arange(n)
    elif shape == 'solid' and n == 6:
        xyz = np.vstack([np.eye(3), -np.eye(3)]) / math.sqrt(2)
    else:
        count = n if shape == 'ring' else 3
        angles = 2 * np.pi * np.arange(count) / count
        xyz = np.column_stack((np.cos(angles), np.sin(angles), np.zeros(count))) / (
            2 * np.sin(np.pi / count)
        )
        if shape == 'solid':
            height = math.sqrt(2 / 3)
            xyz = np.vstack([xyz, [0, 0, height]])
            if n == 5:
                xyz = np.vstack([xyz, [0, 0, -height]])
    return (xyz - xyz.mean(axis=0)) * edge


def isolated(symbols, coords, vacuum):
    from pymatgen.core import Lattice, Structure

    size = float(np.ptp(coords, axis=0).max() + vacuum)
    xyz = coords - (coords.max(axis=0) + coords.min(axis=0)) / 2 + size / 2
    return Structure(Lattice.cubic(size), symbols, xyz, coords_are_cartesian=True)


def demo():
    return encode_cell(isolated(['P'] * 4, geometry(4, 'solid', 2.2), 15))


def _saved(raw):
    doc, cell = read_cell(raw)
    if not 2 <= len(cell) <= 6 or has_extra_data(doc):
        raise ValueError('请选择 2 至 6 个原子的自由团簇，且不含非零速度或附加数据。')
    if doc.selective and any(not all(a.flags) for a in doc.ordered()):
        raise ValueError('团簇包含固定自由度，请先在独立分支中核对并解除约束。')
    xyz = cell.cart_coords
    # Do not join fragments across a periodic boundary or change an optimized geometry.
    if (
        not np.allclose(cell.lattice.matrix, np.diag(cell.lattice.abc), atol=1e-6)
        or min(np.array(cell.lattice.abc) - np.ptp(xyz, axis=0)) < 5
    ):
        raise ValueError('请将完整的团簇放在同一个正交晶胞内，并预留真空。')
    return [s.specie.symbol for s in cell], xyz - xyz.mean(axis=0)


def _place(slab, symbols, coords, spec):
    opts = spec.cluster
    angle = math.radians(opts.angle)
    cs, sn = math.cos(angle), math.sin(angle)
    xyz = coords @ np.array([[cs, sn, 0], [-sn, cs, 0], [0, 0, 1]])
    xyz += np.asarray(spec.seed) @ slab.lattice.matrix[:2]
    xyz[:, 2] += slab.cart_coords[:, 2].max() + spec.height - xyz[:, 2].min()
    lattice = slab.lattice
    if xyz[:, 2].max() >= lattice.c or lattice.c - xyz[:, 2].max() + slab.cart_coords[:, 2].min() < 5:
        raise ValueError('团簇超出晶胞或剩余真空不足 5 Å，请增加衬底真空或降低放置高度。')
    frac = lattice.get_fractional_coords(xyz)
    distance = float(lattice.get_all_distances(frac, slab.frac_coords).min())
    reason = '' if distance + 1e-8 >= spec.minimum else '团簇与衬底距离过小，请调整高度或位置。'
    # Check translated copies separately from the bonds inside this cluster.
    for point in xyz:
        images = lattice.get_points_in_sphere(frac, point, spec.minimum)
        if any(np.any(shift) and gap + 1e-8 < spec.minimum for _, gap, _, shift in images):
            reason = '相邻晶胞中的团簇距离过小，请扩大面内超胞或旋转团簇。'
            break
    result = slab.copy()
    props = {'selective_dynamics': [True] * 3} if 'selective_dynamics' in slab.site_properties else None
    for symbol, pos in zip(symbols, frac):
        result.append(symbol, pos, properties=props)
    order = list(dict.fromkeys(s.specie.symbol for s in result))
    result = result.get_sorted_structure(key=lambda s: order.index(s.specie.symbol))
    return result, dict(
        positions=frac[:, :2].tolist(),
        added=len(symbols),
        labels=symbols,
        slab_distance=distance,
        blocked=reason,
    )


def generate(cell, spec, source_raw):
    from pymatgen.core import Element
    from .research_models import _candidate, check_slab

    opts = spec.cluster
    if not opts:
        raise ValueError('请填写团簇设置。')
    supported = spec.kind == 'supported'
    if supported:
        check_slab(cell)
    if opts.source:
        if not supported or source_raw is None:
            raise ValueError('请选择可用的自由团簇版本。')
        symbols, coords = _saved(source_raw)
        options = [('saved', '已保存构型', coords)]
    else:
        if not Element.is_valid_symbol(spec.element):
            raise ValueError('请填写有效的元素符号，如 P 或 Ag。')
        symbols = [spec.element] * opts.count
        names = shapes(opts.count)
        if opts.shape != 'all' and opts.shape not in names:
            raise ValueError('该原子数没有对应构型。')
        options = [
            (key, name, geometry(opts.count, key, opts.edge))
            for key, name in reversed(names.items())
            if opts.shape in ('all', key)
        ]
    formula = ''.join(
        s + (str(symbols.count(s)) if symbols.count(s) > 1 else '') for s in dict.fromkeys(symbols)
    )
    models = []
    for i, (key, name, coords) in enumerate(options, 1):
        distances = np.linalg.norm(coords[:, None] - coords[None, :], axis=2)
        shortest = float(distances[np.triu_indices(len(coords), 1)].min())
        if shortest < 0.5 - 1e-8:
            raise ValueError('团簇原子重叠，请核对来源坐标。')
        if supported:
            out, details = _place(cell, symbols, coords, spec)
        else:
            out = isolated(symbols, coords, spec.vacuum)
            details = dict(
                box=out.lattice.a, clearance=float(out.lattice.a - np.ptp(out.cart_coords, axis=0).max())
            )
        title = formula + ' · ' + name + (' · 表面' if supported else '')
        models.append(
            _candidate(
                out, title, i, shape=key, cluster_formula=formula, internal_distance=shortest, **details
            )
        )
    return dict(element=formula if supported else None), models
