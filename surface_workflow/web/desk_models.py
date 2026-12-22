"""Rebuild desk models from their original input, without creating a research task."""
from typing import Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from ..vasp import analyze_vacuum_axis_for_structure
from ..workflows.surface import assign_layer_indices_by_z
from .research_bulk import encode_cell, has_extra_data, read_cell
from .research_models import Axis, ModelSpec, Repeat, check_slab, checksum, generate


class DeskInput(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)


class Cut(DeskInput):
    hkl: tuple[Axis, Axis, Axis] = (1, 1, 1)
    basis: Literal['conventional', 'input'] = 'conventional'
    layers: int = Field(default=3, ge=2, le=64)
    fixed: int = Field(default=1, ge=0, le=63)
    vacuum: float = Field(default=12, ge=6, le=100)
    repeat: tuple[Repeat, Repeat] = (2, 2)
    termination: int = Field(default=1, ge=1)


class SiteQuery(DeskInput):
    element: str = Field(min_length=1, max_length=3)
    height: float = Field(gt=0, le=30)
    minimum: float = Field(gt=0, le=10)


class SiteChoice(SiteQuery):
    digest: str = Field(pattern='^[a-f0-9]{64}$')


class DeskPlan(DeskInput):
    base: str = Field(pattern='^[a-f0-9]{64}$')
    cut: Cut | None = None
    keep: int | None = Field(default=None, ge=2, le=64)
    site: SiteChoice | None = None


def describe_geometry(cell, kind=None, trace=None, digest=None):
    if kind == 'cluster':
        return dict(kind='cluster')
    try:
        analyze_vacuum_axis_for_structure(cell)
    except ValueError:
        return dict(kind='unknown' if kind in ('surface', 'adsorption') else 'bulk')
    try:
        check_slab(cell)
    except ValueError as exc:
        return dict(kind='unknown', reason=str(exc))
    layers = assign_layer_indices_by_z(cell)[1]
    if kind == 'adsorption':
        # The adatom is not a substrate layer. Do not infer the count after manual edits.
        model = (trace or {}).get('desk_model', {})
        layers = model.get('layers') if model.get('site', {}).get('digest') == digest else None
    return dict(kind='adsorption' if kind == 'adsorption' else 'slab',
                layers=layers,
                gap=float(cell.lattice.c - np.ptp(cell.cart_coords[:, 2])))


def _checked(raw):
    doc, cell = read_cell(raw)
    if has_extra_data(doc):
        raise ValueError('请先核对速度和附加数据，再使用纯结构建模。')
    groups = [g['symbol'] for g in doc.groups]
    if len(set(groups)) != len(groups):
        raise ValueError('同元素存在多个 POSCAR 分组，请先核对赝势分组后再建模。')
    return cell


def _trim(raw, keep):
    from pymatgen.core import Structure

    cell = _checked(raw)
    check_slab(cell)
    mapping, count = assign_layer_indices_by_z(cell)
    if keep >= count:
        raise ValueError('只可从底部减层。增加层数请从原体相重新切面。')
    gap = cell.lattice.c - np.ptp(cell.cart_coords[:, 2])
    cell.remove_sites([i for i, layer in mapping.items() if layer <= count - keep])
    coords = cell.cart_coords.copy()
    coords[:, 2] += gap / 2 - min(coords[:, 2])
    matrix = cell.lattice.matrix.copy()
    matrix[2, 2] = gap + np.ptp(coords[:, 2])
    cut = Structure(matrix, cell.species, coords, coords_are_cartesian=True,
                    site_properties=cell.site_properties)
    check_slab(cut)
    return encode_cell(cut)


def candidates(raw, query):
    _checked(raw)
    spec = ModelSpec(kind='sites', **query.model_dump(include={'element', 'height', 'minimum'}))
    return generate(raw, spec)


def derive(raw, plan, previous, trace):
    if checksum(raw) != plan.base:
        raise ValueError('原结构已变化，请重新预览后建模。')
    if previous.get('model_kind') in ('adsorption', 'cluster'):
        raise ValueError('请从体相或清洁表面开始，避免重复添加吸附原子。')
    if plan.cut and plan.keep is not None:
        raise ValueError('切面和减层不能同时使用。')
    if not (plan.cut or plan.keep or plan.site):
        raise ValueError('请先选择建模操作。')
    label = trace['label']
    details = dict(plan=plan.model_dump(exclude_none=True))
    if plan.cut:
        _checked(raw)
        info, (raw,) = generate(raw, ModelSpec(kind='slab', **plan.cut.model_dump()))
        row = info['rows'][0]
        label += ' · ' + row['title']
        details.update(terms=info['terms'], shift=row['shift'])
    elif plan.keep:
        raw = _trim(raw, plan.keep)
        label += f' · 保留上部 {plan.keep} 层'
    substrate = read_cell(raw)[1]
    check_slab(substrate)
    details.update(substrate=checksum(raw), layers=assign_layer_indices_by_z(substrate)[1])
    if plan.site:
        info, models = candidates(raw, plan.site)
        for row, candidate in zip(info['rows'], models):
            if row['digest'] == plan.site.digest:
                if row['blocked']:
                    raise ValueError(row['blocked'])
                details.update(site=row, element=info['element'])
                label += ' · ' + row['title']
                raw = candidate
                break
        else:
            raise ValueError('吸附候选已变化，请重新识别位点。')
    trace = {**trace, 'label': label, 'desk_model': details}
    trace.pop('run', None)
    inherited = {key: previous[key] for key in ('settings', 'potcar', 'template', 'origin')
                 if previous.get(key) is not None}
    inherited['model_kind'] = 'adsorption' if plan.site else 'surface'
    return raw, inherited, trace
