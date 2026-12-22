"""Construct a POSCAR in memory on the local gateway, before a task exists."""

from __future__ import annotations

import base64
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from .research_bulk import encode_cell

Vector = tuple[float, float, float]


def lattice_references():
    # ASE annotates this table as Ashcroft & Mermin. Do not reinterpret
    # 'cubic' entries with an unspecified basis as simple cubic.
    from ase import __version__
    from ase.data import chemical_symbols, reference_states

    rows = {}
    for element, entry in zip(chemical_symbols, reference_states):
        if not entry or entry.get('symmetry') not in ('fcc', 'bcc', 'sc', 'diamond', 'hcp'):
            continue
        if not entry.get('a'):
            continue
        row = dict(lattice=entry['symmetry'], a=entry['a'])
        if row['lattice'] == 'hcp':
            if not entry.get('c/a'):
                continue
            row.update(ratio=entry['c/a'], c=round(entry['a'] * entry['c/a'], 6))
        rows[element] = row
    return dict(version=__version__, rows=rows)


class Site(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    element: str = Field(max_length=8)
    xyz: Vector


class CrystalInput(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    lattice: Literal['fcc', 'bcc', 'sc', 'hcp', 'diamond', 'custom']
    element: str = Field(default='', max_length=8)
    reference: bool = False
    parameters: tuple[float, float, float, float, float, float] | None = None
    a: float | None = None
    c: float | None = None
    vectors: tuple[Vector, Vector, Vector] | None = None
    coordinates: Literal['direct', 'cartesian'] = 'direct'
    sites: list[Site] = Field(default_factory=list, max_length=256)


def build_crystal(spec: CrystalInput) -> dict:
    import numpy as np
    from ase.build import bulk
    from pymatgen.core import Element, Structure

    def symbol(value):
        name = value.strip().capitalize()
        if not Element.is_valid_symbol(name):
            raise ValueError('请填写有效的元素符号，例如 Ag、P。')
        return name

    if spec.lattice == 'custom':
        if not spec.sites or bool(spec.parameters) == bool(spec.vectors):
            raise ValueError('请选择一种晶胞输入方式，并填写至少一个原子。')
        if spec.parameters:
            from ase.geometry import cellpar_to_cell

            if not all(0.1 <= x <= 1000 for x in spec.parameters[:3]):
                raise ValueError('晶格常数须在 0.1 至 1000 Å 之间。')
            angles = sorted(spec.parameters[3:])
            if (angles[0] <= 0 or angles[-1] >= 180 or sum(angles) >= 360
                    or angles[0] + angles[1] <= angles[2]):
                raise ValueError('晶胞夹角无法构成三维晶胞，请检查 α、β、γ。')
            try:
                vectors = cellpar_to_cell(spec.parameters)
            except (AssertionError, ValueError, FloatingPointError):
                raise ValueError('晶胞夹角无效。') from None
        else:
            vectors = np.array(spec.vectors)
        if np.max(np.abs(vectors)) > 1000 or np.linalg.det(vectors) <= 1e-6:
            raise ValueError('晶格矢量需要构成右手系，体积须大于零，分量不能超过 1000 Å。')
        if np.linalg.cond(vectors) > 1000:
            raise ValueError('晶胞过于狭长或接近共面，请核对晶格矢量。')
        coords = np.array([site.xyz for site in spec.sites])
        if np.max(np.abs(coords)) > 10000:
            raise ValueError('原子坐标过大，请核对坐标及单位。')
        elements = [symbol(s.element) for s in spec.sites]
        cell = Structure(vectors, elements, coords, coords_are_cartesian=spec.coordinates == 'cartesian')
        # Compare fractional positions modulo lattice translations without moving the atoms.
        frac = cell.frac_coords
        for i in range(1, len(cell)):
            delta = frac[:i] - frac[i]
            if np.any(np.linalg.norm((delta - np.rint(delta)) @ vectors, axis=1) < 1e-5):
                raise ValueError(f'第 {i+1} 个原子与之前的原子重合，请检查周期边界和坐标。')
        order = list(dict.fromkeys(elements))
        cell = cell.get_sorted_structure(key=lambda s: order.index(s.specie.symbol))
        label = '自定义晶胞 · ' + ('分数坐标' if spec.coordinates == 'direct' else '笛卡尔坐标')
    else:
        el = symbol(spec.element)
        hexagonal = spec.lattice == 'hcp'
        if any(x is None or not 0.1 <= x <= 1000 for x in ([spec.a, spec.c] if hexagonal else [spec.a])):
            raise ValueError('晶格常数须在 0.1 至 1000 Å 之间。')
        atoms = bulk(el, spec.lattice, a=spec.a, c=spec.c if hexagonal else None, cubic=not hexagonal)
        cell = Structure(atoms.cell.array, atoms.get_chemical_symbols(), atoms.get_scaled_positions())
        label = f'{el} {spec.lattice.upper()} · a={spec.a:g}' + (f' c={spec.c:g}' if hexagonal else '') + ' Å'
        if spec.reference:
            table = lattice_references()
            row = table['rows'].get(el)
            if (not row or row['lattice'] != spec.lattice or row['a'] != spec.a
                    or (hexagonal and row['c'] != spec.c)):
                raise ValueError('参考值与输入不符，请重新选用或手动输入。')
            label += ' · ASE ' + table['version'] + ' 参考值'
    raw = encode_cell(cell)
    # Keep the existing upload protocol so installed remote workers can preview and save it.
    return dict(kind='upload', path=f'从零建结构 · {label}.vasp', data=base64.b64encode(raw).decode())
