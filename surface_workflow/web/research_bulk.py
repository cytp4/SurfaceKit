"""Bulk transformations on saved structures, without mutating the project or the source."""

from __future__ import annotations

import hashlib
import math

from ..workflows import bulk
from .editor_backend.poscar import PoscarDocument, number


def read_cell(raw):
    from pymatgen.core import Structure

    doc = PoscarDocument(raw, 'POSCAR')
    atoms = list(doc.ordered())
    properties = {'selective_dynamics': [a.flags for a in atoms]} if doc.selective else {}
    structure = Structure(
        doc.cell,
        [doc.symbol(a) for a in atoms],
        [a.pos for a in atoms],
        coords_are_cartesian=True,
        site_properties=properties,
    )
    return doc, structure


def encode_cell(structure):
    from pymatgen.io.vasp import Poscar

    return (
        Poscar(
            structure,
            selective_dynamics=structure.site_properties.get('selective_dynamics'),
            sort_structure=False,
        )
        .get_str(direct=True, significant_figures=16)
        .encode()
    )


def has_extra_data(doc):
    # Relaxed CONTCAR files commonly include a placeholder block of zero velocities.
    if doc.tail_kind == 'velocities':
        return any(number(x) != 0 for row in doc.velocity_rows.values() for x in row.split()[:3])
    return doc.tail_kind != 'blank'


def analyze(raw, symprec):
    doc, base = read_cell(raw)
    cells = {}
    info = bulk.analyze_structure_object(base, symprec=symprec, _cells=cells, include_bonds=False)
    reason = ''
    if doc.selective and any(not all(a.flags) for a in doc.ordered()):
        reason = '存在固定自由度，标准化可能改变原子对应关系。请先在独立分支核对并解除约束。'
    elif has_extra_data(doc):
        reason = '结构含速度或其他附加数据。请先核对并导入纯结构，再转换晶胞。'
    elif info['symmetry_warning']:
        reason = '空间群识别失败，请核对输入和对称性容差。'
    rows = {}
    converted = {}
    order = [g['symbol'] for g in doc.groups]
    for key, cell in cells.items():
        if key != 'input':
            # Standardization can reorder elements. Preserve the user's POTCAR order.
            cell = cell.get_sorted_structure(key=lambda site: order.index(site.specie.symbol))
            if cell.composition.fractional_composition != base.composition.fractional_composition:
                raise ValueError('标准化前后元素比例发生变化，请核对结构。')
        encoded = raw if key == 'input' else encode_cell(cell)
        converted[key] = encoded
        rows[key] = {**bulk.structure_cell_details(cell), 'digest': hashlib.sha256(encoded).hexdigest()}
    result = {
        key: info[key] for key in ('space_group_symbol', 'space_group_number', 'crystal_system', 'symprec')
    }
    return dict(**result, cells=rows, blocked=reason), converted


def scaled(base, factor):
    return bulk.build_scaled_structure_by_params(base, 'isotropic', {'iso': factor})


def scan_plan(raw, factors, mesh):
    if len(factors) < 5 or factors != sorted(set(factors)):
        raise ValueError('EOS 需要至少 5 个严格递增的晶格倍率。')
    doc, base = read_cell(raw)
    if has_extra_data(doc):
        raise ValueError('结构含速度或其他附加数据。请先核对并导入纯结构，再缩放晶格。')
    fixed = mesh['kmesh']
    if mesh['mode'] == 'bulk':
        fixed = bulk.estimate_bulk_scan_fixed_kmesh(
            base, 'isotropic', [('', {'iso': s}) for s in factors], mesh['kspacing']
        )
    return base, list(fixed)


def static_structure_matches(folder, report):
    # Reject a stale relaxation accidentally mixed into a static directory.
    if report.get('structure_source') != 'CONTCAR':
        return not (folder / 'CONTCAR').is_file() or not (folder / 'CONTCAR').stat().st_size
    import numpy as np

    try:
        _, initial = read_cell((folder / 'POSCAR').read_bytes())
        _, final = read_cell((folder / 'CONTCAR').read_bytes())
    except (ValueError, OSError):
        return False
    if initial.species != final.species or not np.allclose(
        initial.lattice.matrix, final.lattice.matrix, atol=1e-6, rtol=0
    ):
        return False
    delta = initial.frac_coords - final.frac_coords
    return bool(np.allclose(delta, np.rint(delta), atol=1e-6, rtol=0))


def fit_eos(record, energies):
    """Only interpolate complete scans. Never mix fitted and measured energies."""
    from pymatgen.analysis.eos import EOSError

    volumes = [case['volume'] for case in record['cases']]
    if any(e is None or not math.isfinite(e) for e in energies):
        return dict(message='有测试点缺少可用的收敛能量，暂不拟合。')
    if min(energies) in (energies[0], energies[-1]):
        return dict(message='最低能量在扫描边界，请扩大扫描范围后再拟合。')
    try:
        fit = bulk.fit_birch_murnaghan(volumes, energies)
        v0, e0, b0, b1 = map(float, (fit.v0, fit.e0, fit.b0_GPa, fit.b1))
        if not all(map(math.isfinite, (v0, e0, b0, b1))) or not volumes[0] < v0 < volumes[-1] or b0 <= 0:
            return dict(message='拟合极小值超出扫描区间或体模量无效，请检查采样。')
        scale = (v0 / record['base_volume']) ** (1 / 3)
        grid = [volumes[0] + (volumes[-1] - volumes[0]) * i / 100 for i in range(101)]
        curve = [[x, float(fit.func(x))] for x in grid]
        rmse = math.sqrt(
            sum((float(fit.func(v)) - e) ** 2 for v, e in zip(volumes, energies)) / len(volumes)
        )
        if not math.isfinite(rmse) or not all(math.isfinite(e) for _, e in curve):
            raise ValueError('invalid fit')
    except (ArithmeticError, ValueError, RuntimeError, TypeError, EOSError):
        # Pymatgen raises its own EOSError when the initial parabola is out of bounds.
        return dict(message='无法稳定拟合 Birch–Murnaghan 曲线，请检查能量或调整扫描范围。')
    return dict(
        v0=v0,
        e0=e0,
        b0=b0,
        b1=b1,
        scale=scale,
        lengths=[scale * x for x in record['base_lengths']],
        rmse=rmse * 1000 / record['atoms'],
        curve=curve,
    )
