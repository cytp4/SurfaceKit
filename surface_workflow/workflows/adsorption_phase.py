"""Relative surface grand potentials for one neutral adsorbate and a common slab."""

from __future__ import annotations

import math
import numpy as np

from .surface_energy_reporting import minimum_regions


def phase_lines(energies, counts, area, faces, mu0, lower, upper):
    """Index 0 is the bare slab. Energies in eV, area of one face in Å²."""
    if (
        len(energies) != len(counts)
        or len(counts) < 2
        or counts[0] != 0
        or any(not isinstance(n, int) or n <= 0 for n in counts[1:])
    ):
        raise ValueError('请选择清洁表面和至少一个含吸附原子的构型。')
    if (
        faces not in (1, 2)
        or area <= 0
        or not all(math.isfinite(x) for x in (*energies, area, mu0, lower, upper))
    ):
        raise ValueError('表面积、能量或受影响面数无效。')
    if upper - lower < 1e-6 or upper > 0:
        raise ValueError('请设置递增的 Δμ 范围，上限不超过 0，跨度至少 0.000001 eV。')
    lines = []
    for i, (energy, n) in enumerate(zip(energies, counts)):
        formation = energy - energies[0] - n * mu0
        lines.append(
            dict(
                index=i,
                count=n,
                adsorption=formation / n if n else None,
                intercept=formation / (area * faces),
                slope=-n / (area * faces),
            )
        )
    # Only endpoints are needed. The classic routine solves all affine intersections.
    endpoints = np.array([lower, upper])
    values = np.array([[line['intercept'] + x * line['slope'] for line in lines] for x in endpoints])
    if not np.isfinite(values).all():
        raise ValueError('能量超出有效范围。')
    spans = minimum_regions(
        endpoints,
        values,
        np.ones(2, dtype=bool),
        [dict(structure_id=i, workdir='') for i in range(len(lines))],
    )
    regions = [
        dict(left=s['delta_mu_min_ev'], right=s['delta_mu_max_ev'], winners=s['structure_ids'])
        for s in spans
    ]
    # Keep endpoint-only and three-way ties, even if a line has no stable interval.
    boundaries = []
    for x in [s['left'] for s in regions] + [upper]:
        y = [line['intercept'] + x * line['slope'] for line in lines]
        best = min(y)
        boundaries.append(dict(x=x, winners=[i for i, v in enumerate(y) if v - best <= 1e-10]))
    return dict(
        area=area,
        faces=faces,
        mu0=mu0,
        lower=lower,
        upper=upper,
        lines=lines,
        regions=regions,
        boundaries=boundaries,
    )
