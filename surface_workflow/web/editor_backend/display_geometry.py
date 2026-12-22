"""Periodic copies, geometric bonds and cell outlines for the editor display."""

from itertools import product
import math

from ase.data import atomic_numbers, covalent_radii
from ase.geometry import find_mic
from ase.neighborlist import neighbor_list
import numpy as np

from ...vasp import VACUUM_DOMINANCE_A, VACUUM_MIN_GAP_A


ATOM_LIMIT = 200_000
BOND_LIMIT = 400_000


def display_repeat(value):
    if type(value) is int and value in (1, 3):
        value = [value, value, 1]
    if (not isinstance(value, list) or len(value) != 3
            or any(type(n) is not int or not 1 <= n <= 12 for n in value)):
        raise ValueError('a、b、c 方向的显示倍数须为 1–12 的整数')
    return value


def display_motif(atoms, options, editing_pbc):
    cell = np.asarray(atoms.cell)
    inverse = np.linalg.inv(cell)
    fractional = atoms.positions @ inverse
    wrapped = np.sort(fractional % 1.0, axis=0)
    gaps = np.diff(np.vstack((wrapped, wrapped[:1] + 1)), axis=0)
    gap_index = np.argmax(gaps, axis=0)
    largest = gaps[gap_index, np.arange(3)]
    # Perpendicular plane spacing works for oblique primitive cells as well.
    vacancy = largest / np.linalg.norm(inverse, axis=0)
    mode = options.get('periodicMode', 'auto')
    if mode not in ('auto', 'editing', 'all'):
        raise ValueError('未知显示周期模式')
    primary, runner_up = np.argsort(vacancy)[-2:][::-1]
    vacuum_axis = 'abc'[primary] if (
        vacancy[primary] >= VACUUM_MIN_GAP_A and vacancy[primary] - vacancy[runner_up] >= VACUUM_DOMINANCE_A
    ) else None
    periodic = {'auto': vacancy < 8.0, 'editing': editing_pbc, 'all': [True] * 3}[mode]
    shift = np.zeros(3)
    origin_mode = options.get('frameOrigin', 'centered')
    if origin_mode not in ('centered', 'input'):
        raise ValueError('未知晶胞框位置')
    if origin_mode == 'centered':
        # Cut periodic directions at the middle of the largest gap. Nonperiodic
        # directions use the occupied extent without moving atoms across vacuum.
        gap_midpoint = wrapped[gap_index, np.arange(3)] + 0.5 * largest
        midpoint = (fractional.min(axis=0) + fractional.max(axis=0)) * 0.5
        shift = np.where(periodic, (gap_midpoint + 0.5) % 1 - 0.5, midpoint - 0.5)
    fractional[:, periodic] -= np.floor(fractional[:, periodic] - shift[periodic] + 1e-10)
    atoms.set_positions(fractional @ cell)
    atoms.set_pbc(periodic)
    return shift, list(map(bool, periodic)), vacuum_axis


def motif_bonds(atoms, uids, options, editing_pbc, original_positions):
    bonds = []
    if options.get('show', True):
        factor = float(options.get('factor', 1.15))
        minimum = float(options.get('min', .4))
        maximum = float(options.get('max', 2.8))
        mode = options.get('mode', 'radii')
        if (not .4 <= factor <= 2.5 or not 0 <= minimum <= 12 or not .1 <= maximum <= 12
                or mode not in ('radii', 'fixed')):
            raise ValueError('连键参数超出范围。')
        if mode == 'fixed' and minimum > maximum:
            raise ValueError('最小距离不能大于最大距离。')
        rules = options.get('rules', {})
        for rule in rules.values():
            lo, hi = float(rule.get('min', minimum)), float(rule.get('max', maximum))
            if not 0 <= lo <= hi <= 12:
                raise ValueError('元素对需满足 0 ≤ 最小距离 ≤ 最大距离 ≤ 12 Å。')
        symbols = atoms.get_chemical_symbols()
        active = set(symbols)
        cutoff = {}
        for a, b in product(active, repeat=2):
            rule = rules.get('-'.join(sorted((a, b))))
            default = factor * (covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]]) if mode == 'radii' else maximum
            limit = (float(rule.get('max', maximum)) if rule.get('enabled', True) else 0) if rule else default
            cutoff[a, b] = limit + 1e-9 if limit > 0 else 0
        i, j, distances, shifts = neighbor_list('ijdS', atoms, cutoff, self_interaction=False)
        for a, b, distance, shift in zip(i, j, distances, shifts):
            a, b = int(a), int(b)
            shift = tuple(map(int, shift))
            if (a, b, shift) > (b, a, tuple(-x for x in shift)):
                continue
            rule = rules.get('-'.join(sorted((symbols[a], symbols[b]))), {})
            if distance >= max(float(rule.get('min', minimum)), 1e-8) - 1e-9:
                bonds.append((a, b, shift, float(distance), False))
                if len(bonds) > BOND_LIMIT:
                    raise ValueError('显示连键超过 400,000 条，请减小阈值。')
    overrides = options.get('overrides', {})
    if not isinstance(overrides, dict) or len(overrides) > 2000:
        raise ValueError('最多保留2000项原子对显示覆盖')
    indices = {uid: i for i, uid in enumerate(uids)}
    overridden = {}
    for rule in overrides.values():
        ids = rule.get('ids', [])
        if len(ids) == 2 and all(uid in indices for uid in ids):
            overridden[tuple(sorted(indices[uid] for uid in ids))] = rule.get('show')
    bonds = [row for row in bonds if tuple(sorted(row[:2])) not in overridden]
    inverse = np.linalg.inv(atoms.cell)
    for (a, b), show in overridden.items():
        if show:
            original_delta = original_positions[b] - original_positions[a]
            mic, distance = find_mic(original_delta, atoms.cell, editing_pbc)
            display_delta = atoms.positions[b] - atoms.positions[a]
            shift = tuple(np.rint((mic - display_delta) @ inverse).astype(int).tolist())
            bonds.append((a, b, shift, float(distance), True))
    return bonds


def display_scene(atoms, uids, options, editing_pbc, name):
    repeat = display_repeat(options.get('repeat', 1))
    origin = [-(n // 2) for n in repeat]
    copies = math.prod(repeat)
    if len(atoms) * copies > ATOM_LIMIT:
        raise ValueError('周期显示超出20万原子上限，请减小倍数')
    original_positions = atoms.get_positions()
    frame_shift, periodic, vacuum_axis = (display_motif(atoms, options, editing_pbc) if len(atoms)
                                          else (np.zeros(3), list(editing_pbc), None))
    boundary = options.get('boundary', 'inside')
    if boundary not in ('auto', 'inside', 'bonds', 'images', 'faces'):
        raise ValueError('未知边界连键选项')
    if boundary == 'auto':
        boundary = 'bonds' if copies == 1 else 'inside'
    cell = np.asarray(atoms.cell)
    base = [{'elem': symbol, 'radius': float(covalent_radii[number]), 'uid': uid, 'id': i}
            for i, (symbol, number, uid) in enumerate(zip(atoms.symbols, atoms.numbers, uids))]
    images = list(product(*(range(start, start+n) for start, n in zip(origin, repeat))))
    images.remove((0, 0, 0))
    images.insert(0, (0, 0, 0))
    offsets = {image: i*len(base) for i, image in enumerate(images)}
    scene_atoms, edges, boundary_bonds, ghosts = [], [], [], {}

    def site(index, image, translation, ghost=False):
        return {**base[index], 'pos': (atoms.positions[index] + translation).tolist(),
                'shift': list(image), 'ghost': ghost}

    for image in images:
        translation = np.asarray(image) @ cell
        scene_atoms.extend(site(i, image, translation) for i in range(len(base)))

    def endpoint(index, image):
        if image in offsets:
            return offsets[image] + index
        key = (index, image)
        if key not in ghosts:
            if len(scene_atoms) >= ATOM_LIMIT:
                raise ValueError('周期显示超出20万原子上限，请减小倍数')
            ghosts[key] = len(scene_atoms)
            scene_atoms.append(site(index, image, np.asarray(image) @ cell, ghost=True))
        return ghosts[key]

    def add_edge(a, image, b, target, distance, shift, manual):
        if len(edges) + len(boundary_bonds) >= BOND_LIMIT:
            raise ValueError('显示连键超过 400,000 条，请减小阈值或显示倍数。')
        metadata = {'distance': distance, 'shift': list(shift), **({'manual': True} if manual else {})}
        if boundary == 'bonds' and target not in offsets:
            position = atoms.positions[b] + np.asarray(target) @ cell
            boundary_bonds.append({'i': offsets[image] + a, 'end': position.tolist(), 'endId': b,
                                   'element': base[b]['elem'], **metadata})
        else:
            edges.append({'i': endpoint(a, image), 'j': endpoint(b, target), **metadata})

    # Complete the closed faces of the display box. These images share the source UID.
    face_images = {}
    if boundary == 'faces':
        relative = atoms.positions @ np.linalg.inv(cell) - frame_shift
        for index, coord in enumerate(relative):
            spans = [range(origin[k], origin[k]+repeat[k]+int(periodic[k] and abs(x)<1e-7))
                     for k, x in enumerate(coord)]
            for image in product(*spans):
                if image not in offsets:
                    endpoint(index, image)
                    face_images.setdefault(index, []).append(image)

    for a, b, shift, distance, manual in motif_bonds(atoms, uids, options, editing_pbc, original_positions):
        if boundary == 'faces':
            for image in (*images, *face_images.get(a, ())):
                target = tuple(x+y for x, y in zip(image, shift))
                if target in offsets or (b, target) in ghosts:
                    add_edge(a, image, b, target, distance, shift, manual)
            continue
        periodic_edge = any(shift)
        for image in images:
            target = tuple(x+y for x, y in zip(image, shift)) if periodic_edge else image
            if target in offsets or boundary != 'inside':
                add_edge(a, image, b, target, distance, shift, manual)
            if boundary != 'inside' and periodic_edge:
                source = tuple(x-y for x, y in zip(image, shift))
                if source not in offsets:
                    add_edge(b, image, a, source, distance, tuple(-x for x in shift), manual)

    return {'atoms': scene_atoms, 'edges': edges, 'boundaryBonds': boundary_bonds,
            'cell': cell.tolist(), 'baseCount': len(base), 'name': name,
            'repeat': repeat, 'repeatOrigin': origin, 'displayCount': len(base)*copies, 'ghostCount': len(ghosts),
            'displayPbc': periodic, 'vacuumAxis': vacuum_axis, 'frameOrigin': (frame_shift + origin).tolist()}
