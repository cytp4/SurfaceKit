from __future__ import annotations

import copy
import io
import threading
import uuid

import ase
import numpy as np
from ase import Atom
from ase.build import fcc111, diamond111
from ase.constraints import FixAtoms
from ase.data import atomic_numbers, covalent_radii
from ase.geometry import find_mic, get_angles
from ase.io import write
from ase.neighborlist import neighbor_list

from .display_geometry import display_scene
from .poscar import PoscarDocument, Record


def vector(value, name='坐标'):
    arr = np.array(value, dtype=float)
    if arr.shape != (3,) or not np.isfinite(arr).all():
        raise ValueError(f'{name}需要三个有限数值。')
    return arr


def unit(value):
    arr = vector(value, '方向')
    length = np.linalg.norm(arr)
    if length < 1e-10:
        raise ValueError('方向向量不能为零。')
    return arr / length


def sample_document(kind='cu111', size=4):
    size = int(size)
    if not 1 <= size <= 12:
        raise ValueError('示例尺寸范围为 1–12。')
    if kind == 'si111':
        atoms = diamond111('Si', size=(size, size, 4), vacuum=10.0)
        # Select the ideal three-back-bond top termination for the monohydrogen example.
        top = atoms.positions[:, 2].max()
        del atoms[np.where(atoms.positions[:, 2] > top - .1)[0]]
        title = 'Si(111) slab | ASE-generated example'
    else:
        atoms = fcc111('Cu', size=(size, size, 3), vacuum=10.0)
        title = 'Cu(111) slab | ASE-generated example'
    atoms.set_constraint(FixAtoms(mask=atoms.get_tags() == max(atoms.get_tags())))
    out = io.StringIO()
    write(out, atoms, format='vasp', direct=True, sort=False, vasp5=True)
    lines = out.getvalue().splitlines()
    lines[0] = title
    return PoscarDocument(('\n'.join(lines) + '\n').encode(), 'POSCAR')


class EditorSession:
    def __init__(self, doc):
        self.doc = doc
        self.id = uuid.uuid4().hex
        self.lock = threading.RLock()
        self.revision = 0
        self.undo_stack = []
        self.redo_stack = []
        self.previews = {}
        self.pbc = [True, True, False]
        self.bond_options = {'show': True, 'factor': 1.15, 'min': .4, 'max': 2.8, 'mode': 'radii',
                             'rules': {}, 'boundary': 'inside'}

    def check_revision(self, revision):
        if revision != self.revision:
            raise ValueError('结构已更新，请等待画面刷新后重试。')

    def selected(self, ids):
        selected = list(dict.fromkeys(ids or []))
        if not selected or any(uid not in self.doc.records for uid in selected):
            raise ValueError('请先选择有效的原子。')
        return selected

    def normal(self):
        return unit(np.cross(self.doc.cell[0], self.doc.cell[1]))

    def select(self, params):
        records = self.doc.ordered()
        ids = [r.uid for r in records]
        mode = params.get('mode', 'all')
        if mode == 'ids':
            requested = params.get('indices', [])
            if any(not isinstance(i, int) or i < 1 or i > len(records) for i in requested):
                raise ValueError('原子编号超出范围。')
            return [records[i - 1].uid for i in dict.fromkeys(requested)]
        if mode == 'invert':
            return [uid for uid in ids if uid not in set(params.get('ids', []))]
        if mode == 'element':
            return [r.uid for r in records if self.doc.symbol(r) == params.get('element')]
        if mode in ('top', 'bottom', 'both'):
            normal = self.normal()
            heights = np.array([np.dot(r.pos, normal) for r in records])
            tolerance = float(params.get('tolerance', .35))
            if not 0 < tolerance <= 10:
                raise ValueError('表面层厚度需在 0–10 Å 范围内。')
            return [r.uid for r, h in zip(records, heights) if (mode in ('top', 'both') and h >= max(heights) - tolerance - 1e-9) or (mode in ('bottom', 'both') and h <= min(heights) + tolerance + 1e-9)]
        if mode != 'all':
            raise ValueError('未知选择方式。')
        return ids

    def _check_collision(self, points, minimum, ignore=()):
        records = [r for r in self.doc.ordered() if r.uid not in ignore]
        positions = [r.pos for r in records]
        for point in points:
            if positions:
                _, distances = find_mic(np.array(positions) - point, self.doc.cell, self.pbc)
                if float(min(distances)) < minimum - 1e-9:
                    return False
            positions.append(point.tolist())
        return True

    def surface_add_position(self, symbol, ids):
        if symbol not in atomic_numbers or symbol == 'X':
            raise ValueError('请输入有效元素符号。')
        records = self.doc.ordered()
        normal = self.normal()
        if ids:
            selected = self.selected(ids)
            if len(selected) != 1:
                raise ValueError('顶位放置需要恰好一个支撑原子，或清空选择以自动选择。')
            anchor = self.doc.records[selected[0]]
        else:
            positions = np.array([record.pos for record in records])
            heights = positions @ normal
            top = np.flatnonzero(heights >= heights.max() - 0.35)
            center = 0.5 * (self.doc.cell[0] + self.doc.cell[1])
            offsets = positions[top] - center
            lateral = offsets - (offsets @ normal)[:, None] * normal
            _, distances = find_mic(lateral, self.doc.cell, [True, True, False])
            anchor = records[top[distances.argmin()]]
        support = self.doc.symbol(anchor)
        length = float(covalent_radii[atomic_numbers[symbol]] + covalent_radii[atomic_numbers[support]])
        position = np.asarray(anchor.pos) + length * normal
        return {'position': position.tolist(), 'length': length, 'support': support,
                'index': records.index(anchor) + 1}

    def measure_angle(self, ids):
        ids = self.selected(ids)
        if len(ids) != 3:
            raise ValueError('请按 A、B、C 顺序选择三个原子，B 为顶点。')
        a, b, c = (np.array(self.doc.records[uid].pos) for uid in ids)
        try:
            (angle,) = get_angles([a - b], [c - b], cell=self.doc.cell, pbc=self.pbc)
        except ZeroDivisionError as exc:
            raise ValueError('存在重合的周期位置，无法计算键角。') from exc
        return float(angle)

    def operate(self, action, params, ids, revision):
        self.check_revision(revision)
        if action in ('undo', 'redo'):
            source = self.undo_stack if action == 'undo' else self.redo_stack
            dest = self.redo_stack if action == 'undo' else self.undo_stack
            if not source:
                raise ValueError('没有可以撤销/重做的操作。')
            command = source.pop()
            payload = command['before'] if action == 'undo' else command['after']
            for uid, snapshot in payload.items():
                if snapshot is None:
                    self.doc.records.pop(uid, None)
                else:
                    self.doc.records[uid] = Record(**copy.deepcopy(snapshot))
            self.doc.groups = copy.deepcopy(command['groupsBefore' if action == 'undo' else 'groupsAfter'])
            dest.append(command)
            self.revision += 1
            self.previews.clear()
            return command['label']

        records = self.doc.ordered()
        index_by_uid = {r.uid: i for i, r in enumerate(records)}
        atoms = self.doc.ase_atoms(self.pbc)
        selected = [] if action in ('add', 'apply-preview') else self.selected(ids)
        before = {uid: self.doc.records[uid].snapshot() for uid in selected}
        groups_before = copy.deepcopy(self.doc.groups)
        created = []
        label = ''
        try:
            if action == 'delete':
                if len(selected) >= len(records):
                    raise ValueError('至少需要保留一个原子，不能删除整个结构。')
                del atoms[[index_by_uid[uid] for uid in selected]]
                for uid in selected:
                    del self.doc.records[uid]
                label = f'删除 {len(selected)} 个原子'
            elif action == 'replace':
                symbol = params.get('element', '')
                target = self.doc.ensure_group(symbol, params.get('group'))
                for uid in selected:
                    atoms[index_by_uid[uid]].symbol = symbol
                    self.doc.records[uid].group = target
                label = f'将 {len(selected)} 个原子替换为 {symbol}'
            elif action == 'translate':
                displacement = vector(params.get('vector'))
                if params.get('mode') == 'direct':
                    displacement = displacement @ self.doc.cell
                for uid in selected:
                    i = index_by_uid[uid]
                    atoms.positions[i] += displacement
                    self.doc.records[uid].pos = atoms.positions[i].tolist()
                label = f'平移 {len(selected)} 个原子'
            elif action == 'set-position':
                if len(selected) != 1:
                    raise ValueError('精确设置坐标时请选择一个原子。')
                pos = vector(params.get('position'))
                if params.get('mode') == 'direct':
                    pos = pos @ self.doc.cell
                atoms.positions[index_by_uid[selected[0]]] = pos
                self.doc.records[selected[0]].pos = pos.tolist()
                label = '设置原子坐标'
            elif action == 'rotate':
                angle = float(params.get('angle', 0))
                if not np.isfinite(angle):
                    raise ValueError('旋转角度无效。')
                axis = unit(params.get('axis', [0, 0, 1]))
                indices = [index_by_uid[uid] for uid in selected]
                fragment = atoms[indices]
                fragment.rotate(angle, axis, center='COP', rotate_cell=False)
                for uid, pos in zip(selected, fragment.positions):
                    self.doc.records[uid].pos = pos.tolist()
                label = f'旋转 {len(selected)} 个原子'
            elif action == 'flags':
                if not self.doc.selective:
                    raise ValueError('原文件没有 Selective dynamics 行；保留框架模式不自动插入该行。')
                flags = params.get('flags')
                if not isinstance(flags, list) or len(flags) != 3 or any(type(v) is not bool for v in flags):
                    raise ValueError('固定标记需要三个布尔值。')
                for uid in selected:
                    self.doc.records[uid].flags = list(flags)
                label = f'修改 {len(selected)} 个原子的固定标记'
            elif action == 'add':
                symbol = params.get('element', 'H')
                mode = params.get('mode', 'cartesian')
                if mode == 'surface-top':
                    pos = np.array(self.surface_add_position(symbol, ids)['position'])
                    _, distances = find_mic(np.array([r.pos for r in records]) - pos, self.doc.cell, self.pbc)
                    radius = covalent_radii[atomic_numbers[symbol]]
                    limits = [0.8 * (radius + covalent_radii[atomic_numbers[self.doc.symbol(r)]]) for r in records]
                    if np.any(distances < np.asarray(limits) - 1e-9):
                        raise ValueError('估算顶位与其他原子过近。请选择另一支撑原子，或手动设置坐标。')
                else:
                    pos = vector(params.get('position', [0, 0, 0]))
                if mode == 'direct':
                    pos = pos @ self.doc.cell
                elif mode == 'relative':
                    anchors = self.selected(ids)
                    if len(anchors) != 1:
                        raise ValueError('相对添加需要选择一个参考原子。')
                    pos = np.array(self.doc.records[anchors[0]].pos) + pos
                minimum = float(params.get('minimum', .6))
                if not .1 <= minimum <= 5:
                    raise ValueError('最小间距需在 0.1–5 Å 范围内。')
                if not self._check_collision([pos], minimum):
                    raise ValueError(f'新原子与已有原子的间距小于 {minimum:g} Å，未添加。')
                group = self.doc.ensure_group(symbol)
                atoms.append(Atom(symbol, pos))
                uid = 'n' + uuid.uuid4().hex[:16]
                self.doc.records[uid] = Record(uid, self.doc.next_order, group, pos.tolist(), [True] * 3 if self.doc.selective else None)
                self.doc.next_order += 1
                before[uid] = None
                created.append(uid)
                label = f'添加 {symbol} 原子'
            elif action == 'apply-preview':
                candidate = self.previews.get(params.get('token'))
                if not candidate or candidate['revision'] != self.revision:
                    raise ValueError('预览已失效，请重新生成钝化预览。')
                for atom in candidate['atoms']:
                    group = self.doc.ensure_group(atom['elem'])
                    uid = 'n' + uuid.uuid4().hex[:16]
                    self.doc.records[uid] = Record(uid, self.doc.next_order, group, atom['pos'], [True] * 3 if self.doc.selective else None)
                    self.doc.next_order += 1
                    before[uid] = None
                    created.append(uid)
                    atoms.append(Atom(atom['elem'], atom['pos']))
                label = f'应用表面终止 / 钝化：添加 {len(created)} 个原子'
            else:
                raise ValueError('未知结构操作。')
            if len(self.doc.records) > 100000:
                raise ValueError('原子数超过本地编辑器 100,000 上限。')
            # Validate serialization before committing: never silently lose an unsupported extension.
            self.doc.export()
        except Exception:
            for uid, snapshot in before.items():
                if snapshot is None:
                    self.doc.records.pop(uid, None)
                else:
                    self.doc.records[uid] = Record(**snapshot)
            self.doc.groups = groups_before
            raise
        after = {uid: self.doc.records[uid].snapshot() if uid in self.doc.records else None for uid in before}
        if before == after and groups_before == self.doc.groups:
            return '结构没有变化'
        self.undo_stack.append({'label': label, 'before': before, 'after': after, 'groupsBefore': groups_before, 'groupsAfter': copy.deepcopy(self.doc.groups)})
        while len(self.undo_stack) > 60 or (len(self.undo_stack) > 1 and sum(len(c['before']) for c in self.undo_stack) > 250000):
            self.undo_stack.pop(0)
        self.redo_stack.clear()
        self.revision += 1
        self.previews.clear()
        return label

    def passivation_preview(self, params, ids, revision):
        self.check_revision(revision)
        source = params.get('source', 'selection')
        targets = self.selected(ids) if source == 'selection' else self.select({'mode': source, 'tolerance': params.get('tolerance', .35)})
        coverage = float(params.get('coverage', 1))
        if not 0 < coverage <= 1:
            raise ValueError('覆盖率应大于 0 且不超过 100%。')
        number = max(1, int(round(len(targets) * coverage)))
        targets = [targets[i] for i in np.linspace(0, len(targets) - 1, number, dtype=int)]
        length = float(params.get('length', 1.5))
        minimum = float(params.get('minimum', .65))
        if not .3 <= length <= 6 or not .1 <= minimum <= 5:
            raise ValueError('键长或最小间距超出合理的几何预览范围。')
        species = params.get('species', 'H')
        if species not in ('H', 'O', 'F', 'Cl', 'OH'):
            raise ValueError('当前支持 H / O / F / Cl / OH 终止。')
        normal = self.normal()
        records = self.doc.ordered()
        positions = np.array([r.pos for r in records])
        projection = positions @ normal
        midpoint = (min(projection) + max(projection)) / 2
        index = {r.uid: i for i, r in enumerate(records)}
        atoms = self.doc.ase_atoms(self.pbc)
        neighbors = {}
        if params.get('direction') == 'tetrahedral':
            i, j, D = neighbor_list('ijD', atoms, covalent_radii[atoms.numbers] * 1.18, self_interaction=False)
            for a, b, d in zip(i, j, D):
                if np.linalg.norm(d) > .1:
                    neighbors.setdefault(int(a), []).append(d / np.linalg.norm(d))
        candidates, skipped = [], []
        occupied = positions.tolist()
        for uid in targets:
            rec = self.doc.records[uid]
            outward = normal if np.dot(rec.pos, normal) >= midpoint else -normal
            direction = params.get('direction', 'outward')
            if direction == 'custom':
                d = unit(params.get('vector', [0, 0, 1]))
            elif direction == 'tetrahedral':
                near = neighbors.get(index[uid], [])
                if self.doc.symbol(rec) not in ('Si', 'Ge', 'C') or len(near) != 3:
                    skipped.append({'uid': uid, 'reason': '四面体模式要求 Si/Ge/C 且恰有三个近邻'})
                    continue
                dots = [float(np.dot(near[a], near[b])) for a in range(3) for b in range(a + 1, 3)]
                if any(abs(v + 1 / 3) > .3 for v in dots):
                    skipped.append({'uid': uid, 'reason': '近邻方向不符合近似四面体几何'})
                    continue
                d = unit(-np.sum(near, axis=0))
                if np.dot(d, outward) < .05:
                    skipped.append({'uid': uid, 'reason': '缺键方向未朝向选定表面外侧'})
                    continue
            else:
                d = outward
            anchor = np.array(rec.pos)
            group = [{'elem': 'O' if species == 'OH' else species, 'pos': (anchor + d * length).tolist(), 'anchor': uid}]
            if species == 'OH':
                group.append({'elem': 'H', 'pos': (anchor + d * (length + .98)).tolist(), 'anchor': uid})
            collision = False
            accepted = []
            for candidate in group:
                if occupied or accepted:
                    _, distances = find_mic(np.array(occupied + accepted) - candidate['pos'], self.doc.cell, self.pbc)
                    if min(distances) < minimum - 1e-9:
                        collision = True
                        break
                accepted.append(candidate['pos'])
            if collision:
                skipped.append({'uid': uid, 'reason': '与已有原子或其他候选原子的间距过近'})
            else:
                candidates.extend(group)
                occupied.extend(accepted)
        token = uuid.uuid4().hex
        preview = {'token': token, 'revision': self.revision, 'atoms': candidates, 'targets': len(targets), 'skipped': skipped, 'acceptedSites': len(targets) - len(skipped)}
        self.previews = {token: preview}
        return preview

    def state(self):
        records = self.doc.ordered()
        symbols = {g['id']: g['symbol'] for g in self.doc.groups}
        fractional = np.array([r.pos for r in records]).reshape(-1, 3) @ np.linalg.inv(self.doc.cell)
        normal = self.normal()
        output = []
        for i, (r, frac) in enumerate(zip(records, fractional)):
            orig = self.doc.originals.get(r.uid)
            output.append({'uid': r.uid, 'index': i + 1, 'elem': symbols[r.group], 'radius': float(covalent_radii[ase.data.atomic_numbers[symbols[r.group]]]), 'group': r.group, 'pos': r.pos, 'frac': frac.tolist(), 'flags': r.flags, 'height': float(np.dot(r.pos, normal)), 'new': orig is None, 'moved': bool(orig and r.pos != orig['pos']), 'replaced': bool(orig and r.group != orig['group'])})
        if isinstance(self.doc, PoscarDocument):
            _, report = self.doc.export()
        else:
            report = self.doc.integrity_report()
        report.pop('lineMap', None)
        return {'session': self.id, 'revision': self.revision, 'filename': self.doc.filename, 'atoms': output, 'cell': self.doc.cell.tolist(), 'pbc': self.pbc, 'normal': normal.tolist(), 'groups': self.doc.groups, 'selective': self.doc.selective, 'coordinateMode': 'Direct' if self.doc.direct else 'Cartesian', 'tailKind': self.doc.tail_kind, 'undo': [c['label'] for c in self.undo_stack], 'redo': [c['label'] for c in self.redo_stack], 'report': report, 'bondOptions': copy.deepcopy(self.bond_options), 'aseVersion': ase.__version__}

    def scene(self, options=None, pbc=None):
        if options:
            self.bond_options = options
        if pbc is not None:
            if not isinstance(pbc, list) or len(pbc) != 3 or any(type(v) is not bool for v in pbc):
                raise ValueError('周期边界需要三个布尔值。')
            if pbc != self.pbc:
                self.previews.clear()
            self.pbc = pbc
        return display_scene(self.doc.ase_atoms(self.pbc),
                             [record.uid for record in self.doc.ordered()],
                             self.bond_options, self.pbc, self.doc.filename)

    def validate_distances(self, minimum=.65):
        minimum = float(minimum)
        if not .1 <= minimum <= 5:
            raise ValueError('检查距离需在 0.1–5 Å 范围内。')
        atoms = self.doc.ase_atoms(self.pbc)
        records = self.doc.ordered()
        i, j, d, S = neighbor_list('ijdS', atoms, minimum, self_interaction=False)
        pairs = []
        for a, b, dist, shift in zip(i, j, d, S):
            if (int(a), int(b), *map(int, shift)) > (int(b), int(a), *[-int(v) for v in shift]):
                continue
            pairs.append({'a': int(a) + 1, 'b': int(b) + 1, 'uidA': records[a].uid, 'uidB': records[b].uid, 'distance': float(dist), 'shift': list(map(int, shift))})
        return {'minimum': minimum, 'count': len(pairs), 'pairs': pairs[:100]}
