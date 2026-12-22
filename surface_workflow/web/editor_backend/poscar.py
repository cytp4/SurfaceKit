from __future__ import annotations

from dataclasses import dataclass, field
import copy
import difflib
import re
from typing import Any

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers


def number(value: str) -> float:
    return float(value.replace('D', 'E').replace('d', 'e'))


def body(line: str) -> str:
    return line.rstrip('\r\n')


def ending(line: str) -> str:
    return line[len(body(line)):]


def spans(line: str):
    return list(re.finditer(r'\S+', body(line)))


def fields(line: str):
    result = []
    for token in spans(line):
        if token.group().startswith(('#', '!')):
            break
        result.append(token)
    return result


def replace_fields(line: str, values: list[str], original_count: int) -> str:
    tokens = spans(line)
    raw = body(line)
    extra = ''
    if len(values) > original_count:
        extra = '  ' + '  '.join(values[original_count:])
    elif len(values) < original_count:
        last = tokens[len(values) - 1]
        raw = raw[:last.end()] + raw[tokens[original_count - 1].end():]
        original_count = len(values)
    for i in range(original_count - 1, -1, -1):
        if i >= len(tokens):
            raise ValueError('POSCAR 头部字段不足。')
        raw = raw[:tokens[i].start()] + values[i] + (extra if i == original_count - 1 else '') + raw[tokens[i].end():]
    return raw + ending(line)


def patch_tokens(line: str, replacements: dict[int, str]) -> str:
    raw = body(line)
    tokens = spans(line)
    for index in sorted(replacements, reverse=True):
        token = tokens[index]
        raw = raw[:token.start()] + replacements[index] + raw[token.end():]
    return raw + ending(line)


def formatted(value: float, template: str = '0.000000000000') -> str:
    if abs(value) < 5e-16:
        value = 0.0
    match = re.search(r'[eEdD]', template)
    mantissa = re.split(r'[eEdD]', template)[0]
    decimals = len(mantissa.split('.')[1]) if '.' in mantissa else 0
    precision = min(17, max(12, decimals))
    if match:
        result = f'{value:.{precision}e}'
        return result.replace('e', match.group())
    return f'{value:.{precision}f}'


@dataclass
class Record:
    uid: str
    order: int
    group: str
    pos: list[float]
    flags: list[bool] | None

    def snapshot(self):
        return copy.deepcopy(self.__dict__)


@dataclass
class PoscarDocument:
    original: bytes
    filename: str
    records: dict[str, Record] = field(default_factory=dict)
    originals: dict[str, dict[str, Any]] = field(default_factory=dict)
    groups: list[dict[str, Any]] = field(default_factory=list)

    def __post_init__(self):
        self.bom = self.original.startswith(b'\xef\xbb\xbf')
        try:
            text = self.original.decode('utf-8-sig')
        except UnicodeDecodeError as exc:
            raise ValueError('请使用 UTF-8 / ASCII 编码的 POSCAR。') from exc
        self.lines = text.splitlines(keepends=True)
        self.eol = '\r\n' if '\r\n' in text else '\n'
        if len(self.lines) < 9:
            raise ValueError('POSCAR 内容不完整。需要带元素名称行的 VASP 5/6 格式。')
        scale_tokens = fields(self.lines[1])
        scale = np.array([number(t.group()) for t in scale_tokens])
        lattice = np.array([[number(t.group()) for t in fields(line)[:3]] for line in self.lines[2:5]])
        if lattice.shape != (3, 3) or not np.isfinite(lattice).all() or abs(np.linalg.det(lattice)) < 1e-10:
            raise ValueError('晶格矢量无效或晶胞体积为零。')
        if len(scale) == 1 and scale[0] != 0:
            factor = scale[0] if scale[0] > 0 else np.cbrt(abs(scale[0] / np.linalg.det(lattice)))
            self.scale = np.array([factor] * 3)
        elif len(scale) == 3 and np.all(scale > 0):
            self.scale = scale
        else:
            raise ValueError('缩放行需要一个非零缩放/体积因子，或三个正的笛卡尔缩放因子。')
        self.cell = lattice * self.scale
        labels = [t.group() for t in fields(self.lines[5])]
        if not labels or all(re.fullmatch(r'\d+', label) for label in labels):
            raise ValueError('需要 VASP 5/6 的元素名称行；VASP 4 缺少元素信息，无法安全编辑。')
        counts = [int(t.group()) for t in fields(self.lines[6])]
        if len(counts) != len(labels) or min(counts) < 0 or not 1 <= sum(counts) <= 100000:
            raise ValueError('元素名称与计数不匹配，或原子数量不在 1–100,000 范围内。')
        for i, label in enumerate(labels):
            symbol = label if label in atomic_numbers else re.match(r'^[A-Z][a-z]?', label)
            symbol = symbol.group() if hasattr(symbol, 'group') else symbol
            if symbol not in atomic_numbers:
                raise ValueError(f'无法识别元素标签 {label}。请使用明确的化学元素名称。')
            self.groups.append({'id': f'g{i}', 'label': label, 'symbol': symbol, 'original': True})
        row = 7
        self.selective = body(self.lines[row]).lstrip().lower().startswith('s')
        if self.selective:
            row += 1
        self.mode_row = row
        mode = body(self.lines[row]).lstrip().lower()
        if not mode or mode[0] not in 'dck':
            raise ValueError('坐标模式需要是 Direct 或 Cartesian。')
        self.direct = mode[0] == 'd'
        row += 1
        self.coord_start = row
        self.original_count = sum(counts)
        if len(self.lines) < row + self.original_count:
            raise ValueError('POSCAR 的坐标行数不足。')
        self.original_order = []
        index = 0
        for group, count in zip(self.groups, counts):
            for _ in range(count):
                line = self.lines[row + index]
                tokens = spans(line)
                if len(tokens) < (6 if self.selective else 3):
                    raise ValueError(f'第 {row + index + 1} 行缺少坐标或 Selective dynamics 标记。')
                coords = np.array([number(t.group()) for t in tokens[:3]])
                if not np.isfinite(coords).all():
                    raise ValueError('坐标含非有限数值。')
                flags = None
                if self.selective:
                    f = [t.group()[0].upper() for t in tokens[3:6]]
                    if any(v not in ('T', 'F') for v in f):
                        raise ValueError('Selective dynamics 标记需要为 T 或 F。')
                    flags = [v == 'T' for v in f]
                pos = coords @ self.cell if self.direct else coords * self.scale
                uid = f'a{index + 1:07d}'
                rec = Record(uid, index, group['id'], pos.tolist(), flags)
                self.records[uid] = rec
                self.originals[uid] = {'line': line, 'coords': coords.tolist(), 'pos': pos.tolist(), 'flags': flags, 'group': group['id'], 'lineNumber': row + index + 1}
                self.original_order.append(uid)
                index += 1
        self.next_order = index
        self.tail = self.lines[row + self.original_count:]
        self.tail_kind = 'blank'
        self.velocity_rows: dict[str, str] = {}
        self.velocity_prefix: list[str] = []
        self.velocity_suffix: list[str] = []
        nonblank = next((i for i, line in enumerate(self.tail) if body(line).strip()), len(self.tail))
        if nonblank < len(self.tail):
            cursor = nonblank
            text = body(self.tail[cursor]).strip()
            if text and text[0].lower() in 'cdk' and not re.match(r'^[+\-\d.]', text):
                cursor += 1
            start = cursor
            try:
                rows = self.tail[start:start + self.original_count]
                if len(rows) != self.original_count:
                    raise ValueError()
                for line in rows:
                    vals = [number(t.group()) for t in spans(line)[:3]]
                    if len(vals) != 3 or not np.isfinite(vals).all():
                        raise ValueError()
                rest = self.tail[start + self.original_count:]
                if any(body(line).strip() for line in rest):
                    raise ValueError()
                self.tail_kind = 'velocities'
                self.velocity_prefix = self.tail[:start]
                self.velocity_suffix = rest
                self.velocity_rows = dict(zip(self.original_order, rows))
            except (ValueError, IndexError):
                self.tail_kind = 'unsupported'

    def ordered(self):
        return sorted(self.records.values(), key=lambda r: r.order)

    def symbol(self, record: Record):
        return next(g['symbol'] for g in self.groups if g['id'] == record.group)

    def ase_atoms(self, pbc=(True, True, False)):
        records = self.ordered()
        return Atoms(symbols=[self.symbol(r) for r in records], positions=[r.pos for r in records], cell=self.cell, pbc=pbc)

    def ensure_group(self, symbol: str, group_id: str | None = None):
        if symbol not in atomic_numbers or symbol == 'X':
            raise ValueError(f'无效的化学元素：{symbol}')
        if group_id:
            group = next((g for g in self.groups if g['id'] == group_id and g['symbol'] == symbol), None)
            if group is None:
                raise ValueError('目标元素分组不存在或元素不匹配。')
            return group['id']
        existing = next((g for g in self.groups if g['label'] == symbol), None)
        if existing:
            return existing['id']
        gid = 'g' + str(max([int(g['id'][1:]) for g in self.groups], default=-1) + 1)
        self.groups.append({'id': gid, 'label': symbol, 'symbol': symbol, 'original': False})
        return gid

    def raw_coords(self, pos):
        return np.linalg.solve(self.cell.T, pos) if self.direct else np.array(pos) / self.scale

    def coordinate_line(self, record: Record):
        orig = self.originals.get(record.uid)
        if orig:
            replacements = {}
            if record.pos != orig['pos']:
                values = self.raw_coords(record.pos)
                tokens = spans(orig['line'])
                for i, value in enumerate(values):
                    # Only coordinates of intentionally moved records are regenerated.
                    replacements[i] = formatted(float(value), tokens[i].group())
            if self.selective and record.flags != orig['flags']:
                for i, flag in enumerate(record.flags):
                    old = spans(orig['line'])[i + 3].group()
                    replacements[i + 3] = ('T' if flag else 'F').lower() if old[0].islower() else ('T' if flag else 'F')
            return patch_tokens(orig['line'], replacements) if replacements else orig['line']
        template = next(iter(self.originals.values()))['line']
        tokens = spans(template)
        coords = self.raw_coords(record.pos)
        prefix = body(template)[:tokens[0].start()]
        separators = [body(template)[tokens[k].end():tokens[k + 1].start()] for k in range(2)]
        result = prefix + formatted(float(coords[0]), tokens[0].group())
        for k in (1, 2):
            result += separators[k - 1] + formatted(float(coords[k]), tokens[k].group())
        if self.selective:
            gap = body(template)[tokens[2].end():tokens[3].start()] or '   '
            result += gap + ' '.join('T' if flag else 'F' for flag in record.flags)
        return result + self.eol

    def export(self, *, drop_empty_groups=False):
        records = self.ordered()
        if not records:
            raise ValueError('POSCAR 至少需要保留一个原子。')
        occupied = {r.group for r in records}
        active_groups = [g for g in self.groups if g['id'] in occupied or (g['original'] and not drop_empty_groups)]
        output_order = [r for g in active_groups for r in records if r.group == g['id']]
        counts = [sum(r.group == g['id'] for r in records) for g in active_groups]
        header = self.lines[:self.coord_start].copy()
        original_labels = [t.group() for t in fields(self.lines[5])]
        labels = [g['label'] for g in active_groups]
        if labels != original_labels:
            header[5] = replace_fields(header[5], labels, len(original_labels))
        original_counts = [int(t.group()) for t in fields(self.lines[6])]
        if counts != original_counts:
            header[6] = replace_fields(header[6], list(map(str, counts)), len(original_counts))
        pieces = header + [self.coordinate_line(r) for r in output_order]
        if self.tail_kind == 'velocities':
            pieces += self.velocity_prefix
            for record in output_order:
                if record.uid in self.velocity_rows:
                    pieces.append(self.velocity_rows[record.uid])
                else:
                    template = next(iter(self.velocity_rows.values()))
                    pieces.append(patch_tokens(template, {i: formatted(0, spans(template)[i].group()) for i in range(3)}))
            pieces += self.velocity_suffix
        else:
            pieces += self.tail
        text = ''
        for piece in pieces:
            if text and not text.endswith(('\n', '\r')) and piece:
                text += self.eol
            text += piece
        data = (b'\xef\xbb\xbf' if self.bom else b'') + text.encode('utf-8')
        # Unchanged documents are returned byte-for-byte, including final-newline choice.
        unchanged = len(records) == self.original_count and [r.uid for r in output_order] == self.original_order and all(r.pos == self.originals[r.uid]['pos'] and r.flags == self.originals[r.uid]['flags'] and r.group == self.originals[r.uid]['group'] for r in records)
        if unchanged and (not drop_empty_groups or labels == original_labels):
            data = self.original
        if self.tail_kind == 'unsupported' and not unchanged:
            raise ValueError('文件包含暂未支持的 MD/预测校正扩展块，不能保证逐原子扩展数据正确，因此本次编辑未执行；请使用静态 POSCAR 或标准离子速度块。')
        untouched = [r for r in records if r.uid in self.originals and r.pos == self.originals[r.uid]['pos']]
        report = {
            'originalAtoms': self.original_count, 'currentAtoms': len(records),
            'unchangedPositionRecords': len(untouched),
            'unchangedCoordinateText': all([t.group() for t in spans(self.coordinate_line(r))[:3]] == [t.group() for t in spans(self.originals[r.uid]['line'])[:3]] for r in untouched),
            'latticeTextPreserved': header[1:5] == self.lines[1:5],
            'coordinateModePreserved': header[self.mode_row] == self.lines[self.mode_row],
            'selectiveDynamicsPreserved': self.selective,
            'byteIdentical': data == self.original,
            'speciesOrder': labels, 'counts': counts,
            'reorderedRecords': sum(i >= len(self.original_order) or r.uid != self.original_order[i] for i, r in enumerate(output_order)),
            'tailKind': self.tail_kind,
            'lineMap': [{'uid': r.uid, 'outputAtom': i + 1, 'originalLine': self.originals.get(r.uid, {}).get('lineNumber')} for i, r in enumerate(output_order)],
        }
        return data, report

    def diff(self, output: bytes):
        return ''.join(difflib.unified_diff(self.original.decode('utf-8-sig').splitlines(keepends=True), output.decode('utf-8-sig').splitlines(keepends=True), fromfile='original/POSCAR', tofile='edited/POSCAR'))
