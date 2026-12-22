"""Read-only atomic records for the shared WEAS editor."""
from io import StringIO

from ase import Atoms
from ase.io import read
import numpy as np

from .poscar import Record


class PreviewDocument:
    def __init__(self, atoms, filename, *, original=None, flags=None):
        if len(atoms) > 100000 or not np.isfinite(atoms.positions).all() or not np.isfinite(atoms.cell).all():
            raise ValueError('结构超出原子上限或含非有限坐标。')
        self.filename = filename
        self.original = original
        self.has_lattice = bool(atoms.cell.rank == 3 and abs(atoms.cell.volume) > 1e-10)
        self.cell = np.asarray(atoms.cell if self.has_lattice else np.eye(3))
        self.pbc = atoms.pbc.tolist() if self.has_lattice else [False] * 3
        self.selective = flags is not None and any(value is not None for value in flags)
        self.direct = False
        self.tail_kind = 'blank'
        groups = {}
        self.records = {}
        for i, (symbol, position) in enumerate(zip(atoms.symbols, atoms.positions)):
            group = groups.setdefault(symbol, f'g{len(groups)}')
            uid = f'a{i + 1:07d}'
            self.records[uid] = Record(uid, i, group, position.tolist(), flags[i] if flags else None)
        self.groups = [{'id': group, 'label': symbol, 'symbol': symbol, 'original': True}
                       for symbol, group in groups.items()]
        self.originals = {uid: {'pos': record.pos, 'group': record.group}
                          for uid, record in self.records.items()}

    def ordered(self):
        return list(self.records.values())

    def symbol(self, record):
        return self.groups[int(record.group[1:])]['symbol']

    def ase_atoms(self, pbc):
        records = self.ordered()
        return Atoms(symbols=[self.symbol(r) for r in records],
                     positions=[r.pos for r in records] if records else None, cell=self.cell, pbc=pbc)

    def integrity_report(self):
        count = len(self.records)
        return {'originalAtoms': count, 'currentAtoms': count, 'unchangedPositionRecords': count,
                'latticeTextPreserved': True, 'coordinateModePreserved': True,
                'unchangedCoordinateText': True, 'byteIdentical': self.original is not None}


def read_preview(data, filename):
    suffix = filename.lower().rsplit('.', 1)[-1]
    stream = StringIO(data.decode('utf-8-sig'))
    try:
        atoms = read(stream, format='cif' if suffix == 'cif' else 'extxyz', index=0)
    except StopIteration as exc:
        raise ValueError('文件没有可查看的结构。') from exc
    return PreviewDocument(atoms, filename, original=data)


def snapshot_preview(snapshot, label, *, original=None):
    sites = snapshot['atoms']
    atoms = Atoms(symbols=[site['element'] for site in sites],
                  positions=[site['position'] for site in sites] if sites else None,
                  cell=snapshot['lattice'], pbc=snapshot.get('pbc', True))
    flags = [site.get('properties', {}).get('selective_dynamics') for site in sites]
    return PreviewDocument(atoms, label, original=original, flags=flags)
