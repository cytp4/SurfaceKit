"""Rebuild the three offline demonstration geometries from the two source POSCARs."""
import json
from pathlib import Path

from ase.build import fcc111
from ase.io import read

ROOT = Path(__file__).resolve().parents[1]
cu = read(ROOT / 'POSCAR_Cu_only_mp-30_Cu', format='vasp')
cup2 = read(ROOT / 'POSCAR_Cu-P_only_mp-927_CuP2', format='vasp')
a = float(cu.cell.lengths()[0]) * 2**0.5
slab = fcc111('Cu', (4, 4, 4), a=a, vacuum=6.0)

def structure(atoms):
    return dict(cell=atoms.cell.array.round(10).tolist(), positions=atoms.positions.round(10).tolist(),
                elements=atoms.get_chemical_symbols())

(ROOT / 'surface_workflow/data/studio_samples.json').write_text(
    json.dumps(dict(slab=structure(slab), cup2=structure(cup2), cu=structure(cu)), indent=2) + '\n',
    encoding='utf-8')
