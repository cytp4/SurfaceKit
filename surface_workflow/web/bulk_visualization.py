"""Read-only geometry for the exact cells captured by a Bulk analysis."""

from typing import Literal

from ase import Atoms
from ase.geometry import find_mic
import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from .editor_backend.crystal import brillouin_zone
from .editor_backend.display_geometry import display_scene


class BulkViewRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')

    action: Literal['scene', 'brillouin', 'pair'] = 'scene'
    repeat: list[int] = Field(default_factory=lambda: [1, 1, 1], min_length=3, max_length=3)
    show_bonds: bool = True
    bond_cutoff: float | None = Field(default=None, ge=.4, le=12)
    boundary: Literal['auto', 'inside', 'bonds', 'images'] = 'inside'
    frame_origin: Literal['centered', 'input'] = 'centered'
    indices: tuple[int, int] | None = None
    include_structure: bool = False


def visualize_bulk_cell(snapshot, basis, request: BulkViewRequest):
    cell = snapshot['lattice']
    if request.action == 'brillouin':
        return brillouin_zone(cell, 3)
    sites = snapshot['atoms']
    if request.action == 'pair':
        if not request.indices:
            raise ValueError('请选择两个原子')
        a, b = request.indices
        if a == b or not (1 <= a <= len(sites) and 1 <= b <= len(sites)):
            raise ValueError('请选择两个不同的原子编号')
        delta = np.subtract(sites[b - 1]['position'], sites[a - 1]['position'])
        nearest, distance = find_mic(delta, cell, [True] * 3)
        shift = np.rint((nearest - delta) @ np.linalg.inv(cell)).astype(int)
        return {'distance': float(distance), 'shift': shift.tolist()}

    atoms = Atoms(
        symbols=[site['element'] for site in sites],
        positions=[site['position'] for site in sites],
        cell=cell,
        pbc=True,
    )
    options = {
        'repeat': request.repeat, 'show': request.show_bonds, 'periodicMode': 'all',
        'boundary': request.boundary, 'frameOrigin': request.frame_origin,
    }
    if request.bond_cutoff is not None:
        options.update(mode='fixed', max=request.bond_cutoff)
    scene = display_scene(atoms, [str(site['index']) for site in sites], options, [True] * 3, basis)
    return {'available': True, 'scene': scene, **({'structure': snapshot} if request.include_structure else {})}
