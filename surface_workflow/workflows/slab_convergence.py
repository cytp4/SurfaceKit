"""Thickness series for stoichiometric, two-faced slab calculations."""
from pathlib import Path
import math

import numpy as np

from .bulk_archive import calculation_encut
from .results import (EV_A2_TO_J_M2, _bulk_scale_for_surface, _read_structure_with_fallback,
                      _structure_composition, _surface_area, extract_vasp_e0)
from .surface_energy_reporting import inspect_analysis_result


def _is_surface_case(directory):
    return (directory.parent.name.endswith('_layers') and
            directory.parent.parent.name.startswith('termination_'))


def surface_convergence_workdirs(root):
    if root.is_file():
        root = root.parent
    if not root.is_dir():
        return []
    if _is_surface_case(root):
        return [root] if (root / 'POSCAR').is_file() else []
    return sorted({path.parent for path in root.rglob('POSCAR') if _is_surface_case(path.parent)
                   and not path.parent.name.startswith('.surface-case-') and path.is_file()
                   and path.resolve().is_relative_to(root)})


def _encut(workdir):
    try:
        return calculation_encut(workdir)['value_eV']
    except ValueError:
        return None


class SlabSurfaceEnergies:
    def __init__(self, project_root, bulk_reference):
        self.project_root = project_root.resolve()
        self.reference = bulk_reference
        self.references = {}
        self.series = {}

    def _bulk(self, source_poscar):
        reference = self.reference
        if reference is None and source_poscar:
            source = (self.project_root / source_poscar).resolve()
            if source.is_relative_to(self.project_root) and source.name in ('POSCAR', 'CONTCAR'):
                reference = source.parent
        if reference is None:
            return None
        reference = reference.resolve()
        if reference.is_file():
            reference = reference.parent
        if reference not in self.references:
            if _is_surface_case(reference):
                record = {'workdir': str(reference), 'status': 'invalid', 'reason': 'slab_as_bulk'}
            elif reference.is_dir():
                inspected = inspect_analysis_result(reference, 'bulk')
                record = {'workdir': str(reference), 'formula': inspected['formula'],
                          'composition': inspected['composition'], 'encut_ev': _encut(reference),
                          'energy_source': inspected['energy_source'],
                          'structure_source': inspected['structure_source'],
                          'diagnostics': inspected['warnings']}
                if inspected['usable'] and inspected['converged']:
                    record.update(status='ready', energy_ev_per_atom=inspected['energy'] / inspected['atom_count'])
                else:
                    record.update(status='invalid', reason='bulk_unusable' if not inspected['usable'] else 'bulk_unconverged')
            else:
                record = {'workdir': str(reference), 'status': 'invalid', 'reason': 'no_bulk_directory'}
            self.references[reference] = record
        return self.references[reference]

    def add(self, workdir, meta, row):
        row.update(surface_energy_status='excluded', surface_energy_reason='slab_unconverged')
        if row['status'] != 'CONVERGED':
            return
        energy, origin = extract_vasp_e0(workdir)
        row.update(energy_e0_ev=energy, energy_e0_source=origin)
        if energy is None or not math.isfinite(energy):
            row.update(energy_e0_ev=None, surface_energy_reason='missing_e0')
            return
        structure, source, _ = _read_structure_with_fallback(workdir)
        if structure is None:
            row['surface_energy_reason'] = 'slab_unreadable'
            return
        composition = _structure_composition(structure)
        area = _surface_area(structure)
        if not math.isfinite(area) or area <= 0:
            row['surface_energy_reason'] = 'invalid_area'
            return
        from .surface import assign_layer_indices_by_z
        from pymatgen.core import Structure

        try:
            initial = structure if source == 'POSCAR' else Structure.from_file(str(workdir / 'POSCAR'))
        except (ValueError, OSError):
            row['surface_energy_reason'] = 'slab_unreadable'
            return
        _, layers = assign_layer_indices_by_z(initial)
        if not layers or _structure_composition(initial) != composition:
            row['surface_energy_reason'] = 'slab_composition_changed'
            return
        encut = _encut(workdir)
        formula = structure.composition.reduced_formula
        row.update(formula=formula, n_atoms=len(structure), actual_detected_layers=layers,
                   area_a2=area, encut_ev=encut, surface_energy_structure_source=source)
        reference = self._bulk(meta.get('source_poscar'))
        if reference is None:
            row['surface_energy_reason'] = 'bulk_required'
            return
        row['bulk_reference'] = reference['workdir']
        if reference['status'] != 'ready':
            row['surface_energy_reason'] = reference['reason']
            return
        bulk_encut = reference['encut_ev']
        row.update(bulk_encut_ev=bulk_encut, bulk_energy_ev_per_atom=reference['energy_ev_per_atom'])
        if encut is not None and bulk_encut is not None and not math.isclose(encut, bulk_encut, rel_tol=0, abs_tol=1e-6):
            row['surface_energy_reason'] = 'encut_mismatch'
            return
        scale, _ = _bulk_scale_for_surface(reference['composition'], composition)
        if scale is None:
            row['surface_energy_reason'] = 'not_stoichiometric'
            return
        excess = energy - len(structure) * reference['energy_ev_per_atom']
        per_area = excess / (2 * area)
        plane = initial.lattice.matrix[:2]
        plane_metric = tuple(np.round((plane @ plane.T).ravel(), 4))
        family = workdir.parents[3]
        key = (str(family), row['surface_hkl'], str(row['termination_index']), row['supercell_label'],
               row['fixed_bottom_layers'], plane_metric, encut, reference['workdir'])
        series = self.series.get(key)
        if series is None:
            series = self.series[key] = dict(id=f'S{len(self.series) + 1:02d}', formula=formula,
                hkl=row['surface_hkl'], termination=row['termination_index'], supercell=row['supercell_label'],
                family=str(family), fixed_bottom_layers=row['fixed_bottom_layers'], encut_ev=encut,
                bulk_reference=reference['workdir'], points=[])
        row.update(surface_energy_series=series['id'], surface_energy_status='ready',
                   surface_energy_reason='encut_unverified' if encut is None or bulk_encut is None else '',
                   excess_energy_ev=excess, surface_energy_ev_per_a2=per_area,
                   surface_energy_j_per_m2=per_area * EV_A2_TO_J_M2,
                   excess_energy_ev_per_atom=excess / len(structure))
        series['points'].append(row)

    def report(self):
        records = []
        for series in self.series.values():
            points = sorted(series['points'], key=lambda row: (row['actual_detected_layers'], row['workdir']))
            records.append({**{key: value for key, value in series.items() if key != 'points'},
                            'workdirs': [point['workdir'] for point in points]})
        return {'faces': 2, 'reference_mode': 'explicit' if self.reference else 'source_directory',
                'per_atom_basis': 'all_slab_atoms', 'energy_convention': 'VASP E0',
                'references': list(self.references.values()), 'series': records}
