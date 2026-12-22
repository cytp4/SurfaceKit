from pathlib import Path
from tempfile import TemporaryDirectory
import base64
import json
import unittest

from ase.build import fcc111
from ase.constraints import FixAtoms
from ase.io import write
from fastapi.testclient import TestClient
import numpy as np
from pymatgen.io.vasp import Poscar

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.vasp import read_poscar_elements
from surface_workflow.web.adsorption_models import generate_adsorption_models
from surface_workflow.web.adsorption_review import adsorption_review, recent_slabs
from surface_workflow.web.app import create_app
from surface_workflow.web import tasks
from surface_workflow.workflows.adsorption import _collective_geometry_key, _collective_symmetry


class AdsorptionModelTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / 'Cu'
        self.root.mkdir()
        self.potcar = self.root / 'potentials'
        for symbol in ('Cu', 'H', 'O'):
            folder = self.potcar / symbol
            folder.mkdir(parents=True)
            (folder / 'POTCAR').write_text(f'{symbol} mock potential\nENMAX = 400\n')
        self.project = Project(self.root, WorkflowConfig(encut_mode='fixed', potcar_pbe_root=self.potcar,
                                                          potcar_allow_fallback=True))
        case = self.root / 'generated/surface/Cu_111/termination_1/4_layers/2x2'
        case.mkdir(parents=True)
        self.source = case / 'CONTCAR'
        slab = fcc111('Cu', (2, 2, 4), vacuum=12)
        slab.set_constraint(FixAtoms(indices=[0, 2]))
        write(self.source, slab, format='vasp')
        (case / 'workflow.json').write_text(json.dumps({'supercell_matrix2d':[[2,0],[0,2]], 'surface_hkl':'111'}))

    def compile_batch(self, mode, **kwargs):
        return generate_adsorption_models(self.project, self.source, model=mode, **kwargs)

    def test_explicit_contcar_is_used_instead_of_input_poscar(self):
        initial = fcc111('Cu', (2, 2, 4), vacuum=12)
        initial.positions[:, 2] -= 1
        write(self.source.with_name('POSCAR'), initial, format='vasp')
        result = self.compile_batch('single', site_types=['top'], height_mode='manual', prepare_potcar=False)
        self.assertEqual(Path(result['source']), self.source)
        row = result['rows'][0]
        atoms = Poscar.from_file(row['poscar'], check_for_potcar=False).structure
        expected = Poscar.from_file(str(self.source), check_for_potcar=False).structure
        np.testing.assert_allclose(sorted(atom.z for atom in atoms if atom.specie.symbol == 'Cu'),
                                   sorted(atom.z for atom in expected))
        self.source.unlink()
        with self.assertRaises(ValueError):
            self.compile_batch('single', site_types=['top'], prepare_potcar=False)

    def test_recent_slabs_and_review_edited_case(self):
        from unittest.mock import patch

        (self.source.parent / 'POSCAR').write_bytes(self.source.read_bytes())
        with patch('surface_workflow.web.adsorption_review.inspect_analysis_result', return_value={'converged':True}):
            self.assertEqual(Path(recent_slabs(self.root)[0]['path']), self.source)
        result = self.compile_batch('single', site_types=['top','bridge'], height_mode='manual')
        self.assertGreaterEqual(len(result['rows']), 2)
        task = '7' * 32
        report = tasks.task_root(self.root) / task
        report.mkdir()
        tasks.atomic(report/'status.json', {'operation':'ads_models', 'status':'succeeded'})
        tasks.atomic(report/'result.json', result)
        entries = adsorption_review(self.root, task)['rows']
        self.assertTrue(all(entry['submit_ready'] for entry in entries))
        first, second = [Path(row['workdir']) for row in entries[:2]]
        source = Poscar.from_file(first/'POSCAR', check_for_potcar=False)
        flags = [list(row) for row in source.selective_dynamics]
        old = (first/'POSCAR').read_bytes()
        source.structure.replace(len(source.structure)-1, 'O')
        edit = self.root/'edited_POSCAR'
        Poscar(source.structure, selective_dynamics=flags).write_file(edit)
        patched = adsorption_review(self.root, task, apply=0, edited_poscar=edit)
        self.assertTrue(patched['rows'][0]['edited'])
        self.assertEqual((first/'POSCAR.before_edit').read_bytes(), old)
        self.assertEqual((first/'POSCAR').read_bytes(), edit.read_bytes())
        self.assertIn('POTCAR', patched['rows'][0]['missing'])
        self.assertIn('INCAR', patched['rows'][0]['missing'])
        (first/'OUTCAR').touch()
        with self.assertRaises(ValueError):
            adsorption_review(self.root, task, remove=0)
        removed = adsorption_review(self.root, task, remove=1)
        self.assertTrue(removed['rows'][1]['removed'])
        self.assertFalse(second.exists())
        app = create_app(self.root/'gateway', 'test')
        gateway_project = app.state.store.put('project', {'root':str(self.root)})
        request = dict(project_id=gateway_project['id'], operation='jobs_submit', adsorption_generation=task,
                       approved=True, idempotency_key='ads-review-test',
                       parameters=dict(workdirs=[str(second)], surface_inputs='complete', dry_run=True))
        with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer test'}) as client:
            self.assertEqual(client.post('/api/tasks', json=request).status_code, 400)
            ready = entries[2]['workdir'] if len(entries) > 2 else str(first)
            if len(entries) == 2:
                (first/'OUTCAR').unlink()
            request['parameters']['workdirs'] = [ready]
            with patch('surface_workflow.web.tasks.launch', return_value={'id':'8'*32}) as launch:
                self.assertEqual(client.post('/api/tasks', json=request).status_code, 200)
            self.assertTrue(launch.call_args.kwargs['parameters']['dry_run'])
            self.assertFalse(launch.call_args.kwargs['parameters']['allow_resubmit_converged'])

    def test_collective_equivalence_checks_translation_and_heights(self):
        slab = Poscar.from_file(self.source, check_for_potcar=False).structure
        ops = _collective_symmetry(slab, None)
        a = slab.lattice.matrix[0] / 2
        left = [{'cart_coord':np.array([0,0,20])}]
        translated = [{'cart_coord':left[0]['cart_coord']+a}]
        raised = [{'cart_coord':left[0]['cart_coord']+[0,0,.2]}]
        self.assertEqual(_collective_geometry_key(slab,left,ops), _collective_geometry_key(slab,translated,ops))
        self.assertNotEqual(_collective_geometry_key(slab,left,ops), _collective_geometry_key(slab,raised,ops))
        write(self.source, fcc111('Cu', (2, 2, 4), vacuum=12), format='vasp')
        result = self.compile_batch('collective', coverage_values=[.25,.24], site_types=['top'], height_mode='manual')
        self.assertEqual(result['created'], 1)

    def test_separate_pair_default_uses_radii_for_height_and_spacing(self):
        batch = self.compile_batch('pair', adsorbate_element='H', second_element='O',
                                   site_types=['top','fcc_hollow','hcp_hollow'], prepare_potcar=False)
        self.assertGreater(batch['created'], 0, batch['errors'])
        for row in batch['rows']:
            self.assertEqual(row['height_mode'], 'radius_scan')
            self.assertAlmostEqual(row['minimum_pair_distance_A'], .7*(.31+.66))
            self.assertGreaterEqual(row['representative_distance_A'], row['minimum_pair_distance_A'])
            self.assertTrue(all(height > 0 for height in row['adsorption_heights_A']))

    def test_unified_generation_preserves_source_and_potcar_groups(self):
        original = self.source.read_bytes()
        source = Poscar.from_file(str(self.source), check_for_potcar=False)
        for mode, options in (
            ('single', {'site_types':['top'], 'height_mode':'manual'}),
            ('collective', {'site_types':['top'], 'coverage_templates':['2x2']}),
            ('pair', {'site_types':['top','fcc_hollow','hcp_hollow']}),
            ('dimer', {'site_types':['top'], 'second_element':'O', 'include_swapped_order':True}),
            ('substitution', {'substitution_layers':['second_layer'], 'substitution_element':'Cu'}),
            ('interstitial', {}),
        ):
            with self.subTest(mode=mode):
                result = self.compile_batch(mode, **options)
                self.assertGreater(result['created'], 0, result['errors'])
                group, = result['potcar_groups']
                self.assertEqual(group['status'], 'assembled', group['error'])
                self.assertEqual(group['species_order'], ['Cu','H','O'] if mode=='dimer' else ['Cu','H'])
                potentials = set()
                for row in result['rows']:
                    path = Path(row['poscar'])
                    self.assertEqual(read_poscar_elements(path), group['species_order'])
                    generated=Poscar.from_file(str(path), check_for_potcar=False)
                    np.testing.assert_allclose(generated.structure.lattice.matrix, source.structure.lattice.matrix, atol=1e-9)
                    for i, atom in enumerate(source.structure):
                        distance = np.linalg.norm(generated.structure.cart_coords - atom.coords, axis=1)
                        match = int(distance.argmin())
                        self.assertLess(distance[match], 1e-8)
                        np.testing.assert_array_equal(generated.selective_dynamics[match], source.selective_dynamics[i])
                    potentials.add((path.parent/'POTCAR').read_bytes())
                    self.assertEqual((path.parent/'KPOINTS').read_text().splitlines()[3].split()[-1], '1')
                    self.assertFalse((path.parent/'vasp.lsf').exists())
                self.assertEqual(len(potentials), 1)
                if mode=='collective':
                    self.assertEqual(result['rows'][0]['actual_coverage'], .25)
                if mode=='substitution':
                    self.assertEqual(result['rows'][0]['site_label'], 'replace_second_layer')
                if mode=='interstitial':
                    self.assertLessEqual(result['created'], 3)
        self.assertEqual(self.source.read_bytes(), original)

    def test_redefine_layers_missing_potcar_and_short_contact(self):
        generated = self.compile_batch('single', site_types=['top'], selective_dynamics_policy='bottom_layers',
                                      fixed_bottom_layers=1, supercell=(2,1), adsorbate_element='Te', height_mode='manual', adsorption_height=2.5)
        row, = generated['rows']
        flags = Poscar.from_file(row['poscar'], check_for_potcar=False).selective_dynamics
        self.assertEqual(sum(not all(x) for x in flags), 8)
        self.assertTrue(all(flags[-1]))
        self.assertEqual(row['potcar_status'], 'unavailable')
        self.assertFalse((Path(row['workdir']) / 'POTCAR').exists())
        short = self.compile_batch('dimer', site_types=['top'], adsorption_height=.2, prepare_potcar=False)
        self.assertEqual(short['created'], 0)
        self.assertIn('最短接触', short['errors'][0]['error'])

        self.project = Project(self.root, WorkflowConfig(potcar_pbe_root=self.root/'missing_library'))
        partial = self.compile_batch('collective', site_types=['top'], coverage_templates=['2x2'])
        candidate, = partial['rows']
        self.assertIn('POTCAR', candidate['incar_error'])
        self.assertTrue(Path(candidate['poscar']).is_file())
        self.assertTrue((Path(candidate['workdir'])/'KPOINTS').is_file())
        self.assertFalse((Path(candidate['workdir'])/'INCAR').exists())

    def test_shared_substrate_supercells_and_flags(self):
        source = Poscar.from_file(str(self.source), check_for_potcar=False)
        for settings, matrix in (
            ({'supercell_mode': 'diagonal', 'diagonal': (2, 1)}, [[2, 0], [0, 1]]),
            ({'supercell_mode': 'matrix2d', 'matrix2d': ((2, 1), (0, 1))}, [[2, 1], [0, 1]]),
            ({'supercell_mode': 'named_surface_cell', 'named_choice': 'sqrt3xsqrt3_R30'}, [[1, 1], [-1, 2]]),
        ):
            with self.subTest(settings=settings):
                batch = self.compile_batch('single', site_types=['top'], height_mode='manual',
                                           prepare_potcar=False, **settings)
                row = batch['rows'][0]
                generated = Poscar.from_file(row['poscar'], check_for_potcar=False)
                substrate = batch['substrate']
                self.assertEqual(substrate['supercell']['matrix2d'], matrix)
                self.assertEqual(json.loads((Path(row['workdir'])/'case_info.json').read_text())['substrate'], substrate)
                transform = np.eye(3, dtype=int)
                transform[:2, :2] = matrix
                np.testing.assert_allclose(generated.structure.lattice.matrix, transform @ source.structure.lattice.matrix)
                reference = source.structure.copy()
                reference.add_site_property('source_flags', list(source.selective_dynamics))
                reference.make_supercell(transform, to_unit_cell=False)
                self.assertEqual(substrate['atom_count'], len(reference))
                self.assertEqual(len(generated.structure), len(reference)+1)
                for atom in reference:
                    distances = np.linalg.norm(generated.structure.cart_coords - atom.coords, axis=1)
                    self.assertLess(distances.min(), 1e-8)
                    np.testing.assert_array_equal(generated.selective_dynamics[distances.argmin()], atom.properties['source_flags'])
                self.assertTrue(all(generated.selective_dynamics[-1]))

    def test_named_supercell_is_used_by_all_models(self):
        for model, settings in (
            ('single', {'site_types': ['top'], 'height_mode': 'manual'}),
            ('collective', {'site_types': ['top'], 'coverage_templates': ['sqrt3xsqrt3_R30']}),
            ('pair', {'site_types': ['top', 'fcc_hollow', 'hcp_hollow']}),
            ('dimer', {'site_types': ['top']}),
            ('substitution', {'substitution_layers': ['second_layer']}),
            ('interstitial', {}),
        ):
            with self.subTest(model=model):
                batch = self.compile_batch(model, supercell_mode='named_surface_cell', named_choice='sqrt3xsqrt3_R30',
                                           selective_dynamics_policy='bottom_layers', fixed_bottom_layers=1,
                                           prepare_potcar=False, **settings)
                self.assertGreater(batch['created'], 0, batch['errors'])
                row = batch['rows'][0]
                generated = Poscar.from_file(row['poscar'], check_for_potcar=False)
                self.assertEqual(batch['substrate']['atom_count'], 48)
                self.assertEqual(len(generated.structure), 48 + row['adsorbate_count'] - (model == 'substitution'))
                self.assertEqual(sum(not any(flags) for flags in generated.selective_dynamics), 12)
                for atom, flags in zip(generated.structure, generated.selective_dynamics):
                    if atom.specie.symbol == 'H':
                        self.assertTrue(all(flags))
                if model == 'collective':
                    self.assertEqual(row['generation_mode'], 'strict_periodic_template')
                    self.assertEqual(row['adsorbate_count'], 4)
                self.assertEqual((Path(row['workdir'])/'KPOINTS').read_text().splitlines()[3].split()[-1], '1')

    def test_named_sqrt3_template_on_120_degree_surface(self):
        slab = fcc111('Cu', (2, 2, 4), vacuum=12)
        vectors = slab.cell.array.copy()
        vectors[1] -= vectors[0]
        slab.set_cell(vectors)
        write(self.source, slab, format='vasp')
        batch = self.compile_batch('collective', site_types=['top'], coverage_templates=['sqrt3xsqrt3_R30'],
                                   supercell_mode='named_surface_cell', named_choice='sqrt3xsqrt3_R30',
                                   prepare_potcar=False)
        self.assertGreater(batch['created'], 0, batch['errors'])
        self.assertEqual(batch['substrate']['supercell']['matrix2d'], [[1, -1], [1, 2]])
        for row in batch['rows']:
            self.assertEqual(row['generation_mode'], 'strict_periodic_template')
            self.assertEqual(row['adsorbate_count'], 4)

    def test_slab_browser_and_edited_poscar_drop_only_empty_groups(self):
        row, = self.compile_batch('single', site_types=['top'], prepare_potcar=False)['rows']
        app = create_app(self.root / 'gateway', 'token')
        with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer token'}) as client:
            project = client.post('/api/projects', json={'name':'Cu', 'root':str(self.root)}).json()
            endpoint = f"/api/projects/{project['id']}"
            files = client.get(endpoint+'/files', params={'source':'slabs'}).json()['entries']
            self.assertEqual([item['name'] for item in files], ['Cu_111'])
            viewed = client.post(endpoint+'/structure-editor/open', json={'path':row['poscar']}).json()['state']
            h, = [atom for atom in viewed['atoms'] if atom['elem']=='H']
            update = client.post(endpoint+'/structure-editor/operate', json={'session':viewed['session'],
                'revision':viewed['revision'], 'action':'delete', 'ids':[h['uid']]}).json()['state']
            value = client.post(endpoint+'/structure-editor/export', json={'session':viewed['session'],
                'revision':update['revision'], 'drop_empty_groups':True}).json()
            self.assertEqual(value['report']['speciesOrder'], ['Cu'])
            self.assertTrue(value['report']['compatibility']['potcar_reassembly_required'])
            restored = Poscar.from_str(base64.b64decode(value['base64']).decode())
            self.assertEqual(len(restored.structure), 16)
            self.assertEqual(sum(not all(x) for x in restored.selective_dynamics), 2)
