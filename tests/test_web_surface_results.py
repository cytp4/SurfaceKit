from pathlib import Path
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import Mock, patch

from fastapi.testclient import TestClient
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.web.app import create_app
from surface_workflow.web.editor_backend.crystal import brillouin_zone
from surface_workflow.web.surface_review import surface_review
from surface_workflow.web.surface_visualization import surface_view
from surface_workflow.web.tasks import atomic
from surface_workflow.workflows.jobs import find_vasp_workdirs, submit_vasp_workdirs
from surface_workflow.workflows.surface import (analyze_generated_slab_vasp_results, analyze_surface_poscars,
    generate_surface_slabs, standardize_bulk_structure, typical_miller_indices)


class SurfaceResultsTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / 'project'
        self.root.mkdir()
        self.project = Project(self.root, WorkflowConfig(encut_mode='fixed'))
        self.poscar = self.root / 'POSCAR'
        self.bulk = Structure.from_spacegroup('Fm-3m', Lattice.cubic(3.6), ['Cu'], [[0, 0, 0]])
        Poscar(self.bulk).write_file(self.poscar)

    def write_task(self, task, op, result, params=None, state='succeeded'):
        folder = self.root / '.surfacekit-web' / 'tasks' / task
        folder.mkdir(parents=True, exist_ok=True)
        atomic(folder / 'status.json', dict(id=task, operation=op, status=state, parameters=params or {}, finished=time.time()))
        atomic(folder / 'result.json', result)
        return folder

    def test_standardized_miller_faces_and_surface_reciprocal_geometry(self):
        primitive = self.root / 'POSCAR_primitive'
        Poscar(SpacegroupAnalyzer(self.bulk).get_primitive_standard_structure()).write_file(primitive)
        task = '1' * 32
        folder = self.write_task(task, 'surface_analyze', {})
        result = analyze_surface_poscars(self.project, self.root, mode='all', max_miller=2,
                                        _visualization_dir=folder / 'surface-cells')
        first, second = result['records']
        planes = first['miller_planes']
        self.assertEqual([entry['hkl'] for entry in planes], [entry['hkl'] for entry in second['miller_planes']])
        self.assertEqual(len(planes), 6)
        originals = self.poscar.read_bytes()
        for hkl in ((1, 0, 0), (1, 1, 0), (1, 1, 1)):
            index = next(index for index, plane in enumerate(planes) if plane['hkl'] == hkl)
            snapshot = surface_view(str(self.root), task, 0, 'plane', index)
            self.assertEqual(snapshot['surface']['layers'], 4)
            self.assertEqual(snapshot['structure']['pbc'], [True, True, False])
            zone = brillouin_zone(snapshot['structure']['lattice'], 2)
            self.assertAlmostEqual(zone['measure'], (2 * 3.141592653589793)**2 / snapshot['surface']['area'])
        self.assertFalse((self.root / 'generated' / 'surface').exists())
        self.assertEqual(self.poscar.read_bytes(), originals)

    def generated_cases(self):
        generated = generate_surface_slabs(self.project, self.poscar, max_miller=1, surfaces='111', layers='4 5',
                                           prepare_lsf=False, prepare_potcar=False)
        task = '2' * 32
        self.assertEqual(generated['created'], 2, generated['errors'])
        self.write_task(task, 'surface_generate', generated)
        return task, [Path(row['workdir']) for row in generated['rows']]

    def test_typical_crystal_faces_and_polar_directions(self):
        options = dict(max_miller=3, surfaces='typical', layers='6', prepare_lsf=False, prepare_potcar=False)
        result = generate_surface_slabs(self.project, self.poscar, **options)
        self.assertEqual(result['chosen_hkls'], ['111', '100', '110'])
        self.assertEqual(result['created'], 3, result['errors'])

        tetragonal = Structure(Lattice.tetragonal(4, 7), ['Pb', 'Ti'], [[0, 0, 0], [0, 0, .27]])
        conventional, _, info = standardize_bulk_structure(tetragonal)
        faces = typical_miller_indices(conventional, info['crystal_system'])
        self.assertIn((1, 0, 0), faces)
        self.assertIn((0, 0, -1), faces)
        self.assertIn((0, 0, 1), faces)
        self.assertNotIn((0, 1, 0), faces)

    def test_surface_energy_convergence_uses_bulk_e0_and_groups_only_comparable_slabs(self):
        from ase.build import fcc100
        from ase.io import write

        family = self.root / 'generated/surface/Cu100'

        def slab(layers, energy, *, termination=1, cutoff=400, converged=True, element='Cu'):
            case = family / f'termination_{termination}/{layers}_layers/1x1'
            case.mkdir(parents=True)
            write(case / 'POSCAR', fcc100(element, (1, 1, layers), a=4, vacuum=8), format='vasp')
            (case / 'INCAR').write_text(f'ENCUT = {cutoff}\n')
            (case / 'KPOINTS').write_text('fixture')
            (case / 'POTCAR').write_text('fixture')
            (case / 'OUTCAR').write_text('reached required accuracy\n' if converged else 'fatal error\n')
            (case / 'OSZICAR').write_text(f' 1 F= -999 E0= {energy}\n')
            atomic(case / 'workflow.json', {'source_poscar':str(self.poscar), 'surface_hkl':'100',
                'termination_index':termination, 'requested_layers':layers, 'fixed_bottom_layers':2})
            return case

        (self.root / 'INCAR').write_text('ENCUT = 400\n')
        (self.root / 'OUTCAR').write_text('reached required accuracy\n')
        (self.root / 'OSZICAR').write_text(' 1 F= -100 E0= -16\n')
        thin = slab(4, -12)
        thick = slab(6, -21)
        (thick / 'POTCAR').unlink()
        separate = slab(5, -17, termination=2)
        wrong_cutoff = slab(7, -24, cutoff=450)
        failed = slab(8, -31, converged=False)
        different_composition = slab(9, -32, element='Au')

        result = analyze_generated_slab_vasp_results(self.project, family)
        rows = {r['workdir']:r for r in result['rows']}
        series = result['surface_energy']['series']
        self.assertEqual([group['workdirs'] for group in series], [[str(thin), str(thick)], [str(separate)]])
        self.assertAlmostEqual(rows[str(thin)]['area_a2'], 8)
        self.assertAlmostEqual(rows[str(thin)]['surface_energy_j_per_m2'], 4/16*16.02176634)
        self.assertAlmostEqual(rows[str(thick)]['surface_energy_j_per_m2'], 3/16*16.02176634)
        self.assertAlmostEqual(rows[str(thick)]['excess_energy_ev_per_atom'], .5)
        self.assertEqual(rows[str(thick)]['missing_inputs'], 'POTCAR')
        self.assertEqual(rows[str(thick)]['actual_detected_layers'], 6)
        self.assertEqual(rows[str(thick)]['fixed_bottom_layers'], 2)
        for path, reason in ((wrong_cutoff,'encut_mismatch'), (failed,'slab_unconverged'),
                             (different_composition,'not_stoichiometric')):
            self.assertEqual(rows[str(path)]['surface_energy_reason'], reason)
            self.assertNotIn('surface_energy_j_per_m2', rows[str(path)])
        self.assertIn('excess_energy_ev_per_atom', Path(result['files']['csv']).read_text().splitlines()[0])
        invalid = analyze_generated_slab_vasp_results(self.project, thin, bulk_reference=thick)
        self.assertEqual(invalid['rows'][0]['surface_energy_reason'], 'slab_as_bulk')

    def test_failed_layer_count_retries_legacy_empty_case(self):
        options = dict(surfaces='(2,2,1)', layers='6', prepare_lsf=False, prepare_potcar=False)
        first = generate_surface_slabs(self.project, self.poscar, **options)
        case, = first['rows']
        workdir = Path(case['workdir'])
        self.assertEqual(case['status'], 'failed')
        self.assertEqual(case['error_code'], 'layer_count_unavailable')
        self.assertTrue({4, 8}.issubset(case['available_layer_counts']))
        self.assertFalse(workdir.exists())
        workdir.mkdir(parents=True)
        task = '4' * 32
        self.write_task(task, 'surface_generate', {**first, 'rows':[{**case, 'status':'skipped_existing'}]})
        self.assertTrue(surface_review(str(self.root), task)['rows'][0]['needs_retry'])
        repeated = generate_surface_slabs(self.project, self.poscar, **options)
        self.assertEqual(repeated['skipped_existing'], 0)
        self.assertEqual(repeated['rows'][0]['status'], 'failed')
        self.assertFalse((workdir / 'POSCAR').exists())
        thinner = generate_surface_slabs(self.project, self.poscar, **{**options, 'layers':'4'})
        self.assertEqual(thinner['created'], 1, thinner['errors'])

    def test_retry_failed_packaging_then_reuse_and_remove_valid_structure(self):
        options = dict(surfaces='111', layers='6', prepare_lsf=False, prepare_potcar=False, fixed_bottom_layers=2)
        with patch('surface_workflow.workflows.surface.prepare_vasp_package', side_effect=ValueError('POTCAR unavailable')):
            failed = generate_surface_slabs(self.project, self.poscar, **options)
        case = Path(failed['rows'][0]['workdir'])
        self.assertFalse(case.exists())
        self.assertNotIn('n_atoms', failed['rows'][0])
        case.mkdir()  # Simulate the empty case directories left by older runs.
        retried = generate_surface_slabs(self.project, self.poscar, **options)
        self.assertEqual(retried['created'], 1, retried['errors'])

        task = '5' * 32
        self.write_task(task, 'surface_generate', retried)
        reused = generate_surface_slabs(self.project, self.poscar, **{**options, 'fixed_bottom_layers':3})
        self.assertEqual(reused['skipped_existing'], 1)
        self.assertEqual(reused['rows'][0]['fixed_bottom_layers'], 2)
        self.write_task('6' * 32, 'surface_generate', reused)
        review = surface_review(str(self.root), '6' * 32)['rows'][0]
        self.assertTrue(review['removable'])
        self.assertEqual(review['geometry']['fixed_bottom_layers'], 2)
        removed = surface_review(str(self.root), '6' * 32, remove=0)['rows'][0]
        self.assertTrue(removed['removed'])
        self.assertTrue((Path(removed['recycle_path']) / 'POSCAR').is_file())

    def test_recycle_only_idle_owned_cases_and_keep_original_inputs(self):
        task, (first, second) = self.generated_cases()
        current = surface_review(str(self.root), task)
        self.assertTrue(current['rows'][0]['removable'])
        self.assertEqual(current['rows'][0]['missing'], ['POTCAR'])
        original = (first / 'POSCAR').read_bytes()
        self.write_task('3' * 32, 'jobs_submit', {}, {'workdirs':[str(second)]}, state='queued')
        with self.assertRaisesRegex(ValueError, '尚未提交'):
            surface_review(str(self.root), task, remove=1)
        removed = surface_review(str(self.root), task, remove=0)['rows'][0]
        self.assertTrue(removed['removed'])
        self.assertFalse(first.exists())
        self.assertEqual((Path(removed['recycle_path']) / 'POSCAR').read_bytes(), original)
        self.assertNotIn(removed['recycle_path'], [row['workdir'] for row in find_vasp_workdirs(self.project, self.root)])

    def test_batch_applies_surface_checks_before_shared_scheduler(self):
        _, (first, second) = self.generated_cases()
        for path in [first, second]:
            (path / 'POTCAR').write_text('fixture', encoding='utf-8')
        (second / 'KPOINTS').write_text('mesh\n0\nGamma\n4 4 2\n0 0 0\n', encoding='utf-8')
        scheduler = Mock()
        scheduler.submit.return_value = Mock(status='submitted', job_id='123', command='bsub', output='accepted')
        with patch('surface_workflow.workflows.jobs.make_scheduler', return_value=scheduler):
            result = submit_vasp_workdirs(self.project, [first, second], dry_run=False, surface_inputs='verify')
        scheduler.submit.assert_called_once()
        self.assertEqual(result['submitted'][0]['job_id'], '123')
        self.assertIn('KPOINTS', result['skipped_surface_inputs'][0]['reason'])

    def test_surface_job_handoff_rejects_other_workdirs(self):
        task, (first, _) = self.generated_cases()
        app = create_app(self.root.parent / 'state', 'test')
        current = app.state.store.put('project', {'root':str(self.root)})
        launch = Mock(return_value={'id':'f' * 32})
        with (TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer test'}) as client,
              patch('surface_workflow.web.tasks.launch', launch)):
            body = dict(project_id=current['id'], operation='jobs_submit', surface_generation=task,
                        approved=True, idempotency_key='surface-test', parameters=dict(workdirs=[str(first)],
                            dry_run=False, surface_inputs='complete'))
            self.assertEqual(client.post('/api/tasks', json=body).status_code, 200)
            self.assertEqual(launch.call_args.kwargs['parameters']['surface_inputs'], 'complete')
            body['parameters']['workdirs'] = [str(self.root)]
            self.assertEqual(client.post('/api/tasks', json=body).status_code, 400)
            launch.assert_called_once()
