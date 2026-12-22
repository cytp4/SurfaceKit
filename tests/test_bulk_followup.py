import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from fastapi.testclient import TestClient
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from surface_workflow.project import Project
from surface_workflow.web import tasks
from surface_workflow.web.app import create_app
from surface_workflow.workflows import bulk
from surface_workflow.workflows.bulk_followup import FollowupSelection, append_bulk_followup, preview_bulk_followup
from surface_workflow.workflows.jobs import submit_vasp_workdirs


class BulkFollowupTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.project = Project(self.base / 'project')
        self.root = self.project.path('generated', 'bulk', 'scan')

    def make_scan(self, crystal, lattice, include_base=True, scales=(.98, .99, 1, 1.01, 1.02)):
        self.root.mkdir(parents=True)
        structure = Structure(lattice, ['Cu'], [[.1, .2, .3]], site_properties={
            'selective_dynamics': [[True, False, True]],
        })
        parameters = bulk.get_independent_parameters(crystal)
        if include_base:
            Poscar(structure).write_file(self.root / 'POSCAR')
        (self.root / 'scan_info.json').write_text(json.dumps({'symmetry': {'crystal_system': crystal},
                                                              'independent_parameters': parameters}), encoding='utf-8')
        rows = []
        for label, scales in bulk.generate_parameter_combinations(parameters, list(scales)):
            case = self.root / label
            case.mkdir()
            shifted = bulk.build_scaled_structure_by_params(structure, crystal, scales)
            Poscar(shifted).write_file(case / 'POSCAR')
            (case / 'INCAR').write_text('ENCUT = 400\nISIF = 2\n', encoding='ascii')
            (case / 'KPOINTS').write_text('original KPOINTS\n0\nGamma\n4 4 4\n0 0 0\n', encoding='ascii')
            (case / 'POTCAR').write_text('test POTCAR\n', encoding='ascii')
            energy = -3.2 + sum(40*(v-1.008)**2 for v in scales.values())
            (case / 'OUTCAR').write_text(' reached required accuracy\n', encoding='ascii')
            (case / 'OSZICAR').write_text(f' 1 F= {energy:.10f} E0= {energy:.10f}\n', encoding='ascii')
            rows.append(bulk.analyze_case_dir(case))
        analysis = {'root': str(self.root), 'results': rows, 'eos': {'success': len(parameters) == 1,
                    'v0': structure.volume*1.008**3}, 'independent_parameters': parameters}
        (self.root / 'bulk_analysis.json').write_text(json.dumps(analysis), encoding='utf-8')
        return rows

    def test_manually_add_case_in_place_and_refit(self):
        rows = self.make_scan('cubic', Lattice.cubic(3.6))
        selection = FollowupSelection.model_validate({'points': [
            {'lengths': {'a': 3.6}}, {'lengths': {'a': 3.61234}}, {'lengths': {'a': 3.61234}},
        ]})
        plan = preview_bulk_followup(self.root, selection)
        self.assertEqual(plan['axis_groups'], [('a', 'b', 'c')])
        self.assertEqual([row['status'] for row in plan['rows']], ['existing', 'ready', 'existing'])
        self.assertAlmostEqual(plan['fitted_lengths']['a'], 3.6*1.008)
        self.assertEqual(len(list(self.root.iterdir())), len(rows)+3)
        result = append_bulk_followup(self.project, self.root, selection, plan['plan_id'], prepare_lsf=False)
        new = Path(result['rows'][1]['workdir'])
        poscar = Poscar.from_file(new / 'POSCAR')
        self.assertEqual(result['created'], 1)
        self.assertEqual(new.parent, self.root)
        self.assertListEqual(list(poscar.selective_dynamics[0]), [True, False, True])
        self.assertAlmostEqual(poscar.structure.lattice.a, 3.61234, places=5)
        self.assertAlmostEqual(poscar.structure.lattice.b, poscar.structure.lattice.a)
        self.assertEqual((new/'INCAR').read_bytes(), (Path(plan['template'])/'INCAR').read_bytes())
        self.assertEqual((new/'KPOINTS').read_bytes(), (Path(plan['template'])/'KPOINTS').read_bytes())
        self.assertEqual((new/'POTCAR').read_bytes(), (Path(plan['template'])/'POTCAR').read_bytes())
        self.assertFalse((new/'vasp.lsf').exists())
        self.assertEqual(preview_bulk_followup(self.root, selection)['ready'], 0)
        with self.assertRaisesRegex(ValueError, '重新预览'):
            append_bulk_followup(self.project, self.root, selection, plan['plan_id'])
        (new/'OUTCAR').write_text('reached required accuracy\n')
        (new/'OSZICAR').write_text('1 F= -3.25 E0= -3.25\n')
        latest = bulk.analyze_bulk_scan_results(self.project, self.root)['analyses'][0]
        self.assertEqual(latest['converged_count'], len(rows)+1)
        self.assertIn(new.name, [row['directory'] for row in latest['results']])

    def test_multiaxis_plan_reconstructs_reference_and_refines_axes(self):
        self.make_scan('hexagonal', Lattice.hexagonal(3, 6), include_base=False)
        plan = preview_bulk_followup(self.root, FollowupSelection(strategy='refine', span=.01, step=.005))
        self.assertEqual(plan['axes'], ['a', 'c'])
        self.assertEqual(plan['axis_groups'], [('a', 'b'), ('c',)])
        self.assertAlmostEqual(plan['reference_lengths']['a'], 3)
        self.assertAlmostEqual(plan['reference_lengths']['c'], 6)
        self.assertEqual(len(plan['rows']), 9)
        self.assertIsNone(plan['fitted_lengths'])
        for row in plan['rows']:
            self.assertAlmostEqual(row['lengths']['b'], row['lengths']['a'])
            self.assertTrue(any(abs(row['lengths'][axis]-plan['center_lengths'][axis]) < 1e-7 for axis in plan['axes']))
        with self.assertRaisesRegex(ValueError, '独立晶格'):
            preview_bulk_followup(self.root, FollowupSelection.model_validate({'points': [{'lengths': {'a': 3.1}}]}))

    def test_web_preview_and_job_approval_then_generate_in_worker(self):
        self.make_scan('cubic', Lattice.cubic(3.6))
        (self.project.root/'workflow.toml').write_text('[scheduler]\ndry_run = true\n', encoding='utf-8')
        app = create_app(self.base / 'state', 'followup-test')
        client = TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer followup-test'})
        self.addCleanup(client.close)
        project = client.post('/api/projects', json={'name':'Cu test', 'root':str(self.project.root)}).json()
        endpoint = '/api/projects/' + project['id']
        data = {'root': str(self.root), 'selection': {'points': [{'lengths': {'a':3.635}}]}}
        reply = client.post(endpoint+'/bulk-followup-preview', json=data)
        self.assertEqual(reply.status_code, 200, reply.text)
        plan = reply.json()
        self.assertEqual(plan['ready'], 1)
        params = {**data, 'plan_id': plan['plan_id'], 'queue':'mem256', 'nodes':.5, 'prepare_lsf':True}
        request = {'project_id':project['id'], 'operation':'bulk_followup', 'parameters':{**params, 'submit':True},
                   'idempotency_key':'followup-submit-check'}
        with patch('surface_workflow.workflows.bulk_followup.submit_vasp_workdirs') as submit:
            self.assertEqual(client.post('/api/tasks', json=request).status_code, 400)
            submit.assert_not_called()
        request.update(parameters=params, idempotency_key='followup-generate')
        response = client.post('/api/tasks', json=request)
        self.assertEqual(response.status_code, 200, response.text)
        task = response.json()['id']
        proc = tasks._CHILDREN.get(task)
        if proc is not None:
            proc.wait(30)
        record = client.get(endpoint+'/tasks/'+task).json()
        self.assertEqual(record['status'], 'succeeded', record.get('error'))
        self.assertEqual(record['result']['created'], 1)
        workdir = Path(plan['rows'][0]['workdir'])
        self.assertTrue((workdir/'POSCAR').is_file())
        self.assertIn('#BSUB -n 28', (workdir/'vasp.lsf').read_text(encoding='utf-8'))
        self.assertFalse((workdir/'submit_info.json').exists())
        self.assertTrue(record['result']['rows'][0]['input_complete'])
        self.assertTrue(record['result']['rows'][0]['lsf_prepared'])
        handoff = {'project_id':project['id'], 'operation':'jobs_submit', 'parent_task':task,
                   'followup_preparation':task,
                   'parameters':{'workdirs':[str(workdir)], 'queue':'mem256', 'nodes':.5, 'refresh_lsf':False},
                   'idempotency_key':'confirmed-selection'}
        self.assertEqual(client.post('/api/tasks', json=handoff).status_code, 400)
        handoff['approved'] = True
        wrong = dict(handoff, parameters=dict(handoff['parameters'], workdirs=[str(self.root/'a_1.000')]))
        self.assertEqual(client.post('/api/tasks', json=wrong).status_code, 400)
        submitted = client.post('/api/tasks', json=handoff)
        self.assertEqual(submitted.status_code, 200, submitted.text)
        job = submitted.json()['id']
        worker = tasks._CHILDREN.get(job)
        if worker is not None:
            worker.wait(30)
        receipt = client.get(endpoint+'/tasks/'+job).json()
        self.assertEqual(receipt['status'], 'succeeded', receipt.get('error'))
        self.assertEqual(receipt['result']['submitted'][0]['status'], 'dry_run')
        self.assertEqual(receipt['result']['cores'], 28)
        handoff['idempotency_key'] = 'retry-confirmed-selection'
        self.assertEqual(client.post('/api/tasks', json=handoff).json()['id'], job)

        original_call = app.state.executor.call
        formal_task = {}
        formal_key = []
        scheduler_result = subprocess.CompletedProcess('bsub < vasp.lsf', 0, 'Job <57421> is submitted.', '')

        async def execute(selected, action, **arguments):
            if action == 'task_launch' and arguments.get('operation') == 'jobs_submit' and arguments['parameters'].get('dry_run') is False:
                formal_key.append(arguments['key'])
                result = submit_vasp_workdirs(self.project, **arguments['parameters'])
                formal_task.update(id='b'*32, status='succeeded', operation='jobs_submit', result=result,
                                   parameters=arguments['parameters'])
                return formal_task
            if action == 'task_status' and arguments['id'] == formal_task.get('id'):
                return formal_task
            return await original_call(selected, action, **arguments)

        real = {**handoff, 'parameters':{**handoff['parameters'], 'dry_run':False}}
        with (patch.object(app.state.executor, 'call', side_effect=execute),
              patch('surface_workflow.scheduler.subprocess.run', return_value=scheduler_result) as bsub):
            response = client.post('/api/tasks', json=real)
            self.assertEqual(response.status_code, 200, response.text)
            actual = response.json()
            self.assertEqual(actual['result']['submitted'][0]['job_id'], '57421')
            self.assertFalse(actual['result']['dry_run'])
            self.assertTrue(Project(self.project.root).config.dry_run)
            self.assertEqual(formal_key, ['bulk-followup-live:'+task])
            self.assertEqual(client.post('/api/tasks', json=real).json()['id'], actual['id'])
            repeated = submit_vasp_workdirs(self.project, **real['parameters'])
            self.assertEqual(repeated['skipped'][0]['status'], 'skipped_already_submitted')
            bsub.assert_called_once()

    def test_rhombohedral_basis_links_all_axes_despite_legacy_scan_labels(self):
        self.make_scan('trigonal', Lattice.rhombohedral(3.5, 76))
        selection = FollowupSelection.model_validate({'points': [{'lengths': {'b': 3.61}}]})
        plan = preview_bulk_followup(self.root, selection)
        self.assertEqual(plan['axes'], ['a'])
        self.assertEqual(plan['axis_groups'], [('a', 'b', 'c')])
        self.assertTrue(plan['symmetry_reduced_parameters'])
        self.assertEqual(plan['rows'][0]['scale_dict']['a'], plan['rows'][0]['scale_dict']['c'])
        incompatible = FollowupSelection.model_validate({'points': [{'lengths': {'a':3.6,'c':3.7}}]})
        with self.assertRaisesRegex(ValueError, '等价晶轴'):
            preview_bulk_followup(self.root, incompatible)
        result = append_bulk_followup(self.project, self.root, selection, plan['plan_id'], prepare_lsf=False)
        directory = Path(result['rows'][0]['workdir'])
        original = Poscar.from_file(self.root/'POSCAR').structure
        appended = Poscar.from_file(directory/'POSCAR').structure
        self.assertEqual(SpacegroupAnalyzer(original).get_space_group_number(), SpacegroupAnalyzer(appended).get_space_group_number())

    def test_auto_refinement_can_interpolate_between_thousandth_scales(self):
        self.make_scan('hexagonal', Lattice.hexagonal(3, 6), scales=(1.007, 1.008, 1.009))
        plan = preview_bulk_followup(self.root, FollowupSelection(strategy='optimize'))
        self.assertEqual(plan['ready'], 4)
        self.assertTrue(all(row['origin'] == 'refinement' for row in plan['rows']))
        self.assertEqual({name for row in plan['rows'] for name in row['scale_dict'].values()}, {1.0075, 1.008, 1.0085})
