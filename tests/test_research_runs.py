from pathlib import Path
import tempfile, uuid, unittest, json
from unittest.mock import patch
from surface_workflow.web.research import research, _sample
from surface_workflow.web.research_runs import research_run, convergence, INPUTS
from surface_workflow.scheduler import SubmitResult
from surface_workflow.web.app import create_app
from fastapi.testclient import TestClient


class RunTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.pos = self.root / 'POSCAR'
        self.pos.write_bytes(_sample('pag111'))
        self.pot = self.root / 'POTCAR'
        self.pot.write_text('TITEL = TEST Ag demo\nENMAX = 247;\nTITEL = TEST P demo\nENMAX = 378;\n')
        self.folder = research(self.root, dict(action='create', name='P–Ag'))['changed']
        self.id = research(
            self.root, dict(action='create', target=self.folder, expected=1, name='P/Ag', source='POSCAR')
        )['changed']
        self.request = dict(target=self.id, version=1, profile='adsorption_relax', queue='mem64', nodes=1)

    def call(self, action, **kw):
        return research_run(self.root, dict(self.request, action=action, **kw))

    def prepare(self):
        preview = self.call('preview')
        self.assertFalse(preview['blockers'])
        self.request.update(run=uuid.uuid4().hex, fingerprint=preview['fingerprint'])
        case = self.call('prepare')['record']
        self.assertEqual(self.call('prepare')['record'], case)
        return self.root / case['path']

    def test_actual_package_and_result(self):
        first = research(self.root, {'action': 'list'})['records'][-1]
        raw = (self.root / first['versions'][0]['path']).read_bytes()
        settings = dict(
            values=dict(encut=450, ediff=1e-7, ediffg=-0.01, ispin=2, sigma=0.1, kspacing=0.19),
            auto=False,
            locks=['encut'],
            thresholds={'encut': 1, 'kpoints': 10},
        )
        research(self.root, dict(action='parameters', settings=settings, target=self.id, expected=1))
        self.request['version'] = 2
        preview = self.call('preview')
        self.assertNotIn('TITEL', json.dumps(preview))
        self.assertFalse((self.root / 'SurfaceKit' / self.id / 'calculations').exists())
        work = self.prepare()
        self.assertTrue(all((work / k).is_file() for k in INPUTS))
        self.assertEqual((work / 'POTCAR').read_bytes(), self.pot.read_bytes())
        self.assertEqual((work / 'POSCAR').read_bytes(), raw)
        incar = (work / 'INCAR').read_text()
        for value in ['ENCUT = 450', 'EDIFF = 1e-07', 'EDIFFG = -0.01', 'ISPIN = 2', 'SIGMA = 0.1']:
            self.assertIn(value, incar)
        self.assertNotIn('KSPACING', incar)
        self.assertEqual(preview['mesh'][2], 1)
        self.assertEqual(preview['spacing'], 0.19)
        self.assertIn('#BSUB -n 24', (work / 'vasp.lsf').read_text())
        with patch('surface_workflow.scheduler.subprocess.run', side_effect=AssertionError):
            self.assertEqual(self.call('simulate')['record']['status'], 'dry_run')
        with self.assertRaises(ValueError):
            self.call('submit', approved=True)
        (work / 'OSZICAR').write_text(' 1 F= -12 E0= -12.0100\n')
        (work / 'CONTCAR').write_bytes(raw)
        self.assertFalse(self.call('inspect')['result']['can_apply'])
        (work / 'OUTCAR').write_text('reached required accuracy\n')
        info = self.call('inspect')['result']
        self.assertEqual(info['energy'], -12.01)
        self.assertTrue(info['can_apply'])
        (work / 'vasprun.xml').write_text('<modeling>')
        self.assertFalse(self.call('inspect')['result']['can_apply'])
        (work / 'vasprun.xml').unlink()
        with self.assertRaises(ValueError):
            self.call('apply', expected=2, result_digest='0' * 64)
        (work / 'OSZICAR').write_text(' 1 F= -12 E0= -12.0200\n')
        with self.assertRaises(ValueError):
            self.call('apply', expected=2, result_digest=info['result_digest'])
        info = self.call('inspect')['result']
        new = self.call('apply', expected=2, result_digest=info['result_digest'])['item']
        self.assertEqual(new['versions'][0], first['versions'][0])
        self.assertEqual(new['versions'][2]['calculation']['run'], self.request['run'])
        self.assertEqual(new['versions'][2]['settings'], new['versions'][1]['settings'])
        with self.assertRaises(ValueError):
            self.call('apply', expected=3, result_digest=info['result_digest'])

    def test_binding_and_duplicate_submission(self):
        (self.root / 'workflow.toml').write_text('[scheduler]\ndry_run=false\n')
        work = self.prepare()
        with patch(
            'surface_workflow.scheduler.LSFScheduler.submit',
            return_value=SubmitResult('submitted', '123', 'mock'),
        ) as fake:
            with self.assertRaises(ValueError):
                self.call('submit')
            fake.assert_not_called()
            self.assertEqual(self.call('submit', approved=True)['record']['job_id'], '123')
            with self.assertRaises(ValueError):
                self.call('submit', approved=True)
            fake.assert_called_once()
        (work / 'vasp.lsf').write_text('changed')
        with self.assertRaises(ValueError):
            self.call('inspect')

    def test_changed_run_limit_requires_fresh_inputs(self):
        config = self.root / 'workflow.toml'
        config.write_text('[scheduler]\ndry_run=false\nrun_limit_minutes=10\n')
        work = self.prepare()
        self.assertIn('#BSUB -W 10\n', (work / 'vasp.lsf').read_text())
        config.write_text('[scheduler]\ndry_run=false\nrun_limit_minutes=5\n')
        with patch('surface_workflow.scheduler.LSFScheduler.submit') as submit:
            with self.assertRaisesRegex(ValueError, '运行时限'):
                self.call('submit', approved=True)
            submit.assert_not_called()

    def test_stale_potcar_and_absent_source(self):
        preview = self.call('preview')
        self.pot.write_text(self.pot.read_text() + 'changed')
        with self.assertRaises(ValueError):
            self.call('prepare', run=uuid.uuid4().hex, fingerprint=preview['fingerprint'])
        self.pot.unlink()
        self.assertTrue(self.call('preview')['blockers'])

    def test_scan_threshold_and_incomplete_results(self):
        self.request.update(scan='encut', cutoffs=[400, 450, 500], tolerance=10)
        directory = self.prepare()
        self.assertEqual(self.call('simulate')['record']['status'], 'dry_run')
        for i in [1, 2, 3]:
            work = directory / f'point-{i:02d}'
            incar = (work / 'INCAR').read_text()
            self.assertIn('ENCUT = ' + str(350 + 50 * i), incar)
            self.assertIn('NSW = 0', incar)
            self.assertEqual((work / 'KPOINTS').read_text(), (directory / 'point-01/KPOINTS').read_text())
            (work / 'OSZICAR').write_text(f'E0= {-120-i*.13}\n')
            if i != 2:
                (work / 'OUTCAR').write_text('reached required accuracy')
        self.assertFalse(self.call('inspect')['series']['complete'])
        (directory / 'point-02/OUTCAR').write_text('reached required accuracy')
        series = self.call('inspect')['series']
        self.assertTrue(series['converged'])
        self.assertAlmostEqual(series['rows'][1]['delta'], 2)
        self.assertFalse(self.call('inspect', tolerance=1)['series']['converged'])
        self.assertFalse(self.call('inspect', tolerance=1.5)['series']['converged'])
        self.assertTrue(convergence([(1, -10), (2, -10.001), (3, -10.002)], 1, 1)['converged'])

    def test_mesh_scan(self):
        self.request.update(scan='kpoints', meshes=[[n, n, 1] for n in (3, 5, 7)])
        directory = self.prepare()
        self.assertIn('5 5 1', (directory / 'point-02/KPOINTS').read_text())
        self.assertEqual(
            (directory / 'point-01/INCAR').read_bytes(), (directory / 'point-03/INCAR').read_bytes()
        )
        with self.assertRaises(ValueError):
            self.call('preview', meshes=[[2, 2, 1], [3, 3, 1], [4, 4, 2]])
        with self.assertRaises(ValueError):
            self.call('preview', meshes=[[2, 2, 1], [3, 3, 1], [3, 3, 1]])

    def test_library_import(self):
        (self.root / 'inputs/bulk').mkdir(parents=True)
        (self.root / 'inputs/bulk/Ag.vasp').write_bytes(_sample('ag111'))
        record = research(
            self.root,
            dict(
                action='create',
                target=self.folder,
                expected=1,
                name='Ag',
                source='Ag.vasp',
                library='inputs',
            ),
        )['records'][-1]
        self.assertEqual(record['versions'][0]['formula'], 'Ag64')
        with self.assertRaises(ValueError):
            research(
                self.root,
                dict(
                    action='create',
                    target=self.folder,
                    expected=1,
                    name='Ag',
                    source='../../POSCAR',
                    library='inputs',
                ),
            )

    def test_offline_submit_refused(self):
        with TestClient(
            create_app(self.root / 'state', 'test'),
            base_url='http://localhost',
            headers={'Authorization': 'Bearer test'},
        ) as c:
            for action in ('prepare', 'simulate', 'submit', 'apply'):
                res = c.post(
                    '/api/studio/offline/runs', json={**self.request, 'action': action, 'approved': True}
                )
                self.assertEqual(res.status_code, 400)

    def test_threshold_history_and_locked_variables(self):
        settings = dict(
            values=dict(kspacing=0.21, encut=400), locks=['kspacing'], thresholds=dict(encut=1, kpoints=2.5)
        )
        out = research(self.root, dict(action='parameters', settings=settings, target=self.id, expected=1))
        v = next(t for t in out['records'] if t['id'] == self.id)['versions'][-1]
        self.assertIn('encut_threshold', [change['key'] for change in v['changes']])
        self.request.update(version=2)
        encut = self.call('preview', scan='encut', cutoffs=[400, 450, 500])
        self.assertEqual(encut['tolerance'], 1)
        self.assertFalse(encut['blockers'])
        grid = self.call('preview', scan='kpoints', meshes=[[n, n, 1] for n in (3, 5, 7)])
        self.assertEqual(grid['tolerance'], 2.5)
        self.assertIn('已锁定', ''.join(grid['blockers']))
        with self.assertRaises(ValueError):
            self.call('preview', tolerance=0)
        for energies in [(-2, -2, -2, -1), (-2, None, -2, -2, -2), (-1, -1, -1, float('nan'))]:
            self.assertFalse(convergence(list(enumerate(energies)), 1, 10)['converged'])

    def test_partial_scan_does_not_retry_on_disconnect(self):
        (self.root / 'workflow.toml').write_text('[scheduler]\ndry_run=false\n')
        self.request.update(scan='encut', cutoffs=[400, 450, 500])
        self.prepare()
        with patch(
            'surface_workflow.scheduler.LSFScheduler.submit',
            side_effect=[SubmitResult('submitted', '42', 'mock'), RuntimeError('lost receipt')],
        ) as fake:
            with self.assertRaisesRegex(ValueError, '回执'):
                self.call('submit', approved=True)
            record = self.call('inspect')['record']
            self.assertEqual(record['status'], 'partial')
            self.assertEqual([c['status'] for c in record['cases']], ['submitted', 'uncertain', 'prepared'])
            with self.assertRaises(ValueError):
                self.call('submit', approved=True)
            self.assertEqual(fake.call_count, 2)

    def test_assemble_project_potcar(self):
        (self.root / 'workflow.toml').write_text(
            '[paths]\npotcar_root="potentials"\n[vasp]\npotcar_pbe_policy="manual"\n'
        )
        expected = b''
        for element, value in [('Ag', 239), ('P', 378)]:
            directory = self.root / 'potentials' / element
            directory.mkdir(parents=True)
            data = f'VRHFIN = {element}: demo\nENMAX = {value};\n'.encode()
            (directory / 'POTCAR').write_bytes(data)
            expected += data
        self.id = research(
            self.root, dict(action='create', target=self.folder, expected=1, name='PAg', sample='pag111')
        )['changed']
        self.request.update(target=self.id)
        work = self.prepare()
        self.assertEqual((work / 'POTCAR').read_bytes(), expected)
        self.assertIn('ENCUT = 400', (work / 'INCAR').read_text())
