"""All scheduler interactions are mocked. No real jobs, credentials or calculation files."""

from pathlib import Path
import json
import tempfile
import unittest
import uuid
from unittest.mock import patch

from surface_workflow.web.job_center import job_center, progress
from surface_workflow.web.research import research, _sample
from surface_workflow.web.research_runs import research_run


class CenterTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        (self.root / 'POSCAR').write_bytes(_sample('ag_bulk'))
        (self.root / 'POTCAR').write_text('TITEL = TEST Ag demo\nENMAX = 249;\n')
        (self.root / 'workflow.toml').write_text('[scheduler]\ndry_run=false\n')
        self.project = research(self.root, dict(action='create', name='Ag project'))['changed']
        self.task = research(
            self.root, dict(action='create', name='Bulk', source='POSCAR', target=self.project, expected=1)
        )['changed']
        self.status = {}
        self.commands = []
        self.owner = patch('surface_workflow.web.job_center.getpass.getuser', return_value='fixture')
        self.scheduler = patch('surface_workflow.workflows.jobs._run_lsf_command', side_effect=self.lsf)
        self.owner.start()
        self.scheduler.start()
        self.addCleanup(self.owner.stop)
        self.addCleanup(self.scheduler.stop)

    def lsf(self, cmd, **kwargs):
        self.commands.append(cmd)
        if cmd[0] == 'bkill':
            return dict(status='ok', output='requested')
        self.assertEqual(cmd[0], 'bjobs')
        return dict(
            status='ok',
            output='\n'.join(
                f'Job <{jid}>, User <{owner}>, Status <{state}>, Queue <mem64>\nSubmitted from host <test>, CWD <{path[:27]}\n                     {path[27:]}>;'
                for jid, (state, owner, path) in self.status.items()
            ),
        )

    def prepare(self, batch=False, submit=True):
        args = dict(target=self.task, version=1, profile='bulk_relax_isif2', nodes=1, queue='mem64')
        if batch:
            args.update(scan='encut', cutoffs=[300, 350, 400])
        view = research_run(self.root, dict(args, action='preview'))
        self.assertEqual(view['blockers'], [])
        run = uuid.uuid4().hex
        r = research_run(self.root, dict(args, action='prepare', fingerprint=view['fingerprint'], run=run))[
            'record'
        ]
        self.meta = self.root / '.surfacekit-web/research/runs' / self.task / (run + '.json')
        self.work = self.root / r['path']
        if submit:
            for i, c in enumerate(r.get('cases', [r])):
                folder = self.work / c.get('name', '')
                jid = str(112 + i)
                self.status[jid] = (['RUN', 'PEND', 'EXIT'][i], 'fixture', str(folder))
                c.update(job_id=jid, status='submitted')
                (folder / 'submit_info.json').write_text(
                    json.dumps(dict(status='submitted', workdir=str(folder), job_id=jid))
                )
            self.meta.write_text(json.dumps(r))
        return r

    def rows(self):
        return job_center(self.root, dict(action='overview'))['rows']

    def call(self, action, rows, **extra):
        return job_center(self.root, dict(action=action, selection=[r['key'] for r in rows], **extra))

    def test_metrics_and_details(self):
        self.prepare()
        (self.work / 'OSZICAR').write_text(
            ' DAV:   8   -.1E+01\n 1 F= -9 E0= -1.245D+01\n 2 F= -9 E0= -12.54\n RMM: 3  -1.3\n'
        )
        (self.work / 'OUTCAR').write_text(
            'TOTAL-FORCE (eV/Angst)\n ---\n'
            + (' 0 0 0 .03 -.04 0\n' * 4)
            + '---\n TOTAL-FORCE (eV/Angst)\n ---\n 0 0 0 5 5 5\n'
        )
        (self.work / 'vasprun.xml').write_text('<modeling>')
        row = self.rows()[0]
        self.assertEqual(row['state'], 'running')
        self.assertEqual(row['project'], 'Ag project')
        self.assertEqual(row['energy'], -12.54)
        self.assertTrue(row['can_cancel'])
        d = self.call('detail', [row])['row']
        self.assertEqual((d['electronic'], d['ionic']), (3, 2))
        self.assertTrue(d['incomplete_xml'])
        self.assertEqual(d['energies'], [[1, -12.45], [2, -12.54]])
        self.assertAlmostEqual(d['force'], 0.05)
        self.assertNotIn('TITEL', json.dumps(d))
        self.assertFalse(d['can_retry'])

    def test_batch_guards_and_cancellation(self):
        self.prepare(batch=True)
        rows = self.rows()
        self.assertEqual([r['state'] for r in rows], ['running', 'pending', 'failed'])
        self.assertEqual(rows[1]['label'], '350 eV')
        self.assertEqual(rows[1]['profile'], '静态单点')
        self.assertEqual(rows[1]['nsw'], 0)
        self.assertEqual(len(self.commands), 1)
        with self.assertRaises(ValueError):
            self.call('cancel', rows[:1])
        with self.assertRaises(ValueError):
            self.call('cancel', rows, approved=True)
        old = self.status['113']
        self.status['113'] = ('RUN', 'other', old[2])
        with self.assertRaises(ValueError):
            self.call('cancel', rows[:2], approved=True)
        self.status['113'] = ('RUN', 'fixture', '/unrelated')
        with self.assertRaises(ValueError):
            self.call('cancel', rows[:2], approved=True)
        self.assertFalse(any(cmd[0] == 'bkill' for cmd in self.commands))
        self.status['113'] = old
        self.call('cancel', rows[:2], approved=True)
        self.assertEqual(
            [cmd for cmd in self.commands if cmd[0] == 'bkill'], [['bkill', '112'], ['bkill', '113']]
        )
        self.assertEqual([r['state'] for r in self.rows()], ['stopping', 'stopping', 'failed'])
        with self.assertRaises(ValueError):
            self.call('cancel', rows[:1], approved=True)

    def test_cancellation_requires_matching_receipt_and_live_configuration(self):
        self.prepare()
        row = self.rows()[0]
        receipt = self.work / 'submit_info.json'
        saved = receipt.read_bytes()
        receipt.unlink()
        self.assertFalse(self.rows()[0]['can_cancel'])
        with self.assertRaises(ValueError):
            self.call('cancel', [row], approved=True)
        receipt.write_bytes(saved)
        (self.root / 'workflow.toml').write_text('[scheduler]\ndry_run=true\n')
        self.assertFalse(self.rows()[0]['can_cancel'])
        with self.assertRaises(ValueError):
            self.call('cancel', [row], approved=True)
        self.assertFalse(any(cmd[0] == 'bkill' for cmd in self.commands))

    def test_zero_cannot_target_all_jobs(self):
        r = self.prepare()
        r['job_id'] = '0'
        self.meta.write_text(json.dumps(r))
        self.status['0'] = self.status.pop('112')
        (self.work / 'submit_info.json').write_text(
            json.dumps(dict(status='submitted', workdir=str(self.work), job_id='0'))
        )
        self.assertFalse(self.rows()[0]['can_cancel'])
        with self.assertRaises(ValueError):
            self.call('cancel', self.rows(), approved=True)
        self.assertFalse(any(cmd[0] == 'bkill' for cmd in self.commands))

    def test_absent_scheduler_and_simulation(self):
        self.prepare()
        self.status.clear()
        self.assertEqual(self.rows()[0]['state'], 'unknown')
        (self.work / 'OUTCAR').write_text('ZBRENT: fatal error')
        self.assertEqual(self.rows()[0]['state'], 'alert')
        (self.work / 'OUTCAR').unlink()
        record = json.loads(self.meta.read_text())
        record.update(status='dry_run', job_id='')
        self.meta.write_text(json.dumps(record))
        (self.work / 'OUTCAR').write_text('reached required accuracy')
        self.assertEqual(self.rows()[0]['state'], 'simulation')
        with self.assertRaises(ValueError):
            self.call('cancel', self.rows(), approved=True)

    def test_normal_zbrent_messages_do_not_flag_completed_relaxations(self):
        self.prepare()
        (self.work / 'OUTCAR').write_text(
            'ZBRENT: increasing intervall\nZBRENT: bracketing found\n'
            'ZBRENT: interpolating\nreached required accuracy\nGeneral timing and accounting\n'
        )
        (self.work / 'cal.out').write_text(
            "ZBRENT: bisectioning\nZBRENT: extrapolating\nZBRENT: can't locate minimum, use default step\n"
        )
        for stat, expected in [('DONE', 'ended'), (None, 'output')]:
            if stat:
                self.status['112'] = (stat, 'fixture', str(self.work))
            else:
                self.status.clear()
            rows = self.rows()
            for row in [rows[0], self.call('detail', rows)['row']]:
                self.assertEqual(row['state'], expected)
                self.assertTrue(row['finished'] and row['accuracy'])
                self.assertEqual(row['issues'], [])

    def test_fatal_diagnostics_are_not_hidden_by_a_footer_or_normal_steps(self):
        self.prepare()
        self.status['112'] = ('DONE', 'fixture', str(self.work))
        (self.work / 'OUTCAR').write_text(
            'ZBRENT: interpolating\nreached required accuracy\nGeneral timing and accounting\n'
        )
        for line, code in [('ZBRENT: fatal error in bracketing', 'ZBRENT'),
                           ('zbrent: failed to bracket', 'ZBRENT'),
                           ('ZBRENT: bisectioning\nBRMIX: very serious problems', 'BRMIX')]:
            (self.work / 'cal.out').write_text(line)
            row = self.rows()[0]
            self.assertEqual(row['state'], 'alert')
            self.assertEqual([item['code'] for item in row['issues']], [code])
            self.assertEqual(row['result_state'], 'failed')

    def test_relaxation_result_survives_queue_expiry_and_last_step(self):
        self.prepare()
        limit = self.rows()[0]['nsw']
        (self.work / 'OSZICAR').write_text(f'{limit} F= -12 E0= -12.5\n')
        (self.work / 'OUTCAR').write_text(
            'ZBRENT: interpolating\nreached required accuracy\nGeneral timing and accounting\n'
        )
        self.assertIsNone(self.rows()[0]['result_state'])
        for scheduler in ('DONE', None):
            if scheduler:
                self.status['112'] = (scheduler, 'fixture', str(self.work))
            else:
                self.status.clear()
            rows = self.rows()
            for row in (rows[0], self.call('detail', rows)['row']):
                self.assertEqual(row['scheduler'], scheduler)
                self.assertEqual(row['result_state'], 'converged')
                self.assertEqual(row['issues'], [])
        self.status['112'] = ('EXIT', 'fixture', str(self.work))
        self.assertEqual(self.rows()[0]['result_state'], 'failed')

    def test_static_completion_requires_output_and_energy(self):
        record = self.prepare(batch=True)
        work = self.work / record['cases'][0]['name']
        self.status['112'] = ('DONE', 'fixture', str(work))
        self.assertEqual(self.rows()[0]['result_state'], 'unverified')
        (work / 'OUTCAR').write_text('General timing and accounting\n')
        self.assertEqual(self.rows()[0]['result_state'], 'unverified')
        (work / 'OSZICAR').write_text('1 F= -1 E0= -1.2\n')
        for scheduler in ('DONE', None):
            if scheduler is None:
                self.status.clear()
            row = self.rows()[0]
            self.assertEqual(row['result_state'], 'completed')
            self.assertEqual(self.call('detail', [row])['row']['result_state'], 'completed')
        (work / 'vasprun.xml').write_text('<modeling>')
        self.assertEqual(self.rows()[0]['result_state'], 'unverified')
        (work / 'vasprun.xml').write_text('<modeling></modeling>')
        (work / 'cal.out').write_text('The electronic self-consistency was not achieved')
        self.assertEqual(self.rows()[0]['result_state'], 'unconverged')

    def test_partial_relaxation_does_not_imply_success_or_exhaustion(self):
        self.prepare()
        self.status['112'] = ('DONE', 'fixture', str(self.work))
        (self.work / 'OSZICAR').write_text('1 F= -1 E0= -1.2\n')
        for out in ('', 'reached required accuracy', 'General timing and accounting'):
            (self.work / 'OUTCAR').write_text(out)
            self.assertEqual(self.rows()[0]['result_state'], 'unverified')

    def test_done_is_not_ionic_convergence(self):
        self.prepare()
        self.status['112'] = ('DONE', 'fixture', str(self.work))
        limit = self.rows()[0]['nsw']
        self.assertGreater(limit, 0)
        (self.work / 'OSZICAR').write_text(f'{limit} F= -12 E0= -12.5\n')
        row = self.rows()[0]
        self.assertEqual(row['state'], 'alert')
        self.assertEqual(row['issues'][0]['code'], 'NSW')
        self.assertEqual(row['result_state'], 'unconverged')
        (self.work / 'OUTCAR').write_text('reached required accuracy')
        self.assertEqual(self.rows()[0]['state'], 'ended')

    def test_continue_keeps_old_files(self):
        r = self.prepare()
        self.status['112'] = ('EXIT', 'fixture', str(self.work))
        (self.work / 'cal.out').write_text('ZBRENT')
        v = (self.work / 'POSCAR').read_bytes()
        file = self.work / 'CONTCAR'
        file.write_bytes(v)
        row = self.call('detail', self.rows())['row']
        self.assertTrue(row['checkpoint'])
        self.assertEqual(row['issues'][0]['code'], 'ZBRENT')
        file.write_bytes(v + b'\n')
        with self.assertRaisesRegex(ValueError, '变化'):
            self.call('continue', [row], approved=True, checkpoint=row['checkpoint'])
        row = self.call('detail', self.rows())['row']
        result = self.call('continue', [row], approved=True, checkpoint=row['checkpoint'])
        child = next(
            t for t in research(self.root, {'action': 'list'})['records'] if t['id'] == result['task']
        )
        self.assertEqual(child['parent'], self.task)
        self.assertEqual(child['versions'][0]['recovery']['run'], r['run'])
        new = self.root / 'SurfaceKit' / result['task'] / 'calculations' / result['run']
        self.assertEqual((new / 'POSCAR').read_bytes(), file.read_bytes())
        self.assertEqual((self.work / 'POSCAR').read_bytes(), v)
        self.assertEqual(
            set(p.name for p in new.iterdir()), {'POSCAR', 'INCAR', 'KPOINTS', 'POTCAR', 'vasp.lsf'}
        )
        self.assertEqual(self.rows()[0]['state'], 'ready')
        self.assertFalse(any(c[0] == 'bsub' for c in self.commands))

    def test_batch_retry_is_separate(self):
        self.prepare(batch=True)
        result = self.call('retry', [self.rows()[2]], approved=True)
        req = dict(target=result['task'], version=1, run=result['run'])
        info = research_run(self.root, dict(req, action='inspect'))
        self.assertIn('ENCUT = 400', info['record']['texts']['INCAR'])
        self.assertTrue(info['record']['analysis_only'])
        self.assertEqual(info['record']['settings']['values']['encut'], 400)
        self.assertEqual(info['record']['recovery']['case'], 'point-03')
        self.assertEqual(len(self.rows()), 4)
        path = self.root / info['record']['path']
        (path / 'OUTCAR').write_text('reached required accuracy')
        (path / 'OSZICAR').write_text('E0= -12.3')
        self.assertFalse(research_run(self.root, dict(req, action='inspect'))['result']['can_apply'])

    def test_corrupt_metadata_and_symlink(self):
        self.prepare()
        (self.work / 'OSZICAR').symlink_to(self.root / 'POTCAR')
        summary = job_center(self.root, dict(action='overview'))
        self.assertTrue(summary['errors'])
        self.assertEqual(summary['rows'], [])
        self.meta.write_text('{invalid')
        self.assertFalse(self.rows())

    def test_invalid_checkpoint_or_modified_inputs(self):
        self.prepare()
        self.status['112'] = ('EXIT', 'fixture', str(self.work))
        (self.work / 'CONTCAR').write_bytes(_sample('p4'))
        row = self.call('detail', self.rows())['row']
        self.assertFalse(row['checkpoint'])
        (self.work / 'INCAR').write_text('changed')
        with self.assertRaisesRegex(ValueError, 'INCAR'):
            self.call('retry', [row], approved=True)
