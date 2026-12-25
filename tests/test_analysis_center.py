"""Read-only reports over temporary Studio workspaces. No scheduler or real POTCAR."""

from pathlib import Path
import json
import tempfile
import unittest
from unittest.mock import patch
import uuid

from surface_workflow.web.analysis_center import analyze
from surface_workflow.web.research import research
from surface_workflow.web.research_runs import research_run
from surface_workflow.workflows.results import EV_A2_TO_J_M2


class AnalysisTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        (self.root / 'workflow.toml').write_text(
            '[paths]\npotcar_root="test"\n[vasp]\npotcar_pbe_policy="manual"\n[scheduler]\ndry_run=false\n'
        )
        for symbol in ('Ag', 'P'):
            path = self.root / 'test' / symbol
            path.mkdir(parents=True)
            (path / 'POTCAR').write_text(f'VRHFIN = {symbol}: test\nENMAX = 350;\n')
        project = research(self.root, dict(action='create', name='P–Ag'))['changed']
        self.task = research(
            self.root, dict(action='create', target=project, expected=1, sample='ag_bulk', name='Ag')
        )['changed']
        self.version = 1
        mock = patch('surface_workflow.workflows.jobs._run_lsf_command', side_effect=AssertionError)
        mock.start()
        self.addCleanup(mock.stop)

    def call(self, action, **kwargs):
        return research_run(
            self.root, dict(action=action, target=self.task, version=self.version, **kwargs)
        )

    def make(self, profile='bulk_static', **kwargs):
        args = dict(profile=profile, queue='mem64', nodes=1, **kwargs)
        preview = self.call('preview', **args)
        self.assertFalse(preview['blockers'])
        record = self.call('prepare', run=uuid.uuid4().hex, fingerprint=preview['fingerprint'], **args)[
            'record'
        ]
        return self.root / record['path'], record

    def model(self, kind, **kwargs):
        spec = dict(kind=kind, **kwargs)
        info = self.call('model_preview', spec=spec)
        return dict(spec=spec, choices=list(range(len(info['rows']))), model_digest=info['fingerprint'])

    def energy(self, folder, energy):
        (folder / 'OUTCAR').write_text('reached required accuracy')
        (folder / 'OSZICAR').write_text(f'1 F= -1 E0= {energy}\n')

    def keys(self, run=None):
        return [
            row['key']
            for row in analyze(self.root, dict(action='catalog'))['rows']
            if not run or row['key']['run'] == run
        ]

    def report(self, keys, action='compare', **kw):
        return analyze(self.root, dict(action=action, selection=keys, **kw))

    def applied(self, profile, e):
        work, r = self.make(profile)
        self.energy(work, e)
        result = self.call('inspect', run=r['run'])['result']
        self.call('apply', run=r['run'], result_digest=result['result_digest'], expected=self.version)
        self.version += 1

    def test_branches_read_only(self):
        work, first = self.make()
        self.energy(work, -12)
        self.task = research(
            self.root, dict(action='branch', name='child', target=self.task, expected=1, version=1)
        )['changed']
        other, second = self.make()
        self.energy(other, -11.96)
        keys = self.keys(second['run']) + self.keys(first['run'])

        def tree():
            return {f: f.read_bytes() for f in self.root.rglob('*') if f.is_file()}

        before = tree()
        rows = self.report(keys)['rows']
        self.assertEqual(tree(), before)
        self.assertAlmostEqual(rows[0]['relative'], 0.04)
        self.assertEqual(rows[1]['relative'], 0)
        self.assertEqual(rows[0]['structure'], second['structure'])
        self.assertNotIn('VRHFIN', json.dumps(rows))
        (other / 'INCAR').write_text('changed')
        self.assertIn('INCAR', self.report(keys)['rows'][0]['reason'])

    def test_catalog_carries_result_independently_of_scheduler(self):
        work, _ = self.make()
        (work / 'OSZICAR').write_text('1 F= -1 E0= -1.2\n')
        (work / 'OUTCAR').write_text('General timing and accounting\n')
        row = analyze(self.root, dict(action='catalog'))['rows'][0]
        self.assertEqual(row['result_state'], 'completed')
        self.assertIsNone(row['scheduler'])
        self.assertNotIn('logs', row)

    def test_locked_down_inputs_and_output(self):
        work, r = self.make()
        self.energy(work, -11)
        keys = self.keys()
        with self.assertRaises(ValueError):
            self.report(keys * 2)
        with self.assertRaises(ValueError):
            self.report([dict(keys[0], token='0' * 64)])
        with self.assertRaises(ValueError):
            self.report(keys, path='/tmp')
        (work / 'vasprun.xml').write_text('<modeling>')
        self.assertIsNone(self.report(keys)['rows'][0]['energy'])
        (work / 'vasprun.xml').unlink()
        (work / 'CONTCAR').symlink_to(work / 'POSCAR')
        self.assertIn('符号链接', self.report(keys)['rows'][0]['reason'])

    def test_simulations_are_excluded(self):
        work, r = self.make()
        self.call('simulate', run=r['run'], fingerprint=r['fingerprint'])
        self.energy(work, -31)
        row = self.report(self.keys())['rows'][0]
        self.assertIn('模拟', row['reason'])
        self.assertIsNone(row['energy'])

    def test_scan_threshold_and_gap(self):
        work, r = self.make('bulk_relax_isif2', scan='encut', cutoffs=[350, 400, 450, 500])
        for c, e in zip(r['cases'], [-10, -10.1, -10.12, -10.123]):
            self.energy(work / c['name'], e)
        keys = self.keys()
        self.assertEqual(self.report(keys, 'scan')['recommended'], 400)
        self.assertFalse(self.report(keys, 'scan', tolerance=1)['converged'])
        with self.assertRaises(ValueError):
            self.report(keys[1:], 'scan')
        with self.assertRaises(ValueError):
            self.report(keys)
        (work / 'point-02/OSZICAR').unlink()
        data = self.report(keys, 'scan')
        self.assertFalse(data['complete'])
        self.assertIsNone(data['rows'][2]['delta'])

    def test_incompatible_settings_and_missing_contcar(self):
        a, first = self.make()
        b, other = self.make('bulk_relax_isif2')
        self.energy(a, -10)
        self.energy(b, -15)
        keys = self.keys(first['run']) + self.keys(other['run'])
        self.assertIn('CONTCAR', self.report(keys)['rows'][1]['reason'])
        (b / 'CONTCAR').write_bytes((b / 'POSCAR').read_bytes())
        rows = self.report(keys)['rows']
        self.assertIn('计算类型', rows[1]['reason'])
        self.assertNotIn('relative', rows[1])
        self.assertEqual(rows[0]['relative'], 0)

    def test_surface_scans_and_absolute_adsorption(self):
        self.applied('bulk_static', -10)
        work, r = self.make('surface_static', scan='models', **self.model('layers', values=[4, 5, 6]))
        for i, c in enumerate(r['cases']):
            self.energy(
                work / c['name'], c['atoms'] * (-2.5) + 2 * c['area'] * (1 + 0.002 * i) / EV_A2_TO_J_M2
            )
        series = self.report(self.keys(r['run']), 'scan')
        self.assertTrue(series['converged'])
        self.assertAlmostEqual(series['rows'][0]['gamma'], 1)
        self.call('model_save', expected=self.version, **self.model('slab'))
        self.version += 1
        self.applied('surface_static', -37)
        work, r = self.make(
            'surface_static', scan='models', chemical=-2, chemical_source='fixture', **self.model('sites')
        )
        for i, c in enumerate(r['cases']):
            self.energy(work / c['name'], -40 + i * 0.5)
        keys = self.keys(r['run'])
        data = self.report(keys, 'scan')
        self.assertEqual(data['adsorption']['source'], 'fixture')
        self.assertAlmostEqual(data['rows'][0]['adsorption'], -1)
        self.assertAlmostEqual(self.report(keys)['rows'][-1]['relative'], 1.5)

    def test_phase_from_verified_slab_and_generated_sites(self):
        self.call('model_save', expected=self.version, **self.model('slab'))
        self.version += 1
        base, clean = self.make('surface_static')
        self.energy(base, -37)
        work, record = self.make('surface_static', scan='models', **self.model('sites'))
        for i, c in enumerate(record['cases']):
            self.energy(work / c['name'], -40 + i * 0.5)
        keys = self.keys(clean['run']) + self.keys(record['run'])
        self.assertEqual(len(analyze(self.root, dict(action='phase_catalog'))['rows']), len(keys))
        spec = dict(element='P', lower=-2, upper=0, manual_mu=-2, source='fixture')
        snapshot = {p: p.read_bytes() for p in self.root.rglob('*') if p.is_file()}
        result = self.report(keys, 'phase', phase_input=spec)
        self.assertEqual({p: p.read_bytes() for p in self.root.rglob('*') if p.is_file()}, snapshot)
        self.assertAlmostEqual(result['boundaries'][1]['x'], -1)
        self.assertEqual(result['lines'][1]['adsorption'], -1)
        self.assertNotIn('VRHFIN', json.dumps(result))
        # Independent pure-element static reference, using the same test pseudopotentials.
        (self.root / 'POSCAR_P').write_text('P\n1\n4 0 0\n0 4 0\n0 0 4\nP\n2\nDirect\n0 0 0\n.5 .5 .5\n')
        parent = research(self.root, dict(action='create', name='P'))['changed']
        self.task = research(
            self.root,
            dict(action='create', target=parent, expected=1, source='POSCAR_P', name='P reference'),
        )['changed']
        self.version = 1
        reference, rec = self.make('bulk_static')
        self.energy(reference, -4)
        combined = keys[:1] + self.keys(rec['run']) + keys[1:]
        auto = dict(element='P', lower=-2, upper=0)
        check = self.report(combined, 'phase', phase_input=auto)
        self.assertEqual(check['lines'], result['lines'])
        self.assertEqual(check['mu0'], -2)
        self.assertIn('ISMEAR', check['reference']['warning'])
        (reference / 'OUTCAR').unlink()
        (reference / 'OSZICAR').unlink()
        with self.assertRaisesRegex(ValueError, '暂无计算输出'):
            self.report(combined, 'phase', phase_input=auto)
        (base / 'INCAR').write_text('modified')
        with self.assertRaisesRegex(ValueError, 'INCAR'):
            self.report(keys, 'phase', phase_input=spec)

    def test_adsorption_branch_to_phase(self):
        self.call('model_save', expected=1, **self.model('slab'))
        self.version += 1
        self.applied('surface_static', -37)
        clean_task = self.task
        spec = self.model('sites')
        spec['choices'] = [0]
        child = self.call('model_save', branches=True, expected=self.version, **spec)['branches'][0]
        self.task, self.version = child['id'], 1
        relaxed, run = self.make('adsorption_relax')
        (relaxed / 'CONTCAR').write_bytes((relaxed / 'POSCAR').read_bytes())
        self.energy(relaxed, -39)
        result = self.call('inspect', run=run['run'])['result']
        self.call('apply', run=run['run'], expected=1, result_digest=result['result_digest'])
        self.version += 1
        work, static = self.make('adsorption_static')
        self.assertEqual((work / 'POSCAR').read_bytes(), (relaxed / 'CONTCAR').read_bytes())
        self.assertIn('NSW = 0', static['texts']['INCAR'])
        self.energy(work, -40)
        result = self.call('inspect', run=static['run'])['result']
        self.assertNotIn('reference', result)
        entry = self.call('apply', run=static['run'], expected=2, result_digest=result['result_digest'])[
            'item'
        ]['versions'][-1]
        self.assertEqual(entry['event'], 'adsorption_point')
        self.assertIsNone(entry['surface_point'])
        self.assertEqual(entry['digest'], static['structure'])
        context = dict(task=self.task, version=3)

        def catalog(ctx):
            return analyze(self.root, dict(action='phase_catalog', context=ctx))

        first = catalog(context)['preset']
        self.assertEqual(len(first['candidates']), 1)
        self.assertFalse(first['bulk'])
        self.assertEqual(first, catalog(dict(task=clean_task, version=3))['preset'])
        self.assertEqual(first, catalog(dict(task=self.task, version=2, run=static['run']))['preset'])
        self.assertNotIn('clean', catalog(dict(task=clean_task, version=2))['preset'])
        records = research(self.root, dict(action='list'))['records']
        parent = next(t for t in records if t['id'] == clean_task)['parent']
        (self.root / 'POSCAR_P').write_text('P\n1\n4 0 0\n0 4 0\n0 0 4\nP\n2\nDirect\n0 0 0\n.5 .5 .5\n')
        self.task = research(
            self.root,
            dict(action='create', target=parent, expected=1, source='POSCAR_P', name='P reference'),
        )['changed']
        self.version = 1
        self.applied('bulk_static', -4)
        data = catalog(context)
        keys = {r['key']['token']: r['key'] for r in data['rows']}
        preset = data['preset']
        chosen = [keys[t] for t in (preset['clean'], preset['bulk'], *preset['candidates'])]
        report = self.report(
            chosen, 'phase', phase_input=dict(element=preset['element'], lower=-2, upper=0)
        )
        self.assertEqual(report['lines'][1]['adsorption'], -1)
        self.assertEqual(report['rows'][1]['key']['run'], static['run'])
        self.applied('bulk_static', -4.1)
        self.assertFalse(catalog(context)['preset']['bulk'])

    def test_offline_distinction(self):
        allrows = analyze(None, dict(action='catalog'))
        self.assertTrue(allrows['demo'])
        self.assertFalse(self.keys())
        with self.assertRaises(ValueError):
            self.report([allrows['rows'][0]['key']])
