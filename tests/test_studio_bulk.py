"""No external servers or scheduler. Energies are synthetic test data."""

import tempfile, uuid, unittest
from pathlib import Path
from surface_workflow.web.research import research, _sample
from surface_workflow.web.research_runs import research_run
from surface_workflow.web.research_bulk import read_cell, analyze


class StudioBulk(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        (self.root / 'POSCAR').write_bytes(_sample('ag_bulk'))
        (self.root / 'POTCAR').write_text('TITEL = TEST Ag demo\nENMAX = 249;\n')
        parent = research(self.root, dict(action='create', name='Ag'))['changed']
        self.task = research(
            self.root, dict(action='create', name='fcc', source='POSCAR', target=parent, expected=1)
        )['changed']
        self.common = dict(target=self.task, version=1)
        self.fields = dict(queue='mem64', nodes=1, profile='bulk_static')

    def call(self, action, **kw):
        return research_run(self.root, {**self.common, **kw, 'action': action})

    def prepare(self, **kw):
        fields = {**self.fields, **kw}
        preview = self.call('preview', **fields)
        self.assertFalse(preview['blockers'])
        self.common.update(run=uuid.uuid4().hex, fingerprint=preview['fingerprint'])
        record = self.call('prepare', **fields)['record']
        self.assertEqual(record['fingerprint'], preview['fingerprint'])
        return self.root / record['path'], record

    def test_structure(self):
        info = self.call('cell_info')
        self.assertEqual(info['space_group_number'], 225)
        self.assertEqual(info['cells']['primitive']['num_atoms'], 1)
        self.assertEqual(info['cells']['conventional']['num_atoms'], 4)
        with self.assertRaises(ValueError):
            self.call('cell_save', basis='primitive', expected=1, fingerprint='0' * 64)
        item = self.call(
            'cell_save', basis='primitive', expected=1, fingerprint=info['cells']['primitive']['digest']
        )['item']
        self.assertEqual(item['versions'][1]['atoms'], 1)
        self.assertEqual(item['versions'][0]['settings'], item['versions'][1]['settings'])
        self.assertEqual((self.root / item['versions'][0]['path']).read_bytes(), _sample('ag_bulk'))
        with self.assertRaises(ValueError):
            self.call(
                'cell_save', basis='primitive', expected=1, fingerprint=info['cells']['primitive']['digest']
            )
        data = _sample('ag_bulk').decode().splitlines()
        data[7:8] = ['Selective dynamics', data[7]]
        for i in range(9, 13):
            data[i] += ' F T F'
        self.assertIn('约束', analyze(('\n'.join(data) + '\n').encode(), 0.01)[0]['blocked'])

    def test_variable_cell(self):
        self.fields.update(profile='bulk_relax_isif3')
        w, record = self.prepare()
        self.assertIn('ISIF = 3', (w / 'INCAR').read_text())
        self.assertEqual(record['profile'], 'bulk_relax_isif3')

    def output(self, w, e):
        (w / 'OSZICAR').write_text(f'E0= {e:.12f}\n')
        (w / 'OUTCAR').write_text('reached required accuracy')

    def test_eos(self):
        scales = [0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06]
        w, record = self.prepare(scan='eos', scales=scales)
        self.assertEqual(self.call('simulate')['record']['status'], 'dry_run')
        self.assertIn('缺少', self.call('inspect')['series']['fit']['message'])
        for c in record['cases']:
            d = w / c['name']
            self.assertEqual((d / 'KPOINTS').read_bytes(), (w / 'point-01/KPOINTS').read_bytes())
            self.assertIn('NSW = 0', (d / 'INCAR').read_text())
            self.assertAlmostEqual(read_cell((d / 'POSCAR').read_bytes())[1].lattice.a, 4.1 * c['point'])
            self.output(d, c['volume'])
        self.assertIn('边界', self.call('inspect')['series']['fit']['message'])
        v0 = 4.09**3
        for c in record['cases']:
            x = (v0 / c['volume']) ** (2 / 3) - 1
            self.output(w / c['name'], -11 + 9 * v0 * 0.65 / 8 * x * x)
        series = self.call('inspect')['series']
        self.assertAlmostEqual(series['fit']['v0'], v0, places=5)
        self.assertAlmostEqual(series['fit']['lengths'][0], 4.09, places=5)
        with self.assertRaises(ValueError):
            self.call('apply', expected=1, result_digest='0' * 64)
        item = self.call('apply', expected=1, result_digest=series['result_digest'])['item']
        v = item['versions'][-1]
        self.assertEqual(v['event'], 'eos')
        self.assertIsNone(v.get('reference'))
        self.assertEqual(len(v['calculation']['points']), 7)
        self.assertAlmostEqual(read_cell((self.root / v['path']).read_bytes())[1].volume, v0, places=5)
        with self.assertRaises(ValueError):
            self.call('apply', expected=2, result_digest=series['result_digest'])

    def test_reference(self):
        w, record = self.prepare()
        self.output(w, -10)
        self.assertFalse((w / 'CONTCAR').exists())
        result = self.call('inspect')['result']
        self.assertEqual(result['reference'], -2.5)
        item = self.call('apply', expected=1, result_digest=result['result_digest'])['item']
        v = item['versions'][-1]
        self.assertEqual(v['digest'], item['versions'][0]['digest'])
        self.assertEqual(v['reference']['per_atom'], -2.5)
        out = research(
            self.root, dict(action='branch', name='slab', target=self.task, version=2, expected=2)
        )
        child = next(t for t in out['records'] if t['id'] == out['changed'])
        self.assertEqual(child['versions'][0]['reference'], v['reference'])

    def test_mismatched_static_result(self):
        w, _ = self.prepare()
        self.output(w, -10)
        (w / 'CONTCAR').write_bytes(_sample('pag111'))
        with self.assertRaisesRegex(ValueError, '静态输出'):
            self.call('inspect')

    def test_zero_velocity_placeholder(self):
        raw = _sample('ag_bulk') + b'\n' + b'0.0 0.0 0.0\n' * 4
        self.assertFalse(analyze(raw, 0.01)[0]['blocked'])
        self.assertTrue(analyze(raw[:-12] + b'1.0 0.0 0.0\n', 0.01)[0]['blocked'])

    def test_bad_scan(self):
        for scales in [[1, 1.1], [0.98, 0.99, 1, 1, 1.1], [1, 0, 1.03, 1.04, 1.05]]:
            with self.assertRaises(ValueError):
                self.call('preview', scan='eos', scales=scales, **self.fields)
