"""Exercise research surface workflows without a scheduler or real pseudopotentials."""

from pathlib import Path
import tempfile, uuid, unittest
from surface_workflow.web.research import research
from surface_workflow.web.research_runs import research_run
from surface_workflow.web.research_models import bulk_reference
from surface_workflow.workflows.results import EV_A2_TO_J_M2


class SurfaceStudy(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name).resolve()
        (self.root / 'workflow.toml').write_text(
            '[paths]\npotcar_root="test"\n[vasp]\npotcar_pbe_policy="manual"\n'
        )
        for el in ('Ag', 'P'):
            f = self.root / 'test' / el
            f.mkdir(parents=True)
            (f / 'POTCAR').write_text(f'VRHFIN = {el}: test\nENMAX = 350;\n')
        p = research(self.root, dict(action='create', name='Ag'))['changed']
        self.task = research(
            self.root, dict(action='create', target=p, expected=1, sample='ag_bulk', name='Ag')
        )['changed']
        self.version = 1

    def call(self, action, **kw):
        return research_run(
            self.root, {**dict(action=action, target=self.task, version=self.version), **kw}
        )

    def model(self, kind, **kw):
        spec = dict(kind=kind, **kw)
        info = self.call('model_preview', spec=spec)
        return info, dict(
            spec=spec, choices=list(range(len(info['rows']))), model_digest=info['fingerprint']
        )

    def apply(self, **kw):
        item = self.call('model_save', expected=self.version, **kw)['item']
        self.version += 1
        return item['versions'][-1]

    def prepare(self, profile='surface_static', **kw):
        args = dict(profile=profile, nodes=1, queue='mem64', **kw)
        preview = self.call('preview', **args)
        self.assertFalse(preview['blockers'])
        ids = dict(run=uuid.uuid4().hex, fingerprint=preview['fingerprint'])
        record = self.call('prepare', **args, **ids)['record']
        self.assertEqual(self.call('simulate', **ids)['record']['status'], 'dry_run')
        return self.root / record['path'], record, ids

    @staticmethod
    def energy(work, energy):
        (work / 'OUTCAR').write_text('reached required accuracy')
        (work / 'OSZICAR').write_text(f'E0= {energy:.12f}')

    def static(self, profile, energy):
        folder, record, ids = self.prepare(profile)
        self.energy(folder, energy)
        result = self.call('inspect', **ids)['result']
        saved = self.call('apply', expected=self.version, result_digest=result['result_digest'], **ids)
        self.version += 1
        return saved['item']['versions'][-1]

    def test_slab_sites(self):
        info, slab = self.model('slab')
        self.assertEqual(info['rows'][0]['atoms'], 16)
        self.assertEqual(info['rows'][0]['fixed'], 8)
        self.assertAlmostEqual(info['rows'][0]['gap'], 12)
        self.assertAlmostEqual(self.model('slab', vacuum=15)[0]['rows'][0]['gap'], 15)
        self.assertTrue(info['terms'])
        with self.assertRaises(ValueError):
            self.apply(**{**slab, 'model_digest': '0' * 64})
        self.apply(**slab)
        info, sites = self.model('sites')
        self.assertEqual(len(info['rows']), 4)
        for r in info['rows']:
            self.assertEqual(r['fixed'], 8)
            self.assertEqual(r['atoms'], 17)
        children = self.call('model_save', expected=2, branches=True, **sites)['branches']
        self.assertEqual(len(children), 4)
        self.assertTrue(all(c['parent'] == self.task for c in children))
        self.assertTrue(all(c['versions'][0]['model_kind'] == 'adsorption' for c in children))
        self.assertEqual(
            len(self.call('model_save', expected=2, **{**sites, 'choices': [0]})['item']['versions']), 3
        )
        with self.assertRaises(ValueError):
            self.call('model_save', expected=2, branches=True, **sites)
        self.version = 3
        record = self.call('preview', profile='adsorption_relax', nodes=1, queue='mem64')
        self.assertEqual(record['mesh'][2], 1)
        self.assertEqual([r['element'] for r in record['guide']['rows']], ['Ag', 'P'])
        with self.assertRaisesRegex(ValueError, '清洁表面'):
            self.call('preview', profile='surface_static', nodes=1, queue='mem64')

    def test_legacy_bulk_reference(self):
        ref = dict(formula='Ag4', atoms=4)
        self.assertEqual(bulk_reference(dict(reference=ref))['composition'], {'Ag': 4})
        self.assertNotIn('composition', ref)
        for formula in ('Ag', 'Ag4?', 'Ag3Ag', ''):
            self.assertIsNone(bulk_reference(dict(reference=dict(formula=formula, atoms=4))))

    def test_surface_reference_is_bound_to_structure_and_settings(self):
        self.static('bulk_static', -10)
        self.apply(**self.model('slab')[1])
        v = self.static('surface_static', -37)
        self.assertEqual(v['model_kind'], 'surface')
        self.assertIn('ISMEAR', v['surface_point']['warning'])
        self.assertEqual(v['surface_point']['structure'], v['digest'])
        _, scan = self.model('vacuum', values=[12, 15, 18])
        v = self.apply(**{**scan, 'choices': [0]})
        self.assertIsNone(v['surface_point'])
        self.assertIn('run', v['reference'])
        _, spec = self.model('sites')
        with self.assertRaisesRegex(ValueError, '清洁表面'):
            self.call(
                'preview',
                profile='surface_static',
                nodes=1,
                queue='mem64',
                scan='models',
                chemical=-2,
                chemical_source='fixture',
                **spec,
            )

    def test_layer_convergence(self):
        self.static('bulk_static', -10)
        info, spec = self.model('layers', values=[4, 5, 6])
        work, record, ids = self.prepare(scan='models', **spec)
        for i, c in enumerate(record['cases']):
            self.energy(
                work / c['name'], c['atoms'] * (-2.5) + 2 * c['area'] * (1 + 0.002 * i) / EV_A2_TO_J_M2
            )
        series = self.call('inspect', **ids)['series']
        self.assertTrue(series['converged'])
        self.assertAlmostEqual(series['rows'][0]['gamma'], 1)
        self.assertTrue(self.call('inspect', tolerance=2, **ids)['series']['converged'])
        self.assertFalse(self.call('inspect', tolerance=1, **ids)['series']['converged'])
        (work / 'point-02/OSZICAR').unlink()
        self.assertFalse(self.call('inspect', **ids)['series']['complete'])

    def test_vacuum_and_adsorption_energy(self):
        self.static('bulk_static', -10)
        self.apply(**self.model('slab')[1])
        v = self.static('surface_static', -37)
        self.assertGreater(v['surface_point']['gamma'], 0)
        info, spec = self.model('vacuum', values=[12, 15, 18])
        work, record, ids = self.prepare(scan='models', **spec)
        for c in record['cases']:
            self.energy(work / c['name'], -37)
            self.assertAlmostEqual(c['gap'], c['point'])
        self.assertTrue(self.call('inspect', **ids)['series']['converged'])
        info, spec = self.model('sites')
        work, record, ids = self.prepare(scan='models', chemical=-2, chemical_source='fixture', **spec)
        for i, c in enumerate(record['cases']):
            self.energy(work / c['name'], -40 + i * 0.5)
        rows = self.call('inspect', **ids)['series']['rows']
        self.assertAlmostEqual(rows[0]['adsorption'], -1)
        self.assertAlmostEqual(rows[-1]['relative'], 1.5)

    def test_symmetry(self):
        self.apply(**self.model('slab')[1])
        info, spec = self.model('symmetry')
        self.assertIn(info['group'], info['groups'])
        self.assertGreater(len(info['polygon']), 2)
        self.assertEqual(info['rows'][0]['added'], 4)
        v = self.apply(**spec)
        self.assertEqual(v['atoms'], 20)
        self.assertEqual(v['model_info']['group'], info['group'])

    def test_validation(self):
        for kind, kw in [
            ('slab', dict(hkl=[0, 0, 0])),
            ('layers', dict(values=[3, 3, 4])),
            ('slab', dict(fixed=4)),
            ('sites', {}),
        ]:
            with self.assertRaises(ValueError):
                self.model(kind, **kw)
        self.apply(**self.model('slab')[1])
        with self.assertRaises(ValueError):
            self.model('sites', height=15)
        with self.assertRaises(ValueError):
            self.apply(**self.model('symmetry', minimum=8)[1])

    def test_wallpaper_report_and_subgroups(self):
        self.apply(**self.model('slab')[1])
        info = self.call('pattern_info', spec={'kind': 'patterns', 'pattern': {}})
        self.assertEqual(info['group'], 'p3m1')
        self.assertEqual(info['selected'], 16)
        self.assertEqual(len(info['translations']), 4)
        self.assertTrue(info['symbols']['mirror_lines'])
        self.assertTrue(info['symbols']['rotation_centers'])
        self.assertAlmostEqual(info['fraction'] * info['operations'], 1)
        self.assertNotIn('rows', info)
        self.assertIn('p1', [s['group'] for s in info['subgroups']])
        sub = self.call('pattern_info', spec={'kind': 'patterns', 'pattern': dict(subgroup='p1')})
        self.assertEqual(sub['operations'], 1)
        with self.assertRaisesRegex(ValueError, '子群'):
            self.call('pattern_info', spec={'kind': 'patterns', 'pattern': dict(subgroup='p6mm')})
        self.assertEqual(
            self.call('pattern_info', spec=dict(kind='patterns', scope='top', pattern={}))['selected'], 4
        )

    def test_filter_and_periodic_seeds(self):
        self.apply(**self.model('slab')[1])
        base = dict(
            kind='patterns',
            pattern=dict(pool='custom', seeds=[[0, 0], [1, 1]], internal=True, occupancy='orbit'),
        )
        pool = self.call('pattern_pool', spec=base)
        self.assertEqual(len(pool['pool']), 1)
        info = self.call('model_preview', spec=base)
        self.assertEqual(info['rows'][0]['added'], 4)
        self.assertEqual(info['rows'][0]['coverage'], 1)
        for mode in ['grid', 'special', 'physical']:
            pool = self.call('pattern_pool', spec=dict(kind='patterns', pattern=dict(pool=mode)))
            self.assertTrue(pool['pool'])
        spec = dict(kind='patterns', pattern=dict(subgroup='p1', families=['top']))
        pool = self.call('pattern_pool', spec=spec)
        self.assertEqual(len(pool['pool']), 4)
        spec['pattern']['allowed'] = [pool['pool'][0]['key']]
        self.assertEqual(len(self.call('model_preview', spec=spec)['rows']), 1)
        spec['pattern']['families'] = ['bridge']
        with self.assertRaisesRegex(ValueError, '候选点已变化'):
            self.call('model_preview', spec=spec)

    def test_saved_scheme_and_locked_inheritance(self):
        research(
            self.root,
            dict(
                action='parameters',
                target=self.task,
                expected=1,
                settings=dict(
                    auto=False,
                    values=dict(encut=500, ispin=2),
                    locks=['encut', 'ispin'],
                    thresholds=dict(encut=1, kpoints=2),
                ),
            ),
        )
        self.version = 2
        slab = self.apply(**self.model('slab')[1])
        spec = dict(
            kind='patterns', height=2.3, pattern=dict(subgroup='p1', composition=dict(P=2), limit=3)
        )
        info = self.call('pattern_info', spec=spec)
        save = dict(spec=spec, expected=3, model_digest=info['fingerprint'])
        with self.assertRaisesRegex(ValueError, '设置已变化'):
            self.call('pattern_save', **{**save, 'spec': dict(spec, height=2.4)})
        v = self.call('pattern_save', **save)['item']['versions'][-1]
        self.assertEqual(v['digest'], slab['digest'])
        self.assertEqual(v['settings'], slab['settings'])
        self.version = 4
        report, request = self.model('patterns', height=2.3, pattern=spec['pattern'])
        self.assertEqual(len(report['rows']), 3)
        children = self.call('model_save', expected=4, branches=True, **request)['branches']
        for child in children:
            c = child['versions'][0]
            self.assertEqual(c['origin'], {'id': self.task, 'version': 4})
            self.assertEqual(c['model_info']['row']['fixed'], 8)
            self.assertEqual(c['settings'], slab['settings'])
            self.assertEqual(c['pattern_settings']['spec']['height'], 2.3)
            self.assertEqual(c['model_kind'], 'adsorption')
            self.assertNotEqual(c['digest'], v['digest'])
        with self.assertRaisesRegex(ValueError, '其他窗口'):
            self.call('pattern_save', **save)

    def test_coadsorption_and_comparable_inputs(self):
        self.apply(**self.model('slab')[1])
        (self.root / 'test/O').mkdir()
        (self.root / 'test/O/POTCAR').write_text('VRHFIN = O: test\nENMAX = 411;\n')
        info, args = self.model(
            'patterns',
            pattern=dict(
                mode='direct', composition={'O': 1, 'P': 1}, heights={'O': 1.8, 'P': 2.1}, limit=4
            ),
        )
        self.assertEqual(len(info['rows']), 4)
        for scene in info['scenes']:
            top = max(r[3] for r in scene['sites'] if r[0] == 'Ag')
            for r in scene['sites']:
                if r[0] != 'Ag':
                    self.assertAlmostEqual(r[3] - top, {'O': 1.8, 'P': 2.1}[r[0]])
        self.assertTrue(info['stats']['duplicates'] + info['stats']['too_close'] > 0)
        for row in info['rows']:
            self.assertEqual(row['composition'], dict(Ag=16, P=1, O=1))
            self.assertEqual(row['fixed'], 8)
            self.assertGreaterEqual(row['pair_distance'], 1.8 - 1e-8)
        work, record, ids = self.prepare(scan='models', **args)
        self.assertEqual(record['guide']['suggested'], 450)
        for i, c in enumerate(record['cases']):
            f = work / c['name']
            self.assertIn('NSW = 0', (f / 'INCAR').read_text())
            self.assertEqual(
                (f / 'POSCAR').read_text().splitlines()[5].split(),
                [r['element'] for r in record['guide']['rows']],
            )
            self.energy(f, -50 - i)
        result = self.call('inspect', **ids)['series']
        self.assertEqual(result['rows'][-1]['relative'], 0)
        self.assertEqual(result['rows'][0]['relative'], 3)
        self.assertNotIn('adsorption', result['rows'][0])

    def test_relaxation_and_incomplete_results(self):
        self.apply(**self.model('slab')[1])
        info, req = self.model('patterns', pattern=dict(mode='direct', composition={'P': 2}, limit=2))
        work, record, ids = self.prepare('adsorption_relax', scan='models', **req)
        for i, c in enumerate(record['cases']):
            folder = work / c['name']
            self.assertNotIn('NSW = 0', (folder / 'INCAR').read_text())
            self.energy(folder, -30 - i)
            if not i:
                self.assertFalse(self.call('inspect', **ids)['series']['complete'])
            (folder / 'CONTCAR').write_bytes((folder / 'POSCAR').read_bytes())
        result = self.call('inspect', **ids)['series']
        self.assertEqual([r['relative'] for r in result['rows']], [1, 0])
        branch = dict(expected=2, choices=[1], result_digest=result['rows'][1]['result_digest'], **ids)
        child = self.call('case_branch', **branch)['item']
        self.assertEqual(child['parent'], self.task)
        saved = child['versions'][0]
        self.assertEqual(saved['atoms'], 18)
        self.assertEqual(saved['calculation']['energy'], -31)
        self.assertEqual(saved['calculation']['case'], 'point-02')
        self.energy(work / 'point-02', -30.999)
        with self.assertRaisesRegex(ValueError, '已变化'):
            self.call('case_branch', **branch)
        (work / 'point-01/CONTCAR').unlink()
        self.assertFalse(self.call('inspect', **ids)['series']['complete'])

    def test_pattern_rejections(self):
        self.apply(**self.model('slab')[1])
        with self.assertRaisesRegex(ValueError, '间距'):
            self.model(
                'patterns',
                pattern=dict(
                    mode='direct', pool='custom', seeds=[[0, 0], [0.01, 0]], composition=dict(P=2)
                ),
            )
        with self.assertRaisesRegex(ValueError, '原子数'):
            self.model('patterns', pattern=dict(internal=True, composition=dict(P=1)))
        data, args = self.model('patterns', pattern={'occupancy': 'orbit'})
        self.assertGreater(len(set(r['added'] for r in data['rows'])), 1)
        with self.assertRaisesRegex(ValueError, '相同元素'):
            self.call('preview', profile='surface_static', queue='mem64', nodes=1, scan='models', **args)
