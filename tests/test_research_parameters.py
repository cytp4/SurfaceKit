import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from surface_workflow.web.research import research, _sample


class Parameters(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.folder = self.change('create', name='P–Ag 测试')
        self.file = self.root / 'POSCAR'
        self.file.write_bytes(_sample('pag111'))
        self.pot = self.root / 'POTCAR'
        self.pot.write_text(
            'TITEL = PAW_PBE Ag 01\nENMAX = 251.2;\nTITEL = PAW_PBE P 02\nENMAX = 3.50D+2;\n'
        )
        self.task = self.change('create', self.folder, name='P/Ag(111)', source='POSCAR')

    def change(self, action, target=None, edited=None, **kw):
        if target:
            kw.update(target=target['id'], expected=target['revision'])
        result = research(self.root, dict(action=action, **kw), edited=edited)
        return next(r for r in result['records'] if r['id'] == result['changed'])

    def test_history_inheritance_and_locks(self):
        first = self.task['versions'][0]
        self.assertEqual(first['settings']['values']['encut'], 350)
        self.assertEqual(first['symbols'], ['Ag', 'P'])
        self.assertNotIn('TITEL', json.dumps(first))
        self.assertEqual(first['guidance']['message'], '')
        self.pot.write_text('ENMAX = 363.1;\nENMAX = 310;\n')
        live = research(self.root, dict(action='inspect', target=self.task['id'], expected=1))
        self.assertEqual(live['guidance']['suggested'], 400)
        settings = dict(values=dict(encut=400, ediff=1e-6), locks=['encut', 'ediff'], auto=False)
        updated = self.change('parameters', self.task, settings=settings, title='统一截断能')
        self.assertEqual(updated['versions'][0], first)
        v2 = updated['versions'][1]
        self.assertEqual(v2['digest'], first['digest'])
        self.assertEqual(len(v2['changes']), 2)
        self.pot.write_text('ENMAX = 407.4;\nENMAX = 310;\n')
        edited = self.change(
            'apply', updated, source=v2['path'], digest=v2['digest'], edited=self.file.read_bytes()
        )
        v3 = edited['versions'][-1]
        self.assertEqual(v3['settings']['values']['encut'], 400)
        self.assertEqual(v3['guidance']['suggested'], 450)
        branch = self.change('branch', edited, name='对照', version=2)
        self.assertEqual(branch['versions'][0]['settings'], v2['settings'])
        self.assertEqual(branch['versions'][0]['guidance'], v2['guidance'])
        with self.assertRaisesRegex(ValueError, '解锁'):
            self.change('parameters', branch, settings=dict(values={'encut': 450}, auto=False))
        with self.assertRaisesRegex(ValueError, '赝势建议已变化'):
            self.change(
                'parameters',
                branch,
                settings=dict(auto=True, values={'encut': 400}),
                unlocked=['ediff', 'encut'],
            )
        unlocked = self.change(
            'parameters',
            branch,
            settings=dict(auto=True, values={'encut': 450}),
            unlocked=['ediff', 'encut'],
        )
        self.assertEqual(unlocked['versions'][-1]['settings']['values']['encut'], 450)
        restored = self.change('restore', edited, version=1)
        self.assertEqual(restored['versions'][-1]['settings'], first['settings'])
        self.assertEqual(restored['versions'][2], v3)
        noted = self.change('annotate', restored, version=1, memo='输入结构')
        self.assertEqual(noted['versions'][0], {**first, 'memo': '输入结构'})
        self.assertEqual(len(noted['versions']), 4)
        with self.assertRaisesRegex(ValueError, '其他窗口'):
            self.change('parameters', restored, settings=settings)

    def test_library_and_composition_change(self):
        (self.root / 'workflow.toml').write_text(
            '[paths]\npotcar_root="potentials"\n[vasp]\npotcar_pbe_policy="manual"\n'
        )
        for el, number in [('Ag', 220), ('P', 351)]:
            directory = self.root / 'potentials' / el
            directory.mkdir(parents=True)
            (directory / 'POTCAR').write_text(f'VRHFIN ={el}: demo\nENMAX = {number};\n')
        ag = self.change('create', self.folder, name='Ag', sample='ag111')
        v = ag['versions'][0]
        self.assertEqual(v['settings']['values']['encut'], 250)
        pag = self.change('apply', ag, source=v['path'], digest=v['digest'], edited=_sample('pag111'))
        self.assertEqual(pag['versions'][1]['settings']['values']['encut'], 400)
        self.assertEqual(pag['versions'][1]['settings']['values']['ediff'], 1e-5)
        self.assertEqual(pag['versions'][0], v)

    def test_missing_invalid_or_mismatched_potcar_never_fabricates_energy(self):
        for content in (
            '',
            'ENMAX = -5;\nENMAX = 222;',
            'ENMAX = 350;',
            'ENMAX = NaN;\nENMAX = 105;',
            'VRHFIN =P:\nENMAX = 311;\nVRHFIN =Ag:\nENMAX = 200;',
        ):
            self.pot.write_text(content)
            task = self.change('create', self.folder, name='demo', source='POSCAR')
            self.assertIsNone(task['versions'][0]['settings']['values']['encut'])
        example = self.change('create', self.folder, name='template', sample='pag111')
        self.assertEqual(example['versions'][0]['formula'], 'Ag64P')
        self.assertIsNone(example['versions'][0]['settings']['values']['encut'])
