import unittest
from unittest.mock import patch

from surface_workflow.web.analysis_center import analyze
from surface_workflow.web.phase_analysis import calculate
from surface_workflow.workflows.adsorption_phase import phase_lines


class PhaseTests(unittest.TestCase):
    def setUp(self):
        self.keys = [r['key'] for r in analyze(None, dict(action='phase_catalog'))['rows']]

    def report(self, keys=None, **params):
        spec = dict(element='P', lower=-2, upper=0)
        spec.update(params)
        return analyze(None, dict(action='phase', selection=keys or self.keys, phase_input=spec))

    def test_exact_demo_intervals(self):
        result = self.report()
        self.assertTrue(result['demo'])
        self.assertEqual(result['mu0'], -4.8)
        self.assertEqual([r['winners'] for r in result['regions']], [[0], [1], [3], [4]])
        self.assertEqual([round(r['x'], 3) for r in result['boundaries']], [-2, -1.5, -0.85, -0.3, 0])
        self.assertEqual(result['boundaries'][2]['winners'], [1, 3])
        self.assertAlmostEqual(result['lines'][4]['adsorption'], -0.7375)
        self.assertAlmostEqual(result['lines'][4]['slope'], -4 / 29.1)
        self.assertIsNone(result['lines'][0]['adsorption'])

    def test_manual_and_faces(self):
        with self.assertRaisesRegex(ValueError, '来源'):
            self.report([self.keys[0], self.keys[2]], manual_mu=-4.8)
        manual = self.report([self.keys[0], self.keys[-1]], manual_mu=-4.8, source='sim', faces=2)
        self.assertIsNone(manual['reference'])
        self.assertEqual(manual['source'], 'sim')
        self.assertAlmostEqual(manual['lines'][1]['intercept'] * 2, self.report()['lines'][-1]['intercept'])

    def test_ties(self):
        a = phase_lines([0, -1, -1, -2], [0, 1, 1, 2], 1, 1, 0, -2, 0)
        self.assertEqual(a['boundaries'][1]['winners'], [0, 1, 2, 3])
        b = phase_lines([0, -1, -1], [0, 1, 1], 1, 1, 0, -1, 0)
        self.assertEqual(b['regions'][0]['winners'], [1, 2])
        self.assertEqual(b['boundaries'][0]['winners'], [0, 1, 2])

    def test_incompatible_rows_block_whole_report(self):
        for field, message in [
            ('晶胞', '晶胞'),
            ('KPOINTS', 'KPOINTS'),
            ('POTCAR', '赝势'),
            ('INCAR', 'ENCUT'),
            ('固定自由度', '固定自由度'),
        ]:

            def mismatch(rows, spec):
                row = rows[-1]
                if field == 'POTCAR':
                    row['phase_input']['pots']['Ag'] = 'changed'
                elif field == 'INCAR':
                    row['criteria']['INCAR']['ENCUT'] = '600'
                elif field == '固定自由度':
                    row['criteria'][field][0] = [False] * 3
                else:
                    row['criteria'][field] = 'different'
                return calculate(rows, spec)

            with (
                self.subTest(field=field),
                patch('surface_workflow.web.phase_analysis.calculate', side_effect=mismatch),
                self.assertRaisesRegex(ValueError, message),
            ):
                self.report()

    def test_bad_inputs(self):
        for params in [
            dict(upper=0.1),
            dict(lower=0),
            dict(element='X'),
            dict(element='Ag'),
            dict(element='N'),
            dict(faces=3),
        ]:
            with self.assertRaises(ValueError):
                self.report(**params)
        for keys in [self.keys[:2], self.keys + [self.keys[-1]], self.keys[1:], self.keys[::2]]:
            with self.assertRaises(ValueError):
                self.report(keys)
