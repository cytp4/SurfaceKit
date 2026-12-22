"""Cluster geometry, independent snapshots and mock VASP jobs in temporary projects."""

from pathlib import Path
import tempfile
import unittest
import uuid

import numpy as np

from surface_workflow.web.research import _sample, research
from surface_workflow.web.research_bulk import read_cell
from surface_workflow.web.research_models import ModelSpec, generate
from surface_workflow.web.research_runs import research_run


class ClusterStudy(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        (self.root / 'workflow.toml').write_text(
            '[paths]\npotcar_root="pseudo"\n[vasp]\npotcar_pbe_policy="manual"\n'
        )
        for el, cut in [('Ag', 245), ('P', 376)]:
            path = self.root / 'pseudo' / el
            path.mkdir(parents=True)
            (path / 'POTCAR').write_text(f'VRHFIN = {el}: fixture\nENMAX = {cut};\n')
        parent = research(self.root, dict(action='create', name='fixture'))['changed']
        self.free = self.create(parent, 'p4')
        self.bulk = self.create(parent, 'ag_bulk')

    def create(self, parent, sample):
        return research(
            self.root, dict(action='create', name=sample, target=parent, expected=1, sample=sample)
        )['records'][-1]

    def call(self, item, action, **kw):
        return research_run(
            self.root, dict(target=item['id'], version=len(item['versions']), action=action, **kw)
        )

    def save(self, item, spec, i=0, branch=False):
        preview = self.call(item, 'model_preview', spec=spec)
        result = self.call(
            item,
            'model_save',
            spec=spec,
            expected=item['revision'],
            choices=[i],
            model_digest=preview['fingerprint'],
            branches=branch,
        )
        return result['branches'][0] if branch else result['item']

    def test_geometry_and_clearance(self):
        for count in range(2, 7):
            with self.subTest(count=count):
                spec = ModelSpec(
                    kind='cluster', element='Ag', cluster=dict(count=count, edge=2.6), vacuum=13
                )
                info, raws = generate(_sample('ag111'), spec)
                self.assertEqual(len(raws), min(count - 1, 3))
                for row, raw in zip(info['rows'], raws):
                    cell = read_cell(raw)[1]
                    self.assertEqual(row['composition'], {'Ag': count})
                    self.assertAlmostEqual(row['clearance'], 13)
                    self.assertAlmostEqual(row['internal_distance'], 2.6)
                    np.testing.assert_allclose(
                        cell.cart_coords.min(axis=0) + cell.cart_coords.max(axis=0), cell.lattice.abc
                    )
                    if row['shape'] == 'solid':
                        distances = cell.distance_matrix[np.triu_indices(count, 1)]
                        self.assertEqual(np.isclose(distances, 2.6).sum(), {4: 6, 5: 9, 6: 12}[count])

    def test_branches_locks_and_stale_preview(self):
        slab = self.save(self.bulk, dict(kind='slab'))
        locked = research(
            self.root,
            dict(
                action='parameters',
                target=slab['id'],
                expected=2,
                settings=dict(auto=False, locks=['encut'], values=dict(encut=450)),
            ),
        )['records'][-1]
        spec = dict(kind='cluster', cluster=dict(count=4))
        preview = self.call(locked, 'model_preview', spec=spec)
        args = dict(model_digest=preview['fingerprint'], choices=[0, 1, 2], branches=True, expected=3)
        with self.assertRaisesRegex(ValueError, '候选结构已变化'):
            self.call(locked, 'model_save', spec=dict(spec, element='Ag'), **args)
        result = self.call(locked, 'model_save', spec=spec, **args)
        self.assertEqual(result['item']['versions'][-1]['atoms'], 16)
        self.assertEqual(len(result['branches']), 3)
        for child in result['branches']:
            v = child['versions'][0]
            self.assertEqual(v['model_kind'], 'cluster')
            self.assertEqual(v['settings'], locked['versions'][-1]['settings'])
            self.assertEqual(v['atoms'], 4)
            self.assertIsNone(v['reference'])
            self.assertIsNone(v['surface_point'])
            self.assertIsNone(v['pattern_settings'])

    def test_relax_then_place_on_surface(self):
        args = dict(profile='cluster_relax', nodes=1, queue='mem64')
        spec = self.call(self.free, 'preview', **args)
        self.assertFalse(spec['blockers'])
        self.assertEqual(spec['mesh'], [1, 1, 1])
        self.assertEqual(spec['guide']['suggested'], 400)
        ids = dict(run=uuid.uuid4().hex, fingerprint=spec['fingerprint'])
        prepared = self.call(self.free, 'prepare', **args, **ids)['record']
        folder = self.root / prepared['path']
        self.assertIn('ISIF = 2', (folder / 'INCAR').read_text())
        self.assertEqual(self.call(self.free, 'simulate', **ids)['record']['status'], 'dry_run')
        from surface_workflow.web.research_bulk import encode_cell

        relaxed = read_cell((folder / 'POSCAR').read_bytes())[1]
        relaxed.translate_sites([0], [0.13, 0.03, 0], frac_coords=False)
        (folder / 'CONTCAR').write_bytes(encode_cell(relaxed))
        (folder / 'OSZICAR').write_text('E0= -12.2')
        (folder / 'OUTCAR').write_text('reached required accuracy')
        checked = self.call(self.free, 'inspect', **ids)['result']
        item = self.call(self.free, 'apply', expected=1, result_digest=checked['result_digest'], **ids)[
            'item'
        ]
        v = item['versions'][-1]
        self.assertEqual(v['model_kind'], 'cluster')
        slab = self.save(self.bulk, dict(kind='slab'))
        ref = dict(task=item['id'], version=2, digest=v['digest'])
        request = dict(kind='supported', cluster=dict(source=ref, angle=25), seed=[0.5, 0.5], height=2.25)
        combined = self.save(slab, request, branch=True)
        version = combined['versions'][0]
        self.assertEqual(version['model_kind'], 'adsorption')
        self.assertEqual(version['settings']['values']['encut'], 400)
        self.assertEqual(version['model_info']['spec']['cluster']['source'], ref)
        atoms = read_cell((self.root / version['path']).read_bytes())[1]
        self.assertEqual(len(atoms), 20)
        self.assertEqual(version['model_info']['row']['fixed'], 8)
        np.testing.assert_array_equal(
            atoms.site_properties['selective_dynamics'][-4:], np.ones((4, 3), bool)
        )
        np.testing.assert_allclose(atoms.distance_matrix[-4:, -4:], relaxed.distance_matrix, atol=1e-8)
        self.assertAlmostEqual(min(atoms.cart_coords[-4:, 2]) - max(atoms.cart_coords[:-4, 2]), 2.25)
        surface = self.call(combined, 'preview', **dict(args, profile='adsorption_relax'))
        self.assertEqual(surface['mesh'][2], 1)
        self.assertGreater(surface['mesh'][0], 1)
        self.assertFalse(surface['blockers'])
        self.assertTrue(self.call(combined, 'preview', **args)['blockers'])
        ref['digest'] = '0' * 64
        with self.assertRaisesRegex(ValueError, '团簇来源'):
            self.call(slab, 'model_preview', spec=request)

    def test_collision_and_bad_inputs(self):
        with self.assertRaisesRegex(ValueError, '元素'):
            self.call(self.free, 'model_preview', spec=dict(kind='cluster', element='Xx', cluster={}))
        with self.assertRaisesRegex(ValueError, '真空'):
            self.call(self.bulk, 'model_preview', spec=dict(kind='supported', cluster={}))
        slab = self.save(self.bulk, dict(kind='slab', repeat=[1, 1]))
        args = dict(kind='supported', cluster=dict(count=2, edge=2.8))
        info = self.call(slab, 'model_preview', spec=args)
        self.assertIn('相邻晶胞', info['rows'][0]['blocked'])
        with self.assertRaisesRegex(ValueError, '相邻晶胞'):
            self.call(
                slab, 'model_save', spec=args, expected=2, choices=[0], model_digest=info['fingerprint']
            )
        with self.assertRaisesRegex(ValueError, '真空'):
            self.call(slab, 'model_preview', spec=dict(args, height=12))

    def test_boundary_crossing_preserves_relative_coordinates(self):
        slab = self.save(self.bulk, dict(kind='slab', repeat=[3, 3]))
        info = self.call(
            slab,
            'model_preview',
            spec=dict(kind='supported', cluster=dict(count=2, edge=1), seed=[0, 0], minimum=1.5),
        )
        self.assertFalse(info['rows'][0]['blocked'])
