"""Materials and Studio integration checks in disposable directories."""

import base64
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch

from fastapi.testclient import TestClient
from pymatgen.io.cif import CifWriter
from surface_workflow.web.app import create_app
from surface_workflow.web.materials import materials
from surface_workflow.web.research import research, _sample
from surface_workflow.web.research_bulk import read_cell


class MaterialsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.source = dict(kind='sample', sample='pag111')
        self.parent = research(self.root, dict(action='create', name='Ag'))['changed']

    def call(self, action, src=None, **kw):
        return materials(self.root, dict(action=action, source=src, **kw))

    def create(self, src, **kw):
        digest = self.call('preview', src)['digest']
        data = self.call('create', src, digest=digest, name='Ag', **kw)
        return next(
            r for r in research(self.root, dict(action='list'))['records'] if r['id'] == data['changed']
        )

    def test_settings_version_and_independent_copy(self):
        task = self.create(self.source, target=self.parent, expected=1)
        settings = dict(
            auto=False,
            values=dict(encut=525, ediff=1e-6),
            locks=['encut'],
            thresholds=dict(encut=1, kpoints=2),
        )
        research(self.root, dict(action='parameters', target=task['id'], expected=1, settings=settings))
        src = dict(kind='version', id=task['id'], version=2)
        info = self.call('preview', src)
        self.assertEqual(info['settings']['locks'], ['encut'])
        saved = self.call('save', src, digest=info['digest'], name='P on Ag')
        with self.assertRaisesRegex(ValueError, '同名'):
            self.call('save', src, digest=info['digest'], name='P on Ag')
        personal = dict(kind='personal', id=saved['changed'])
        self.assertEqual(self.call('preview', personal)['structure'], info['structure'])
        with patch('surface_workflow.web.materials.os.getuid', return_value=1234567, create=True):
            self.assertEqual(self.call('catalog')['entries'], [])
        self.call('favorite', personal, favorite=False)
        self.assertFalse(self.call('catalog')['entries'][0]['favorite'])
        original = next(
            r for r in research(self.root, dict(action='list'))['records'] if r['id'] == task['id']
        )
        path = self.root / original['versions'][1]['path']
        raw = path.read_bytes()
        path.write_bytes(raw + b'\n')
        with self.assertRaisesRegex(ValueError, '修改'):
            self.call('preview', src)
        new = self.create(personal, project_name='Other project')
        self.assertNotEqual(new['parent'], self.parent)
        v = new['versions'][0]
        self.assertEqual((self.root / v['path']).read_bytes(), raw)
        self.assertEqual(v['settings'], original['versions'][1]['settings'])
        self.assertEqual(v['origin'], dict(id=task['id'], version=2))
        self.assertEqual(v['material']['entry'], saved['changed'])
        self.assertEqual(v['model_kind'], 'adsorption')
        self.assertNotIn('calculation', v)
        self.assertFalse((self.root / 'SurfaceKit' / new['id'] / 'calculations').exists())

    def test_file_constraints_digest_auto_and_copy(self):
        raw = b'Ag\r\n1\r\n4 0 0\r\n0 4 0\r\n0 0 4\r\nAg\r\n1\r\nSelective dynamics\r\nDirect\r\n0 0 0 F T F\r\n'
        folder = self.root / 'past'
        folder.mkdir()
        path = folder / 'CONTCAR'
        path.write_bytes(raw)
        pot = folder / 'POTCAR'
        pot.write_text('TITEL = TEST Ag demo\nENMAX = 249;\n')
        src = dict(kind='file', path='past/CONTCAR')
        info = self.call('preview', src)
        self.assertEqual(info['fixed'], 1)
        self.assertEqual(info['suggested'], 250)
        self.assertNotIn('TITEL', json.dumps(info))
        saved = self.call('save', src, digest=info['digest'], name='slab')
        path.write_bytes(raw + b'\n')
        with self.assertRaisesRegex(ValueError, '预览'):
            self.call('create', src, digest=info['digest'], name='bad', project_name='bad')
        self.assertEqual(len(self.call('catalog')['projects']), 1)
        path.write_bytes(raw)
        pot.write_text('TITEL = TEST Ag demo\nENMAX = 301;\n')
        with self.assertRaisesRegex(ValueError, '赝势'):
            self.call('create', src, digest=info['digest'], name='bad', project_name='bad')
        self.assertEqual(len(self.call('catalog')['projects']), 1)
        new = self.create(dict(kind='personal', id=saved['changed']), target=self.parent, expected=1)[
            'versions'
        ][0]
        self.assertEqual(new['settings']['values']['encut'], 350)
        self.assertEqual((self.root / new['path']).read_bytes(), raw)

    def test_repeated_element_groups_follow_the_poscar_order(self):
        raw = b'Ag\n1\n4 0 0\n0 4 0\n0 0 4\nAg Ag\n1 1\nDirect\n0 0 0\n.5 .5 .5\n'
        (self.root / 'POSCAR').write_bytes(raw)
        (self.root / 'POTCAR').write_text(
            'TITEL = TEST Ag demo\nENMAX = 249;\nTITEL = TEST Ag demo\nENMAX = 301;\n'
        )
        source = dict(kind='file', path='POSCAR')
        preview = self.call('preview', source)
        self.assertEqual(preview['counts'], {'Ag': 2})
        self.assertEqual(preview['suggested'], 350)
        first = self.create(source, target=self.parent, expected=1)['versions'][0]
        self.assertEqual(first['settings'], preview['settings'])
        self.assertEqual(first['symbols'], ['Ag', 'Ag'])

    def test_classic_library_paths_and_guards(self):
        (self.root / 'workflow.toml').write_text('[directories]\nmp_library="mp-cache"\n')
        file = self.root / 'mp-cache' / 'POSCAR_Ag'
        file.parent.mkdir()
        file.write_bytes(_sample('ag_bulk'))
        self.assertEqual(
            self.call('preview', dict(kind='file', library='mp', path=file.name))['formula'], 'Ag4'
        )
        for path in ('../../POSCAR', '.surfacekit-web/research/index.json', '.ssh/POSCAR'):
            with self.assertRaises(ValueError):
                self.call('preview', dict(kind='file', path=path))
        with self.assertRaises(ValueError):
            self.create(self.source, target=self.parent, expected=7)

    def test_cif_and_upload(self):
        cell = read_cell(_sample('ag_bulk'))[1]
        raw = str(CifWriter(cell)).encode()

        def upload(data):
            return dict(kind='upload', path='Ag.cif', data=base64.b64encode(data).decode())

        info = self.call('preview', upload(raw))
        self.assertIn('225', info['group'])
        self.assertEqual(info['counts'], dict(Ag=4))
        self.assertTrue(info['trace']['converted'])
        self.assertAlmostEqual(info['volume'], cell.volume, places=4)
        new = self.create(upload(raw), target=self.parent, expected=1)
        self.assertEqual(info['structure'], new['versions'][0]['digest'])
        for invalid in (b'bad', raw + raw):
            with self.assertRaises(ValueError):
                self.call('preview', upload(invalid))
        (self.root / 'silver.cif').write_bytes(raw)
        local = self.call('preview', dict(kind='file', path='silver.cif'))
        self.assertEqual(local['structure'], info['structure'])
        self.assertNotEqual(local['digest'], info['digest'])
        cell.replace(0, {'Ag': 0.5, 'P': 0.5})
        with self.assertRaisesRegex(ValueError, '占位'):
            self.call('preview', upload(str(CifWriter(cell)).encode()))

    def test_mocked_online_queries(self):
        obj = SimpleNamespace(
            material_id='mp-100',
            formula_pretty='Ag',
            nsites=4,
            energy_above_hull=0.0,
            structure=read_cell(_sample('ag_bulk'))[1],
        )
        client = MagicMock()
        search = client.return_value.__enter__.return_value.materials.summary.search
        search.return_value = [obj]
        with (
            patch.dict('sys.modules', {'mp_api.client': SimpleNamespace(MPRester=client)}),
            patch(
                'surface_workflow.web.materials.mp.get_mp_api_key', return_value=('example-secret', None)
            ),
        ):
            result = self.call('search', query='P—Ag')
            self.assertEqual(search.call_args.kwargs['chemsys'], 'Ag-P')
            self.assertEqual(result['results'][0]['id'], 'mp-100')
            self.call('search', query='Ag3P', mode='formula')
            self.assertEqual(search.call_args.kwargs['formula'], 'Ag3P')
            self.call('search', query='mp-100', mode='id')
            self.assertEqual(search.call_args.kwargs['material_ids'], ['mp-100'])
            new = self.create(dict(kind='mp', mp_id='mp-100'), target=self.parent, expected=1)
            self.assertNotIn('example-secret', json.dumps(new))
            self.assertEqual(new['versions'][0]['material']['mp_id'], 'mp-100')
            search.side_effect = RuntimeError('example-secret')
            with self.assertRaises(ValueError) as caught:
                self.call('search', query='Ag')
            self.assertNotIn('example-secret', str(caught.exception))

    def test_gateway_offline_and_auth(self):
        credential = self.root / 'secrets' / 'mp' / 'unit-test'
        key_path = patch('surface_workflow.workflows.mp.mp_api_key_path', return_value=credential)
        key_path.start()
        self.addCleanup(key_path.stop)
        url = '/api/studio/offline/materials'
        with TestClient(create_app(self.root / 'local', 'test'), base_url='http://localhost') as client:
            self.assertEqual(client.post(url, json={'action': 'catalog'}).status_code, 401)
            table = '/api/studio/lattice-references'
            self.assertEqual(client.get(table).status_code, 401)
            client.headers['Authorization'] = 'Bearer test'
            for body in (
                dict(action='search', query='Ag'),
                dict(action='preview', source=dict(kind='file', library='archive', path='POSCAR')),
            ):
                self.assertEqual(client.post(url, json=body).status_code, 400)
            self.assertEqual(
                client.post(url, json=dict(action='preview', source=self.source)).json()['atoms'], 65
            )

            self.assertEqual(client.get(table).json()['rows']['Ag']['a'], 4.09)
            key_url = '/api/projects/offline/mp-key'
            self.assertFalse(client.get(key_url).json()['configured'])
            result = client.post(key_url, json=dict(api_key='example-secret'))
            self.assertEqual(result.status_code, 200)
            self.assertTrue(client.get(key_url).json()['configured'])
            self.assertNotIn('example-secret', result.text)
            mock = MagicMock()
            mock.return_value.__enter__.return_value.materials.summary.search.return_value = []
            with patch.dict('sys.modules', {'mp_api.client': SimpleNamespace(MPRester=mock)}):
                hits = client.post(url, json=dict(action='search', query='Ag-P'))
                self.assertEqual(hits.json()['results'], [])
                mock.assert_called_once_with('example-secret')
            self.assertEqual(client.post(key_url + '/clear').status_code, 200)
            self.assertFalse(client.get(key_url).json()['configured'])
