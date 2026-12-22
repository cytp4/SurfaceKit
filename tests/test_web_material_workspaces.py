import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from surface_workflow.project import Project
from surface_workflow.web import tasks
from surface_workflow.web.app import create_app


POSCAR = b'Au\n1\n4 0 0\n0 4 0\n0 0 4\nAu\n1\nSelective dynamics\nDirect\n0 0 0 F F T\n'
AUTH = {'Authorization': 'Bearer test'}


class MaterialWorkspaceTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name) / 'workspace'
        self.root.mkdir()
        self.library = self.root / 'library'
        self.library.mkdir()
        self.client = TestClient(create_app(Path(scratch.name) / 'state', 'test'),
                                 base_url='http://localhost', headers=AUTH)
        self.addCleanup(self.client.close)
        self.project = self.client.post('/api/projects', json={'name': 'Au studies', 'root': str(self.root)}).json()
        self.url = '/api/projects/' + self.project['id']

    def test_recent_mp_and_material_creation_preserve_source_and_isolate_outputs(self):
        (self.root / 'workflow.toml').write_text(
            '[directories]\nmp_library = "library"\ngenerated_root = "old_outputs"\n'
            '[paths]\npotcar_root = "pseudo"\n[vasp]\nkspacing_bulk = 0.31\n', encoding='utf-8')
        for i in range(7):
            task_id = f'{i:032x}'
            folder = tasks.task_root(self.root) / task_id
            folder.mkdir()
            batch = self.library / str(i)
            (batch / 'Au_only').mkdir(parents=True)
            (batch / 'Au_only' / 'POSCAR_Au').write_bytes(POSCAR)
            tasks.atomic(folder / 'status.json', {'id': task_id, 'operation': 'mp_download', 'status': 'succeeded',
                                                  'created': 100 + i, 'finished': 101 + i})
            tasks.atomic(folder / 'result.json', {'output_dir': str(batch), 'elements': ['Au']})
        records = self.client.get(self.url + '/mp-recent').json()
        self.assertFalse(records['partial'])
        self.assertEqual([r['finished'] for r in records['records']], [107, 106, 105, 104, 103])
        task_id = records['records'][0]['id']
        listing = self.client.post(f'{self.url}/mp-downloads/{task_id}/list', json={}).json()
        mp = dict(listing['entries'][0], task=task_id, project_id=self.project['id'])
        endpoint = self.url + '/material-workspace'
        info = self.client.post(endpoint, json={'mp': mp}).json()
        self.assertEqual(info['formula'], 'Au')
        self.assertEqual(info['sha256'], hashlib.sha256(POSCAR).hexdigest())
        wrong = self.client.post(endpoint, json={'mp': mp, 'name': 'Au', 'sha256': '0'*64})
        self.assertEqual(wrong.status_code, 409)
        create = {'mp': mp, 'name': 'Au phase 1', 'sha256': info['sha256']}
        response = self.client.post(endpoint, json=create)
        self.assertEqual(response.status_code, 200, response.text)
        material = response.json()
        structure = Path(material['root']) / material['poscar']
        self.assertEqual(structure.read_bytes(), POSCAR)
        self.assertEqual(structure.parent.parent.parent, self.root / 'materials' / 'Au phase 1')
        project = Project(material['root'])
        self.assertEqual(project.mp_library_root, self.library)
        for workflow in ('bulk', 'surface', 'adsorption'):
            self.assertTrue(project.path('generated', workflow).is_dir())
        self.assertEqual(project.config.kspacing_bulk, .31)
        self.assertFalse((self.root / 'old_outputs').exists())
        self.assertEqual(self.client.post(endpoint, json=create).status_code, 400)
        self.assertEqual(structure.read_bytes(), POSCAR)
        self.assertEqual(json.loads((project.root / 'material_info.json').read_text())['source_sha256'], info['sha256'])

    def test_scan_list_and_saved_report(self):
        root = self.root / 'generated' / 'bulk' / 'Au_scan'
        case = root / 'a_1.0000'
        case.mkdir(parents=True)
        (case / 'POSCAR').write_bytes(POSCAR)
        (case / 'OUTCAR').touch()
        report = {'root': str(root), 'case_count': 1, 'converged_count': 1, 'results': [
            {'directory': case.name, 'status': 'CONVERGED', 'energy': -3.2,
             'metrics': {'volume': 64.0, 'num_atoms': 1, 'a': 4, 'b': 4, 'c': 4}}],
            'eos': {'success': False}, 'independent_parameters': ['a']}
        (root / 'bulk_analysis.json').write_text(json.dumps(report), encoding='utf-8')
        response = self.client.get(self.url + '/bulk-recent')
        self.assertEqual(response.status_code, 200, response.text)
        row, = response.json()
        self.assertEqual((row['best_energy'], row['converged_count']), (-3.2, 1))
        self.assertFalse(row['analysis_missing'])
        saved = self.client.get(self.url + '/bulk-saved-analysis', params={'path': str(root)})
        self.assertEqual(saved.json()['analyses'], [report])
        outside = self.client.get(self.url + '/bulk-saved-analysis', params={'path': '..'})
        self.assertEqual(outside.status_code, 400)

    def test_material_can_use_project_browser_poscar(self):
        (self.root / 'POSCAR_old').write_bytes(POSCAR)
        endpoint = self.url + '/material-workspace'
        source = {'file': {'path': 'POSCAR_old', 'source': 'project'}}
        preview = self.client.post(endpoint, json=source)
        self.assertEqual(preview.status_code, 200, preview.text)
        result = self.client.post(endpoint, json=dict(source, sha256=preview.json()['sha256']))
        self.assertEqual(result.status_code, 200, result.text)
        self.assertEqual(Path(result.json()['root'], result.json()['poscar']).read_bytes(), POSCAR)
        outside = self.client.post(endpoint, json={'file': {'path': '../POSCAR_other'}})
        self.assertEqual(outside.status_code, 400)
