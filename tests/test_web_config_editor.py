from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fastapi.testclient import TestClient

from surface_workflow.project import Project
from surface_workflow.vasp import prepare_vasp_package
from surface_workflow.web.app import create_app


class ConfigEditorTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / 'project'
        app = create_app(Path(self.temp.name) / 'state', 'local-test-token')
        self.client = TestClient(app, base_url='http://localhost', headers={'Authorization': 'Bearer local-test-token'})
        self.addCleanup(self.client.close)
        project = self.client.post('/api/projects', json={'name': 'test project', 'root': str(self.root)}).json()
        self.endpoint = f"/api/projects/{project['id']}/configuration"
        self.path = self.root / 'workflow.toml'

    def save(self, revision, updates, status=200):
        response = self.client.post(self.endpoint, json={'revision': revision, 'updates': updates})
        self.assertEqual(response.status_code, status, response.text)
        return response.json()

    def test_saved_project_defaults_generate_incar_and_kpoints(self):
        original = '# keep this setting\n[local_tool]\ncustom = "preserved"\n'
        self.path.write_text(original, encoding='utf-8')
        snapshot = self.client.get(self.endpoint).json()
        saved = self.save(snapshot['revision'], {
            'vasp': {'encut_mode': 'fixed', 'encut': 515}, 'scheduler': {'default_nodes': 3},
            'vasp.profiles.bulk_relax_isif2': {'sigma': .11, 'kpoints_mode': 'manual', 'kmesh': [3, 4, 2], 'NELM': 90},
        })
        self.assertNotEqual(saved['revision'], snapshot['revision'])
        self.assertIn(original, self.path.read_text(encoding='utf-8'))
        self.assertEqual(saved['profiles']['bulk_relax_isif2']['nsw'], 300)
        self.assertEqual(saved['profiles']['bulk_static'], snapshot['profiles']['bulk_static'])
        project = Project(self.root)
        self.assertEqual(project.config.default_nodes, 3)
        workdir = self.root / 'next-calculation'
        prepare_vasp_package(workdir, self.root / 'POSCAR', project.config, prepare_potcar=False, prepare_lsf=False)
        incar = (workdir / 'INCAR').read_text(encoding='utf-8')
        self.assertIn('ENCUT = 515', incar)
        self.assertIn('SIGMA = 0.11', incar)
        self.assertIn('NELM = 90', incar)
        self.assertIn('3 4 2', (workdir / 'KPOINTS').read_text(encoding='utf-8'))

    def test_first_save_validation_and_external_conflict(self):
        snapshot = self.client.get(self.endpoint).json()
        self.assertIsNone(snapshot['revision'])
        self.assertFalse(self.path.exists())
        self.save(None, {'vasp.profiles.surface_relax': {'kpoints_mode': 'manual'}}, 400)
        self.assertFalse(self.path.exists())
        saved = self.save(None, {'surface': {'default_layers': [4, 6]}, 'scheduler': {'dry_run': False}})
        with self.path.open('ab') as handle:
            handle.write(b'\n# edited in terminal\n')
        after_terminal = self.path.read_bytes()
        self.save(saved['revision'], {'vasp': {'encut': 500}}, 409)
        current = self.client.get(self.endpoint).json()
        self.save(current['revision'], {'vasp.profiles.surface_relax': {
            'kpoints_mode': 'manual', 'kmesh': [4, 4, 2], 'vacuum_axis': 'c',
        }}, 400)
        self.assertEqual(self.path.read_bytes(), after_terminal)
        self.assertEqual(Project(self.root).config.default_layers, (4, 6))
