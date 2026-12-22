import base64
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import AsyncMock, patch
import zipfile

from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app
from surface_workflow.web.remote import MissingRuntimeError
from surface_workflow.web.runtime_install import INSTALL, source_bundle


class RecoverRuntime(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        app = create_app(tmp.name, 'test')
        self.store = app.state.store
        self.profile = self.store.put('server', {'name':'Example','host':'example','username':'user','python':'python3'})
        self.base = '/api/servers/' + self.profile['id']
        self.client = TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer test'})
        self.addCleanup(self.client.close)
        self.executor = app.state.executor
        self.executor.call = AsyncMock(side_effect=MissingRuntimeError('missing'))
        self.executor.installed_runtimes = AsyncMock(return_value=[{'python':'/invalid'}, {'python':'/usable'}])
        self.runtime = dict(protocol=1,version='0.1.70',root='/home/user',structure_editor_io=1,
                            material_workspaces=1,bulk_followup=1,node_availability_io=1)

    def test_test_only_probes_and_start_persists_after_list(self):
        self.executor.call_remote = AsyncMock(side_effect=[{'protocol':2}, self.runtime,
            MissingRuntimeError('missing'), self.runtime, {'entries':[]}])
        result = self.client.post(self.base+'/test',json={})
        self.assertTrue(result.json()['discovered'])
        self.assertEqual(self.store.list('server'), [self.profile])
        response = self.client.post(self.base+'/start',json={})
        self.assertEqual(response.status_code, 200, response.text)
        self.assertEqual(response.json()['runtime']['python_command'], '/usable')
        self.assertEqual(self.store.list('server'), [{**self.profile,'python':'/usable'}])
        self.assertEqual(self.executor.call_remote.await_args.args[1]['action'], 'list')

    def test_missing_or_incomplete_environment_does_not_install(self):
        self.executor.call_remote = AsyncMock(return_value={'version':'0.1.70','protocol':1,'root':'/home/user'})
        with patch('surface_workflow.web.app.install_runtime') as installer:
            response = self.client.post(self.base+'/start',json={})
            self.assertEqual(response.json()['code'],'missing_runtime')
            self.assertIn('安装或修复',response.json()['detail'])
            self.assertEqual(self.store.list('server'), [self.profile])
            self.assertEqual(self.store.list('project'), [])
            installer.assert_not_called()

    def test_custom_path_and_login_errors_never_switch(self):
        self.store.put('server',{**self.profile,'python':'/custom/env/python'})
        self.assertEqual(self.client.post(self.base+'/start',json={}).status_code,400)
        self.store.put('server',self.profile)
        self.executor.call.side_effect = ValueError('permission denied')
        self.assertEqual(self.client.post(self.base+'/start',json={}).status_code,400)
        self.executor.installed_runtimes.assert_not_awaited()

    def test_stale_managed_path_and_directory_error(self):
        old = {**self.profile,'python':'/home/u/.local/share/surfacekit-web/runtime/1234567812345678/python'}
        self.store.put('server',old)
        self.executor.call_remote = AsyncMock(side_effect=[self.runtime,ValueError('unreadable')])
        response = self.client.post(self.base+'/start',json={})
        self.assertEqual(response.json()['detail'],'unreadable')
        self.assertEqual(self.store.list('server'), [old])
        self.assertEqual(self.store.list('project'), [])

    def test_install_requires_consent_and_current_profile(self):
        url = self.base+'/runtime/install'
        body = {'expected_python':'python3','python':'python3'}
        with patch('surface_workflow.web.app.install_runtime',new_callable=AsyncMock) as installer:
            self.assertEqual(self.client.post(url,json=body).status_code,422)
            self.assertEqual(self.client.post(url,json=dict(body,confirm=False)).status_code,422)
            body['confirm'] = True
            self.assertEqual(self.client.post(url,json=dict(body,expected_python='other')).status_code,409)
            installer.assert_not_awaited()
            installer.side_effect = ValueError('Missing dependencies')
            self.assertEqual(self.client.post(url,json=body).status_code,400)
            self.assertEqual(self.store.list('server'),[self.profile])
            installer.side_effect = None
            installer.return_value = ('/verified',self.runtime)
            self.assertEqual(self.client.post(url,json=body).status_code,200)
            self.assertEqual(self.store.list('server'),[{**self.profile,'python':'/verified'}])

    def test_bundled_source_runs_isolated_without_gateway_or_secrets(self):
        data = source_bundle()
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            self.assertIn('surface_workflow/web/bridge.py',z.namelist())
            self.assertNotIn('surface_workflow/web/app.py',z.namelist())
            self.assertTrue(all(n.endswith(('.py','.json')) and '.surfacekit-web' not in n for n in z.namelist()))
        with tempfile.TemporaryDirectory() as home:
            env = dict(os.environ,HOME=home,USERPROFILE=home)
            result = subprocess.run([sys.executable,'-I','-B','-c',INSTALL,hashlib.sha256(data).hexdigest()],
                input=base64.b64encode(data),cwd=home,env=env,capture_output=True,timeout=60)
            self.assertEqual(result.returncode,0,result.stderr)
            directory = Path(json.loads(result.stdout)['directory'])
            self.assertTrue(directory.is_relative_to(home))
            self.assertIn('PYTHONPATH', (directory/'.pending').read_text(encoding='utf-8'))
            code = """import sys, pathlib
sys.path.insert(0,sys.argv[1])
from surface_workflow.web import bridge, catalog
assert pathlib.Path(bridge.__file__).is_relative_to(sys.argv[1])
assert bridge.dispatch({'action':'capabilities','root':'~'})['material_workspaces']
for row in catalog.ROWS: catalog.spec(row[0])
"""
            subprocess.run([sys.executable,'-I','-B','-c',code,str(directory)],env=env,cwd=home,check=True,timeout=90)
