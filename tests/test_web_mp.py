import tempfile
import os
import time
import unittest
from pathlib import Path
from unittest.mock import AsyncMock, Mock, patch
import hashlib
from pathlib import PurePosixPath
import asyncssh

from fastapi.testclient import TestClient

from surface_workflow.web.app import create_app
from surface_workflow.web.mp_sources import source_roots
from surface_workflow.web import tasks
from surface_workflow.web.mp_download_files import remote_action, manage, save_project_copy, DownloadBatches
from surface_workflow.project import Project
from surface_workflow.workflows.mp import download_mp_poscars, get_mp_api_key, mp_api_key_path


class MPWebTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        self.user_home = base / 'operator home'
        self.user_home.mkdir()
        self.enterContext(patch.object(Path, 'home', return_value=self.user_home))
        self.library = base / 'shared MP'
        self.source = self.library / 'Au' / 'full-system'
        self.source.mkdir(parents=True)
        (self.source / 'POSCAR_Au').write_text('Au\n1\n4 0 0\n0 4 0\n0 0 4\nAu\n1\nDirect\n0 0 0\n')
        self.root = base / 'project'
        self.root.mkdir()
        (self.root / 'workflow.toml').write_text(f'[directories]\nmp_library = "{self.library.as_posix()}"\n')
        app = create_app(base / 'state', 'test')
        self.client = TestClient(app, base_url='http://localhost',headers={'Authorization':'Bearer test'})
        self.addCleanup(self.client.close)
        self.project = self.client.post('/api/projects',json={'root':str(self.root),'name':'MP test'}).json()['id']
        self.url = '/api/projects/' + self.project

    def test_key_requires_explicit_setup_and_is_private_to_user_and_project(self):
        endpoint = self.url + '/mp-key'
        unconfigured = {'configured': False, 'source': ''}
        legacy = self.root/'.swf/mp_api_key'
        legacy.parent.mkdir()
        legacy.write_text('legacy-example-value', encoding='utf-8')
        other_project = Project(self.root.parent/'other')
        auth = {'Authorization': ''}
        self.assertEqual(self.client.get(endpoint, headers=auth).status_code, 401)
        with patch.dict(os.environ, {'MP_API_KEY': 'fake-env-key'}):
            self.assertEqual(self.client.get(endpoint).json(), unconfigured)
            with self.assertRaisesRegex(RuntimeError, '尚未设置'):
                download_mp_poscars(Project(self.root), 'Au')
        for key in ('first-dummy-value','second-dummy-value'):
            response = self.client.post(endpoint,json={'api_key':key})
            self.assertEqual(response.json(), {'configured': True, 'source': 'project-user-store'})
            self.assertNotIn(key, response.text)
            self.assertEqual(response.headers['Cache-Control'], 'no-store')
            self.assertEqual(get_mp_api_key(Project(self.root))[0], key)
            self.assertEqual(get_mp_api_key(other_project), (None, None))
            status = self.client.get(endpoint)
            self.assertEqual(status.json(), response.json())
            self.assertNotIn(key, status.text)
        path = mp_api_key_path(Project(self.root))
        self.assertTrue(path.is_relative_to(self.user_home))
        self.assertEqual(legacy.read_text(encoding='utf-8'), 'legacy-example-value')
        if os.name == 'nt':
            self.assertNotIn('second-dummy-value', path.read_text(encoding='utf-8'))
        else:
            self.assertEqual(path.stat().st_mode & 0o777, 0o600)
        with patch.object(Path, 'home', return_value=self.root.parent/'another account'):
            self.assertEqual(get_mp_api_key(Project(self.root)), (None, None))
        home_project = self.client.post('/api/projects',json={'root':str(self.user_home),'name':'Home'}).json()['id']
        self.assertEqual(self.client.get(f'/api/projects/{home_project}/file',params={'path':str(path)}).status_code,400)
        self.assertEqual(self.client.post(endpoint+'/clear',json={}).json(),unconfigured)
        self.assertFalse(path.exists())

    def test_scoped_directories(self):
        locations = self.client.get(self.url+'/mp-sources').json()
        self.assertEqual(locations['summary_default'],str(self.library))
        directories = self.url+'/mp-directories'
        result = self.client.get(directories,params={'source':0,'path':'Au'}).json()
        self.assertEqual([item['name'] for item in result['entries']],['full-system'])
        self.assertEqual(self.client.get(directories,params={'source':0,'path':'..'}).status_code,400)
        self.assertEqual(self.client.get(directories,params={'source':99}).status_code,400)

    def run_operation(self, operation, params):
        response = self.client.post('/api/tasks',json={'project_id':self.project,'operation':operation,
            'parameters':params,'idempotency_key':operation+'-test-'+str(time.monotonic_ns())})
        self.assertEqual(response.status_code,200,response.text)
        task_id = response.json()['id']
        child = tasks._CHILDREN.get(task_id)
        if child is not None:
            child.wait(timeout=60)
        task_url = self.url+'/tasks/'+task_id
        task = self.client.get(task_url).json()
        self.assertEqual(task['status'],'succeeded',task.get('error'))
        return task['result']

    def test_download_file_lifecycle_and_scope(self):
        batch='a'*32
        task=tasks.task_root(self.root)/batch
        task.mkdir()
        tasks.atomic(task/'status.json',{'operation':'mp_download','status':'succeeded','id':batch})
        tasks.atomic(task/'result.json',{'output_dir':str(self.source)})
        group=self.source/'Au_only'
        group.mkdir()
        original=group/'POSCAR_Au'
        original.write_bytes((self.source/'POSCAR_Au').read_bytes())
        url=self.url+'/mp-downloads/'+batch+'/'
        def call(action,**params):
            return self.client.post(url+action,json=params)
        row,=call('list').json()['entries']
        self.assertEqual(call('preview',**row).json()['atom_count'],1)
        self.assertEqual(call('delete',**{**row,'group':'..'}).status_code,400)
        self.assertEqual(call('delete',**{**row,'revision':'stale'}).status_code,400)
        self.assertEqual(call('rename',**row,new_name='POSCAR/../../x').status_code,400)
        target=group/'POSCAR_gold'
        target.touch()
        self.assertEqual(call('rename',**row,new_name=target.name).status_code,400)
        self.assertTrue(original.is_file())
        target.unlink()
        self.assertEqual(call('rename',**row,new_name=target.name).status_code,200)
        self.assertFalse(original.exists())
        renamed,=call('list').json()['entries']
        self.assertEqual(renamed['name'],target.name)
        self.assertEqual(call('delete',**renamed).status_code,200)
        self.assertEqual(call('list').json()['entries'],[])
        self.assertTrue((self.source/'POSCAR_Au').exists())
        tasks.atomic(task/'result.json',{'output_dir':str(self.root.parent)})
        self.assertEqual(call('list').status_code,400)

    def test_plan_import_and_summary(self):
        for mode, count in [('combinations',7),('full-system',1)]:
            result = self.run_operation('mp_plan',{'elements':'Cu P O','energy_max':0.2,
                'num_sites_max':200,'query_mode':mode})
            self.assertEqual(len(result['query_groups']),count)
        self.run_operation('mp_import',{'source_dir':str(self.source),'mode':'copy','limit':1})
        self.assertTrue(list((self.root/'inputs/bulk/from_mp').rglob('POSCAR*')))
        result = self.run_operation('mp_summary',{'source_dir':str(self.library)})
        self.assertEqual(Path(result['source_dir']), self.library)
        self.assertTrue(Path(result['output_dir']).is_dir())

    def test_open_six_downloads_and_save_dirty_draft_in_project(self):
        batch = 'b'*32
        task = tasks.task_root(self.root)/batch
        task.mkdir()
        tasks.atomic(task/'status.json', {'operation':'mp_download','status':'succeeded','id':batch})
        tasks.atomic(task/'result.json', {'output_dir':str(self.source)})
        directory = self.source/'Au_only'
        directory.mkdir()
        original = (self.source/'POSCAR_Au').read_bytes()
        for i in range(6):
            (directory/f'POSCAR_{i}').write_bytes(original)
        rows = self.client.post(self.url+f'/mp-downloads/{batch}/list',json={}).json()['entries']
        def editor(action, body):
            return self.client.post(self.url+'/structure-editor/'+action,json=body)
        def open_row(row):
            response = editor('open', {'mp':dict(task=batch, **row), 'compact':True})
            self.assertEqual(response.status_code, 200, response.text)
            self.assertNotIn('scene',response.json())
            return response.json()['state']
        first = open_row(rows[0])
        result = editor('operate',dict(first,action='replace',params={'element':'Pt'},ids=['a0000001']))
        self.assertEqual(result.json()['state']['revision'],1)
        for row in rows[1:]:
            open_row(row)
        reopened = open_row(rows[0])
        self.assertEqual(reopened,dict(first,revision=1))
        target = 'inputs/bulk/edited/POSCAR_0'
        self.assertEqual(editor('save',dict(reopened,target=target)).json()['path'],target)
        self.assertIn('Pt',(self.root/target).read_text())
        self.assertEqual((directory/'POSCAR_0').read_bytes(),original)
        self.assertEqual(editor('save',dict(reopened,target=target)).status_code,409)
        (directory/'POSCAR_0').write_bytes(original+b'\n')
        self.assertEqual(editor('save',dict(reopened,target='other')).status_code,409)
        self.assertFalse((self.root/'other').exists())


class RemoteMPTests(unittest.IsolatedAsyncioTestCase):
    async def test_remote_group_listing_and_mutation_using_sftp(self):
        class Server(asyncssh.SSHServer):
            def begin_auth(self, username):
                return False
        with tempfile.TemporaryDirectory() as tmp:
            group=Path(tmp)/'batch'/'Cu_only'
            group.mkdir(parents=True)
            (group/'POSCAR_Cu').write_text('Cu')
            async with await asyncssh.create_server(Server,'127.0.0.1',0,
                    server_host_keys=[asyncssh.generate_private_key('ssh-ed25519')],
                    sftp_factory=lambda channel:asyncssh.SFTPServer(channel,chroot=tmp)) as server:
                async with asyncssh.connect('127.0.0.1',server.get_port(),known_hosts=None) as conn:
                    async with conn.start_sftp_client() as sftp:
                        async def action(op,name='',new_name='',rev=''):
                            return await remote_action(sftp,PurePosixPath('/batch'),op,'Cu_only',name,new_name,rev)
                        row,=await action('list')
                        executor=AsyncMock()
                        executor.store=Mock()
                        executor.connect.return_value=conn
                        executor.call.return_value={'operation':'mp_download','status':'succeeded','result':{'output_dir':'/batch'}}
                        project={'id':'p','root':'/project','server_id':'test'}
                        (Path(tmp)/'project').mkdir()
                        batches=DownloadBatches()
                        with patch('surface_workflow.web.mp_download_files.source_roots',new=AsyncMock(return_value=[{'path':'/batch'}])):
                            await manage(project,executor,'task','list',batches=batches)
                        source,raw=batches.source(project,{**row,'task':'task'})
                        self.assertEqual(raw,b'Cu')
                        executor.connect.assert_awaited_once()
                        digest=hashlib.sha256(raw).hexdigest()
                        await save_project_copy(project,executor,source,digest,'inputs/POSCAR',b'edited')
                        self.assertEqual((Path(tmp)/'project/inputs/POSCAR').read_bytes(),b'edited')
                        with self.assertRaises(asyncssh.SFTPError):
                            await save_project_copy(project,executor,source,digest,'inputs/POSCAR',b'other')
                        self.assertEqual((group/'POSCAR_Cu').read_bytes(),b'Cu')
                        await action('rename',row['name'],'POSCAR_copper',row['revision'])
                        row,=await action('list')
                        self.assertEqual(row['name'],'POSCAR_copper')
                        await action('delete',row['name'],rev=row['revision'])
                        self.assertEqual(await action('list'),[])

    async def test_remote_uses_server_home_and_configured_input_root(self):
        executor = AsyncMock()
        executor.call.side_effect = [ValueError('Unknown bridge action'),
                                     {'text':'[directories]\nmaterial_library="~/data"\ninputs_root="in"','truncated':False},
                                     {'root':'/home/researcher'}]
        sources = await source_roots({'root':'/work/experiment','server_id':'ssh'}, executor)
        self.assertEqual(sources[0]['path'],'/home/researcher/data/mp')
        self.assertEqual(sources[2]['path'],'/work/experiment/in/bulk/from_mp')
