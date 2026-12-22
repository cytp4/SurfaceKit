import asyncio
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import asyncssh
from fastapi.testclient import TestClient
from httpx import ASGITransport, AsyncClient

from surface_workflow.web.app import create_app
from surface_workflow.web import bridge
from surface_workflow.web.research import research


class Study(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / 'POSCAR_Cu'
        self.source.write_bytes(Path('POSCAR_Cu_only_mp-30_Cu').read_bytes())
        self.folder = self.op('create', name='Cu')
        self.task = self.op('create', self.folder, name='bulk', source=self.source.name)

    def op(self, action, target=None, **kw):
        if target:
            kw.update(target=target['id'], expected=target['revision'])
        data = research(self.root, dict(action=action, **kw))
        return next(row for row in data['records'] if row['id'] == data['changed'])

    def test_snapshot_and_branch_lazy_and_independent(self):
        before = self.source.read_bytes()
        self.source.write_text('changed')
        node = self.task
        for _ in range(5):
            node = self.op('branch', node, name='child')
        snapshot = self.root / node['versions'][0]['path']
        self.assertEqual(snapshot.read_bytes(), before)
        snapshot.write_bytes(b'changed')
        with self.assertRaisesRegex(ValueError, '校验|外部修改'):
            self.op('branch', node, name='bad')
        self.assertEqual((self.root/self.task['versions'][0]['path']).read_bytes(), before)
        self.assertEqual(self.op('edit', self.folder, status='trash')['status'], 'trash')
        self.assertTrue(snapshot.exists())

    def test_concurrent_editor_and_metadata(self):
        def update(_):
            try:
                return self.op('edit', self.task, note='edited', favorite=True)
            except ValueError:
                return None
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assertEqual(sum(bool(r) for r in pool.map(update, range(4))), 1)
        with self.assertRaisesRegex(ValueError, '其他窗口'):
            self.op('edit', self.task, status='trash')

    def test_paths(self):
        for path in ('../POSCAR', '.ssh/POSCAR', 'POTCAR'):
            with self.assertRaises(ValueError):
                self.op('create', self.folder, name='bad',source=path)
        with self.assertRaises(ValueError):
            self.op('create', self.task, name='nested',sample='cu')

    def test_offline_editor_revision_and_restore(self):
        app = create_app(self.root/'state','test')
        with TestClient(app,base_url='http://localhost',headers={'Authorization':'Bearer test'}) as client:
            def call(action, **kw):
                r=client.post('/api/studio/offline',json=dict(action=action,**kw))
                self.assertEqual(r.status_code,200,r.text)
                return r.json()['records'][-1]
            folder = call('create',name='Cu')
            task = call('create',target=folder['id'],expected=1,name='slab',sample='slab')
            v=task['versions'][0]
            def editor(action, **payload):
                return client.post('/api/projects/offline/structure-editor/'+action,json=payload)
            state=editor('open',path=v['path'],expected_digest=v['digest'],compact=True).json()['state']
            self.assertEqual(editor('open',path=v['path'],expected_digest='bad').status_code,409)
            args=dict(session=state['session'],revision=state['revision'],research_id=task['id'])
            saved=editor('save',**args)
            self.assertEqual(saved.status_code,200,saved.text)
            self.assertEqual(saved.json()['record']['versions'][-1]['number'],2)
            self.assertEqual(editor('save',**args).status_code,409)
            row=call('restore',target=task['id'],expected=2,version=1)
            self.assertEqual(row['versions'][2]['digest'],v['digest'])
            self.assertEqual(len(set(p['path'] for p in row['versions'])),3)
            self.assertEqual(call('branch',name='branch',target=task['id'],expected=3,version=1)['versions'][0]['digest'],v['digest'])


class Remote(unittest.IsolatedAsyncioTestCase):
    async def test_remote_failure_does_not_create_draft(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test')
            store = app.state.store
            profile = store.put('server', dict(host='localhost', username='user'))
            project = store.put('project', dict(root='/unavailable', server_id=profile['id']))
            url = '/api/studio/' + project['id']
            async def unavailable(profile, request):
                raise TimeoutError
            async def outdated(profile, request):
                raise ValueError('Unknown bridge action')
            async with AsyncClient(transport=ASGITransport(app=app), base_url='http://localhost',
                                   headers={'Authorization':'Bearer test'}) as c:
                for handler, status, text in [(unavailable, 502, '超时'), (outdated, 409, '安装或修复')]:
                    app.state.executor.call_remote = handler
                    response = await c.post(url, json={'action':'create', 'name':'remote only'})
                    self.assertEqual(response.status_code, status)
                    self.assertIn(text, response.json()['detail'])
                self.assertFalse((Path(tmp)/'drafts').exists())

    async def test_two_gateways_same_workspace(self):
        class Server(asyncssh.SSHServer):
            def begin_auth(self,username):
                return False

        requests=[]
        async def process(proc):
            raw=await proc.stdin.read()
            requests.append(raw)
            result=await asyncio.to_thread(bridge.dispatch,json.loads(raw))
            proc.stdout.write(json.dumps({'ok':True,'result':result}))
            proc.exit(0)

        key=asyncssh.generate_private_key('ssh-ed25519')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'remote'
            root.mkdir()
            data=Path('POSCAR_Cu-P_only_mp-927_CuP2').read_bytes()
            (root/'CONTCAR').write_bytes(data)
            async with await asyncssh.create_server(Server,'127.0.0.1',0,server_host_keys=[key],process_factory=process) as server:
                for machine in ('mac','other'):
                    state=Path(tmp)/machine
                    app=create_app(state,'test')
                    store=app.state.store
                    profile=store.put('server',{'host':'127.0.0.1','port':server.get_port(),'username':'u',
                        'host_key':key.export_public_key().decode(),'python':'python3'})
                    project=store.put('project',dict(root=str(root),server_id=profile['id']))
                    url='/api/studio/'+project['id']
                    async with AsyncClient(transport=ASGITransport(app=app),base_url='http://localhost',
                                           headers={'Authorization':'Bearer test'}) as c:
                        if machine=='mac':
                            folder=(await c.post(url,json=dict(action='create',name='Cu'))).json()['changed']
                            response=await c.post(url,json=dict(action='create',target=folder,expected=1,name='bulk',source='CONTCAR'))
                            self.assertEqual(response.status_code,200,response.text)
                            local = '/api/studio/offline'
                            parent = (await c.post(local,json=dict(action='create',name='drafts'))).json()['changed']
                            draft = (await c.post(local,json=dict(action='create',name='test',target=parent,expected=1,sample='cu'))).json()['records'][-1]
                            payload = dict(offline_task=draft['id'], version=1, target=folder, expected=1, name='copied')
                            imported = await c.post(url+'/from-draft',json=payload)
                            self.assertEqual(imported.status_code,200,imported.text)
                            snap = imported.json()['records'][-1]['versions'][0]
                            self.assertEqual(snap['digest'],draft['versions'][0]['digest'])
                            self.assertEqual(snap['origin'],dict(offline=True,id=draft['id'],version=1))
                            self.assertNotIn(str(state),imported.text)
                            (state/'drafts'/draft['versions'][0]['path']).write_bytes(b'changed')
                            self.assertEqual((await c.post(url+'/from-draft',json=payload)).status_code,400)
                        rows=(await c.post(url,json=dict(action='list'))).json()['records']
                        self.assertEqual(len(rows),3)
                        self.assertEqual(rows[1]['versions'][0]['digest'], hashlib.sha256(data).hexdigest())
                        self.assertFalse((state/'SurfaceKit').exists())
            self.assertEqual([json.loads(r)['action'] for r in requests if 'data_base64' in r], ['research_import'])
            self.assertEqual((root/rows[1]['versions'][0]['path']).read_bytes(),data)
