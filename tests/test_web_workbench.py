from __future__ import annotations
import asyncio
import base64
import contextlib
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app
from surface_workflow.web.catalog import ROWS,spec,validate,resolve_paths
from surface_workflow.web import files,tasks,bridge


ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'0921-test/POSCAR'
if not SOURCE.exists():SOURCE=ROOT/'docs/examples/surface06_v0.1.54/source_POSCAR'


def wait(root,id,timeout=50):
    start=time.monotonic()
    while time.monotonic()-start<timeout:
        value=tasks.status(root,id)
        if value['status'] not in ('queued','running'):
            child=tasks._CHILDREN.get(id)
            if child:child.wait(timeout=10)
            return value
        time.sleep(.2)
    raise AssertionError('Timed out: '+str(value))


class WebWorkbenchTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.base=Path(self.temp.name)
        self.root=self.base/'research';self.root.mkdir()
        shutil.copy2(SOURCE,self.root/'POSCAR')
        (self.root/'workflow.toml').write_text('[vasp]\nencut_mode="fixed"\nencut=400\n',encoding='utf-8')
        self.app=create_app(self.base/'state','local-test-token')
        self.client=TestClient(self.app,base_url='http://localhost',headers={'Authorization':'Bearer local-test-token'})
        self.project=self.client.post('/api/projects',json={'name':'Au111','root':str(self.root)}).json()
    def tearDown(self):
        self.client.close();self.temp.cleanup()

    def test_auth_host_origin_and_cookie(self):
        self.assertEqual(self.client.get('/api/catalog',headers={'Authorization':''}).status_code,401)
        self.assertEqual(self.client.get('/api/catalog',headers={'Host':'evil.example'}).status_code,403)
        self.assertEqual(self.client.post('/api/projects',json={},headers={'Origin':'https://evil.example'}).status_code,403)
        r=self.client.post('/api/session',json={'token':'local-test-token'})
        self.assertEqual(r.status_code,200);self.assertIn('HttpOnly',r.headers['set-cookie'])

    def test_catalog_all_nine_modules_and_typed_parameters(self):
        value=self.client.get('/api/catalog').json()
        operations = {item['id'] for item in value['operations']}
        self.assertNotIn('surface_summary', operations)
        self.assertIn('surface_convergence', operations)
        self.assertEqual(set(value['groups']),set(f'{i:02}' for i in range(1,10)))
        self.assertEqual(set(spec('triangle_channels')['schema']['required']),{'poscar','center_atom','edge_atom_count'})
        for row in ROWS:self.assertNotIn('project',spec(row[0])['schema']['properties'])
        with self.assertRaises(ValueError):validate('triangle_channels',{'poscar':'POSCAR','center_atom':111,'edge_atom_count':8,'_generator':'x'})
        with self.assertRaises(ValueError):validate('project_info',{'shell':'rm'})

    def test_paused_surface_operations_are_visible_and_cannot_start(self):
        from surface_workflow.web.agent import tools

        paused = {'surface_slip', 'surface_boundary', 'triangle_channels', 'surface_release',
                  'ads_boundary', 'ads_boundary_batch', 'ads_compressed', 'ads_compressed_batch'}
        catalog = self.client.get('/api/catalog').json()['operations']
        self.assertEqual({op['id'] for op in catalog if op.get('unavailable_reason')}, paused)
        for op in paused:
            for preview in (None, 'a' * 32):
                response = self.client.post('/api/tasks', json={'project_id':self.project['id'], 'operation':op,
                    'parameters':{}, 'preview_task':preview, 'idempotency_key':f'{op}-{preview}'})
                self.assertEqual(response.status_code, 409, response.text)
                self.assertEqual(response.json()['detail'], '功能未完善，暂不提供使用。')
        self.assertEqual(tasks.list_tasks(self.root), [])
        prepare = next(tool['function'] for tool in tools('04') if tool['function']['name']=='prepare_action')
        available = prepare['parameters']['properties']['operation']['enum']
        self.assertTrue(paused.isdisjoint(available))
        self.assertIn('surface_generate', available)
        prepare_ads = next(tool['function'] for tool in tools('05') if tool['function']['name']=='prepare_action')
        self.assertEqual(set(prepare_ads['parameters']['properties']['operation']['enum']), {'ads_models', 'ads_summary'})
        self.assertEqual({op['id'] for op in catalog if not op['show_in_menu']},
                         {'ads_single', 'ads_collective', 'ads_dimer', 'ads_embedding'})

    @unittest.skipUnless(sys.platform == 'win32', 'Windows desktop file picker')
    def test_native_key_picker_returns_only_local_path_and_requires_desktop_session(self):
        endpoint = '/api/servers/pick-private-key'
        self.assertEqual(self.client.post(endpoint, json={}).status_code, 403)
        self.assertFalse(self.client.get('/api/health').json()['native_key_picker'])
        desktop = create_app(self.base / 'desktop', 'desktop-test-token', desktop_local=True)
        key_path = self.base / 'local private key'
        key_path.write_text('private file contents', encoding='utf-8')
        with TestClient(desktop, base_url='http://localhost', client=('127.0.0.1', 5000)) as desktop_client:
            self.assertTrue(desktop_client.get('/api/health').json()['native_key_picker'])
            with patch('surface_workflow.web.app.pick_private_key_path', side_effect=[str(key_path), None]) as picker:
                self.assertEqual(desktop_client.post(endpoint, json={}).status_code, 401)
                headers = {'Authorization': 'Bearer desktop-test-token'}
                selected = desktop_client.post(endpoint, json={}, headers=headers)
                self.assertEqual(selected.json(), {'path': str(key_path)})
                self.assertEqual(desktop_client.post(endpoint, json={}, headers=headers).json(), {'path': None})
                self.assertEqual(picker.call_count, 2)
                self.assertNotIn('private file contents', selected.text)
        with TestClient(desktop, base_url='http://localhost', client=('192.0.2.4', 5000)) as remote_client:
            self.assertEqual(remote_client.post(endpoint, json={}, headers=headers).status_code, 403)

    def test_files_structure_upload_save_conflicts_and_roots(self):
        id=self.project['id']
        s=self.client.get(f'/api/projects/{id}/structure',params={'path':'POSCAR'}).json()
        self.assertEqual(s['atom_count'],333)
        self.assertEqual(s['atoms'][0]['index'],1)
        outside=self.client.get(f'/api/projects/{id}/file',params={'path':'../secret'})
        self.assertEqual(outside.status_code,400)
        self.assertEqual(self.client.get(f'/api/projects/{id}/file',params={'path':'.surfacekit-web/tasks/x'}).status_code,400)
        data={'path':'inputs/test.txt','data_base64':base64.b64encode(b'abc').decode()}
        r=self.client.post(f'/api/projects/{id}/file',json=data);self.assertEqual(r.status_code,200)
        self.assertEqual(self.client.post(f'/api/projects/{id}/file',json=data).status_code,400)
        data.update(overwrite=True,expected_sha256=hashlib.sha256(b'abc').hexdigest())
        self.assertEqual(self.client.post(f'/api/projects/{id}/file',json=data).status_code,200)
        data['expected_sha256']='wrong'
        self.assertEqual(self.client.post(f'/api/projects/{id}/file',json=data).status_code,400)
        self.assertEqual(files.read(self.root,'inputs/test.txt',offset=-1)['text'],'c')

    def test_durable_task_idempotency_and_real_analysis(self):
        params={'source':'POSCAR','mode':'single'}
        first=tasks.launch(self.root,'bulk_analyze',params,key='same-request')
        again=tasks.launch(self.root,'bulk_analyze',params,key='same-request')
        self.assertEqual(first['id'],again['id'])
        result=wait(self.root,first['id']);self.assertEqual(result['status'],'succeeded',result)
        restarted=create_app(self.base/'state','local-test-token')
        c=TestClient(restarted,base_url='http://localhost',headers={'Authorization':'Bearer local-test-token'})
        self.assertEqual(c.get(f"/api/projects/{self.project['id']}/tasks/{first['id']}").json()['status'],'succeeded')
        c.close()
        with self.assertRaises(ValueError):tasks.launch(self.root,'bulk_analyze',{'source':'.'},key='same-request')

    def test_actual_triangle_preview_and_reused_write(self):
        params={'poscar':'POSCAR','center_atom':111,'edge_atom_count':8,'compression_fractions':[.02],
                'translation_branch':1,'preview_only':True,'prepare_potcar':False}
        preview=tasks.launch(self.root,'triangle_channels',params)
        result=wait(self.root,preview['id'])
        self.assertEqual(result['status'],'succeeded',result)
        self.assertEqual(result['result']['accepted_count'],1)
        self.assertTrue(result['preview_reusable'])
        self.assertFalse(list((self.root/'generated').rglob('POSCAR')))
        params['preview_only']=False
        written=wait(self.root,tasks.launch(self.root,'triangle_channels',params,preview_task=preview['id'])['id'])
        self.assertEqual(written['status'],'succeeded',written)
        self.assertTrue(written['preview_reused'])
        self.assertEqual(written['result']['constrained_vasp_count'],1)
        out=Path(written['result']['output_dir'])
        self.assertTrue(list(out.rglob('POSCAR')))
        self.assertFalse(list(out.rglob('vasp.lsf')))
        # A cached preview cannot silently accept a modified input.
        with (self.root/'POSCAR').open('a') as f:f.write('\n')
        changed=wait(self.root,tasks.launch(self.root,'triangle_channels',params,preview_task=preview['id'])['id'])
        self.assertEqual(changed['status'],'failed')
        self.assertIn('changed since preview',changed['error'])

    def test_invalid_input_failure_is_not_success(self):
        item=tasks.launch(self.root,'triangle_channels',{'poscar':'POSCAR','center_atom':1,'edge_atom_count':400,'preview_only':True})
        value=wait(self.root,item['id'])
        self.assertEqual(value['status'],'failed')
        self.assertIn('error',value)

    def test_paths_and_submit_approval(self):
        with self.assertRaises(ValueError):tasks.launch(self.root,'job_submit',{'workdir':'.'})
        with self.assertRaises(ValueError):tasks.launch(self.root,'jobs_kill',{'job_ids':['1']})
        with self.assertRaises(ValueError):tasks.launch(self.root,'bulk_analyze',{'source':'../../secret'})
        with self.assertRaises(ValueError):tasks.status(self.root,'../x')

    def test_bridge_protocol_without_shell(self):
        self.assertEqual(bridge.dispatch({'root':str(self.root),'action':'capabilities'})['protocol'],1)
        with self.assertRaises(ValueError):bridge.dispatch({'root':str(self.root),'action':'shell','arguments':{'command':'echo bad'}})

    def test_cancel_worker_cooperatively(self):
        item=tasks.launch(self.root,'bulk_analyze',{'source':'POSCAR'})
        tasks.cancel(self.root,item['id'])
        self.assertEqual(wait(self.root,item['id'])['status'],'cancelled')

    def test_settings_do_not_expose_credentials(self):
        r=self.client.post('/api/agent/settings',json={'base_url':'https://api.deepseek.com','model':'test-model','api_key':'test-secret'})
        self.assertEqual(r.status_code,200)
        self.assertNotIn('test-secret',r.text)
        self.assertNotIn('test-secret',(self.base/'state/platform.sqlite').read_bytes().decode('latin-1'))
        self.assertTrue(r.json()['has_key'])


class AgentProtocolTests(unittest.IsolatedAsyncioTestCase):
    async def test_tool_round_trip_preserves_provider_fields_and_action_is_not_executed(self):
        from surface_workflow.web.agent import chat
        calls=[]
        class FakeExecutor:
            async def call(self,*args,**kwargs):raise AssertionError('No execution during action preparation')
        class Response:
            status_code=200
            def __init__(self,message):self.message=message
            def json(self):return {'choices':[{'message':self.message}]}
        class Client:
            def __init__(self,**kwargs):pass
            async def __aenter__(self):return self
            async def __aexit__(self,*args):pass
            async def post(self,url,**kwargs):
                import copy
                calls.append(copy.deepcopy(kwargs['json']))
                if len(calls)==1:return Response({'role':'assistant','content':None,'reasoning_content':'provider field',
                    'tool_calls':[{'id':'a','type':'function','function':{'name':'prepare_action','arguments':json.dumps({'operation':'surface_generate','parameters':{'poscar':'POSCAR'},'explanation':'generate'})}},
                                  {'id':'b','type':'function','function':{'name':'prepare_action','arguments':json.dumps({'operation':'triangle_channels','parameters':{'poscar':'POSCAR','center_atom':111,'edge_atom_count':8},'explanation':'search'})}}]})
                return Response({'role':'assistant','content':'参数已准备'})
        with patch('httpx.AsyncClient',Client):
            value=await chat({'model':'test'},'secret',[{'role':'user','content':'search'}],{'name':'test'},'04',FakeExecutor())
        self.assertEqual(len(value['actions']),1)
        self.assertEqual(value['actions'][0]['operation'],'surface_generate')
        self.assertEqual(value['events'][-1]['status'],'error')
        self.assertEqual(calls[1]['messages'][2]['reasoning_content'],'provider field')
        self.assertNotIn('provider field',json.dumps(value))


class SSHProtocolTests(unittest.IsolatedAsyncioTestCase):
    async def test_scan_network_errors_identify_stage_and_actual_target(self):
        from httpx import ASGITransport, AsyncClient
        # An unused loopback port can time out or reject connections depending
        # on the OS. Exercise each outcome at the SSH transport boundary.
        target = {'host': '127.0.0.1', 'port': 2202}
        cases = [
            (ConnectionRefusedError(), '连接被拒绝', '尚未开始用户名和密码验证'),
            (TimeoutError(), '网络连接超时', '尚未完成 SSH 登录'),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(Path(tmp), 'test-token')
            async with AsyncClient(transport=ASGITransport(app=app), base_url='http://localhost',
                                   headers={'Authorization':'Bearer test-token'}) as client:
                for error, reason, stage in cases:
                    with self.subTest(reason=reason), patch('asyncssh.get_server_host_key', side_effect=error) as scan:
                        response = await client.post('/api/servers/scan-key', json=target)
                        scan.assert_awaited_once_with(target['host'], target['port'], tunnel=None)
                        self.assertEqual(response.status_code, 400, response.text)
                        detail = response.json()['detail']
                        self.assertIn(target['host'], detail)
                        self.assertIn(str(target['port']), detail)
                        self.assertIn(reason, detail)
                        self.assertIn(stage, detail)

    async def test_remember_existing_ssh_password_and_turn_it_off(self):
        import asyncssh
        from httpx import ASGITransport, AsyncClient
        saved = {}
        def delete(service, key):
            saved.pop((service, key), None)
        with tempfile.TemporaryDirectory() as tmp, \
                patch('keyring.set_password', side_effect=lambda service, key, value: saved.__setitem__((service, key), value)), \
                patch('keyring.get_password', side_effect=lambda service, key: saved.get((service, key))), \
                patch('keyring.delete_password', side_effect=delete):
            state = Path(tmp) / 'state'
            app = create_app(state, 'local-token')
            def client_for(application):
                return AsyncClient(transport=ASGITransport(app=application), base_url='http://localhost',
                                   headers={'Authorization':'Bearer local-token'})
            async with client_for(app) as client:
                response = await client.post('/api/servers', json={
                    'name':'Remember test', 'host':'127.0.0.1', 'username':'tester',
                    'host_key':asyncssh.generate_private_key('ssh-ed25519').export_public_key().decode(),
                    'auth_mode':'password', 'password':'temporary-test-password', 'persist':False,
                })
                self.assertEqual(response.status_code, 200, response.text)
                profile = response.json()
                self.assertFalse(profile['remember_credentials'])
                self.assertFalse(saved)
                endpoint = f"/api/servers/{profile['id']}/credential"
                remembered = await client.post(endpoint, json={'persist':True})
                self.assertEqual(remembered.status_code, 200, remembered.text)
                self.assertTrue(remembered.json()['server']['remember_credentials'])
                self.assertIn('temporary-test-password', saved.values())
            restarted = create_app(state, 'local-token')
            async with client_for(restarted) as client:
                profile = (await client.get('/api/servers')).json()[0]
                self.assertTrue(profile['remember_credentials'])
                disabled = await client.post(endpoint, json={'persist':False})
                self.assertEqual(disabled.status_code, 200, disabled.text)
                self.assertFalse(disabled.json()['server']['remember_credentials'])
                self.assertFalse(saved)
                self.assertEqual(restarted.state.executor.secrets.get('ssh:'+profile['id']), 'temporary-test-password')
            self.assertIsNone(create_app(state, 'local-token').state.executor.secrets.get('ssh:'+profile['id']))

    async def test_dashboard_scans_through_jump_and_reuses_saved_credentials(self):
        import asyncssh
        from httpx import ASGITransport, AsyncClient

        target_host_key = asyncssh.generate_private_key('ssh-ed25519')
        jump_host_key = asyncssh.generate_private_key('ssh-ed25519')
        client_key = asyncssh.generate_private_key('ssh-ed25519')
        user_password = 'test-ssh-password'
        key_passphrase = 'test-private-key-passphrase'
        saved = {}

        class Target(asyncssh.SSHServer):
            def password_auth_supported(self):
                return True

            def validate_password(self, username, password):
                return username == 'tester' and password == user_password

            def public_key_auth_supported(self):
                return True

            def validate_public_key(self, username, key):
                return username == 'tester' and key == client_key.convert_to_public()

        class Jump(Target):
            def connection_requested(self, dest_host, dest_port, orig_host, orig_port):
                if (dest_host, dest_port) != ('compute.internal', target_port):
                    return False
                self.forwarded = True
                return self.connection.forward_connection('127.0.0.1', target_port)

            def connection_made(self, connection):
                self.connection = connection

        with tempfile.TemporaryDirectory() as tmp, \
                patch('keyring.set_password', side_effect=lambda service, key, value: saved.__setitem__((service, key), value)), \
                patch('keyring.get_password', side_effect=lambda service, key: saved.get((service, key))):
            state = Path(tmp) / 'state'
            private_key = Path(tmp) / 'id_ed25519'
            client_key.write_private_key(private_key, passphrase=key_passphrase)
            async with await asyncssh.create_server(Target, '127.0.0.1', 0, server_host_keys=[target_host_key]) as target:
                target_port = target.get_port()
                async with await asyncssh.create_server(Jump, '127.0.0.1', 0, server_host_keys=[jump_host_key]) as jump:
                    def browser():
                        return AsyncClient(transport=ASGITransport(app=create_app(state, 'test-token')),
                                           base_url='http://localhost', headers={'Authorization': 'Bearer test-token'})

                    async with browser() as client:
                        jump_address = {'host': '127.0.0.1', 'port': jump.get_port()}
                        scanned_jump = await client.post('/api/servers/scan-key', json=jump_address)
                        self.assertEqual(scanned_jump.status_code, 200, scanned_jump.text)
                        self.assertEqual(scanned_jump.json()['fingerprint'], jump_host_key.get_fingerprint())
                        resp = await client.post('/api/servers', json={
                            **jump_address, 'host_key': scanned_jump.json()['host_key'], 'name': 'Jump',
                            'username': 'tester', 'auth_mode': 'password', 'password': user_password, 'persist': True,
                        })
                        self.assertEqual(resp.status_code, 200, resp.text)
                        jump_id = resp.json()['id']

                    async with browser() as client:  # fresh backend memory
                        jump_test = await client.post(f'/api/servers/{jump_id}/test', json={'ssh_only': True})
                        self.assertEqual(jump_test.json(), {'authenticated': True})
                        addr = {'host': 'compute.internal', 'port': target_port, 'jump_id': jump_id}
                        scanned = await client.post('/api/servers/scan-key', json=addr)
                        self.assertEqual(scanned.status_code, 200, scanned.text)
                        self.assertEqual(scanned.json()['fingerprint'], target_host_key.get_fingerprint())
                        self.assertEqual(scanned.json()['algorithm'], 'ssh-ed25519')
                        resp = await client.post('/api/servers', json={
                            **addr, 'host_key': scanned.json()['host_key'], 'name': 'Compute',
                            'username': 'tester', 'auth_mode': 'key', 'key_path': str(private_key),
                            'passphrase': key_passphrase, 'persist': True,
                        })
                        self.assertEqual(resp.status_code, 200, resp.text)
                        target_id = resp.json()['id']
                        refused = await client.post('/api/servers/scan-key', json={'host': 'ssh://example', 'port': 22})
                        self.assertEqual(refused.status_code, 422)

                    async with browser() as client:
                        test_path = f'/api/servers/{target_id}/test'
                        successful = await client.post(test_path, json={'ssh_only': True})
                        self.assertEqual(successful.json(), {'authenticated': True})
                        profiles = await client.get('/api/servers')
                        for secret in (user_password, key_passphrase):
                            self.assertNotIn(secret, profiles.text)
                            self.assertNotIn(secret.encode(), (state / 'platform.sqlite').read_bytes())
                        update = await client.post(f'/api/servers/{target_id}/credential', json={
                            'auth_mode': 'password', 'password': 'incorrect',
                        })
                        self.assertEqual(update.status_code, 200, update.text)
                        rejected = await client.post(test_path, json={'ssh_only': True})
                        self.assertEqual(rejected.status_code, 400, rejected.text)
                        self.assertIn('身份验证失败', rejected.json()['detail'])

    async def test_real_ssh_pinned_key_json_bridge(self):
        import asyncssh
        from surface_workflow.web.storage import Store,Secrets
        from surface_workflow.web.remote import Executor
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'a.txt').write_text('remote-data')
            key=asyncssh.generate_private_key('ssh-ed25519')
            class Server(asyncssh.SSHServer):
                def begin_auth(self,username):return False
            async def process(proc):
                try:
                    raw=await proc.stdin.read()
                    self.assertIn('surface_workflow.web.bridge',proc.command)
                    result=bridge.dispatch(json.loads(raw))
                    proc.stdout.write(json.dumps({'ok':True,'result':result}));proc.exit(0)
                except Exception as exc:proc.stderr.write(str(exc));proc.exit(1)
            async with await asyncssh.create_server(Server,'127.0.0.1',0,server_host_keys=[key],process_factory=process) as server:
                store=Store(root/'state');vault=Secrets(root/'state')
                profile=store.put('server',{'host':'127.0.0.1','port':server.get_port(),'username':'tester',
                    'host_key':key.export_public_key().decode(),'python':'python3'})
                ex=Executor(store,vault)
                value=await ex.call({'server_id':profile['id'],'root':str(root)},'read',path='a.txt')
                self.assertEqual(value['text'],'remote-data')
                other=asyncssh.generate_private_key('ssh-ed25519')
                store.put('server',{**profile,'host_key':other.export_public_key().decode()})
                with self.assertRaises(asyncssh.HostKeyNotVerifiable):await ex.call({'server_id':profile['id'],'root':str(root)},'list')


if __name__=='__main__':unittest.main()
