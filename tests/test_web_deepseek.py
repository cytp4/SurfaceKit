import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import httpx
from fastapi.testclient import TestClient
from surface_workflow.web import agent
from surface_workflow.web.app import create_app


class MemoryVault:
    def __init__(self, root):
        self.values = {}
        self.calls = []

    def get(self, key):
        return self.values.get(key)

    def set(self, key, value, persist=False, **kwargs):
        self.values[key] = value
        self.calls.append((key, value, persist, kwargs))


class DeepSeekSettingsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        with patch('surface_workflow.web.app.Secrets', MemoryVault):
            self.app = create_app(self.temp.name, 'local-token')
        self.client = TestClient(self.app, base_url='http://localhost',
                                 headers={'Authorization':'Bearer local-token'})

    def tearDown(self):
        self.client.close()
        self.temp.cleanup()

    def test_address_and_model_validation(self):
        for url in ('https://api-docs.deepseek.com/zh-cn/', 'https://api.deepseek.com/anthropic',
                    'https://', 'https://api.deepseek.com?key=x'):
            response = self.client.post('/api/agent/settings', json={'base_url':url, 'api_key':'private'})
            self.assertEqual(response.status_code, 422)
        self.assertEqual(self.app.state.store.list('agent_settings'), [])
        saved = self.client.post('/api/agent/settings', json={
            'base_url':' https://api.deepseek.com/v1/chat/completions/ ', 'model':' deepseek-flash ',
        }).json()
        self.assertEqual(saved['base_url'], 'https://api.deepseek.com/v1')
        self.assertEqual(saved['model'], 'deepseek-flash')
        self.assertEqual(self.client.post('/api/agent/settings', json={'model':' '}).status_code, 422)

    def test_model_test_uses_unsaved_settings_without_persistence(self):
        calls = []
        def provider(request):
            calls.append(request)
            return httpx.Response(200, json={'data':[{'id':'deepseek-flash'}, {'id':'deepseek-v4-pro'}]})
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
            response = self.client.post('/api/agent/test', json={'api_key':'temporary-secret'})
        self.assertEqual(response.status_code, 200, response.text)
        self.assertEqual(response.json()['model'], 'deepseek-flash')
        self.assertEqual(str(calls[0].url), 'https://api.deepseek.com/models')
        self.assertEqual(calls[0].method, 'GET')
        self.assertEqual(calls[0].headers['authorization'], 'Bearer temporary-secret')
        self.assertNotIn('temporary-secret', response.text)
        self.assertEqual(self.app.state.store.list('agent_settings'), [])
        self.assertFalse(self.client.get('/api/agent/settings').json()['has_key'])

    def test_thinking_depth_new_legacy_and_saved_settings(self):
        path = '/api/agent/settings'
        self.assertEqual(self.client.get(path).json()['thinking_depth'], 'high')
        self.app.state.store.put('agent_settings', {'model':'deepseek-flash'}, id='default')
        self.assertEqual(self.client.get(path).json()['thinking_depth'], 'off')
        for depth in ('low', 'high', 'max', 'off'):
            self.assertEqual(self.client.post(path, json={'thinking_depth':depth}).status_code, 200)
            self.assertEqual(self.client.get(path).json()['thinking_depth'], depth)
        self.assertEqual(self.client.post(path, json={'thinking_depth':'unknown'}).status_code, 422)
        self.assertEqual(self.client.get(path).json()['thinking_depth'], 'off')

    def test_save_retains_key_and_updates_storage_policy(self):
        first = self.client.post('/api/agent/settings', json={'api_key':'a-secret','persist':True})
        self.assertTrue(first.json()['persist'])
        second = self.client.post('/api/agent/settings', json={'api_key':'','persist':False})
        self.assertTrue(second.json()['has_key'])
        self.assertFalse(second.json()['persist'])
        self.assertNotIn('a-secret', second.text)
        self.assertNotIn(b'a-secret', (Path(self.temp.name)/'platform.sqlite').read_bytes())
        with patch('surface_workflow.web.app.agent.test_connection') as check:
            check.return_value = {'status':'ok'}
            self.client.post('/api/agent/test', json={})
            self.assertEqual(check.call_args.args[1], 'a-secret')


class DeepSeekProtocolTests(unittest.IsolatedAsyncioTestCase):
    async def test_identity_and_selected_context_are_grounded_in_platform_metadata(self):
        captured = []
        def provider(request):
            captured.append(json.loads(request.content))
            return httpx.Response(200, json={'model':'deepseek-flash', 'choices':[
                {'message':{'role':'assistant','content':'来自平台配置的 DeepSeek API。'}}]})
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
            response = await agent.chat({'model':'deepseek-flash'}, 'test-secret', [],
                {'name':'Au111','root':'/project'}, '04', None,
                context={'selected_file':'POSCAR','selected_task_id':'task-001','ignored':'not injected'})
        prompt = captured[0]['messages'][0]['content']
        self.assertIn('平台调用配置', prompt)
        self.assertIn('DeepSeek', prompt)
        self.assertIn('deepseek-flash', prompt)
        self.assertIn('POSCAR', prompt)
        self.assertNotIn('not injected', prompt)
        self.assertNotIn('test-secret', prompt + json.dumps(response))
        self.assertNotIn('"requests": 0', prompt)
        self.assertEqual(response['runtime']['provider'], 'DeepSeek')
        self.assertEqual(response['runtime']['response_model'], 'deepseek-flash')
        self.assertEqual(response['runtime']['requests'], 1)

    async def test_custom_endpoint_is_not_mislabeled_as_verified_deepseek(self):
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(
                lambda request: httpx.Response(200, json={'choices':[{'message':{'role':'assistant','content':'ok'}}]})), **kw)):
            response = await agent.chat({'base_url':'https://compatible.example/v1','model':'other-model'},
                'secret', [], {'name':'test'}, '04', None)
        self.assertEqual(response['runtime']['provider'], '兼容 API')
        self.assertEqual(response['runtime']['requested_model'], 'other-model')
        self.assertIsNone(response['runtime']['response_model'])

    async def test_task_discovery_and_result_reading_leave_an_auditable_trace(self):
        requests = []
        class Executor:
            async def call(self, project, action, **kwargs):
                if action == 'tasks':
                    return [{'id':'task-001','status':'failed','operation':'surface_generate',
                             'created':1,'private_field':'excluded'}]
                if action == 'task_status':
                    self.asserted = kwargs['id']
                    return {'id':'task-001','status':'failed','error':'missing POSCAR','result':None}
                raise AssertionError('No writes expected')
        executor = Executor()
        def provider(request):
            payload = json.loads(request.content)
            requests.append(payload)
            step = len(requests)
            if step < 3:
                name = 'list_project_tasks' if step == 1 else 'get_task'
                arguments = '{}' if step == 1 else json.dumps({'task_id':'task-001'})
                message = {'role':'assistant','content':None,'tool_calls':[
                    {'id':str(step),'type':'function','function':{'name':name,'arguments':arguments}}]}
            else:
                message = {'role':'assistant','content':'任务失败：缺少 POSCAR。'}
            return httpx.Response(200, json={'model':'deepseek-flash','choices':[{'message':message}]})
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
            response = await agent.chat({}, 'secret', [], {'name':'test'}, '04', executor)
        self.assertEqual(executor.asserted, 'task-001')
        self.assertEqual(response['runtime']['requests'], 3)
        self.assertEqual(response['events'], [
            {'tool':'list_project_tasks','status':'ok','detail':''},
            {'tool':'get_task','status':'ok','detail':'task-001'}])
        self.assertNotIn('private_field', requests[1]['messages'][-1]['content'])
        self.assertIn('missing POSCAR', requests[2]['messages'][-1]['content'])
        self.assertEqual(response['actions'], [])

    async def test_directory_size_is_not_presented_as_subdirectory_content(self):
        payloads = []
        class Executor:
            async def call(self, *args, **kwargs):
                return {'total':2,'entries':[
                    {'name':'inputs','path':'inputs','directory':True,'size':4096},
                    {'name':'POSCAR','path':'POSCAR','directory':False,'size':1200}]}
        def provider(request):
            payloads.append(json.loads(request.content))
            message = {'role':'assistant','content':'ok'} if len(payloads)>1 else {
                'role':'assistant','content':None,'tool_calls':[{'id':'dir','type':'function',
                    'function':{'name':'list_project_files','arguments':'{"path":"."}'}}]}
            return httpx.Response(200, json={'choices':[{'message':message}]})
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
            await agent.chat({}, 'secret', [], {'name':'test'}, '04', Executor())
        listing = json.loads(payloads[1]['messages'][-1]['content'])
        self.assertNotIn('size', listing['entries'][0])
        self.assertEqual(listing['entries'][1]['size'], 1200)

    async def test_auth_balance_rate_and_network_errors_are_clear_and_do_not_echo_secrets(self):
        for status, phrase in ((401,'认证失败'), (402,'余额不足'), (429,'频繁'), (503,'繁忙')):
            async with httpx.AsyncClient(transport=httpx.MockTransport(
                    lambda request: httpx.Response(status, json={'error':'sensitive-secret'}))) as client:
                with self.assertRaisesRegex(ValueError, phrase) as failure:
                    await agent.request_json(client, 'get', 'https://api.deepseek.com/models', 'sensitive-secret')
                self.assertNotIn('sensitive-secret', str(failure.exception))
        def timeout(request):
            raise httpx.ReadTimeout('secret proxy detail', request=request)
        async with httpx.AsyncClient(transport=httpx.MockTransport(timeout)) as client:
            with self.assertRaisesRegex(ValueError, '超时'):
                await agent.request_json(client, 'get', 'https://api.deepseek.com/models', 'secret')

    async def test_missing_key_and_unavailable_model(self):
        with self.assertRaisesRegex(ValueError, '密钥'):
            await agent.test_connection({}, None)
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(
                lambda request: httpx.Response(200, json={'data':[{'id':'deepseek-flash'}]})), **kw)):
            with self.assertRaisesRegex(ValueError, '可用模型：deepseek-flash'):
                await agent.test_connection({'model':'missing-model'}, 'secret')

    async def test_multiturn_tools_use_explicit_non_thinking_mode(self):
        calls = []
        def provider(request):
            calls.append(json.loads(request.content))
            if len(calls) == 1:
                message = {'role':'assistant','content':None,'tool_calls':[
                    {'id':'call1','type':'function','function':{'name':'list_operations','arguments':'{}'}}]}
            else:
                message = {'role':'assistant','content':'已列出操作'}
            return httpx.Response(200, json={'choices':[{'message':message}]})
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
            result = await agent.chat({}, 'secret', [
                {'role':'user','content':'previous'}, {'role':'assistant','content':'reply'},
                {'role':'user','content':'list tools'},
            ], {'name':'test'}, '04', None)
        self.assertEqual(result['content'], '已列出操作')
        for call in calls:
            self.assertEqual(call['thinking'], {'type':'disabled'})
            self.assertEqual(call['model'], 'deepseek-flash')
        self.assertEqual(calls[1]['messages'][-1]['tool_call_id'], 'call1')

    async def test_official_models_use_selected_depth_through_tool_followup(self):
        original = httpx.AsyncClient
        for model in ('deepseek-flash', 'deepseek-v4-pro'):
            for depth in ('off', 'low', 'high', 'max'):
                with self.subTest(model=model, depth=depth):
                    calls = []
                    def provider(request):
                        calls.append(json.loads(request.content))
                        message = {'role':'assistant', 'content':'done'}
                        if len(calls) == 1:
                            message.update(content=None, tool_calls=[{'id':'list', 'type':'function',
                                'function':{'name':'list_operations', 'arguments':'{}'}}])
                        if depth != 'off':
                            message['reasoning_content'] = 'provider-private'
                        return httpx.Response(200, json={'model':model, 'choices':[{'message':message}]})
                    with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(provider), **kw)):
                        result = await agent.chat({'model':model, 'thinking_depth':depth}, 'secret',
                            [{'role':'assistant','content':'previous answer'},{'role':'user','content':'continue'}],
                            {'name':'test'}, '04', None)
                    self.assertEqual(len(calls), 2)
                    for call in calls:
                        self.assertEqual(call['model'], model)
                        self.assertEqual(call['thinking']['type'], 'disabled' if depth == 'off' else 'enabled')
                        if depth == 'off':
                            self.assertNotIn('reasoning_effort', call)
                        else:
                            self.assertEqual(call['reasoning_effort'], depth)
                    self.assertIn('previous answer', json.dumps(calls[0]['messages']))
                    if depth != 'off':
                        self.assertFalse(any(m['role']=='assistant' for m in calls[0]['messages']))
                        self.assertEqual(calls[1]['messages'][-2]['reasoning_content'], 'provider-private')
                    self.assertEqual(result['runtime']['thinking_depth'], depth)
                    self.assertNotIn('provider-private', json.dumps(result))

    async def test_truncated_completion_is_reported(self):
        original = httpx.AsyncClient
        with patch('httpx.AsyncClient', side_effect=lambda **kw: original(transport=httpx.MockTransport(
                lambda request: httpx.Response(200, json={'choices':[{'finish_reason':'length','message':{}}]})), **kw)):
            with self.assertRaisesRegex(ValueError, '长度上限'):
                await agent.chat({}, 'secret', [], {'name':'test'}, '04', None)
