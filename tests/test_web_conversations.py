import asyncio
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import AsyncMock, patch

import httpx
from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app


def reply(text='**已回答**'):
    return {'content':text,'actions':[],'events':[{'tool':'list_operations','status':'ok'}],
            'runtime':{'provider':'DeepSeek','response_model':'deepseek-flash','requests':1},
            'reasoning_content':'do not persist'}


class ConversationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.app=create_app(self.tmp.name,'token')
        self.project=self.app.state.store.put('project',{'name':'Project','root':self.tmp.name})
        self.client=TestClient(self.app,base_url='http://localhost',headers={'Authorization':'Bearer token'})

    def tearDown(self):
        self.client.close();self.tmp.cleanup()

    def create(self, group='04', project_id=None):
        response=self.client.post('/api/agent/conversations',json={
            'project_id':project_id or self.project['id'],'group':group})
        self.assertEqual(response.status_code,200,response.text)
        return response.json()

    def send(self, identifier, text='检查结构', group='04'):
        return self.client.post('/api/agent/chat',json={'project_id':self.project['id'],'group':group,
            'conversation_id':identifier,'messages':[{'role':'user','content':text,'reasoning_content':'ignored'}]})

    def test_complete_history_survives_app_recreation_and_does_not_truncate_at_twenty(self):
        identifier=self.create()['id']
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock,return_value=reply()) as chat:
            for index in range(15):self.assertEqual(self.send(identifier,f'问题 {index}').status_code,200)
            self.assertEqual(len(chat.call_args.args[2]),29)
        other=create_app(self.tmp.name,'token')
        with TestClient(other,base_url='http://localhost',headers={'Authorization':'Bearer token'}) as client:
            data=client.get('/api/agent/conversations/'+identifier).json()
        self.assertEqual(len(data['messages']),30)
        self.assertEqual(data['messages'][0]['content'],'问题 0')
        self.assertEqual(data['title'],'问题 0')
        self.assertEqual(data['messages'][-1]['runtime']['response_model'],'deepseek-flash')
        self.assertEqual(data['messages'][-1]['events'][0]['tool'],'list_operations')
        self.assertNotIn('do not persist',json.dumps(data))
        self.assertNotIn('ignored',json.dumps(data))

    def test_legacy_snapshot_is_readable_and_can_be_continued(self):
        old=self.app.state.store.put('conversation',{'project_id':self.project['id'],'group':'04',
            'messages':[{'role':'user','content':'历史问题'}],'response':reply('历史回答')})
        data=self.client.get('/api/agent/conversations/'+old['id']).json()
        self.assertTrue(data['legacy'])
        self.assertEqual([m['content'] for m in data['messages']],['历史问题','历史回答'])
        self.assertGreater(data['created_at'],0)
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock,return_value=reply('新回答')):
            self.assertEqual(self.send(old['id'],'继续问题').status_code,200)
        updated=self.client.get('/api/agent/conversations/'+old['id']).json()
        self.assertEqual(len(updated['messages']),4)
        self.assertEqual(updated['messages'][-1]['content'],'新回答')

    def test_failure_is_saved_and_can_be_retried(self):
        identifier=self.create()['id']
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock,side_effect=ValueError('请求超时')):
            self.assertEqual(self.send(identifier).status_code,400)
        data=self.client.get('/api/agent/conversations/'+identifier).json()
        self.assertEqual(data['status'],'error')
        self.assertEqual([m['role'] for m in data['messages']],['user','error'])
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock,return_value=reply()) as chat:
            self.assertEqual(self.send(identifier,'再检查一次').status_code,200)
            self.assertNotIn('error',[m['role'] for m in chat.call_args.args[2]])

    def test_project_and_group_cannot_be_mixed(self):
        identifier=self.create()['id']
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock) as chat:
            self.assertEqual(self.send(identifier,group='05').status_code,400)
            other=self.app.state.store.put('project',{'name':'Other','root':self.tmp.name})
            response=self.client.post('/api/agent/chat',json={'project_id':other['id'],'group':'04',
                'conversation_id':identifier,'messages':[{'role':'user','content':'question'}]})
            self.assertEqual(response.status_code,400)
            chat.assert_not_called()
        self.assertEqual(self.client.get('/api/agent/conversations/'+identifier).json()['messages'],[])

    def test_search_scope_pagination_rename_and_batch_delete(self):
        ids=[self.create()['id'] for _ in range(13)]
        other=self.create(group='05')['id']
        renamed=self.client.post('/api/agent/conversations/'+ids[0]+'/rename',json={'title':'Au 表面吸附'}).json()
        self.assertEqual(renamed['title'],'Au 表面吸附')
        result=self.client.get('/api/agent/conversations',params={'project_id':self.project['id'],'group':'04','limit':10}).json()
        self.assertEqual(result['total'],13)
        self.assertEqual(len(result['items']),10)
        self.assertEqual(result['items'][0]['id'],ids[0])
        last=self.client.get('/api/agent/conversations',params={'group':'04','offset':10,'limit':10}).json()
        self.assertEqual(len(last['items']),3)
        found=self.client.get('/api/agent/conversations',params={'q':'Au 表面'}).json()
        self.assertEqual([item['id'] for item in found['items']],[ids[0]])
        response=self.client.post('/api/agent/conversations/delete',json={'ids':[ids[0],ids[1],ids[0]]})
        self.assertEqual(len(response.json()['deleted_ids']),2)
        self.assertEqual(self.client.get('/api/agent/conversations/'+ids[0]).status_code,400)
        self.assertEqual(self.client.get('/api/agent/conversations/'+other).status_code,200)
        self.assertEqual(self.app.state.store.get('project',self.project['id'])['name'],'Project')

    def test_executed_action_task_links_survive_reopening(self):
        identifier=self.create()['id']
        response=reply();response['actions']=[{'operation':'project_info','parameters':{},'explanation':'检查'}]
        with patch('surface_workflow.web.app.agent.chat',new_callable=AsyncMock,return_value=response):
            self.send(identifier)
        self.app.state.store.put('task_reference',{'project_id':self.project['id'],
            'remote_task_id':'task1','operation':'project_info'},id=self.project['id']+':task1')
        updated=self.client.post('/api/agent/conversations/'+identifier+'/action-task',json={
            'message_index':1,'action_index':0,'task_id':'task1'})
        self.assertEqual(updated.status_code,200,updated.text)
        data=self.client.get('/api/agent/conversations/'+identifier).json()
        self.assertEqual(data['messages'][1]['actions'][0]['task_id'],'task1')

    def test_unfinished_reply_is_marked_interrupted_on_restart(self):
        record=self.create()
        self.app.state.store.put('conversation',{**record,'status':'generating'})
        other=create_app(self.tmp.name,'token')
        self.assertEqual(other.state.store.get('conversation',record['id'])['status'],'interrupted')


class ConversationConcurrencyTests(unittest.IsolatedAsyncioTestCase):
    async def test_pending_message_survives_refresh_and_busy_conversation_cannot_be_deleted_or_resent(self):
        with tempfile.TemporaryDirectory() as tmp:
            app=create_app(tmp,'token');project=app.state.store.put('project',{'name':'Test','root':tmp})
            entered, release=asyncio.Event(), asyncio.Event()
            async def provider(*args,**kwargs):
                entered.set();await release.wait();return reply()
            async with httpx.AsyncClient(transport=httpx.ASGITransport(app=app),base_url='http://localhost',
                    headers={'Authorization':'Bearer token'}) as client:
                record=(await client.post('/api/agent/conversations',json={'project_id':project['id'],'group':'04'})).json()
                payload={'project_id':project['id'],'group':'04','conversation_id':record['id'],
                         'messages':[{'role':'user','content':'pending question'}]}
                with patch('surface_workflow.web.app.agent.chat',provider):
                    pending=asyncio.create_task(client.post('/api/agent/chat',json=payload))
                    await entered.wait()
                    restored=(await client.get('/api/agent/conversations/'+record['id'])).json()
                    self.assertEqual(restored['status'],'generating')
                    self.assertEqual(restored['messages'][-1]['content'],'pending question')
                    self.assertEqual((await client.post('/api/agent/conversations/delete',json={'ids':[record['id']]})).status_code,400)
                    self.assertEqual((await client.post('/api/agent/chat',json=payload)).status_code,400)
                    release.set();self.assertEqual((await pending).status_code,200)
                    final=(await client.get('/api/agent/conversations/'+record['id'])).json()
                    self.assertEqual(len(final['messages']),2)
                    self.assertEqual(final['status'],'ready')
