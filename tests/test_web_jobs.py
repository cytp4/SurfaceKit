import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch, AsyncMock

from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app
from surface_workflow.web.bridge import dispatch
from surface_workflow.web.catalog import spec
from surface_workflow.web import jobs
from surface_workflow.web.remote import BridgeUnavailableError, run_bridge


class RemoteRuntimeErrors(unittest.IsolatedAsyncioTestCase):
    async def test_missing_package_reports_runtime_stage_and_guides_recovery(self):
        connection = SimpleNamespace(run=AsyncMock(return_value=SimpleNamespace(
            stdout='', stderr="Error finding surface_workflow.web.bridge (ModuleNotFoundError: No module named 'surface_workflow')",
            exit_status=1,
        )))
        with self.assertRaises(BridgeUnavailableError) as failure:
            await run_bridge(connection, '/opt/deepmd/bin/python3', {'action': 'capabilities'})
        self.assertIn('SSH 已登录', str(failure.exception))
        self.assertIn('surface_workflow.web.bridge', str(failure.exception))
        self.assertIn('运行环境', str(failure.exception))
        self.assertIn('/opt/deepmd/bin/python3', str(failure.exception))


class WebJobsTests(unittest.TestCase):
    def test_existing_bridge_result_without_additional_queries(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test-token')
            project = app.state.store.put('project', dict(root='/work', server_id='test', name='Demo'))
            endpoint = f"/api/studio/{project['id']}/jobs"
            complete = dict(state='ended', scheduler='DONE', finished=True, accuracy=True,
                            nsw=50, ionic=3, energy=-1., issues=[])
            legacy = dict(complete, state='alert', issues=[dict(code='ZBRENT')])
            with TestClient(app, base_url='http://localhost',
                            headers={'Authorization':'Bearer test-token'}) as client, \
                    patch.object(app.state.executor, 'call', new_callable=AsyncMock) as execute:
                execute.return_value = dict(rows=[
                    complete, dict(complete, state='output', scheduler=None, nsw=0),
                    dict(complete, state='alert', issues=[dict(code='NSW')], accuracy=False, ionic=50),
                    dict(complete, state='failed', scheduler='EXIT'), dict(complete, finished=False),
                    dict(complete, state='running', scheduler='RUN'), legacy,
                ])
                rows = client.post(endpoint, json={'action': 'overview'}).json()['rows']
                self.assertEqual([r['result_state'] for r in rows],
                                 ['converged', 'completed', 'unconverged', 'failed', 'unverified', None, 'unverified'])
                self.assertEqual(rows[0]['state'], 'ended')
                self.assertIn('关键词', rows[-1]['issues'][0]['advice'])
                execute.assert_awaited_once()
                execute.return_value = dict(row=dict(complete, state='alert', issues=[dict(code='ZBRENT')],
                                                     logs={'cal.out':'ZBRENT: fatal error in bracketing'}))
                key = dict(task='a'*32, run='b'*32, index=0, token='c'*64)
                detail = client.post(endpoint, json={'action':'detail', 'selection':[key]}).json()['row']
                self.assertEqual(detail['result_state'], 'failed')
                self.assertEqual(execute.await_count, 2)

    def test_start_workbench_checks_environment_and_reuses_default_project(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test-token')
            server = app.state.store.put('server', {
                'name':'Server', 'host':'server', 'port':22, 'python':'/runtime/python',
                'default_project_root':'/research',
            })
            with TestClient(app, base_url='http://localhost',
                            headers={'Authorization':'Bearer test-token'}) as client:
                with patch.object(app.state.executor, 'call', new_callable=AsyncMock) as execute:
                    execute.side_effect = lambda project, action, **kwargs: (
                        {'version':'0.1.70','python':'3.12','root':'/home/user',
                         'python_executable':'/env/bin/python','package_path':'/runtime/surface_workflow'}
                        if action == 'capabilities' else {'path':project['root'],'entries':[]}
                    )
                    endpoint = f"/api/servers/{server['id']}/start"
                    first = client.post(endpoint, json={})
                    self.assertEqual(first.status_code, 200, first.text)
                    data = first.json()
                    self.assertEqual(data['project']['root'], '/research')
                    self.assertEqual(data['runtime']['python_command'], '/runtime/python')
                    second = client.post(endpoint, json={})
                    self.assertEqual(second.json()['project']['id'], data['project']['id'])
                    self.assertEqual(len(app.state.store.list('project')), 1)
                    other = app.state.store.put('project', {'name':'local','root':tmp})
                    execute.reset_mock()
                    rejected = client.post(endpoint, json={'project_id':other['id']})
                    self.assertEqual(rejected.status_code, 400)
                    execute.assert_not_awaited()

    def test_failed_start_does_not_create_a_project(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test-token')
            server = app.state.store.put('server', {'name':'Server','host':'test','port':22})
            with TestClient(app, base_url='http://localhost',
                            headers={'Authorization':'Bearer test-token'}) as client:
                with patch.object(app.state.executor, 'call', new_callable=AsyncMock,
                                  side_effect=ValueError('Remote runtime unavailable')):
                    response = client.post(f"/api/servers/{server['id']}/start", json={})
                    self.assertEqual(response.status_code, 400)
                    self.assertEqual(app.state.store.list('project'), [])

    def test_runtime_settings_save_only_verified_command(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test-token')
            original = app.state.store.put('server', {
                'name':'XH', 'host':'test', 'port':26111, 'username':'user', 'python':'python3',
                'host_key':'pinned-key', 'auth_mode':'password', 'remember_credentials':True,
                'default_project_root':'/research',
            })
            with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer test-token'}) as client:
                endpoint = f"/api/servers/{original['id']}/runtime"
                selected = '/home/user/.local/share/surfacekit-web/runtime/90bad72e749e347e/python'
                body = {'python':selected,'expected_python':'python3'}
                with patch.object(app.state.executor, 'call_remote', new_callable=AsyncMock) as execute:
                    execute.side_effect = BridgeUnavailableError('SSH 已登录，但 SurfaceKit 启动失败。')
                    self.assertEqual(client.post(endpoint, json=body).status_code, 400)
                    self.assertEqual(app.state.store.get('server', original['id']), original)
                    execute.side_effect = None
                    execute.return_value = {'protocol':2, 'version':'1.0'}
                    self.assertEqual(client.post(endpoint, json=body).status_code, 400)
                    self.assertEqual(app.state.store.get('server', original['id']), original)
                    execute.return_value = {'protocol':1, 'version':'0.1.70'}
                    saved = client.post(endpoint, json=body)
                    self.assertEqual(saved.status_code, 200, saved.text)
                    self.assertEqual(saved.json()['server'], {**original, 'python': selected})
                    self.assertEqual(execute.await_args.args[1], {'root':'~','action':'capabilities'})
                    execute.reset_mock()
                    self.assertEqual(client.post(endpoint, json=body).status_code, 409)
                    execute.assert_not_awaited()
                    self.assertEqual(app.state.store.list('project'), [])

    def test_directory_selection_and_creation_do_not_escape_selected_parent(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'existing').mkdir()
            (root/'POSCAR').write_text('example', encoding='utf-8')
            listing = dispatch({'root': tmp, 'action': 'directories'})
            self.assertEqual([item['name'] for item in listing['entries']], ['existing'])
            created = dispatch({'root': tmp, 'action': 'create_directory', 'arguments':{'name':'new project'}})
            self.assertTrue(Path(created['path']).is_dir())
            with self.assertRaises(ValueError):
                dispatch({'root': tmp, 'action': 'create_directory', 'arguments':{'name':'../outside'}})

    def test_job_read_does_not_require_project_creation(self):
        with tempfile.TemporaryDirectory() as tmp:
            app = create_app(tmp, 'test-token')
            profile = app.state.store.put('server', {'host':'test', 'name':'test'})
            with TestClient(app, base_url='http://localhost',
                            headers={'Authorization':'Bearer test-token'}) as client:
                with patch.object(app.state.executor, 'call', new_callable=AsyncMock) as execute:
                    execute.return_value = {'job_rows':[], 'bjobs':{'status':'ok','output':'No job found'}}
                    response = client.post(f"/api/servers/{profile['id']}/jobs/query",
                                           json={'operation':'running_jobs','parameters':{}})
                    self.assertEqual(response.status_code, 200)
                    self.assertEqual(response.json()['job_rows'], [])
                    self.assertEqual(execute.call_args.args[0]['server_id'], profile['id'])
                    self.assertEqual(execute.call_args.args[0]['root'], '~')
                rejected = client.post(f"/api/servers/{profile['id']}/jobs/query",
                                       json={'operation':'jobs_kill','parameters':{}})
                self.assertEqual(rejected.status_code, 422)

    def test_read_bridge_rejects_submit_and_job_id_injection(self):
        with tempfile.TemporaryDirectory() as tmp:
            for op, parameters in (('jobs_kill', {}), ('job_details', {'job_id':'123;hostname'})):
                with self.subTest(op=op), self.assertRaises(ValueError):
                    dispatch({'root':tmp, 'action':'job_read',
                              'arguments':{'operation':op, 'parameters':parameters}})
            self.assertFalse((Path(tmp)/'.surfacekit-web').exists())

    def test_queues_default_to_capacity_snapshot_and_include_unmanaged_queues(self):
        query = {'status':'ok','command':['bqueues'],
                 'output':'QUEUE_NAME PRIO STATUS MAX NJOBS PEND RUN SUSP\nmem64 30 Open:Active - 10 4 6 0\ngpu 30 Open:Active - 1 0 1 0'}
        with patch.object(jobs.jobs, 'query_lsf_queues_with_recommendation',
                          return_value={'query':query, 'recommendations':[{'queue':'mem64','free_slots':48}]}) as run:
            result = jobs.queue_snapshot()
        self.assertIsNone(run.call_args.kwargs['required_nodes'])
        self.assertEqual([row['QUEUE_NAME'] for row in result['queue_rows']], ['mem64','gpu'])
        self.assertEqual(result['queue_rows'][0]['free_slots'], 48)
        self.assertIsNone(spec('queues')['schema']['properties']['required_nodes']['default'])

    def test_job_details_uses_fixed_commands_and_keeps_output(self):
        with patch.object(jobs.jobs, '_run_lsf_command',
                          side_effect=lambda cmd: {'command':cmd, 'status':'ok','output':'test output'}) as run:
            result = jobs.job_details('123[1]')
        self.assertEqual([call.args[0] for call in run.call_args_list],
                         [['bjobs','-l','123[1]'],['bhist','-l','123[1]'],['bpeek','123[1]']])
        self.assertEqual(result['output']['output'], 'test output')


if __name__ == '__main__':
    unittest.main()
