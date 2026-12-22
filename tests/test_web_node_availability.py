import tempfile
import unittest
from unittest.mock import AsyncMock, patch

from fastapi.testclient import TestClient

from surface_workflow.config import WorkflowConfig
from surface_workflow.web.app import create_app
from surface_workflow.web.node_availability import NodeDemand, summarize


class NodeAvailabilityTests(unittest.TestCase):
    def snapshot(self, demand, **overrides):
        outputs = {
            'queues': (
                'QUEUE_NAME STATUS MAX JL/U JL/H RUN SUSP RSV PJOBS\n'
                'mem256 Open:Active - - - 80 0 1 3\n'
                'mem384 Open:Active - - - 30 0 0 2\n'
                'mem64 Open:Active - - - 0 0 0 10\n'
                'fat144 Open:Active - - - 0 0 0 0'
            ),
            'queue_hosts': (
                'QUEUE: mem256\n  HOSTS: main/+2 ~spare/\n'
                '           ~wide\n  USERS: all\n'
                'QUEUE: mem384\n  HOSTS: all ~main/ ~fat\n'
                'QUEUE: mem64\n  HOSTS: unknown-group/\n'
                'QUEUE: fat144\n  HOSTS: fat'
            ),
            'groups': 'GROUP_NAME HOSTS\nmain fast slow spare/ wide\nspare down',
            'hosts': (
                'HOST_NAME STATUS JL/U MAX NJOBS RUN SSUSP USUSP RSV\n'
                'fast ok - 56 27 26 0 0 1\n'
                'slow ok - 56 26 26 0 0 0\n'
                'down closed_Adm - 56 0 0 0 0 0\n'
                'wide ok - 56 0 0 0 0 0\n'
                'other ok - 48 24 24 0 0 0\n'
                'fat ok - 144 48 48 0 0 0'
            ),
            'load': (
                'HOST_NAME status r1m ut mem\n'
                'fast ok 1.0 10% 32768M\nslow ok 0.5 4% 100G\n'
                'other ok 0.5 80% 1.5G\nfat ok 0.2 25% 1.2T'
            ),
        }
        outputs.update(overrides)
        return summarize(WorkflowConfig(), demand, {
            key: {'output': output or '', 'status': 'ok' if output is not None else 'error'}
            for key, output in outputs.items()
        })

    def test_expands_hosts_and_prefers_tighter_fit_with_memory_filter(self):
        result = self.snapshot(NodeDemand(mode='half'))
        queues = {queue['queue']: queue for queue in result['queues']}
        nodes = {node['host']: node for node in result['nodes']}
        self.assertEqual(nodes['fast']['free_slots'], 29)
        self.assertEqual(nodes['fast']['memory_gib'], 32)
        self.assertEqual(nodes['other']['queues'], ['mem384'])
        self.assertNotIn('down', nodes)
        self.assertNotIn('wide', nodes)
        self.assertEqual(queues['mem256']['free_slots'], 59)
        self.assertEqual(queues['mem64']['unresolved_hosts'], ['unknown-group/'])
        self.assertEqual([(row['queue'], row['nodes']) for row in result['recommendations']],
                         [('mem384', ['other']), ('mem256', ['fast'])])
        memory = self.snapshot(NodeDemand(mode='half', memory_gib=64))
        self.assertEqual([row['nodes'] for row in memory['recommendations']], [['slow']])

    def test_does_not_sum_scattered_slots_to_fit_whole_node(self):
        whole = self.snapshot(NodeDemand(nodes=1))
        self.assertEqual(whole['recommendations'], [])
        fat = self.snapshot(NodeDemand(mode='cores', cores=96))
        self.assertEqual(fat['recommendations'][0]['nodes'], ['fat'])
        self.assertEqual(fat['recommendations'][0]['total_slots'], 96)
        self.assertEqual(self.snapshot(NodeDemand(mode='cores', cores=97))['recommendations'], [])

    def test_distinct_nodes_and_global_capacity_without_double_counting(self):
        result = self.snapshot(
            NodeDemand(nodes=2),
            queue_hosts='QUEUE: mem256\nHOSTS: fast wide\nQUEUE: mem384\nHOSTS: wide',
            hosts='HOST_NAME STATUS MAX NJOBS\nfast ok 56 0\nwide ok 56 0',
        )
        self.assertEqual(result['totals']['free_slots'], 112)
        self.assertEqual(result['recommendations'][0]['nodes'], ['fast', 'wide'])
        self.assertEqual(result['recommendations'][0]['total_slots'], 112)
        self.assertEqual(len(result['recommendations']), 1)

    def test_handles_partial_command_failure_without_guessing(self):
        result = self.snapshot(NodeDemand(mode='half', memory_gib=1), groups=None, load=None)
        self.assertEqual(result['warnings'], ['groups', 'load'])
        self.assertEqual(result['recommendations'], [])
        self.assertEqual(result['queues'][0]['reason'], 'membership_unknown')

    def test_endpoint_validates_demand_and_project_and_reports_legacy_runtime(self):
        with tempfile.TemporaryDirectory() as directory:
            app = create_app(directory, 'test-token')
            store = app.state.store
            server = store.put('server', {'name': 'Test', 'host': 'test'})
            project = store.put('project', {'root': '/project', 'server_id': server['id']})
            local = store.put('project', {'root': directory})
            endpoint = f"/api/servers/{server['id']}/jobs/node-availability"
            with TestClient(app, base_url='http://localhost', headers={
                'Authorization': 'Bearer test-token',
            }) as client, patch.object(app.state.executor, 'call', new_callable=AsyncMock) as call:
                self.assertEqual(client.post(endpoint, json={'demand': {'nodes': 0}}).status_code, 422)
                self.assertEqual(client.post(endpoint, json={'project_id': local['id']}).status_code, 400)
                call.assert_not_awaited()
                call.return_value = {'recommendations': []}
                self.assertEqual(client.post(endpoint, json={'project_id': project['id']}).status_code, 200)
                self.assertEqual(call.await_args.args, ({'root': '/project', 'server_id': server['id']},
                                                         'node_availability'))
                call.side_effect = ValueError('Unknown bridge action')
                self.assertEqual(client.post(endpoint, json={}).status_code, 409)


if __name__ == '__main__':
    unittest.main()
