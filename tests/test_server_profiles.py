"""SSH profile registration with a temporary local store and no SSH connections."""
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

from surface_workflow.web.app import create_app


class ServerProfiles(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.app = create_app(temp.name, 'test')
        self.store = self.app.state.store
        self.client = TestClient(self.app, base_url='http://localhost',
                                 headers={'Authorization': 'Bearer test'})
        self.addCleanup(self.client.close)
        keyring = patch('keyring.get_password', return_value=None)
        keyring.start()
        self.addCleanup(keyring.stop)
        self.base = dict(host='compute.example', username='Research', name='Cluster',
                         host_key='pinned-key', auth_mode='password', password='dummy')

    def register(self, **changes):
        response = self.client.post('/api/servers', json={**self.base, **changes})
        self.assertEqual(response.status_code, 200, response.text)
        self.assertNotIn('password', response.json())
        result = response.json()
        return result

    def test_add_again_keeps_profile_and_project_binding(self):
        original = self.register(python='/env/python', default_project_root='/work')
        project = self.store.put('project', dict(server_id=original['id'], root='/work'))
        other = self.register(name='Another label', port=22, host='COMPUTE.example',
                              password='different')
        self.assertIs(other.pop('already_saved'), True)
        self.assertEqual(other, original)
        self.assertEqual(self.client.get('/api/servers').json(), [original])
        self.assertEqual(self.store.get('project', project['id']), project)
        vault = self.app.state.executor.secrets
        self.assertEqual(vault.get('ssh:' + original['id']), 'dummy')
        result = self.client.post(f"/api/servers/{original['id']}/credential",
                                  json={'password': 'new-login'})
        self.assertEqual(result.status_code, 200)
        self.assertEqual(vault.get('ssh:' + original['id']), 'new-login')
        self.assertEqual(len(self.store.list('server')), 1)

    def test_different_routes_ports_and_case_sensitive_users(self):
        jump = self.register(host='gateway.example')
        direct = self.register()
        via = self.register(jump_id=jump['id'])
        self.assertEqual(self.register(jump_id=jump['id'], name='another'), {**via, 'already_saved': True})
        profiles = [jump, direct, via, self.register(username='research'), self.register(port=2200)]
        self.assertEqual(len({p['id'] for p in profiles}), 5)
        self.assertEqual(len(self.store.list('server')), 5)

    def test_changed_key_does_not_replace_pin_or_create_a_profile(self):
        saved = self.register()
        response = self.client.post('/api/servers', json={**self.base, 'host_key': 'different-key'})
        self.assertIn(response.status_code, (400, 409))
        self.assertEqual(self.store.list('server'), [saved])

    def test_legacy_aliases_remain_accessible_to_their_projects(self):
        first = self.register()
        alias = self.store.put('server', dict(first, id='legacy', name='Alias'))
        project = self.store.put('project', dict(server_id=first['id'], root='/work'))
        again = self.register(name='New label')
        self.assertTrue(again['already_saved'])
        self.assertIn(again['id'], [first['id'], alias['id']])
        self.assertCountEqual(self.store.list('server'), [first, alias])
        self.assertEqual(self.store.get('project', project['id']), project)

    def test_concurrent_add_is_idempotent(self):
        with ThreadPoolExecutor(max_workers=4) as pool:
            replies = list(pool.map(lambda i: self.register(name=f'Name {i}'), range(4)))
        self.assertEqual(len({row['id'] for row in replies}), 1)
        self.assertEqual(sum(bool(row.get('already_saved')) for row in replies), 3)
        self.assertEqual(len(self.store.list('server')), 1)
