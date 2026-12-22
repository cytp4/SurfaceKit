from pathlib import Path
import json
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import AsyncMock, Mock, patch

import asyncssh

from fastapi.testclient import TestClient

from surface_workflow.web.app import create_app
from surface_workflow.web import tasks
from surface_workflow.web.bulk_sources import listing, remote_location, roots_for
from surface_workflow.web.mp_download_files import DownloadBatches, manage
from surface_workflow.web.remote import Executor
from surface_workflow.web.sftp_browser import DirectorySessions, bulk_cell_snapshot, bulk_listing, editor_snapshot, project_listing, select_surface_file


class RemoteBulkSourceTests(unittest.IsolatedAsyncioTestCase):
    async def test_directory_browsers_reuse_scoped_ssh_channel(self):
        class Server(asyncssh.SSHServer):
            def begin_auth(self, username):
                return False

        with TemporaryDirectory() as temp:
            base = Path(temp)
            project_root = base/'project'
            scan = project_root/'generated'/'bulk'/'Cu'
            scan.mkdir(parents=True)
            (project_root/'POSCAR').write_text('Cu')
            (project_root/'.env').write_text('private')
            (base/'surfacekit_data').mkdir()
            (base/'surfacekit_data'/'POSCAR_Ni').write_text('Ni')
            (base/'.ssh').mkdir()
            (base/'.ssh'/'POSCAR_private').write_text('private')
            task_id = 'a'*32
            task_root = project_root/'.surfacekit-web'/'tasks'/task_id
            task_root.mkdir(parents=True)
            (task_root/'status.json').write_text(json.dumps({'operation':'mp_download','status':'succeeded'}))
            (task_root/'result.json').write_text(json.dumps({'output_dir':'/library/download'}))
            (project_root/'workflow.toml').write_text('[directories]\nmp_library="/library"\n')
            library = base/'library'/'download'/'Cu_only'
            library.mkdir(parents=True)
            (library/'POSCAR_Cu').write_bytes(b'copper sample')
            key = asyncssh.generate_private_key('ssh-ed25519')
            async with await asyncssh.create_server(Server, '127.0.0.1', 0,
                    server_host_keys=[key], sftp_factory=lambda chan:asyncssh.SFTPServer(chan,chroot=temp)) as server:
                profile = {'id':'test','host':'127.0.0.1','port':server.get_port(),'username':'test',
                           'host_key':key.export_public_key().decode()}
                executor = Executor(Mock(get=Mock(return_value=profile)), Mock(get=Mock(return_value=None)))
                executor.connect = AsyncMock(wraps=executor.connect)
                executor.call = AsyncMock(side_effect=AssertionError('unexpected bridge fallback'))
                sessions = DirectorySessions(executor)
                project = {'id':'project','root':'/project','server_id':'test'}
                try:
                    files = await project_listing(project,executor,sessions,'.',0)
                    self.assertEqual([row['name'] for row in files['entries']],['generated','POSCAR','workflow.toml'])
                    bulk = await bulk_listing(project,executor,sessions,'scans','.',0,True,None)
                    self.assertEqual([row['name'] for row in bulk['entries']],['Cu'])
                    self.assertEqual(bulk['entries'][0]['absolute'],'/project/generated/bulk/Cu')
                    self.assertIn('home', {item['id'] for item in bulk['sources']})
                    home = remote_location(project, 'home')
                    at_home = await project_listing(home, executor, sessions, '.', 0)
                    self.assertIn('surfacekit_data', {item['name'] for item in at_home['entries']})
                    self.assertNotIn('.ssh', {item['name'] for item in at_home['entries']})
                    structures = await bulk_listing(project, executor, sessions, 'home', 'surfacekit_data', 0, True, None)
                    self.assertEqual(structures['entries'][0]['absolute'], '/surfacekit_data/POSCAR_Ni')
                    self.assertEqual(await editor_snapshot(project, sessions, 'project', 'POSCAR'), b'Cu')
                    self.assertEqual(await editor_snapshot(project, sessions, 'mp', '/library/download/Cu_only/POSCAR_Cu'), b'copper sample')
                    self.assertEqual(await select_surface_file(project, executor, sessions, 'home', '/surfacekit_data/POSCAR_Ni'),
                                     {'path': '/surfacekit_data/POSCAR_Ni'})
                    with self.assertRaisesRegex(ValueError, 'Credential'):
                        await editor_snapshot(project, sessions, 'home', '.ssh/POSCAR_private')
                    with self.assertRaisesRegex(ValueError, 'Credential'):
                        await project_listing(home, executor, sessions, '.ssh', 0)
                    with self.assertRaisesRegex(ValueError, 'outside'):
                        await project_listing(project,executor,sessions,'..',0)
                    downloads = DownloadBatches()
                    batch = await manage(project,executor,task_id,'list',batches=downloads,sessions=sessions)
                    self.assertEqual([row['name'] for row in batch['entries']],['POSCAR_Cu'])
                    _, raw = downloads.source(project,{**batch['entries'][0],'task':task_id})
                    self.assertEqual(raw,b'copper sample')
                    (task_root/'result.json').write_text(json.dumps({'output_dir':'/'}))
                    with self.assertRaisesRegex(ValueError,'MP 库'):
                        await manage(project,executor,task_id,'list',batches=downloads,sessions=sessions)
                    (task_root/'status.json').write_text(json.dumps({'operation':'bulk_analyze','status':'succeeded'}))
                    snapshots=task_root/'bulk-cells'
                    snapshots.mkdir()
                    (snapshots/'0-input.json').write_text(json.dumps({'atom_count':1}))
                    visual=await bulk_cell_snapshot(project,executor,sessions,task_id,0,'input')
                    self.assertEqual(visual['structure']['atom_count'],1)
                    self.assertFalse((await bulk_cell_snapshot(project,executor,sessions,task_id,0,'primitive'))['available'])
                    executor.connect.assert_awaited_once()
                    sessions.invalidate('test')
                    await project_listing(project,executor,sessions,'generated',0)
                    self.assertEqual(executor.connect.await_count,2)
                finally:
                    await sessions.close()

    async def test_existing_bridge_uses_project_host_and_configured_library(self):
        project = {'root':'/work/project', 'server_id':'remote', 'reference_roots':['/data/shared']}
        config = {'text':'[directories]\nmp_library="~/structures/mp"\ngenerated_root="calcs"', 'truncated':False}
        executor = AsyncMock()
        executor.call.side_effect = [ValueError('Unknown bridge action'), config, {'root':'/home/user'}]
        options = {r['id']:r['path'] for r in await roots_for(project,executor)}
        self.assertEqual(options['mp'], '/home/user/structures/mp')
        self.assertEqual(options['scans'], '/work/project/calcs/bulk')
        self.assertEqual(options['archive'], '/home/user/surfacekit_data/opt_bulk')
        self.assertEqual(options['reference-0'], '/data/shared')

        executor.call.side_effect = [ValueError('Unknown bridge action'), config, {'root':'/home/user'}, {
            'path':'/home/user/structures/mp/Cu', 'relative':'Cu', 'total':2, 'entries':[
                {'name':'POSCAR_Cu','path':'Cu/POSCAR_Cu','directory':False},
                {'name':'metadata.json','path':'Cu/metadata.json','directory':False},
            ],
        }]
        result = await listing(project,executor,'mp','Cu',0)
        executor.call.assert_awaited_with({**project,'root':'/home/user/structures/mp'},'list',path='Cu',offset=0)
        self.assertEqual([item['absolute'] for item in result['entries']], ['/home/user/structures/mp/Cu/POSCAR_Cu'])
        self.assertEqual(result['next_offset'],2)

    async def test_combined_directory_query_uses_one_bridge_request(self):
        project = {'root':'/work/project','server_id':'remote','reference_roots':[]}
        executor = AsyncMock()
        executor.call.return_value = {'source':'scans','entries':[], 'sources':[]}
        self.assertEqual((await listing(project,executor,'scans','.',0,True))['source'],'scans')
        executor.call.assert_awaited_once_with(project,'bulk_browser',reference_roots=[],
                                               source='scans',path='.',offset=0,
                                               include_sources=True,recent=None)


class BulkSourceWebTests(unittest.TestCase):
    def test_surface_analysis_and_generation_can_use_registered_structure_sources(self):
        with TemporaryDirectory() as state:
            app = create_app(state, 'bulk-test')
            project = app.state.store.put('project', {'root':'/work/project', 'server_id':'ssh'})
            with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer bulk-test'}) as client:
                execute = app.state.executor.call = AsyncMock()
                for operation, field, path in [
                    ('surface_analyze', 'source', '/home/user/opt_bulk/Cu'),
                    ('surface_generate', 'poscar', '/home/user/opt_bulk/Cu/CONTCAR'),
                ]:
                    execute.side_effect = [
                        ['/work/project','/home/user/mp','/work/project/inputs','/work/project/generated','/home/user/opt_bulk'],
                        {'id':'a'*32},
                    ]
                    response = client.post('/api/tasks', json={'project_id':project['id'],'operation':operation,
                        'parameters':{field:path},'idempotency_key':operation})
                    self.assertEqual(response.status_code, 200, response.text)
                    self.assertIn('/home/user/opt_bulk', execute.await_args.kwargs['allowed_roots'])
                    self.assertEqual(execute.await_args.kwargs['parameters'][field], path)

    def test_optimized_library_lists_existing_exports_and_reads_only_scoped_poscars(self):
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.vasp import Poscar

        with TemporaryDirectory() as temp:
            root = Path(temp)
            project = root / 'project'
            exported = project / 'inputs' / 'bulk' / 'opt_Cu-Fm-3m-225-primitive'
            archived = root / 'home' / 'surfacekit_data' / 'opt_bulk' / 'Cu_Fm-3m225_primitive' / 'ENCUT_520'
            for directory in (exported, archived):
                directory.mkdir(parents=True)
                Poscar(Structure(Lattice.cubic(3.6), ['Cu'], [[0, 0, 0]])).write_file(directory / 'POSCAR')
            (exported / 'optimized_bulk_manifest.json').write_text('{}', encoding='utf-8')
            (archived.parent / 'ENCUT_520.archive.json').write_text('{unreadable json', encoding='utf-8')
            Poscar(Structure(Lattice.cubic(4), ['Cu'], [[0, 0, 0]])).write_file(root / 'POSCAR')

            app = create_app(root / 'state', 'bulk-test')
            current = app.state.store.put('project', {'root': str(project)})
            prefix = f"/api/projects/{current['id']}"
            with patch.object(Path, 'home', return_value=root / 'home'), TestClient(
                app, base_url='http://localhost', headers={'Authorization': 'Bearer bulk-test'},
            ) as client:
                inventory = client.get(prefix + '/bulk-library')
                self.assertEqual(inventory.status_code, 200, inventory.text)
                rows = {row['scope']: row for row in inventory.json()['records']}
                self.assertEqual(set(rows), {'inputs', 'archive'})
                self.assertEqual(rows['archive']['encut'], 520)
                for scope, directory in [('inputs', exported), ('archive', archived)]:
                    response = client.get(prefix + '/files', params={'source': scope, 'path': str(directory)})
                    self.assertEqual(response.status_code, 200, response.text)
                    self.assertIn(directory / 'POSCAR', {Path(row['absolute']) for row in response.json()['entries']})
                    response = client.get(prefix + '/bulk-library/lattice', params={'source': scope, 'path': rows[scope]['poscar']})
                    self.assertAlmostEqual(response.json()['a'], 3.6)
                    self.assertAlmostEqual(response.json()['volume'], 3.6 ** 3)
                response = client.get(prefix + '/bulk-library/lattice', params={'source': 'archive', 'path': str(root / 'POSCAR')})
                self.assertEqual(response.status_code, 400)

    def test_scan_directory_and_task_accept_registered_roots_on_same_server(self):
        with TemporaryDirectory() as state:
            app = create_app(state, 'bulk-test')
            store = app.state.store
            current = store.put('project', {'root':'/work/current', 'server_id':'ssh',
                                            'reference_roots':['/data/shared']})
            store.put('project', {'root':'/work/experiments', 'server_id':'ssh'})
            store.put('project', {'root':'/other/server', 'server_id':'different-ssh'})
            path = '/work/experiments/generated/bulk/Cu'
            references = ['/data/shared', '/work/experiments']
            with (TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer bulk-test'}) as client,
                  patch('surface_workflow.web.sftp_browser.bulk_listing', new_callable=AsyncMock) as browse):
                prefix = f"/api/projects/{current['id']}"
                browse.return_value = {'path':path}
                reply = client.get(prefix+'/bulk-files', params={'source':'reference-1', 'path':path, 'scan':True})
                self.assertEqual(reply.status_code, 200, reply.text)
                self.assertEqual(browse.await_args.args[0]['reference_roots'], references)
                self.assertEqual(browse.await_args.args[4], path)
                client.get(prefix+'/bulk-files', params={'source':'project'})
                self.assertEqual(browse.await_args.args[0]['reference_roots'], ['/data/shared'])

                call = app.state.executor.call = AsyncMock(side_effect=[
                    ['/work/current','/home/user/mp','/work/current/inputs','/work/current/generated','/home/user/opt_bulk'],
                    {'id':'a'*32},
                ])
                reply = client.post('/api/tasks', json={'project_id':current['id'],'operation':'bulk_eos',
                                                       'parameters':{'root':path}, 'idempotency_key':'scan-root-test'})
                self.assertEqual(reply.status_code, 200, reply.text)
                self.assertEqual(call.await_args.kwargs['parameters']['root'], path)
                self.assertCountEqual(call.await_args.kwargs['allowed_roots'],
                                      ['/work/current', '/data/shared', '/work/current/generated/bulk', '/work/experiments'])

    def test_remote_browser_preview_and_task_use_selected_server(self):
        with TemporaryDirectory() as state:
            app = create_app(state, 'bulk-test')
            remote = app.state.store.put('project', {'root':'/work/project', 'server_id':'ssh'})
            local = app.state.store.put('project', {'root':state})
            execute = app.state.executor.call = AsyncMock()
            with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer bulk-test'}) as client:
                endpoint = f"/api/projects/{remote['id']}/structure"
                execute.return_value = {'atom_count': 1}
                reply = client.get(endpoint, params={'path':'/home/user/sample/POSCAR', 'source':'home'})
                self.assertEqual(reply.json()['atom_count'], 1)
                execute.assert_awaited_once_with({**remote, 'root':'~'}, 'structure', path='/home/user/sample/POSCAR')
                self.assertEqual(client.get(f"/api/projects/{local['id']}/files", params={'source':'home'}).status_code, 400)
                execute.reset_mock()
                execute.side_effect = [
                    ['/work/project','/home/user/mp','/work/project/inputs','/work/project/generated','/home/user/opt_bulk'],
                    {'id':'a'*32},
                ]
                run = client.post('/api/tasks', json={'project_id':remote['id'], 'operation':'bulk_analyze',
                    'parameters':{'source':'/home/user/sample', 'mode':'all'}, 'idempotency_key':'ssh-bulk-root'})
                self.assertEqual(run.status_code, 200, run.text)
                call = execute.await_args
                self.assertEqual(call.args, (remote, 'task_launch'))
                self.assertIn('~', call.kwargs['allowed_roots'])
                self.assertIn('~/surfacekit_data', call.kwargs['allowed_roots'])

    def test_mp_structure_scan_and_scoped_followup(self):
        from ase.build import bulk
        from ase.io import write

        with TemporaryDirectory() as temp:
            base = Path(temp)
            project = base / 'project'
            project.mkdir()
            library = base / 'mp'
            source = library / 'download' / 'Cu_only'
            source.mkdir(parents=True)
            poscar = source / 'POSCAR'
            write(poscar, bulk('Cu', 'fcc', a=3.6), format='vasp', direct=True)
            original = poscar.read_bytes()
            duplicate = source / 'POSCAR_other'
            duplicate.write_bytes(original)
            (source / 'metadata.json').write_text('{}')
            outsider = base / 'POSCAR_outside'
            outsider.write_bytes(original)
            (project / 'workflow.toml').write_text(
                f'[directories]\nmp_library="{library.as_posix()}"\ngenerated_root="calculations"\n'
                '[vasp]\nencut_mode="fixed"\nencut=450\n', encoding='utf-8')
            app = create_app(base / 'state', 'bulk-test')
            with TestClient(app, base_url='http://localhost', headers={'Authorization':'Bearer bulk-test'}) as client:
                p = client.post('/api/projects', json={'name':'bulk', 'root':str(project)}).json()
                prefix = f"/api/projects/{p['id']}"
                roots = {r['id']:Path(r['path']) for r in client.get(prefix+'/bulk-sources').json()}
                self.assertEqual(roots['mp'], library)
                self.assertEqual(roots['scans'], project/'calculations'/'bulk')
                self.assertEqual(roots['inputs'], project/'inputs'/'bulk')
                query = {'source':'mp', 'path':'download/Cu_only'}
                browser = client.get(prefix+'/bulk-files', params=query).json()
                self.assertEqual({Path(row['absolute']) for row in browser['entries']}, {poscar, duplicate})
                self.assertEqual(client.get(prefix+'/bulk-files', params={**query, 'path':'..'}).status_code, 400)
                recent = client.get(prefix+'/bulk-files', params={
                    'source':'mp','include_sources':True,'recent':str(source)}).json()
                self.assertEqual(recent['entries'],browser['entries'])
                self.assertEqual(recent['source'],'mp')
                self.assertIn('sources',recent)
                missing = client.get(prefix+'/bulk-files', params={'source':'scans','include_sources':True}).json()
                self.assertIn('listing_error',missing)
                self.assertIn('sources',missing)

                def launch(operation, parameters, key, status=200):
                    reply = client.post('/api/tasks', json={'project_id':p['id'], 'operation':operation,
                        'parameters':parameters, 'idempotency_key':key})
                    self.assertEqual(reply.status_code, status, reply.text)
                    if status != 200:
                        return None
                    identifier = reply.json()['id']
                    child = tasks._CHILDREN.get(identifier)
                    if child is not None:
                        child.wait(timeout=60)
                    result = client.get(prefix+'/tasks/'+identifier).json()
                    self.assertEqual(result['status'], 'succeeded', result.get('error'))
                    return result['result']

                launch('bulk_analyze', {'source':str(outsider)}, 'disallowed-source', 400)
                analysis = launch('bulk_analyze', {'source':str(poscar)}, 'mp-analyze')
                self.assertEqual(analysis['count'], 1)
                self.assertTrue(analysis['cell_snapshots'])
                task_id=client.get(prefix+'/tasks').json()[0]['id']
                cell_url=prefix+'/tasks/'+task_id+'/bulk-cell'
                for basis, count in [('input',1),('primitive',1),('conventional',4)]:
                    response=client.get(cell_url,params={'basis':basis,'record':0})
                    self.assertEqual(response.status_code,200,response.text)
                    geometry=response.json()['structure']
                    self.assertEqual(len(geometry['atoms']),count)
                    self.assertEqual(geometry['lattice'],list(analysis['records'][0][basis+'_cell']['lattice_vectors'].values()))
                self.assertFalse(client.get(cell_url,params={'basis':'input','record':400}).json()['available'])
                self.assertEqual(client.get(cell_url,params={'basis':'../input','record':0}).status_code,422)
                input_query = {'basis':'input','record':0}
                response = client.post(cell_url, params=input_query, json={'include_structure':True})
                self.assertEqual(response.status_code, 200, response.text)
                view = response.json()
                self.assertEqual(view['structure']['lattice'], view['scene']['cell'])
                self.assertEqual(view['scene']['displayCount'], 1)
                self.assertEqual(view['scene']['displayPbc'], [True, True, True])
                self.assertEqual(view['scene']['boundaryBonds'], [])
                cross = client.post(cell_url, params=input_query, json={'boundary':'bonds'}).json()
                self.assertEqual(len(cross['scene']['boundaryBonds']), 12)
                response = client.post(cell_url, params=input_query, json={
                    'repeat':[2,1,3], 'show_bonds':False, 'frame_origin':'input',
                })
                self.assertEqual(response.status_code, 200, response.text)
                expanded = response.json()['scene']
                self.assertEqual(expanded['repeat'], [2,1,3])
                self.assertEqual(expanded['displayCount'], 6)
                self.assertEqual(expanded['edges'], [])
                self.assertEqual(expanded['boundaryBonds'], [])
                conventional_query = {'basis':'conventional','record':0}
                pair = client.post(cell_url, params=conventional_query, json={'action':'pair','indices':[1,2]})
                self.assertEqual(pair.status_code, 200, pair.text)
                self.assertAlmostEqual(pair.json()['distance'], 3.6 / 2**.5)
                zone = client.post(cell_url, params=input_query, json={'action':'brillouin'})
                folded = client.post(cell_url, params=conventional_query, json={'action':'brillouin'})
                self.assertEqual(zone.status_code, 200, zone.text)
                self.assertEqual(folded.status_code, 200, folded.text)
                self.assertAlmostEqual(zone.json()['measure'] / folded.json()['measure'], 4)
                invalid = client.post(cell_url, params=input_query, json={'action':'pair','indices':[1,2]})
                self.assertEqual(invalid.status_code, 400)
                self.assertFalse(client.post(cell_url,params={'basis':'input','record':400},json={}).json()['available'])
                other_analysis = launch('bulk_analyze', {'source':str(duplicate)}, 'mp-analyze-other')
                self.assertNotEqual(analysis['output_dir'], other_analysis['output_dir'])
                self.assertTrue(Path(analysis['files']['csv']).is_file())
                options = {'scales':[1.0], 'prepare_potcar':False, 'prepare_lsf':False,
                           'symmetry_mode':'conventional'}
                first = launch('bulk_scan', {**options, 'source':str(poscar)}, 'mp-scan-first')
                second = launch('bulk_scan', {**options, 'source':str(duplicate)}, 'mp-scan-second')
                first_root, second_root = (Path(result['roots'][0]) for result in (first, second))
                self.assertNotEqual(first_root, second_root)
                self.assertTrue(all(path.parent == roots['scans'] for path in (first_root, second_root)))
                self.assertEqual(poscar.read_bytes(), original)
                self.assertEqual((first_root/'POSCAR.input').read_bytes(), original)
                from pymatgen.io.vasp import Poscar
                self.assertEqual(len(Poscar.from_file(first_root/'POSCAR').structure), 4)
                cases = client.get(prefix+'/bulk-files', params={'source':'scans'}).json()['entries']
                self.assertEqual({Path(row['absolute']) for row in cases}, {first_root, second_root})
                again = launch('bulk_scan', {**options, 'source':str(duplicate)}, 'mp-scan-again')
                self.assertEqual(Path(again['roots'][0]), second_root)
                self.assertEqual(again['created'], 0)
                summary = launch('bulk_summary', {'root':str(second_root)}, 'mp-scan-summary')
                self.assertEqual(len(summary['roots']), 1)
