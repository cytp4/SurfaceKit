from __future__ import annotations
import asyncio
import base64
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import AsyncMock, patch

from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app
from surface_workflow.web import files, bridge
from surface_workflow.web.editor_backend.poscar import PoscarDocument
from surface_workflow.web.editor_backend.model import EditorSession
from surface_workflow.web.sftp_browser import ListingUnavailable
from surface_workflow.vasp import copy_poscar

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'0921-test/POSCAR'
if not SOURCE.exists():SOURCE=ROOT/'docs/examples/surface06_v0.1.54/source_POSCAR'


class EditorWebTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.root=Path(self.temp.name)/'project';self.root.mkdir()
        shutil.copy2(SOURCE,self.root/'POSCAR')
        self.app=create_app(Path(self.temp.name)/'state','test')
        self.client=TestClient(self.app,base_url='http://localhost',headers={'Authorization':'Bearer test'})
        self.project=self.client.post('/api/projects',json={'name':'test','root':str(self.root)}).json()
        self.prefix=f"/api/projects/{self.project['id']}/structure-editor/"
        self.draft=self.post('open',{'path':'POSCAR'})
        self.state=self.draft['state']
    def tearDown(self):
        self.client.close();self.temp.cleanup()
    def post(self,action,payload=None,status=200):
        body={'session':self.state['session'],'revision':self.state['revision']} if hasattr(self,'state') else {}
        response=self.client.post(self.prefix+action,json={**body,**(payload or {})})
        self.assertEqual(response.status_code,status,response.text)
        result=response.json()
        if 'state' in result:self.state=result['state']
        return result

    def test_external_poscar_uses_readonly_editor_with_remote_file_scope(self):
        p = self.app.state.store.put('project', {'root':'/work/project', 'server_id':'ssh'})
        self.prefix = f"/api/projects/{p['id']}/structure-editor/"
        original = SOURCE.read_bytes()
        raw = {'data_base64':base64.b64encode(original).decode(), 'sha256':hashlib.sha256(original).hexdigest()}
        with (patch('surface_workflow.web.structure_editor.editor_snapshot', side_effect=ListingUnavailable),
              patch.object(self.app.state.executor, 'call', new=AsyncMock(return_value=raw)) as call):
            draft = self.post('open', {'path':'/home/user/sample/POSCAR', 'source':'home'})
            call.assert_awaited_once_with({**p, 'root':'~'}, 'editor_read', path='/home/user/sample/POSCAR')
            self.assertFalse(draft['editable'])
            self.assertTrue(draft['scene']['atoms'])
            self.assertEqual(base64.b64decode(self.post('original')['base64']), original)
            self.post('operate', {'action':'delete','ids':[self.state['atoms'][0]['uid']]}, status=400)
            self.post('save', {'target':'inputs/POSCAR'}, status=400)
            self.assertEqual(call.await_count, 1)

    def test_cif_and_xyz_enter_shared_editor_as_readonly(self):
        from ase.build import bulk
        from ase.io import write

        cif = self.root/'Cu.cif'
        write(cif, bulk('Cu'), format='cif')
        crystal = self.post('open', {'path':cif.name})
        self.assertTrue(crystal['has_lattice'])
        self.assertFalse(crystal['editable'])
        self.assertEqual(crystal['state']['atoms'][0]['elem'], 'Cu')
        self.assertEqual(self.post('brillouin')['dimension'], 3)
        (self.root/'H2.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
        molecule = self.post('open', {'path':'H2.xyz'})
        self.assertFalse(molecule['has_lattice'])
        self.assertFalse(molecule['editable'])
        ids = [item['uid'] for item in molecule['state']['atoms']]
        self.assertAlmostEqual(self.post('pair', {'ids':ids})['distance'], .74)
        self.post('brillouin', status=400)

    def test_surface_top_add_and_ordered_minimum_image_angle(self):
        (self.root/'POSCAR_angles').write_text(
            'Slab\n1\n4 0 0\n0 4 0\n0 0 20\nCu\n3\nSelective dynamics\nCartesian\n'
            '3.5 0.5 5 F F F\n0.5 0.5 5 T F F\n0.5 1.5 5 T T T\n',
            encoding='utf-8',
        )
        slab = self.post('open', {'path': 'POSCAR_angles'})
        a, b, c = [atom['uid'] for atom in slab['state']['atoms']]
        self.assertAlmostEqual(self.post('angle', {'ids': [a, b, c]})['angle'], 90)
        self.assertAlmostEqual(self.post('angle', {'ids': [b, a, c]})['angle'], 45)
        self.assertTrue(self.post('export')['report']['byteIdentical'])
        automatic = self.post('add-position', {'element': 'H'})
        self.assertAlmostEqual(automatic['position'][2], 6.63)
        self.post('add-position', {'element': 'H', 'ids': [a, b]}, status=400)
        estimate = self.post('add-position', {'element': 'H', 'ids': [b]})
        self.assertEqual(estimate['index'], 2)
        self.assertAlmostEqual(estimate['length'], 1.63)
        self.assertAlmostEqual(estimate['position'][2], 6.63)
        result = self.post('operate', {'action': 'add', 'ids': [b], 'params': {'element': 'H', 'mode': 'surface-top'}})
        added, = [atom for atom in result['state']['atoms'] if atom['new']]
        self.assertEqual(added['pos'], estimate['position'])
        self.assertEqual(added['flags'], [True, True, True])
        result = self.post('operate', {'action': 'translate', 'ids': [added['uid']],
                                      'params': {'mode': 'direct', 'vector': [0.01, 0, 0]}})
        moved, = [atom for atom in result['state']['atoms'] if atom['new']]
        self.assertAlmostEqual(moved['pos'][0], 0.54)
        self.assertEqual(result['state']['atoms'][:3], slab['state']['atoms'])

    def test_analysis_snapshot_and_legacy_outline_enter_shared_editor(self):
        from surface_workflow.web.tasks import task_root

        task_id = 'a' * 32
        folder = task_root(self.root) / task_id
        cells = folder / 'bulk-cells'
        cells.mkdir(parents=True)
        lattice = [[3.,0.,0.],[0.,3.,0.],[0.,0.,3.]]
        (folder/'status.json').write_text(json.dumps({'status':'succeeded','operation':'bulk_analyze'}))
        (folder/'result.json').write_text(json.dumps({'records':[{
            'primitive_cell':{'lattice_vectors': dict(zip('abc',lattice))},
        }]}))
        (cells/'0-input.json').write_text(json.dumps({'lattice':lattice,'atoms':[
            {'index':1,'element':'Cu','position':[0.,0.,0.],'properties':{'selective_dynamics':[False,True,True]}},
            {'index':2,'element':'Ag','position':[0.,0.,2.5]},
        ]}))
        target = {'task':task_id,'record':0,'basis':'input'}
        opened = self.post('open', {'cell':target})
        self.assertFalse(opened['editable'])
        self.assertFalse(opened['original_available'])
        self.assertEqual(opened['state']['pbc'], [True]*3)
        self.assertEqual(opened['state']['atoms'][0]['flags'], [False,True,True])
        ids = [site['uid'] for site in opened['state']['atoms']]
        self.assertAlmostEqual(self.post('pair', {'ids':ids})['distance'], .5)
        self.assertEqual(self.post('brillouin')['dimension'], 3)
        self.post('save', {'target':'POSCAR_new'}, status=400)
        outline = self.post('open', {'cell':{**target,'basis':'primitive'}})
        self.assertEqual(outline['scene']['cell'], lattice)
        self.assertEqual(outline['state']['atoms'], [])
        self.assertFalse(outline['editable'])

    def test_input_origin_default_and_saved_centered_view(self):
        from surface_workflow.web.research import _sample
        (self.root/'POSCAR_Cu111').write_bytes(_sample('slab'))
        initial = self.post('open', {'path':'POSCAR_Cu111'})
        self.assertEqual(initial['scene']['frameOrigin'], [0, 0, 0])
        self.assertEqual(self.state['bondOptions']['frameOrigin'], 'input')
        result = self.post('operate', {'action':'add', 'params':dict(
            mode='cartesian', element='P', position=[1,1,1])})
        self.assertEqual(result['scene']['atoms'][-1]['pos'], [1,1,1])
        before = self.post('export')['base64']
        self.post('scene', {'options':{**self.state['bondOptions'], 'frameOrigin':'centered'}})
        self.assertEqual(self.post('export')['base64'],before)
        self.post('close')
        self.post('open', {'path':'POSCAR_Cu111'})
        self.assertEqual(self.state['bondOptions']['frameOrigin'], 'centered')

    def test_crystal_and_display_supercell_are_independent(self):
        from ase.build import bulk
        from ase.io import write

        atoms = bulk('Cu').repeat((2, 3, 1))
        path = self.root/'POSCAR_Cu'
        write(path, atoms, format='vasp', direct=True)
        self.post('open', {'path':path.name})
        info = self.post('crystal')
        self.assertEqual((info['multiplicity'], info['input_atoms'], info['primitive_atoms']), (6, 6, 1))
        bz = self.post('brillouin')
        primitive = self.post('brillouin', {'basis':'primitive'})
        self.assertAlmostEqual(primitive['measure']/bz['measure'], 6)
        self.assertEqual(len(primitive['vertices']), 24)
        self.assertEqual(len(primitive['edges']), 36)
        surface = self.post('brillouin', {'basis':'surface'})
        self.assertEqual(surface['dimension'], 2)
        v, w = surface['reciprocal_vectors']
        self.assertAlmostEqual(sum(x*y for x,y in zip(v, atoms.cell[0])), 2*3.141592653589793)
        self.assertAlmostEqual(sum(x*y for x,y in zip(w, atoms.cell[0])), 0)
        repeated = self.post('scene', {'options':{'show':False,'repeat':[2, 3, 2]}})['scene']
        self.assertEqual((len(repeated['atoms']), repeated['baseCount']), (72, 6))
        self.assertEqual(len({atom['uid'] for atom in repeated['atoms']}), 6)
        self.assertEqual(self.post('crystal'), info)
        self.assertEqual(self.post('brillouin'), bz)
        self.assertEqual(base64.b64decode(self.post('export')['base64']), path.read_bytes())

    def test_cell_previews_poscar_exports_and_zone_share_the_same_basis(self):
        from io import StringIO
        import numpy as np
        from ase.build import bulk
        from ase.io import read, write

        examples = [('Cu', 'bcc', 2.90, False, 2), ('Cu', 'bcc', 2.90, True, 2),
                    ('Cu', 'fcc', 3.60, True, 4), ('NaCl', 'rocksalt', 5.64, False, 4)]
        for symbol, lattice, length, cubic, factor in examples:
            with self.subTest(symbol=symbol, lattice=lattice, cubic=cubic):
                atoms = bulk(symbol, lattice, a=length, cubic=cubic)
                path = self.root / f'POSCAR_{symbol}_{lattice}_{cubic}'
                write(path, atoms, format='vasp', direct=True)
                self.post('open', {'path': path.name})
                original = path.read_bytes()
                info = self.post('crystal')
                self.assertEqual(info['conventional_multiplicity'], factor)
                self.assertEqual(info['multiplicity'], factor if cubic else 1)
                measures = {}
                for basis in ['primitive', 'conventional']:
                    data = self.post('cell-preview', {'basis': basis, 'options': {'show': False, 'repeat': [1, 1, 1]}})
                    rendered = data['scene']
                    export = self.post('cell-export', {'basis': basis})
                    converted = read(StringIO(base64.b64decode(export['base64']).decode('utf-8')), format='vasp')
                    np.testing.assert_allclose(np.asarray(converted.cell), rendered['cell'], atol=1e-10)
                    self.assertEqual(len(converted), rendered['baseCount'])
                    self.assertEqual(len(converted), info[basis+'_atoms'])
                    self.assertEqual(converted.get_chemical_symbols(), [a['elem'] for a in rendered['atoms']])
                    zone = self.post('brillouin', {'basis': basis})
                    np.testing.assert_allclose(converted.cell @ np.array(zone['reciprocal_vectors']).T,
                                               2*np.pi*np.eye(3), atol=1e-9)
                    measures[basis] = zone['measure']
                self.assertAlmostEqual(measures['primitive']/measures['conventional'], factor)
                self.assertEqual(self.post('state')['state']['revision'], 0)
                self.assertEqual(self.post('state')['scene']['repeat'], [1, 1, 1])
                self.assertEqual(base64.b64decode(self.post('export')['base64']), original)
                self.assertEqual(path.read_bytes(), original)
        self.post('cell-preview', {'basis': 'surface'}, status=400)
        self.post('cell-export', {'basis': 'primitive', 'revision': 1}, status=409)

    def test_au_roundtrip_replace_delete_save_and_vasp_copy(self):
        original=(self.root/'POSCAR').read_bytes()
        self.assertEqual(base64.b64decode(self.post('export')['base64']),original)
        self.post('operate',{'action':'replace','ids':['a0000001'],'params':{'element':'Pt'}})
        self.post('operate',{'action':'delete','ids':['a0000002']})
        preview=self.post('export-preview')
        self.assertEqual(preview['report']['counts'],[331,1])
        self.assertIn('Pt',preview['diff'])
        saved=self.post('save',{'target':'slab-edited/POSCAR','ids':['a0000001']})
        data=(self.root/'slab-edited/POSCAR').read_bytes()
        old=PoscarDocument(original,'POSCAR')
        text=data.decode('utf-8-sig')
        self.assertTrue(all(old.originals[uid]['line'] in text for uid in old.original_order if uid!='a0000002'))
        self.assertEqual((self.root/'POSCAR').read_bytes(),original)
        self.assertEqual(next(r['outputAtom'] for r in saved['line_map'] if r['uid']=='a0000001'),332)
        self.assertNotIn('a0000002',[r['uid'] for r in saved['line_map']])
        self.assertEqual(copy_poscar(self.root/'slab-edited/POSCAR',self.root/'vasp').read_bytes(),data)
        # Synthetic fixtures test assembly order, not licensed potentials or DFT.
        from surface_workflow.config import WorkflowConfig
        from surface_workflow.vasp import prepare_vasp_package
        potcars=self.root/'synthetic-potcars'
        for element in ('Au','Pt'):
            folder=potcars/element;folder.mkdir(parents=True)
            (folder/'POTCAR').write_text('TITEL = synthetic '+element+'\nENMAX = 300;\n')
        config=WorkflowConfig(potcar_root=potcars,potcar_pbe_root=potcars,encut_mode='fixed')
        prepare_vasp_package(self.root/'vasp',self.root/'vasp/POSCAR',config,profile='surface_relax',prepare_lsf=False)
        self.assertEqual((self.root/'vasp/POSCAR').read_bytes(),data)
        self.assertEqual((self.root/'vasp/POTCAR').read_text(),''.join((potcars/e/'POTCAR').read_text() for e in ('Au','Pt')))
        self.assertEqual(saved['report']['compatibility']['potcar_order'],['Au','Pt'])
        self.post('operate',{'action':'undo'});self.post('operate',{'action':'undo'})
        self.assertEqual(base64.b64decode(self.post('export')['base64']),original)

    def test_conflicts_keep_draft_and_inputs(self):
        session=self.state['session']
        self.post('operate',{'action':'replace','ids':['a0000001'],'params':{'element':'Pt'}})
        self.post('export',{'revision':0},status=409)
        (self.root/'existing').write_bytes(b'keep')
        self.post('save',{'target':'existing'},status=409)
        self.assertEqual((self.root/'existing').read_bytes(),b'keep')
        self.post('save',{'target':'../outside'},status=409)
        self.post('save',{'target':'.surfacekit-web/secret'},status=409)
        self.post('save',{'target':'POSCAR'},status=409)
        with (self.root/'POSCAR').open('ab') as f:f.write(b'\n')
        self.post('save',{'target':'new/POSCAR'},status=409)
        self.assertEqual(self.post('state')['state']['session'],session)
        self.assertEqual(self.state['atoms'][0]['elem'],'Pt')
        self.assertFalse((self.root/'new/POSCAR').exists())

    def test_auth_project_boundaries_and_complete_large_read(self):
        self.assertEqual(self.client.post(self.prefix+'open',json={'path':'POSCAR'},headers={'Authorization':''}).status_code,401)
        other=self.client.post('/api/projects',json={'name':'other','root':str(self.root)}).json()
        response=self.client.post(f"/api/projects/{other['id']}/structure-editor/state",json={'session':self.state['session'],'revision':0})
        self.assertEqual(response.status_code,400)
        self.post('open',{'path':'../secret'},status=400)
        raw=(b'X'* (2*1024*1024))+b'\n'
        (self.root/'large').write_bytes(raw)
        self.assertEqual(base64.b64decode(files.editor_read(self.root,'large')['data_base64']),raw)
        with patch('surface_workflow.web.files.EDITOR_MAX_BYTES',5):
            with self.assertRaises(ValueError):files.editor_read(self.root,'large')

    def test_md_readonly_and_vasp4_reason(self):
        (self.root/'MD.vasp').write_bytes((self.root/'POSCAR').read_bytes()+b'\nLattice velocities and vectors\n1\n')
        draft=self.post('open',{'path':'MD.vasp'})
        self.assertFalse(draft['editable']);self.assertIn('MD',draft['reason'])
        self.post('operate',{'action':'delete','ids':['a0000001']},status=400)
        self.assertEqual(base64.b64decode(self.post('export')['base64']),(self.root/'MD.vasp').read_bytes())
        data=(self.root/'POSCAR').read_text().splitlines(keepends=True);del data[5]
        (self.root/'old.vasp').write_text(''.join(data))
        draft=self.post('open',{'path':'old.vasp'})
        self.assertFalse(draft['editable']);self.assertIn('VASP 4',draft['reason'])

    def test_pair_overrides_views_and_si_passivation(self):
        raw=base64.b64decode(self.post('export')['base64'])
        pair=self.post('pair',{'ids':['a0000001','a0000002']})
        self.assertEqual(len(pair['shift']),3)
        options={**self.state['bondOptions'],'show':False,'overrides':{'one':{'ids':pair['ids'],'show':True}},'repeat':3}
        scene=self.post('scene',{'options':options,'view':{'material':'Phong'}})['scene']
        self.assertEqual(len(scene['edges']),9)
        self.assertEqual(base64.b64decode(self.post('export')['base64']),raw)
        self.post('view',{'view':{'material':'Phong','camera':{'zoom':2}}})
        self.assertEqual(base64.b64decode(self.post('export')['base64']),raw)
        saved=self.post('save',{'target':'views/POSCAR'})
        self.assertEqual(self.app.state.store.list('structure_editor_view')[0]['view'],{'material':'Phong','camera':{'zoom':2}})
        shutil.copy2(ROOT/'tests/fixtures/editor/POSCAR-Si111',self.root/'Si.vasp')
        self.post('open',{'path':'Si.vasp'})
        old=base64.b64decode(self.post('export')['base64'])
        preview=self.post('passivate-preview',{'params':{'source':'top','species':'H','direction':'tetrahedral','length':1.5,'minimum':.65}})['preview']
        self.assertEqual(len(preview['atoms']),9)
        self.assertEqual(self.state['report']['currentAtoms'],27)
        self.post('operate',{'action':'apply-preview','params':{'token':preview['token']}})
        self.assertEqual(self.state['report']['currentAtoms'],36)
        self.assertEqual(self.state['report']['unchangedPositionRecords'],27)
        self.post('operate',{'action':'undo'})
        self.assertEqual(base64.b64decode(self.post('export')['base64']),old)

    def test_atomic_commit_failure_keeps_target_absent_and_draft_retryable(self):
        with patch('surface_workflow.web.files.os.link',side_effect=OSError('disconnected')):
            self.post('save',{'target':'retry/POSCAR'},status=502)
        self.assertFalse((self.root/'retry/POSCAR').exists())
        self.assertFalse(list((self.root/'retry').glob('.surfacekit-editor-*')))
        self.post('save',{'target':'retry/POSCAR'})


class EditorSSHTests(unittest.IsolatedAsyncioTestCase):
    async def test_real_ssh_read_save_conflicts_disconnect_and_retry(self):
        import asyncssh
        from httpx import AsyncClient,ASGITransport
        class Server(asyncssh.SSHServer):
            def begin_auth(self,username):return False
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'remote';root.mkdir();shutil.copy2(SOURCE,root/'POSCAR')
            key=asyncssh.generate_private_key('ssh-ed25519');disconnect=False
            async def process(proc):
                request=json.loads(await proc.stdin.read())
                if disconnect:proc.channel.abort();return
                request['root']=str(root)
                try:result={'ok':True,'result':await asyncio.to_thread(bridge.dispatch,request)}
                except Exception as exc:result={'ok':False,'error':str(exc)}
                proc.stdout.write(json.dumps(result));proc.exit(0)
            server=await asyncssh.create_server(Server,'127.0.0.1',0,server_host_keys=[key],process_factory=process)
            try:
                app=create_app(Path(tmp)/'state','test')
                profile=app.state.store.put('server',{'host':'127.0.0.1','port':server.get_port(),'username':'test','host_key':key.export_public_key().decode()})
                project=app.state.store.put('project',{'name':'remote','root':'/remote','server_id':profile['id']})
                async with AsyncClient(transport=ASGITransport(app=app),base_url='http://localhost',headers={'Authorization':'Bearer test'}) as client:
                    prefix=f"/api/projects/{project['id']}/structure-editor/"
                    draft=(await client.post(prefix+'open',json={'path':'POSCAR'})).json()['state']
                    payload={'session':draft['session'],'revision':draft['revision']}
                    edit=await client.post(prefix+'operate',json={**payload,'action':'replace','ids':['a0000001'],'params':{'element':'Pt'}})
                    self.assertEqual(edit.status_code,200,edit.text)
                    payload['revision']=edit.json()['state']['revision']
                    edit=await client.post(prefix+'operate',json={**payload,'action':'delete','ids':['a0000002']})
                    self.assertEqual(edit.status_code,200,edit.text)
                    payload['revision']=edit.json()['state']['revision']
                    r=await client.post(prefix+'save',json={**payload,'target':'saved/POSCAR','ids':['a0000001']})
                    self.assertEqual(r.status_code,200,r.text)
                    self.assertEqual(r.json()['report']['counts'],[331,1])
                    self.assertEqual(next(row['outputAtom'] for row in r.json()['line_map'] if row['uid']=='a0000001'),332)
                    self.assertEqual((root/'POSCAR').read_bytes(),SOURCE.read_bytes())
                    self.assertEqual((await client.post(prefix+'save',json={**payload,'target':'saved/POSCAR'})).status_code,409)
                    self.assertEqual((await client.post(prefix+'save',json={**payload,'target':'../outside'})).status_code,409)
                    disconnect=True
                    self.assertEqual((await client.post(prefix+'save',json={**payload,'target':'retry/POSCAR'})).status_code,502)
                    disconnect=False
                    self.assertEqual((await client.post(prefix+'save',json={**payload,'target':'retry/POSCAR'})).status_code,200)
                    with (root/'POSCAR').open('ab') as f:f.write(b'\n')
                    self.assertEqual((await client.post(prefix+'save',json={**payload,'target':'changed/POSCAR'})).status_code,409)
                    self.assertEqual((root/'POSCAR').read_bytes(),SOURCE.read_bytes()+b'\n')
            finally:server.close();await server.wait_closed()


if __name__=='__main__':unittest.main()
