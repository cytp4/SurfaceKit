"""No cluster, no existing research directory, no external services."""
import base64
import hashlib

from fastapi.testclient import TestClient
import pytest

from surface_workflow.web.app import create_app
from surface_workflow.web.crystal_builder import build_crystal, CrystalInput
from surface_workflow.web.materials import materials
from surface_workflow.web.research import research


def test_desk_isolated_sessions(tmp_path):
    app = create_app(tmp_path, 'test')
    with TestClient(app, base_url='http://localhost', headers={'Authorization': 'Bearer test'}) as c:
        path = '/api/studio/offline/materials'
        editor = '/api/projects/offline/structure-editor/'
        src = build_crystal(CrystalInput(lattice='fcc', element='Ag', a=4.1))
        preview = c.post(path, json=dict(action='preview', source=src)).json()
        request = dict(action='editor_copy', source=src, base_digest=preview['structure'])
        assert c.post(path, json={**request, 'base_digest':'0'*64}).status_code == 400
        a, b = [c.post(path, json=request).json()['state'] for _ in range(2)]
        assert a['session'] != b['session']
        op = dict(action='replace', ids=['a0000001'], params={'element':'P'})
        edit = c.post(editor+'operate', json={**a, **op}).json()['state']
        assert c.post(editor+'export', json=a).status_code == 409
        a['revision'] = edit['revision']
        assert c.post(editor+'save', json={**a, 'target':'test/POSCAR'}).status_code == 400
        assert c.post(editor+'export', json=a).json()['base64'] != src['data']
        assert c.post(editor+'export', json=b).json()['base64'] == src['data']
        assert c.post(path, json=dict(action='catalog')).json()['projects'] == []
        assert c.post(editor+'close',json=a).json()['closed']
        assert c.post(editor+'state',json=a).status_code == 400


def test_keep_settings_but_not_computed_results(tmp_path):
    def material(action, **kw):
        return materials(tmp_path, dict(action=action, **kw))

    source = dict(kind='sample', sample='ag_bulk')
    digest = material('preview',source=source)['digest']
    original = material('create',source=source,digest=digest,name='Ag',project_name='test')
    settings = dict(auto=False, values=dict(encut=525), locks=['encut'], thresholds=dict(encut=1,kpoints=2))
    research(tmp_path,dict(action='parameters',target=original['changed'],expected=1,settings=settings))
    src = dict(kind='version',id=original['changed'],version=2)
    before = material('preview',source=src)
    copy = material('editor_copy',source=src,base_digest=before['structure'])
    assert hashlib.sha256(base64.b64decode(copy['data'])).hexdigest()==before['structure']
    changed = build_crystal(CrystalInput(lattice='bcc',element='Ag',a=4.5))
    edit = dict(source=src, edited=changed['data'], base_digest=before['structure'])
    with pytest.raises(ValueError,match='编辑来源'):
        material('preview',**{**edit,'base_digest':'0'*64})
    info = material('preview',**edit)
    assert info['atoms']==2 and info['settings']['locks']==['encut']
    assert info['settings']['values']['encut']==525
    assert info['trace']['edited_from']==before['structure']
    with pytest.raises(ValueError,match='变化'):
        material('create',**edit,digest=before['digest'],name='New',project_name='Other')
    first = material('save',**edit,digest=info['digest'],name='modified')
    second = dict(source=dict(kind='personal',id=first['changed']),base_digest=info['structure'],
                  edited=copy['data'])
    edited_again = material('preview',**second)
    new = material('save',**second,digest=edited_again['digest'],name='edited again')
    saved = dict(kind='personal',id=new['changed'])
    preview = material('preview',source=saved)
    task = material('create',source=saved,digest=preview['digest'],name='separate',project_name='another')
    rows = research(tmp_path,dict(action='list'))['records']
    version, = next(t for t in rows if t['id']==task['changed'])['versions']
    assert version['settings']['locks']==['encut']
    assert not version['reference'] and not version['surface_point'] and not version.get('calculation')
    assert material('preview',source=src)['structure']==before['structure']
    assert material('preview',source=second['source'])['structure']==info['structure']
