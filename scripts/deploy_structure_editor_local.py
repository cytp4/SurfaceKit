"""Start and verify this checkout's owned desktop workbench; preserve user data."""
from pathlib import Path
import json
import shutil
import sys
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import httpx
from surface_workflow.web import desktop
from surface_workflow.web.storage import Store


def main():
    root=Path(__file__).resolve().parents[1]
    state_dir=root/'.surfacekit-web'
    store=Store(state_dir)
    before={kind:{r['id'] for r in store.list(kind)} for kind in ('project','server','conversation')}
    current=desktop.read_state(state_dir)
    if current and desktop.is_own_instance(current):
        raise RuntimeError('An owned service is already running; reconcile its active work before restarting it.')
    with patch.object(desktop.sys,'executable',str(Path(sys.executable).with_name('pythonw.exe'))):
        state,_=desktop.open_workbench(root,open_browser=False)
    token=desktop.protect(state['protected_token'],decrypt=True)
    demo=root/'diagnostics_20261125/editor/local_demo'
    demo.mkdir(parents=True,exist_ok=True)
    for source,target in [(root/'0921-test/POSCAR',demo/'POSCAR'),
                          (root/'tests/fixtures/editor/POSCAR-Si111',demo/'Si.vasp')]:
        if not target.exists():shutil.copy2(source,target)
    url=f"http://127.0.0.1:{state['port']}"
    with httpx.Client(base_url=url,headers={'Authorization':'Bearer '+token},trust_env=False) as client:
        projects=client.get('/api/projects').json()
        project=next((p for p in projects if not p.get('server_id') and Path(p['root'])==demo),None)
        if not project:
            result=client.post('/api/projects',json={'name':'WEAS＋ASE 编辑示例','root':str(demo)})
            result.raise_for_status();project=result.json()
        draft=client.post(f"/api/projects/{project['id']}/structure-editor/open",json={'path':'POSCAR'})
        draft.raise_for_status();draft=draft.json()['state']
        payload={'session':draft['session'],'revision':draft['revision']}
        result=client.post(f"/api/projects/{project['id']}/structure-editor/export",json=payload)
        result.raise_for_status();assert result.json()['report']['byteIdentical']
        result=client.post(f"/api/projects/{project['id']}/structure-editor/close",json=payload);result.raise_for_status()
        for path in ('/structure-editor/editor.html','/structure-editor/editor-frame.html',
                     '/structure-editor/vendor/weas/dist/index.mjs'):
            result=client.get(path);result.raise_for_status()
            assert result.headers['X-Frame-Options']=='SAMEORIGIN'
        assert all(before[k]<={r['id'] for r in store.list(k)} for k in before)
        assert len(client.get('/api/catalog').json()['operations'])==69
    desktop.open_workbench(root,open_browser=True)
    report={'desktop_service':'running','port':state['port'],'editor_api':'passed',
            'source_byte_identical':True,'existing_records_preserved':True,
            'operation_count':69,'demo':str(demo),'browser_opened':True}
    (demo.parent/'deployment.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
