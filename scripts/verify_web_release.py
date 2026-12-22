"""CRC, source scope, runtime exclusions and isolated extracted web package smoke."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import zipfile


def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--baseline',type=Path,required=True);p.add_argument('--report',type=Path,required=True)
    args=p.parse_args();digest=hashlib.sha256(args.archive.read_bytes()).hexdigest()
    assert Path(str(args.archive)+'.sha256').read_text(encoding='utf-8').split()[0]==digest
    with zipfile.ZipFile(args.archive) as z,zipfile.ZipFile(args.baseline) as old:
        assert z.testzip() is None
        names=z.namelist()
        for name in names:
            path=Path(name)
            assert name.startswith('surfacekit/') and '..' not in path.parts
            assert not set(path.parts)&{'node_modules','__pycache__','.surfacekit-web','.venv','.swf','.git','.tools'}
            assert path.suffix not in {'.pyc','.db','.sqlite','.pkl','.pem','.key','.lnk'}
            assert path.name not in {'POTCAR','.env','credentials.json'}
        changed=[]
        for name in old.namelist():
            if name.startswith('surfacekit/surface_workflow/'):
                if name.startswith('surfacekit/surface_workflow/web/static/'):
                    continue  # Frontend rebuilds replace content-addressed assets.
                assert name in names,name
                if z.read(name)!=old.read(name):changed.append(name.removeprefix('surfacekit/'))
        assert set(changed)<={'surface_workflow/cli.py','surface_workflow/version.py'},changed
        version=z.read('surfacekit/VERSION').decode().strip()
        for name in ('README_WEB.md','requirements-web.txt','web/package-lock.json','web/src/main.tsx',
                     'surface_workflow/web/static/index.html','tests/test_web_workbench.py'):
            assert 'surfacekit/'+name in names,name
        if version=='0.1.70':
            for name in ('Open_SurfaceKit_Web.vbs','Open_SurfaceKit_Web.cmd','Stop_SurfaceKit_Web.vbs',
                         'Create_Desktop_Shortcut.cmd','surface_workflow/web/desktop.py',
                         'scripts/launch_web.pyw','docs/web_workbench/surfacekit.ico'):
                assert 'surfacekit/'+name in names,name
        with tempfile.TemporaryDirectory(prefix='surfacekit_web_release_') as tmp:
            z.extractall(tmp);root=Path(tmp)/'surfacekit'
            code="""import json,tempfile
from pathlib import Path
from fastapi.testclient import TestClient
from surface_workflow.web.app import create_app
from surface_workflow.version import __version__
with tempfile.TemporaryDirectory() as state:
 app=create_app(state,'test')
 client=TestClient(app,base_url='http://localhost',headers={'Authorization':'Bearer test'})
 assert client.get('/').status_code==200
 catalog=client.get('/api/catalog').json()
 assert len(catalog['operations'])==69
 assert __version__==__EXPECTED_VERSION__
 import surface_workflow
 assert Path(surface_workflow.__file__).resolve().is_relative_to(Path.cwd())
 print(json.dumps({'version':__version__,'operations':69,'frontend':'passed','isolated_import':str(surface_workflow.__file__)}))
""".replace('__EXPECTED_VERSION__',repr(version))
            result=subprocess.run([sys.executable,'-B','-c',code],cwd=root,capture_output=True,text=True,check=True)
            smoke=json.loads(result.stdout)
    report={'archive':str(args.archive),'sha256':digest,'zip_crc':'passed','entry_count':len(names),
            'runtime_and_credentials_excluded':True,'existing_package_changes':changed,'isolated_smoke':smoke}
    args.report.parent.mkdir(parents=True,exist_ok=True);args.report.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
