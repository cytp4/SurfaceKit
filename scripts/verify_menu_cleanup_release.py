"""Verify menu-only v0.1.62 release and retention of runtime legacy resources."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def main():
    root=Path(__file__).resolve().parents[1]
    version=(root/'VERSION').read_text().strip()
    archive=root/'releases'/f'surfacekit-linux-deploy-20260926-simatkit-v{version}.zip'
    baseline=root/'releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.61.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==Path(str(archive)+'.sha256').read_text().split()[0]
    prefix='surfacekit/'
    with zipfile.ZipFile(archive) as new,zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before={n for n in old.namelist() if n.startswith(prefix+'surface_workflow/')}
        after={n for n in new.namelist() if n.startswith(prefix+'surface_workflow/')}
        assert before==after
        assert {n.removeprefix(prefix) for n in before if old.read(n)!=new.read(n)}=={
            'surface_workflow/interface/menu.py','surface_workflow/version.py'}
        name=prefix+'surface_workflow/interface/menu.py'
        def definitions(data):
            return {n.name:ast.dump(n) for n in ast.parse(data).body if isinstance(n,(ast.FunctionDef,ast.ClassDef))}
        a,b=definitions(old.read(name)),definitions(new.read(name))
        assert a.keys()==b.keys()
        assert {k for k in a if a[k]!=b[k]}=={'main_menu','results_menu'}
        for name in old.namelist():
            if name.count('/')==1 and name.endswith('.py'):
                assert old.read(name)==new.read(name),name
        for name in new.namelist():
            parts=Path(name).parts
            assert name.startswith(prefix) and '..' not in parts
            assert not set(parts)&{'__pycache__','.venv','.git','generated','runs','inputs','.swf','0921-test','0829-test'}
            assert not any(p.startswith('diagnostics_') for p in parts)
        assert new.read(prefix+'VERSION').decode().strip()==version
        assert tomllib.loads(new.read(prefix+'pyproject.toml').decode())['project']['version']==version
        with tempfile.TemporaryDirectory(prefix='menu_release_') as tmp:
            new.extractall(tmp); folder=Path(tmp)/'surfacekit'
            env=dict(os.environ);env.pop('PYTHONPATH',None)
            code=('import surface_workflow; from surface_workflow.interface.menu import main_menu, results_menu; '
                  'from surface_workflow.legacy import inventory; '
                  f'assert surface_workflow.__version__=={version!r}; assert inventory(None)')
            subprocess.run([sys.executable,'-B','-c',code],cwd=folder,env=env,check=True)
            result=subprocess.run([sys.executable,'-B','-m','surface_workflow','--version'],cwd=folder,
                env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print('PASS: menu-only application diff, legacy retention, ZIP SHA/CRC, extraction/import/CLI/version.')


if __name__=='__main__':main()
