"""Scoped archive/export release validation; does not write the home library."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def definitions(data):
    return {n.name:ast.dump(n) for n in ast.parse(data).body if isinstance(n,(ast.FunctionDef,ast.ClassDef))}


def main():
    root=Path(__file__).resolve().parents[1]; version=(root/'VERSION').read_text().strip()
    archive=root/'releases'/f'surfacekit-linux-deploy-20260926-simatkit-v{version}.zip'
    baseline=root/'releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.62.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==Path(str(archive)+'.sha256').read_text().split()[0]
    prefix='surfacekit/'
    with zipfile.ZipFile(archive) as new,zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before={n for n in old.namelist() if n.startswith(prefix+'surface_workflow/')}
        after={n for n in new.namelist() if n.startswith(prefix+'surface_workflow/')}
        assert not before-after
        assert after-before=={prefix+'surface_workflow/workflows/bulk_archive.py'}
        expected={'surface_workflow/workflows/bulk.py':{'export_optimized_bulk_to_inputs'},
                  'surface_workflow/interface/menu.py':{'bulk_menu'}}
        assert {n.removeprefix(prefix) for n in before if old.read(n)!=new.read(n)}==set(expected)|{'surface_workflow/version.py'}
        for name,allowed in expected.items():
            a,b=definitions(old.read(prefix+name)),definitions(new.read(prefix+name))
            assert a.keys()==b.keys()
            assert {k for k in a if a[k]!=b[k]}==allowed
        name=prefix+'surface_workflow/interface/menu.py'
        def callbacks(data):
            menu=next(n for n in ast.parse(data).body if isinstance(n,ast.FunctionDef) and n.name=='bulk_menu')
            return {n.name:ast.dump(n) for n in menu.body if isinstance(n,ast.FunctionDef)}
        a,b=callbacks(old.read(name)),callbacks(new.read(name))
        assert a.keys()==b.keys()
        assert {k for k in a if a[k]!=b[k]}=={'export_optimized_inputs','print_optimized_bulk_export_summary'}
        for name in new.namelist():
            parts=Path(name).parts
            assert name.startswith(prefix) and '..' not in parts
            assert not set(parts)&{'__pycache__','.venv','.git','generated','runs','inputs','.swf','0921-test','0829-test'}
            assert not any(p.startswith('diagnostics_') for p in parts)
        assert new.read(prefix+'VERSION').decode().strip()==version
        assert tomllib.loads(new.read(prefix+'pyproject.toml').decode())['project']['version']==version
        with tempfile.TemporaryDirectory(prefix='bulk_archive_release_') as tmp:
            new.extractall(tmp); folder=Path(tmp)/'surfacekit'
            env=dict(os.environ);env.pop('PYTHONPATH',None)
            code=('import surface_workflow; from surface_workflow.workflows.bulk_archive import calculation_encut; '
                  'from surface_workflow.interface.menu import bulk_menu; '
                  f'assert surface_workflow.__version__=={version!r}')
            subprocess.run([sys.executable,'-B','-c',code],cwd=folder,env=env,check=True)
            result=subprocess.run([sys.executable,'-B','-m','surface_workflow','--version'],cwd=folder,
                                  env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print('PASS: bulk export-only diff, ZIP SHA/CRC, clean extraction/import/CLI/version.')


if __name__=='__main__':main()
