"""Verify v0.1.61 archive integrity and isolate the 05/04 output-filter change."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def functions(data):
    return {n.name:ast.dump(n) for n in ast.parse(data).body if isinstance(n,(ast.FunctionDef,ast.ClassDef))}


def main():
    root=Path(__file__).resolve().parents[1]
    version=(root/'VERSION').read_text().strip()
    archive=root/'releases'/f'surfacekit-linux-deploy-20260926-simatkit-v{version}.zip'
    baseline=root/'releases/surfacekit-linux-deploy-20260925-simatkit-v0.1.60.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==Path(str(archive)+'.sha256').read_text().split()[0]
    prefix='surfacekit/'
    with zipfile.ZipFile(archive) as new,zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before={n for n in old.namelist() if n.startswith(prefix+'surface_workflow/')}
        after={n for n in new.namelist() if n.startswith(prefix+'surface_workflow/')}
        assert not before-after
        assert after-before=={prefix+'surface_workflow/workflows/adsorption_compressed_filter.py'}
        changed={n.removeprefix(prefix) for n in before if old.read(n)!=new.read(n)}
        expected={
            'surface_workflow/interface/menu.py':{'adsorption_menu'},
        }
        assert changed==set(expected)|{'surface_workflow/version.py'},changed
        for name,allowed in expected.items():
            a,b=functions(old.read(prefix+name)),functions(new.read(prefix+name))
            assert a.keys()==b.keys()
            assert {k for k in a if a[k]!=b[k]}==allowed,(name,{k for k in a if a[k]!=b[k]})
        name=prefix+'surface_workflow/interface/menu.py'
        def callbacks(data):
            menu=next(n for n in ast.parse(data).body if isinstance(n,ast.FunctionDef) and n.name=='adsorption_menu')
            return {n.name:ast.dump(n) for n in menu.body if isinstance(n,ast.FunctionDef)}
        a,b=callbacks(old.read(name)),callbacks(new.read(name))
        assert a.keys()==b.keys()
        assert {k for k in a if a[k]!=b[k]}=={'boundary_aware_adsorption'}
        for name in new.namelist():
            parts=Path(name).parts
            assert name.startswith(prefix) and '..' not in parts
            assert not set(parts)&{'__pycache__','.venv','.git','generated','runs','inputs','.swf','0921-test','0829-test'}
            assert not any(p.startswith('diagnostics_') for p in parts)
            assert Path(name).suffix not in {'.pyc','.pyo','.db','.sqlite','.key'}
        assert new.read(prefix+'VERSION').decode().strip()==version
        assert tomllib.loads(new.read(prefix+'pyproject.toml').decode())['project']['version']==version
        with tempfile.TemporaryDirectory(prefix='compressed_release_') as tmp:
            new.extractall(tmp);extracted=Path(tmp)/'surfacekit'
            env=dict(os.environ);env.pop('PYTHONPATH',None)
            code=('from pathlib import Path; import surface_workflow; '
                  'from surface_workflow.workflows.adsorption_compressed_filter import filter_compressed_preview; '
                  'from surface_workflow.interface.menu import adsorption_menu; '
                  f'assert surface_workflow.__version__=={version!r}; '
                  'assert Path(surface_workflow.__file__).resolve().parent.parent==Path.cwd()')
            subprocess.run([sys.executable,'-B','-c',code],cwd=extracted,env=env,check=True)
            result=subprocess.run([sys.executable,'-B','-m','surface_workflow','--version'],cwd=extracted,
                                  env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print('PASS: ZIP SHA/CRC, clean extraction/import/CLI/version, exclusions and 05 adsorption-only source scope.')


if __name__=='__main__': main()
