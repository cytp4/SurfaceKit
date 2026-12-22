"""v0.1.59 scoped source comparison and clean archive/import validation."""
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
    return {n.name:ast.dump(n) for n in ast.parse(data).body
            if isinstance(n,(ast.FunctionDef,ast.ClassDef))}


def main():
    root=Path(__file__).resolve().parents[1]
    version=(root/'VERSION').read_text().strip()
    archive=root/'releases'/f'surfacekit-linux-deploy-20260925-simatkit-v{version}.zip'
    baseline=root/'releases/surfacekit-linux-deploy-20260925-simatkit-v0.1.58.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==Path(str(archive)+'.sha256').read_text().split()[0]
    prefix='surfacekit/'
    with zipfile.ZipFile(archive) as new,zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before={n for n in old.namelist() if n.startswith(prefix+'surface_workflow/')}
        after={n for n in new.namelist() if n.startswith(prefix+'surface_workflow/')}
        assert not before-after
        assert after==before
        changed={n.removeprefix(prefix) for n in before & after if old.read(n)!=new.read(n)}
        assert changed=={'surface_workflow/workflows/adsorption.py','surface_workflow/interface/menu.py',
                         'surface_workflow/version.py','surface_workflow/workflows/adsorption_coordinated.py',
                         'surface_workflow/workflows/adsorption_boundary_batch.py'},changed
        name=prefix+'surface_workflow/workflows/adsorption.py'
        a,b=definitions(old.read(name)),definitions(new.read(name))
        assert a.keys()==b.keys()
        assert {k for k in a if a[k]!=b[k]}=={'generate_boundary_aware_adsorption'}
        name=prefix+'surface_workflow/interface/menu.py'
        a,b=definitions(old.read(name)),definitions(new.read(name))
        assert a.keys()==b.keys()
        assert {k for k in a if a[k]!=b[k]}=={'adsorption_menu'}
        # Within 05, only the nested 03 callback may change.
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
        with tempfile.TemporaryDirectory(prefix='boundary_release_') as tmp:
            new.extractall(tmp);extracted=Path(tmp)/'surfacekit'
            env=dict(os.environ);env.pop('PYTHONPATH',None)
            code=('from pathlib import Path; import surface_workflow; '
                  'from surface_workflow.workflows.adsorption_coordinated import maximal_feasible_subsets; '
                  'from surface_workflow.workflows.adsorption_boundary_batch import parse_candidate_selection; '
                  'from surface_workflow.interface.menu import adsorption_menu; '
                  'assert parse_candidate_selection("1,3-5",5)==[0,2,3,4]; '
                  f'assert surface_workflow.__version__=={version!r}; '
                  'assert Path(surface_workflow.__file__).resolve().parent.parent==Path.cwd()')
            subprocess.run([sys.executable,'-B','-c',code],cwd=extracted,env=env,check=True)
            for args in (['--version'],['adsorption','boundary-aware','--help']):
                result=subprocess.run([sys.executable,'-B','-m','surface_workflow',*args],
                    cwd=extracted,env=env,check=True,capture_output=True,text=True)
                if args==['--version']:assert version in result.stdout
    print('PASS: ZIP CRC/SHA, versions, clean imports/CLI, runtime exclusions.')
    print('Scope: only 05->03 generator/menu callback and its helpers; all other package functions unchanged.')


if __name__=='__main__':main()
