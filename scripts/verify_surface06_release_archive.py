"""Read-only release/source-scope checks plus an isolated Surface-06 import smoke."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--report',type=Path)
    parser.add_argument('--fixture',type=Path,default=Path('0921-test/POSCAR'))
    args=parser.parse_args()
    digest=hashlib.sha256(args.archive.read_bytes()).hexdigest()
    assert Path(str(args.archive)+'.sha256').read_text(encoding='utf-8').split()[0]==digest
    with zipfile.ZipFile(args.archive) as archive:
        assert archive.testzip() is None
        names=archive.namelist()
        forbidden=[]
        for name in names:
            path=Path(name)
            assert name.startswith('surfacekit/') and '..' not in path.parts
            if (set(path.parts)&{'__pycache__','.pytest_cache','.venv','.git','.swf','node_modules','0921-test','0829-test','examples'}
                    or any(p.startswith('diagnostics_') for p in path.parts)
                    or path.suffix.lower() in {'.pyc','.pyo','.db','.sqlite','.sqlite3','.pem','.key','.aux','.log','.out','.toc'}
                    or path.name.lower() in {'.env','credentials.json','credentials','id_rsa','id_ed25519','potcar','vasp.lsf'}):
                forbidden.append(name)
        assert not forbidden,forbidden
        # Inspect common literal credential formats; example placeholders and
        # environment-variable names are not secrets.
        for name in names:
            if Path(name).suffix in {'.py','.toml','.json','.md','.sh','.ps1'}:
                data=archive.read(name).decode('utf-8',errors='replace')
                assert not re.search(r'\b(?:sk-[A-Za-z0-9]{32,}|ghp_[A-Za-z0-9]{36}|AKIA[A-Z0-9]{16})\b|-----BEGIN (?:RSA |OPENSSH )?PRIVATE KEY-----',data),name
        assert archive.read('surfacekit/VERSION').decode().strip()=='0.1.55'
        changed=[]
        if args.baseline:
            allowed={'surface_workflow/cli.py','surface_workflow/interface/menu.py','surface_workflow/version.py',
                     'surface_workflow/workflows/surface_triangle_contraction.py'}
            with zipfile.ZipFile(args.baseline) as baseline:
                for name in baseline.namelist():
                    relative=name.removeprefix('surfacekit/')
                    if relative.startswith('surface_workflow/') and name in names and baseline.read(name)!=archive.read(name):
                        changed.append(relative)
                assert set(changed)<=allowed,changed
                for name in names:
                    relative=name.removeprefix('surfacekit/')
                    if relative.startswith('surface_workflow/') and name not in baseline.namelist():
                        assert relative=='surface_workflow/workflows/surface_triangle_flexible.py',relative
        with tempfile.TemporaryDirectory(prefix='surface06_release_') as tmp:
            archive.extractall(tmp)
            root=Path(tmp)/'surfacekit'
            check=subprocess.run([sys.executable,'-B','-c',
                "import json; from pathlib import Path; from surface_workflow.version import __version__; "
                "from pymatgen.io.vasp import Poscar; "
                "from surface_workflow.workflows.surface_triangle_contraction import surface_c3_triangle_contraction_candidates as search; "
                "assert __version__=='0.1.55'; "
                f"s=Poscar.from_file({str(args.fixture.resolve())!r}).structure; "
                "e=search(s,center_atom=111,edge_atom_count=8,compression_fractions=(.02,)); "
                "assert len(e.accepted)==1; assert e.accepted[0].outer_edge_atom_count==11; "
                "f=search(s,center_atom=111,edge_atom_count=8,compression_fractions=(.02,),construction_mode='flexible_triangle_channels',outer_edge_atom_count=8,max_corner_atoms=0,max_decoration_trials=50); "
                "assert len(f.accepted)>1; "
                "import inspect; from surface_workflow.interface import menu; assert \"construction, width, symmetry, corner_tolerance = 'flexible_triangle_channels'\" in inspect.getsource(menu.surface_menu); "
                "print(json.dumps(dict(version=__version__,import_path=str(Path(__import__('surface_workflow').__file__).resolve()),accepted=len(e.accepted),atoms=len(e.accepted[0].structure),flexible_accepted=len(f.accepted))))"],
                cwd=root,capture_output=True,text=True,check=True)
            smoke=json.loads(check.stdout)
            assert str(root.resolve()) in smoke['import_path']
            help_=subprocess.run([sys.executable,'-B','-m','surface_workflow','surface','triangle-contraction-slip','--help'],
                cwd=root,capture_output=True,text=True,check=True).stdout
            for option in ('flexible_triangle_channels','--edge-row-lengths','--max-net-added-atoms','--max-corner-atoms','--max-decoration-trials','--max-output-structures'):
                assert option in help_,option
    report=dict(archive=str(args.archive),sha256=digest,zip_crc='passed',entry_count=len(names),
        cache_environment_database_credential_exclusions='passed',changed_existing_functional_files=changed,
        isolated_package_smoke=smoke,scope='only Surface 06 executed; no other workflow tests')
    if args.report:
        args.report.parent.mkdir(parents=True,exist_ok=True)
        args.report.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__': main()
