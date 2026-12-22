"""Check scoped 09->05 reporting release, extraction, versions and CLI."""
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
    version=(root/"VERSION").read_text().strip()
    archive=root/"releases"/f"surfacekit-linux-deploy-20260926-simatkit-v{version}.zip"
    baseline=root/"releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.65.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==Path(str(archive)+".sha256").read_text().split()[0]
    prefix="surfacekit/"
    with zipfile.ZipFile(archive) as new,zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before={n for n in old.namelist() if n.startswith(prefix+"surface_workflow/")}
        after={n for n in new.namelist() if n.startswith(prefix+"surface_workflow/")}
        assert not before-after
        assert after-before=={prefix+"surface_workflow/workflows/surface_energy_reporting.py"}
        assert {n.removeprefix(prefix) for n in before if old.read(n)!=new.read(n)}=={
            "surface_workflow/interface/surface_thermodynamics_menu.py",
            "surface_workflow/workflows/binary_surface_thermodynamics.py",
            "surface_workflow/workflows/surface_thermodynamics.py","surface_workflow/version.py"}
        assert new.read(prefix+"VERSION").decode().strip()==version
        assert tomllib.loads(new.read(prefix+"pyproject.toml").decode())["project"]["version"]==version
        for name in new.namelist():
            assert name.startswith(prefix) and ".." not in Path(name).parts
            assert not set(Path(name).parts)&{"__pycache__",".venv",".git","generated","runs","inputs",".swf"}
        with tempfile.TemporaryDirectory(prefix="surface_reporting_release_") as temp:
            new.extractall(temp); folder=Path(temp)/"surfacekit"
            env=dict(os.environ);env.pop("PYTHONPATH",None)
            subprocess.run([sys.executable,"-B","-c",
                "import surface_workflow; from surface_workflow.workflows.surface_energy_reporting import inspect_analysis_result; "
                "from surface_workflow.interface.surface_thermodynamics_menu import browse_candidate_records; "
                f"assert surface_workflow.__version__=={version!r}"],cwd=folder,env=env,check=True)
            result=subprocess.run([sys.executable,"-B","-m","surface_workflow","--version"],cwd=folder,
                env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print("PASS: 09->05-only application changes; SHA/CRC, extracted import and CLI/version consistency.")


if __name__=="__main__": main()
