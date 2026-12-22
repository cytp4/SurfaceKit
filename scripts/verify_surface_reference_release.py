"""09->05 external-reference-only release scope and extraction checks."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def main():
    root = Path(__file__).resolve().parents[1]
    version = (root/"VERSION").read_text().strip()
    archive = root/"releases"/f"surfacekit-linux-deploy-20260926-simatkit-v{version}.zip"
    baseline = root/"releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.64.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == Path(str(archive)+".sha256").read_text().split()[0]
    prefix = "surfacekit/"
    with zipfile.ZipFile(archive) as new, zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        names = {n for n in old.namelist() if n.startswith(prefix+"surface_workflow/")}
        assert names == {n for n in new.namelist() if n.startswith(prefix+"surface_workflow/")}
        assert {n for n in names if new.read(n)!=old.read(n)} == {
            prefix+"surface_workflow/interface/surface_thermodynamics_menu.py",
            prefix+"surface_workflow/version.py"}
        assert new.read(prefix+"VERSION").decode().strip()==version
        assert tomllib.loads(new.read(prefix+"pyproject.toml").decode())["project"]["version"]==version
        for name in new.namelist():
            assert name.startswith(prefix) and ".." not in Path(name).parts
            assert not set(Path(name).parts)&{"__pycache__",".venv",".git","generated","runs","inputs",".swf"}
        with tempfile.TemporaryDirectory(prefix="surface_reference_release_") as temporary:
            new.extractall(temporary)
            folder = Path(temporary)/"surfacekit"
            env = dict(os.environ); env.pop("PYTHONPATH",None)
            subprocess.run([sys.executable,"-B","-c",
                "import surface_workflow; from surface_workflow.interface.surface_thermodynamics_menu import resolve_reference_path; "
                f"assert surface_workflow.__version__=={version!r}"],cwd=folder,env=env,check=True)
            result = subprocess.run([sys.executable,"-B","-m","surface_workflow","--version"],
                cwd=folder,env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print("PASS: only 09->05 reference menu + version changed; SHA/CRC, extracted import, CLI/version.")


if __name__ == "__main__":
    main()
