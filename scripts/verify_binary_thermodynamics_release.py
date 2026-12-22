"""Scoped v0.1.64 release audit; no user calculations or archive libraries are changed."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def defs(data):
    return {n.name: ast.dump(n) for n in ast.parse(data).body if isinstance(n, (ast.FunctionDef, ast.ClassDef))}


def main():
    root = Path(__file__).resolve().parents[1]
    version = (root / "VERSION").read_text().strip()
    path = root / "releases" / f"surfacekit-linux-deploy-20260926-simatkit-v{version}.zip"
    baseline = root / "releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.63.zip"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == Path(str(path)+".sha256").read_text().split()[0]
    prefix = "surfacekit/"
    with zipfile.ZipFile(path) as new, zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before = {n for n in old.namelist() if n.startswith(prefix+"surface_workflow/")}
        after = {n for n in new.namelist() if n.startswith(prefix+"surface_workflow/")}
        assert not before-after
        assert after-before == {prefix+"surface_workflow/workflows/binary_surface_thermodynamics.py",
                                prefix+"surface_workflow/interface/surface_thermodynamics_menu.py"}
        assert {n for n in before if old.read(n)!=new.read(n)} == {
            prefix+"surface_workflow/interface/menu.py", prefix+"surface_workflow/version.py"}
        a, b = (defs(z.read(prefix+"surface_workflow/interface/menu.py")) for z in (old,new))
        assert a.keys() == b.keys()
        assert {k for k in a if a[k]!=b[k]} == {"bulk_menu","results_menu"}
        # Bulk is label-only; only 09->05 callback changes in the results menu.
        old_menu = old.read(prefix+"surface_workflow/interface/menu.py").decode().replace(
            '"Export optimized bulk POSCARs to inputs/bulk"',
            '"Export optimized bulk to inputs/bulk and opt_bulk library"')
        assert defs(old_menu)["bulk_menu"] == b["bulk_menu"]
        def nested(data):
            menu = next(n for n in ast.parse(data).body if isinstance(n,ast.FunctionDef) and n.name=="results_menu")
            return {n.name:ast.dump(n) for n in menu.body if isinstance(n,ast.FunctionDef)}
        c,d = (nested(z.read(prefix+"surface_workflow/interface/menu.py")) for z in (old,new))
        assert c.keys()==d.keys()
        assert {k for k in c if c[k]!=d[k]} == {"analyze_adsorption_and_surface_energies"}
        for name in new.namelist():
            parts = Path(name).parts
            assert name.startswith(prefix) and ".." not in parts
            assert not set(parts)&{"__pycache__",".venv",".git","generated","runs","inputs",".swf"}
        assert new.read(prefix+"VERSION").decode().strip()==version
        assert tomllib.loads(new.read(prefix+"pyproject.toml").decode())["project"]["version"]==version
        with tempfile.TemporaryDirectory(prefix="binary_thermo_release_") as temporary:
            new.extractall(temporary)
            folder = Path(temporary)/"surfacekit"
            env = dict(os.environ); env.pop("PYTHONPATH",None)
            code = ("import surface_workflow; from surface_workflow.workflows.binary_surface_thermodynamics import binary_limits; "
                    "from surface_workflow.interface.surface_thermodynamics_menu import run_surface_thermodynamics_menu; "
                    f"assert surface_workflow.__version__=={version!r}")
            subprocess.run([sys.executable,"-B","-c",code],cwd=folder,env=env,check=True)
            result = subprocess.run([sys.executable,"-B","-m","surface_workflow","--version"],
                                    cwd=folder,env=env,check=True,capture_output=True,text=True)
            assert version in result.stdout
    print("PASS: 09->05-only implementation + bulk label-only diff; SHA/CRC, extraction, import, CLI/version.")


if __name__ == "__main__":
    main()
