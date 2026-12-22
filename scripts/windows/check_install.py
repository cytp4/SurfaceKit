"""Smoke-test the private runtime before the installer publishes shortcuts."""
import os
import sys
from importlib.metadata import version
from pathlib import Path

root = Path(__file__).resolve().parents[1]
assert sys.flags.isolated and all(Path(p).resolve().is_relative_to(root) for p in sys.path), sys.path
for line in (root / "dependencies.txt").read_text().splitlines()[1:]:
    name, expected = line.split("==")
    assert version(name) == expected, name
os.environ["MPLBACKEND"] = "Agg"
import tkinter
import sqlite3
import ssl
import asyncssh
import bcrypt
import keyring
import httpx
import uvicorn
import fastapi
from ase.build import fcc111
from mp_api.client import MPRester
from pymatgen.core import Structure
from scipy import optimize
import matplotlib.pyplot
from surface_workflow.web import desktop
from surface_workflow.web.catalog import GROUPS, ROWS, spec
from surface_workflow.web.bridge import dispatch
from surface_workflow.legacy import inventory

assert tkinter.Tcl().eval("info patchlevel")
assert len(fcc111("Cu", (2, 2, 4), a=3.6, vacuum=10)) == 16
assert keyring.get_keyring().priority > 0
assert len(GROUPS) == 9
assert all(row["exists"] == "True" for row in inventory(None))
assert (root / "surface_workflow/web/static/structure-editor/editor-frame.html").is_file()
assert dispatch({"action": "capabilities", "root": str(root)})["structure_editor_io"]
assert desktop.protect(desktop.protect("check"), decrypt=True) == "check"
print(len(GROUPS), len([spec(row[0]) for row in ROWS if row[0] != "surface_summary"]))
