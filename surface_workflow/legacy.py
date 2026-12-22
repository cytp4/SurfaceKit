from __future__ import annotations

import hashlib
import sys
from pathlib import Path


LEGACY_SCRIPTS = {
    "mp_download": "mp-elements_readable_summary.py",
    "job_info": "job_info_analyzer_fixed.py",
    "bulk_scan": "bulk_vasp_symm_scan_modified_v4_scale3.py",
    "bulk_analyze": "lattice_opt_workflow_menu_input_checked_v3_preserve_primitive_basis.py",
    "surface_build": "surface_slabs.py",
    "cluster_generate": "clusters_generic.py",
    "surface_symmetry": "surface_symmetry_workflow_special4_fixed_v4.py",
    "adsorption_generate": "surface_symmetry_adsorption_v15.py",
}


def runtime_resource_root() -> Path:
    """Return the root containing bundled legacy scripts and package data."""
    if hasattr(sys, "_MEIPASS"):
        return Path(getattr(sys, "_MEIPASS"))
    return Path(__file__).resolve().parents[1]


def script_hash(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inventory(root: str | Path | None = ".") -> list[dict[str, str]]:
    base = runtime_resource_root() if root is None else Path(root)
    rows: list[dict[str, str]] = []
    for name, rel in LEGACY_SCRIPTS.items():
        path = base / rel
        rows.append(
            {
                "name": name,
                "path": rel,
                "exists": str(path.exists()),
                "sha256": script_hash(path) if path.exists() else "",
            }
        )
    return rows
