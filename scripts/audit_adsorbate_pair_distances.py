#!/usr/bin/env python3
"""Read-only pair-distance/topology audit for existing SurfaceKit candidates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from pymatgen.core import Structure

from surface_workflow.workflows.symmetry import (
    _pair_geometry_audit,
    _resolve_pair_distance_rules,
    _topology_audit,
)


def _candidate_directories(root: Path) -> list[Path]:
    if (root / "case_info.json").is_file() and (root / "POSCAR").is_file():
        return [root]
    return sorted({path.parent for path in root.rglob("case_info.json") if (path.parent / "POSCAR").is_file()})


def audit_candidate(case: Path, args: argparse.Namespace) -> dict[str, Any]:
    info = json.loads((case / "case_info.json").read_text(encoding="utf-8"))
    elements = [str(value) for value in info.get("atom_elements", [])]
    if not elements:
        raise ValueError(f"{case}: case_info.json has no atom_elements")
    structure = Structure.from_file(str(case / "POSCAR"))
    if len(elements) > len(structure):
        raise ValueError(f"{case}: adsorbate count exceeds POSCAR site count")
    offset = len(structure) - len(elements)
    slab = structure.copy()
    slab.remove_sites(list(range(offset, len(structure))))
    targets = [
        {"operation": "surface_adsorption", "cart_coord": list(structure[index].coords)}
        for index in range(offset, len(structure))
    ]
    rules, profile = _resolve_pair_distance_rules(
        tuple(dict.fromkeys(elements)),
        distance_policy=args.distance_policy,
        global_minimum_A=args.global_minimum,
        pair_distance_overrides=None,
        chemistry_profile=args.chemistry_profile,
        pair_reference_poscars=args.reference_poscar,
    )
    pair_audit = _pair_geometry_audit(slab, elements, targets, rules)
    topology = _topology_audit(elements, pair_audit, profile)
    return {
        "candidate": case.name,
        "path": str(case),
        "pair_distance_policy": args.distance_policy,
        "pair_distance_rules": rules,
        "pair_minimum_distances_A": pair_audit["minimum_by_pair_A"],
        "final_geometry_conflict": not pair_audit["valid"],
        "violations": pair_audit["violations"],
        "topology": topology,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Candidate directory or a directory searched recursively")
    parser.add_argument("--distance-policy", choices=("element_aware", "legacy_global"), default="element_aware")
    parser.add_argument("--global-minimum", type=float, default=1.2)
    parser.add_argument("--chemistry-profile", default=None)
    parser.add_argument("--reference-poscar", action="append", default=[])
    parser.add_argument("--output", type=Path)
    parser.add_argument("--fail-on-conflict", action="store_true")
    args = parser.parse_args()
    cases = _candidate_directories(args.root.resolve())
    if not cases:
        parser.error(f"no candidate directories found below {args.root}")
    records = [audit_candidate(case, args) for case in cases]
    payload = {
        "candidate_count": len(records),
        "conflict_count": sum(bool(row["final_geometry_conflict"]) for row in records),
        "records": records,
    }
    text = json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
    else:
        print(text, end="")
    return 2 if args.fail_on_conflict and payload["conflict_count"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
