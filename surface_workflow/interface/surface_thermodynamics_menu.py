"""Guided binary reference selection, confined to menu 09->05."""
from pathlib import Path
import re

from .prompts import ask_choice, ask_int, ask_text, ask_yes_no
from ..workflows.results import SurfaceReferencePolicy
from ..workflows.binary_surface_thermodynamics import (
    analyze_element_guided_surface, binary_limits, common_encuts, discover_energy_references,
    element_symbols, encut_audit, matching_encut,
)


def selection_indices(text, size, multiple=True):
    if text.strip().lower() == "all" and multiple:
        return list(range(size))
    result = set()
    for token in re.split(r"[\s,]+", text.strip()):
        if not re.fullmatch(r"\d+(?:-\d+)?", token):
            raise ValueError("Use numbers, inclusive ranges (1-3), commas/spaces or all; 0 cancels.")
        ends = [int(x) for x in token.split("-")]
        first, last = ends[0], ends[-1]
        if not 1 <= first <= last <= size:
            raise ValueError(f"Allowed numbers: 1-{size}.")
        result.update(range(first-1, last))
    if not result or (not multiple and len(result) != 1):
        raise ValueError("Select exactly one reference." if not multiple else "Select at least one result.")
    return sorted(result)


def choose_records(label, records, *, multiple=False, preferred_encut=None, default=None):
    # Order matching ENCUT first, but do not silently omit mismatching calculations.
    records = sorted(records, key=lambda r: not matching_encut(r, preferred_encut)) if preferred_encut is not None else records
    print(f"\n{label}")
    print("References: lower E0/atom first within each convergence/ENCUT group; verify phase and computational settings.")
    for i, r in enumerate(records, 1):
        status = "converged" if r["converged"] else "UNCONVERGED"
        print(f" {i:>3} {r['formula']} E0={r['energy']:.10g} eV  ENCUT={r['encut']['value_eV']}  {status}  {r['workdir']}")
        for warning in r["encut"].get("warnings", []):
            print(f"     [WARNING] {warning}")
    while True:
        raw = ask_text("Select numbers/ranges/all; 0 cancels" if multiple else "Select one number; 0 cancels", default if default is not None else ("all" if multiple else "1"))
        if raw.strip() == "0":
            return []
        try:
            return [records[i] for i in selection_indices(raw, len(records), multiple)]
        except ValueError as exc:
            print(f"[ERROR] {exc}")


def confirm_encut(records):
    audit = encut_audit([r["workdir"] for r in records])
    if audit["consistent"]:
        print(f"ENCUT consistency: {audit['reference_encut_ev']:g} eV across all selected calculations.")
        return True
    print("[ERROR] ENCUT values differ or could not be determined; energies may not be comparable.")
    for r in audit["records"]:
        print(f" {r['encut']['value_eV']} eV: {r['workdir']}")
    return ask_yes_no("Continue despite inconsistent/unknown ENCUT (record an explicit override)", False)


def resolve_reference_path(context, text):
    """Read-only input paths may be outside the project; outputs remain project-local."""
    raw = text.strip().strip('"').strip("'")
    if not raw:
        raise ValueError("Path cannot be empty.")
    path = Path(raw).expanduser()
    return (path if path.is_absolute() else context.cwd / path).resolve()


def material_directories(root, elements):
    """Library names are hints only; actual composition is checked during discovery."""
    if not root.is_dir():
        return [], []
    folders = sorted((p for p in root.iterdir() if p.is_dir()), key=lambda p: p.name)
    matches = []
    for folder in folders:
        try:
            symbols = element_symbols(folder.name.split("_", 1)[0])
        except ValueError:
            continue
        if set(symbols) == set(elements):
            matches.append(folder)
    return folders, matches


def discover_reference_records(context, label, default, elements, *, exact=True, material_library=False):
    raw = ask_text(f"{label}: workdir or recursive search root (0 cancels)", str(default))
    while raw.strip() != "0":
        try:
            root = resolve_reference_path(context, raw)
            if root.is_file():
                root = root.parent
            folders, matches = material_directories(root, elements)
            records = []
            if material_library and matches:
                print("Matching material folders (formula prefix; verified against structure):")
                for folder in matches:
                    print(f"  {folder.name}")
                    records.extend(discover_energy_references(folder, elements, exact=exact))
            if not records:
                # Unknown/custom directory names remain valid. Never infer energy,
                # stoichiometry or actual ENCUT from the directory label alone.
                records = discover_energy_references(root, elements, exact=exact)
            excluded=sum(not r["converged"] for r in records)
            if excluded:
                print(f"[SKIP] {excluded} unconverged/unconfirmed calculations ignored.")
            records=[r for r in records if r["converged"]]
            if records:
                return sorted(records, key=lambda r: (not r["converged"], float(r["energy"])/r["atom_count"], r["workdir"]))
            print(f"[WARNING] No converged matching reference for {','.join(elements)} under {root}. Choose another directory; analysis needs a converged reference.")
            print("Select a folder below, type its name, or enter another workdir/search root; 0 cancels.")
            for i, folder in enumerate(folders, 1):
                print(f" {i:>3} {folder.name}")
            raw = ask_text("Folder number/name or new path (0 cancels)", "0")
            if raw.isdigit() and raw != "0":
                if 1 <= int(raw) <= len(folders):
                    raw = str(folders[int(raw)-1])
                else:
                    print("[WARNING] Folder number is out of range; enter a path or 0.")
                    raw = ask_text("Workdir or recursive search root (0 cancels)", "0")
            elif (root / raw).is_dir():
                raw = str(root / raw)
        except (OSError, ValueError) as exc:
            print(f"[WARNING] Cannot read reference directory: {exc}")
            raw = ask_text("Another workdir or recursive search root (0 cancels)", "0")
    return []


def browse_candidate_records(context, default, elements):
    """Navigate one directory level at a time; recurse only on explicit selection."""
    raw = ask_text("Surface / adsorption / defect candidates: starting directory (0 cancels)", str(default))
    if raw == "0":
        return []
    selected = {}
    root = resolve_reference_path(context, raw)
    if root.is_file():
        root = root.parent
    while True:
        try:
            folders = sorted((p for p in root.iterdir() if p.is_dir() and not p.name.startswith(".")),key=lambda p:p.name)
        except OSError as exc:
            print(f"[WARNING] {exc}")
            raw = ask_text("New directory (0 finishes)", "0")
            if raw == "0":
                return list(selected.values())
            root = resolve_reference_path(context,raw)
            continue
        print(f"\nCandidate directory: {root}")
        for i,folder in enumerate(folders,1):
            print(f" {i:>3}  {folder.name}/")
        print("Number: open child; multiple numbers/ranges: include those subtrees.")
        print(" all: include this directory and all descendants; c: this calculation only")
        print(" u: parent directory; p: another path; 0: finish/cancel")
        choice = ask_text("Directory selection", "c" if (root/"POSCAR").is_file() else "0").strip().lower()
        if choice == "0":
            return list(selected.values())
        if choice == "u":
            root = root.parent
            continue
        if choice == "p":
            raw = ask_text("New directory (0 finishes)", "0")
            if raw == "0":
                return list(selected.values())
            root = resolve_reference_path(context,raw)
            continue
        if choice in {"all","c"}:
            roots = [root]
        else:
            try:
                indices = selection_indices(choice,len(folders))
            except ValueError as exc:
                print(f"[WARNING] {exc}")
                continue
            if len(indices)==1:
                root = folders[indices[0]]
                continue
            roots = [folders[i] for i in indices]
        added=[]
        for directory in roots:
            records=discover_energy_references(directory,elements,exact=False,recursive=choice!="c")
            if choice=="c":
                records=[r for r in records if Path(r["workdir"])==directory]
            excluded=sum(not r["converged"] for r in records)
            if excluded:
                print(f"[SKIP] {excluded} unconverged/unconfirmed calculations ignored in {directory}.")
            records=[r for r in records if r["converged"]]
            added.extend(records)
            selected.update({r["workdir"]:r for r in records})
        print(f"Found {len(added)} matching calculated result(s); {len(selected)} unique selected.")
        if not ask_yes_no("Select more directories",False):
            return list(selected.values())


def run_surface_thermodynamics_menu(project, context):

    print("\nElement-guided neutral surface thermodynamics (0 K VASP E0)")
    print("Binary systems only in this guided menu; existing general Python API remains available.")
    try:
        substrate = element_symbols(ask_text("Surface/substrate elements (symbols or formula, e.g. Au or Cu2Te)"))
        ads = element_symbols(ask_text("Adsorbate element (one symbol, e.g. Te)"))
        if len(ads) != 1 or len(set(substrate) | set(ads)) != 2:
            raise ValueError("Specify a system with exactly two distinct elements and one adsorbate element; multicomponent guidance is deferred.")
        b = ads[0]
        a = next(s for s in substrate if s != b)
    except ValueError as exc:
        print(f"[ERROR] {exc}")
        return

    print("\nChemical-potential mode")
    print(f" 1  {b}-rich: mu({b}) = elemental bulk E0/atom [recommended]")
    print(f" 2  Binary compound equilibrium: one-dimensional Delta-mu({b}) scan, poor -> rich")
    print(f" 3  Binary compound equilibrium: fixed {b}-poor")
    print("Two-dimensional / multicomponent phase diagrams are deferred in this menu.")
    choice = ask_choice("Mode", ("1", "2", "3"), "1")
    mode = {"1": "rich", "2": "scan_1d", "3": "poor"}[choice]
    use_compound = len(substrate) == 2 or mode != "rich"
    if not use_compound:
        use_compound = ask_yes_no("Also impose equilibrium with a binary compound and report both rich/poor endpoints", False)
    if use_compound:
        print(f"Compound equilibrium: x*mu({a}) + y*mu({b}) = E(AxBy)/formula.")
        print(f"mu({a}) changes with mu({b}); only the {b}-poor endpoint has {a} at its pure bulk value.")
    else:
        print("Independent elemental references: both pure-bulk chemical potentials are fixed; no compound-equilibrium range is implied.")

    def discover(label, default, elements, exact=True, material_library=False):
        return discover_reference_records(context, label, default, elements,
                                          exact=exact, material_library=material_library)

    library = Path.home() / "surfacekit_data" / "opt_bulk"
    labels = [f"Substrate elemental bulk reference ({a})", f"Adsorbate elemental bulk reference ({b})"]
    species = [(a,), (b,)]
    if use_compound:
        labels.append(f"Binary compound bulk reference ({a}, {b})")
        species.append((a, b))
    pools = []
    for label, elements in zip(labels, species):
        pool = discover(label, library, elements, material_library=True)
        if not pool:
            return
        pools.append(pool)
    shared = common_encuts(pools)
    selected = []
    preferred = None
    if shared:
        values = [f"{v:g}" for v in shared]
        print("Common bulk ENCUT values (eV): " + ", ".join(values))
        preferred = float(ask_choice("Bulk ENCUT to use", values, values[-1]))
        pools = [[r for r in pool if matching_encut(r, preferred)] for pool in pools]
    else:
        print("[ERROR] No common known ENCUT across the elemental/compound reference pools.")
        if not ask_yes_no("Continue by explicitly selecting mismatched references", False):
            return
    for label, pool in zip(labels, pools):
        result = choose_records(label, pool)
        if not result:
            return
        selected.extend(result)
    if not confirm_encut(selected):
        return
    preferred = selected[0]["encut"]["value_eV"]
    if use_compound:
        try:
            limits = binary_limits(*selected, b)
        except ValueError as exc:
            print(f"[ERROR] {exc}")
            return
        print(f"Formula {limits['formula']}: Delta Hf={limits['formation_energy_ev_per_formula']:.10g} eV/formula")
        print(f"Allowed Delta mu({b}): {limits['delta_mu_b_poor_ev']:.10g} (poor) ... 0 (rich) eV/atom")
        print("These bounds assume equilibrium with the selected compound; other competing phases may narrow the interval.")

    home_surface = Path.home() / "generated" / "surface"
    default_surface = home_surface if home_surface.is_dir() else project.path("generated", "surface")
    pool = discover("Ideal clean-slab reference", default_surface, substrate)
    if not pool:
        return
    clean = choose_records("Ideal clean-slab reference", pool, preferred_encut=preferred)
    if not clean or not confirm_encut(selected + clean):
        return
    pool = browse_candidate_records(context, project.path("generated"), (a,b))
    if not pool:
        return
    pool = [r for r in pool if r["workdir"] not in {s["workdir"] for s in selected+clean}]
    if not pool:
        print("[ERROR] No candidate remains after excluding the selected bulk and clean references.")
        return
    print(f"Selected {len(pool)} candidate calculations; incompatible surface cells will be skipped during analysis.")
    candidates = pool
    if not candidates or not confirm_encut(selected + clean + candidates):
        return
    records = selected + clean + candidates
    print("\nSurface-reference policy")
    print(" 1  Equivalent symmetric clean surfaces")
    print(" 2  Asymmetric / unknown: average gamma and relative change only [recommended if unsure]")
    symmetric = ask_choice("Surface-reference policy", ("1", "2"), "2") == "1"
    total = ask_int("Total number of physical slab surfaces", 2, minimum=1)
    affected = ask_int("Number of affected surfaces", 1, minimum=1, maximum=total)
    policy = SurfaceReferencePolicy("equivalent_symmetric" if symmetric else "asymmetric_unknown", total, affected)
    points = ask_int("Delta-mu grid points", 201, minimum=2) if mode == "scan_1d" else 201
    print("\nReference E0 and composition audit")
    for r in records[:10]:
        print(f" {r['composition']} E0={r['energy']} eV: {r['workdir']}")
    if len(records)>10:
        print(f" ... {len(records)-10} more; complete records will be written to input_audit.json.")
    print("Will write CSV/JSON and PNG/PDF; rich/poor endpoint comparisons and a 1D phase diagram when scanning.")
    print("ENCUT equality alone does not validate POTCAR/XC, magnetic state or numerical convergence.")
    if not ask_yes_no("Calculate and write analysis results", True):
        return
    try:
        payload = analyze_element_guided_surface(
            project, elemental_a=selected[0]["workdir"], elemental_b=selected[1]["workdir"],
            compound=selected[2]["workdir"] if use_compound else None, adsorbate_element=b,
            clean_surface=clean[0]["workdir"], candidate_workdirs=[r["workdir"] for r in candidates],
            mode=mode, surface_policy=policy, points=points,
            allow_encut_mismatch=True,  # all reference/candidate stages explicitly confirmed above
        )
    except ValueError as exc:
        print(f"[ERROR] Surface thermodynamics analysis failed: {exc}")
        return
    print(f"Output: {payload['output_directory']}")
    for row in payload["skipped"]:
        print(f"[SKIP] {row['workdir']}: {row['reason']}")
    print(f"JSON: {payload['files']['results_json']}")
    print(f"CSV: {payload['files']['results_csv']}")
    for path in payload["files"]["plots"]:
        print(f"Plot: {path}")
