from __future__ import annotations

import subprocess
from getpass import getpass
import sys
import os
import shlex
import shutil
import fnmatch
import json
import math
import re
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable

import numpy as np

from ..config import load_config, parse_toml_scalar, sync_workflow_defaults, update_config_values, write_default_config
from ..legacy import LEGACY_SCRIPTS, inventory
from ..parsing import parse_elements
from ..project import Project
from ..scheduler import query_lsf_hosts, query_lsf_queues
from ..version import DISPLAY_VERSION
from ..vasp import (
    DEFAULT_RELAX_KSPACING,
    METAL_RELAX_KSPACING,
    SEMICONDUCTOR_RELAX_KSPACING,
    choose_potcar_folder,
    default_vasp_executable,
    effective_potcar_root,
    read_poscar_elements,
    vasp_package_preview,
)
from ..workflows.adsorption import (
    CollectiveAdsorptionRecipe,
    DomainAdsorptionRecipe,
    InfeasibleDomainAdsorptionError,
    create_adsorption_placeholder,
    discover_registry_boundary_candidates,
    find_slab_poscar,
    generate_boundary_aware_adsorption,
    generate_collective_adsorption,
    generate_interlayer_embedding,
    generate_single_atom_adsorption,
    generate_two_atom_adsorption,
    parse_integrated_single_atom_operation_choices,
    parse_collective_site_types,
    parse_coverage_values,
    resolve_slab_supercell_info,
    summarize_adsorption_outputs,
)
from ..workflows.bulk import (
    BULK_KPOINTS_FIXED,
    BULK_KPOINTS_MANUAL,
    BULK_KPOINTS_PER_STRUCTURE,
    analyze_bulk,
    analyze_poscar_files,
    analyze_poscars,
    classify_best_parameter_boundaries,
    classify_best_volume_position,
    discover_bulk_scan_systems,
    discover_optimized_bulk_poscars,
    export_optimized_bulk,
    export_optimized_bulk_to_inputs,
    find_poscar_files,
    format_poscar_analysis_report,
    generate_refinement_scan_points,
    generate_symmetry_bulk_scan_from_poscars,
    generate_symmetry_bulk_scan,
    load_or_analyze_bulk_scan_results,
    make_interpolated_scale_factors,
    optimize_bulk_lattice_from_analysis,
    summarize_bulk_workflow,
)
from ..workflows.cluster import (
    COMBO_ALL,
    COMBO_COMPOUNDS,
    COMBO_CONTAINING,
    generate_cluster_structures,
    select_cluster_combinations,
    summarize_cluster_outputs,
)
from ..workflows.jobs import (
    assess_vasp_lsf_resources,
    classify_vasp_completion,
    discover_vasp_submit_groups,
    find_failed_vasp_jobs,
    find_complete_vasp_workdirs,
    find_vasp_workdirs,
    inspect_vasp_lsf_resources,
    kill_all_user_jobs,
    kill_lsf_jobs,
    partition_vasp_submit_candidates,
    parse_job_id_spec,
    query_available_vasp_modules,
    query_lsf_queues_with_recommendation,
    query_running_vasp_jobs,
    resubmit_failed_jobs_from_contcar,
    submit_vasp_workdir,
    submit_vasp_workdirs,
    write_or_refresh_vasp_lsf,
)
from ..workflows.mp import (
    QUERY_MODE_COMBINATIONS,
    QUERY_MODE_FULL_SYSTEM,
    download_mp_poscars,
    find_latest_mp_output_dir,
    get_mp_api_status,
    import_mp_poscars_to_project,
    list_mp_output_directories,
    list_mp_poscar_directories,
    mp_library_status,
    normalize_query_mode,
    save_mp_api_key,
    summarize_downloaded_poscars,
    validate_energy_max,
    validate_num_sites_max,
)
from ..workflows.results import (
    analyze_surface_thermodynamics,
    ChemicalPotentialRange,
    inspect_vasp_result,
    ReservoirReference,
    SurfaceReferencePolicy,
    summarize_results,
)
from ..workflows.surface import (
    analyze_generated_slab_vasp_results,
    analyze_surface_poscar_files,
    analyze_surface_poscars,
    build_reference_slab_for_supercell,
    classify_surface_2d_lattice,
    convert_hex_matrix_from_canonical_60_to_current_basis,
    discover_generated_surface_slab_poscars,
    generate_surface_slabs,
    format_supercell_preview,
    get_named_supercell_options,
    get_termination_candidates,
    hkl_to_str,
    hex_rn_matrix,
    inequivalent_miller_indices,
    load_latest_surface_analysis,
    matrix_label,
    orthogonalize_slab_cell_and_set_vacuum,
    parse_custom_hex_rn,
    parse_surface_selection,
    resolve_named_supercell,
    resolve_generation_hkl,
    resolve_supercell_info,
    select_slab_generation_structure,
    preview_surface_supercell,
    standardize_bulk_structure,
    symmetry_placeholder,
    validate_matrix2d,
)
from ..workflows.surface_slip import (
    analyze_close_packed_surface,
    analyze_transition_width_capacity,
    generate_surface_local_slip,
    generate_surface_registry_boundary_ensemble,
)
from ..workflows.surface_triangle_contraction import (
    DEFAULT_COMPRESSIONS,
    generate_surface_c3_triangle_contraction,
)
from ..workflows.symmetry import (
    CountSpec,
    ReferenceFragmentSpec,
    analyze_surface_wallpaper,
    build_asymmetric_unit_bundle,
    generate_asu_exhaustive_search_seeds,
    generate_asu_grid_adsorption_structures,
    generate_symmetry_adsorption_structures,
    generate_symmetry_seed_sites,
    list_surface_symmetry_records,
    summarize_symmetry_outputs,
)
from .prompts import ask_choice, ask_float, ask_int, ask_int_tuple, ask_text, ask_text_multiline, ask_yes_no, pause


@dataclass(frozen=True)
class MenuItem:
    code: str
    label: str
    action: Callable[[], None]


@dataclass
class MenuContext:
    root: Path
    cwd: Path
    previous_cwd: Path | None = None


GLOBAL_COMMANDS = (
    "ls",
    "ll",
    "lt",
    "la",
    "pwd",
    "cd",
    "cdroot",
    "root",
    "view",
    "less",
    "cat",
    "head",
    "tail",
    "edit",
    "vim",
    "tree",
    "find",
    "grep",
    "help",
    "?",
)


def print_header(project: Project, context: MenuContext | None = None) -> None:
    cfg = project.config
    config_state = "workflow.toml" if (project.root / "workflow.toml").exists() else "defaults"
    dry_run = "dry-run" if cfg.dry_run else "live-submit"
    print("\n" + "=" * 60)
    print(f" SiMatKit {DISPLAY_VERSION}: Surface and Interface Materials Toolkit")
    print("=" * 60)
    print(f" Current directory: {context.cwd if context is not None else project.root}")
    if context is not None and context.cwd != project.root:
        print(f" Project root: {project.root}")
    print(f" Config: {config_state}")
    print(f" Scheduler: {cfg.scheduler_type.upper()} / {dry_run}")
    print(f" POTCAR root: {cfg.potcar_root}")
    print("-" * 60)


def auto_prepare_project(project: Project, interactive: bool = True) -> None:
    config_path = project.root / "workflow.toml"
    if not config_path.exists():
        create = True if not interactive else ask_yes_no("No workflow.toml found. Create default config?", True)
        if create:
            write_default_config(config_path)
            project.config = load_config(config_path)
            print(f"Created {config_path}")
    if not project.db_path.exists():
        init = True if not interactive else ask_yes_no("No .swf database found. Initialize project?", True)
        if init:
            project.ensure_layout()
            print(f"Initialized project database: {project.db_path}")


def find_menu_item(items: list[MenuItem], choice: str) -> MenuItem | None:
    return next((item for item in items if item.code == choice.zfill(2) or item.code == choice), None)


def print_menu_choices(title: str, items: list[MenuItem], back_label: str) -> None:
    print(f"\n{title}")
    print("-" * len(title))
    for item in items:
        print(f" {item.code:>2}  {item.label}")
    print(f"  0  {back_label}")


def print_global_command_hint() -> None:
    print("Type a number or helper command. Press Tab to complete paths.")
    print("Commands: ls, ll, cd, view/less, edit/vim, find, grep, tree, help")


def is_within_project(path: Path, root: Path) -> bool:
    resolved = path.resolve()
    project_root = root.resolve()
    return resolved == project_root or project_root in resolved.parents


def resolve_menu_path(context: MenuContext, text: str) -> Path:
    raw = text.strip().strip('"')
    if not raw:
        raise ValueError("Path cannot be empty.")
    path = Path(raw)
    if not path.is_absolute():
        path = context.cwd / path
    resolved = path.resolve()
    if not is_within_project(resolved, context.root):
        raise ValueError(f"Path is outside project root: {resolved}")
    return resolved


def human_size(size: int) -> str:
    units = ("B", "KB", "MB", "GB", "TB")
    value = float(size)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{size} B"


def print_directory(path: Path, by_time: bool = False, show_hidden: bool = False) -> None:
    entries = [entry for entry in path.iterdir() if show_hidden or not entry.name.startswith(".")]
    if by_time:
        entries.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    else:
        entries.sort(key=lambda p: (not p.is_dir(), p.name.lower()))
    print(f"\nDirectory: {path}")
    if not entries:
        print("(empty)")
        return
    for entry in entries:
        stat = entry.stat()
        stamp = datetime.fromtimestamp(stat.st_mtime).strftime("%Y-%m-%d %H:%M")
        kind = "<DIR>" if entry.is_dir() else "     "
        size = "" if entry.is_dir() else human_size(stat.st_size)
        suffix = "\\" if entry.is_dir() else ""
        print(f"{stamp} {kind:>5} {size:>10}  {entry.name}{suffix}")


def print_file(path: Path, max_lines: int | None = 200) -> None:
    if not path.is_file():
        raise ValueError(f"File not found: {path}")
    print(f"\nFile: {path}")
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for index, line in enumerate(handle, start=1):
            if max_lines is not None and index > max_lines:
                print(f"... truncated after {max_lines} lines")
                break
            print(f"{index:>4}: {line.rstrip()}")


def print_tail(path: Path, max_lines: int = 50) -> None:
    if not path.is_file():
        raise ValueError(f"File not found: {path}")
    print(f"\nFile: {path}")
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    start = max(0, len(lines) - max_lines)
    for index, line in enumerate(lines[start:], start=start + 1):
        print(f"{index:>4}: {line.rstrip()}")


def pager_command() -> list[str] | None:
    configured = os.environ.get("SURFACEKIT_PAGER") or os.environ.get("PAGER")
    if configured:
        return shlex.split(configured, posix=(os.name != "nt"))
    if os.name == "nt":
        return None
    if shutil.which("less"):
        return ["less", "-R"]
    if shutil.which("more"):
        return ["more"]
    return None


def view_file(path: Path) -> None:
    if not path.is_file():
        raise ValueError(f"File not found: {path}")
    command = pager_command()
    if command and sys.stdin.isatty() and sys.stdout.isatty():
        try:
            subprocess.run([*command, str(path)], check=False, shell=False)
            return
        except FileNotFoundError:
            pass
    print_file(path, max_lines=200)


def editor_command() -> list[str]:
    configured = os.environ.get("SURFACEKIT_EDITOR") or os.environ.get("VISUAL") or os.environ.get("EDITOR")
    if configured:
        return shlex.split(configured, posix=(os.name != "nt"))
    if os.name == "nt":
        return ["notepad"]
    return ["vim"] if shutil.which("vim") else ["vi"]


def edit_file(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    command = [*editor_command(), str(path)]
    subprocess.run(command, check=False, shell=False)


def print_tree(path: Path, context: MenuContext, max_depth: int = 2) -> None:
    if not path.is_dir():
        raise ValueError(f"Directory not found: {path}")
    print(f"\nTree: {path}")

    def walk(directory: Path, prefix: str, depth: int) -> None:
        if depth > max_depth:
            return
        entries = sorted(
            [entry for entry in directory.iterdir() if not entry.name.startswith(".")],
            key=lambda p: (not p.is_dir(), p.name.lower()),
        )
        for index, entry in enumerate(entries):
            if not is_within_project(entry, context.root):
                continue
            branch = "`-- " if index == len(entries) - 1 else "|-- "
            suffix = "/" if entry.is_dir() else ""
            print(f"{prefix}{branch}{entry.name}{suffix}")
            if entry.is_dir():
                next_prefix = prefix + ("    " if index == len(entries) - 1 else "|   ")
                walk(entry, next_prefix, depth + 1)

    print(path.name + "/")
    walk(path, "", 1)


def find_paths(context: MenuContext, pattern: str, limit: int = 200) -> None:
    needle = pattern.strip()
    if not needle:
        raise ValueError("Pattern cannot be empty.")
    matches: list[Path] = []
    for entry in context.cwd.rglob("*"):
        if not is_within_project(entry, context.root):
            continue
        if fnmatch.fnmatch(entry.name, needle) or needle.lower() in entry.name.lower():
            matches.append(entry)
            if len(matches) >= limit:
                break
    print(f"\nFind: {needle}")
    if not matches:
        print("(no matches)")
        return
    for entry in matches:
        suffix = "/" if entry.is_dir() else ""
        print(str(entry.relative_to(context.root)) + suffix)
    if len(matches) >= limit:
        print(f"... truncated after {limit} matches")


def grep_file(path: Path, pattern: str, max_matches: int = 200) -> None:
    if not path.is_file():
        raise ValueError(f"File not found: {path}")
    if not pattern:
        raise ValueError("Pattern cannot be empty.")
    count = 0
    print(f"\nGrep: {pattern} in {path}")
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for index, line in enumerate(handle, start=1):
            if pattern.lower() in line.lower():
                print(f"{index:>4}: {line.rstrip()}")
                count += 1
                if count >= max_matches:
                    print(f"... truncated after {max_matches} matches")
                    break
    if count == 0:
        print("(no matches)")


def parse_helper_args(choice: str) -> list[str]:
    return shlex.split(choice, posix=(os.name != "nt"))


def print_global_help() -> None:
    print("\nGlobal commands")
    print("---------------")
    print("pwd                   Show helper current directory and project root")
    print("ls / la               List files; la includes hidden files")
    print("lt / ll               List files sorted by modification time")
    print("cd PATH               Change helper current directory within this project")
    print("cd -                  Return to previous helper directory")
    print("root / cdroot         Return to project root")
    print("view FILE, less FILE  View text with SURFACEKIT_PAGER, PAGER, less, or more")
    print("cat FILE              Print a text file")
    print("head FILE             Print first 50 lines")
    print("tail FILE             Print last 50 lines")
    print("edit FILE, vim FILE   Edit with SURFACEKIT_EDITOR, VISUAL, EDITOR, vim, or vi")
    print("tree [PATH]           Show a small directory tree")
    print("find PATTERN          Find files by name under current helper directory")
    print("grep PATTERN FILE     Show matching text lines")
    print("help or ?             Show this help")
    print("\nTab completion is enabled on Linux terminals when Python readline is available.")
    print('Examples: export SURFACEKIT_EDITOR="vim"; export SURFACEKIT_PAGER="less -R"')
    print("All helper paths are restricted to the current SiMatKit project root.")


def handle_global_command(context: MenuContext, choice: str) -> bool:
    raw = choice.strip()
    if raw == "..":
        raw = "cd .."
    try:
        parts = parse_helper_args(raw)
    except ValueError as exc:
        raise ValueError(f"Cannot parse helper command: {exc}") from exc
    if not parts:
        return False
    command = parts[0].lower()
    argument = " ".join(parts[1:]) if len(parts) > 1 else ""
    if command == "pwd":
        print(f"Current directory: {context.cwd}")
        print(f"Project root:      {context.root}")
    elif command == "ls":
        print_directory(context.cwd)
    elif command == "la":
        print_directory(context.cwd, show_hidden=True)
    elif command in {"lt", "ll"}:
        print_directory(context.cwd, by_time=True)
    elif command == "cd":
        if argument == "-":
            if context.previous_cwd is None:
                raise ValueError("No previous helper directory.")
            target = context.previous_cwd
        else:
            target = resolve_menu_path(context, argument or ".")
        if not target.is_dir():
            raise ValueError(f"Directory not found: {target}")
        context.previous_cwd = context.cwd
        context.cwd = target
        print(f"Current directory: {context.cwd}")
    elif command in {"root", "cdroot"}:
        context.previous_cwd = context.cwd
        context.cwd = context.root.resolve()
        print(f"Current directory: {context.cwd}")
    elif command in {"view", "less"}:
        view_file(resolve_menu_path(context, argument))
    elif command == "cat":
        print_file(resolve_menu_path(context, argument), max_lines=None)
    elif command == "head":
        print_file(resolve_menu_path(context, argument), max_lines=50)
    elif command == "tail":
        print_tail(resolve_menu_path(context, argument), max_lines=50)
    elif command in {"edit", "vim"}:
        edit_file(resolve_menu_path(context, argument))
    elif command == "tree":
        print_tree(resolve_menu_path(context, argument or "."), context)
    elif command == "find":
        find_paths(context, argument)
    elif command == "grep":
        if len(parts) < 3:
            raise ValueError("Usage: grep PATTERN FILE")
        grep_file(resolve_menu_path(context, parts[2]), parts[1])
    elif command in {"help", "?"}:
        print_global_help()
    else:
        return False
    return True


def path_completion_candidates(context: MenuContext, text: str, only_dirs: bool = False) -> list[str]:
    token = text.strip('"')
    token_path = Path(token) if token else Path("")
    if token_path.is_absolute():
        base = token_path.parent
        prefix = token_path.name
        display_parent: Path | None = token_path.parent
    else:
        parent_token = token_path.parent if str(token_path.parent) != "." else Path("")
        base = context.cwd / parent_token
        prefix = token_path.name
        display_parent = parent_token if str(parent_token) else None
    try:
        base = base.resolve()
    except OSError:
        return []
    if not base.is_dir() or not is_within_project(base, context.root):
        return []

    matches: list[str] = []
    for entry in sorted(base.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower())):
        if not entry.name.startswith(prefix):
            continue
        if only_dirs and not entry.is_dir():
            continue
        if not is_within_project(entry, context.root):
            continue
        if display_parent is None:
            candidate = entry.name
        elif token_path.is_absolute():
            candidate = str(entry)
        else:
            candidate = str(display_parent / entry.name)
        if entry.is_dir():
            candidate += os.sep
        else:
            candidate += " "
        matches.append(candidate)
    return matches


def helper_completions(context: MenuContext, buffer: str, text: str) -> list[str]:
    stripped = buffer.lstrip()
    if not stripped or (len(stripped.split(maxsplit=1)) == 1 and not stripped.endswith(" ")):
        return [command + " " for command in GLOBAL_COMMANDS if command.startswith(text)]
    command = stripped.split(maxsplit=1)[0].lower()
    if command in {"cd"}:
        return path_completion_candidates(context, text, only_dirs=True)
    if command in {"view", "less", "cat", "head", "tail", "edit", "vim", "grep"}:
        return path_completion_candidates(context, text, only_dirs=False)
    if command == "tree":
        return path_completion_candidates(context, text, only_dirs=True)
    return []


def install_menu_completion(context: MenuContext) -> Callable[[], None]:
    if os.name == "nt" or not sys.stdin.isatty():
        return lambda: None
    try:
        import readline  # type: ignore
    except Exception:
        return lambda: None

    old_completer = readline.get_completer()
    old_delims = readline.get_completer_delims()
    readline.set_completer_delims(" \t\n")

    def completer(text: str, state: int) -> str | None:
        buffer = readline.get_line_buffer()
        matches = helper_completions(context, buffer, text)
        return matches[state] if state < len(matches) else None

    readline.set_completer(completer)
    readline.parse_and_bind("tab: complete")

    def restore() -> None:
        readline.set_completer(old_completer)
        readline.set_completer_delims(old_delims)

    return restore


def read_menu_choice(context: MenuContext) -> str:
    print_global_command_hint()
    restore_completion = install_menu_completion(context)
    try:
        print("Selection: ", end="", flush=True)
        try:
            return input().strip()
        except EOFError as exc:
            raise RuntimeError(
                "No interactive input is available. Run this command in a real terminal, "
                "or use a non-interactive subcommand."
            ) from exc
    finally:
        restore_completion()



def run_loop(project: Project, title: str, items: list[MenuItem], context: MenuContext) -> None:
    while True:
        print_menu_choices(title, items, "Back")
        choice = read_menu_choice(context)
        if choice in {"0", "q", "Q"}:
            return
        try:
            if handle_global_command(context, choice):
                pause()
                continue
        except Exception as exc:
            print(f"[ERROR] {exc}")
            pause()
        match = find_menu_item(items, choice)
        if match is None:
            print("Unknown selection.")
            continue
        try:
            match.action()
        except Exception as exc:
            print(f"[ERROR] {exc}")
        pause()


def not_implemented(name: str, legacy: str | None = None) -> Callable[[], None]:
    def action() -> None:
        print(f"{name} is reserved for the next migration step.")
        if legacy:
            print(f"Legacy reference: {legacy}")
    return action


def print_payload(payload: object) -> None:
    import json

    print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))


def choose_poscar_source_mode() -> str:
    print("\nPOSCAR source mode")
    print("  1  Current directory POSCAR files")
    print("  2  Inputs recursive search")
    print("  3  Manual POSCAR file or directory path")
    while True:
        choice = ask_text("Mode", "1").strip()
        if choice == "1":
            return "current"
        if choice == "2":
            return "recursive"
        if choice == "3":
            return "manual"
        if choice in {"current", "recursive", "manual"}:
            return choice
        print("Please enter 1, 2, or 3.")


def parse_poscar_number_selection(raw: str, poscars: list[Path]) -> list[Path]:
    if raw.strip().lower() == "all":
        return poscars
    selected: list[Path] = []
    for token in raw.replace(",", " ").split():
        index = int(token)
        if not 1 <= index <= len(poscars):
            raise ValueError(f"Selection out of range: {index}")
        selected.append(poscars[index - 1])
    return selected


def select_poscars_from_directory(directory: Path, allow_multiple: bool = True) -> list[Path]:
    poscars = sorted(path for path in directory.glob("POSCAR*") if path.is_file())
    if not poscars:
        print("[ERROR] No POSCAR files were found in this directory.")
        print("Please check the path, or make sure POSCAR/POSCAR* files exist.")
        return []
    print("\nPOSCAR files")
    print("------------")
    for index, poscar in enumerate(poscars, start=1):
        print(f" {index:>3}  {poscar.name}")
    while True:
        if allow_multiple:
            raw = ask_text("Select POSCAR numbers, for example 1 or 1 3, or all", "all").strip()
            try:
                return parse_poscar_number_selection(raw, poscars)
            except Exception as exc:
                print(f"Input error: {exc}")
        else:
            raw = ask_text("Select one POSCAR number", "1").strip()
            if raw.isdigit() and 1 <= int(raw) <= len(poscars):
                return [poscars[int(raw) - 1]]
            print("Please enter one valid POSCAR number.")


def dirs_with_poscars(roots: list[Path]) -> list[Path]:
    seen: set[Path] = set()
    dirs: list[Path] = []
    for root in roots:
        if not root.exists():
            continue
        for poscar in root.rglob("POSCAR*"):
            if not poscar.is_file():
                continue
            directory = poscar.parent.resolve()
            if directory not in seen:
                seen.add(directory)
                dirs.append(directory)
    return sorted(dirs, key=lambda path: str(path))


def select_directory_then_poscars(directories: list[Path], allow_multiple: bool = True) -> list[Path]:
    if not directories:
        print("[ERROR] No POSCAR files were found.")
        print("Please check the selected source directory and its subdirectories for POSCAR or POSCAR* files.")
        return []
    print("\nDirectories containing POSCAR files")
    print("-----------------------------------")
    for index, directory in enumerate(directories, start=1):
        count = len([path for path in directory.glob("POSCAR*") if path.is_file()])
        print(f" {index:>3}  {directory}  ({count} POSCAR files)")
    while True:
        raw = ask_text("Select directory number", "1").strip()
        if raw.isdigit() and 1 <= int(raw) <= len(directories):
            return select_poscars_from_directory(directories[int(raw) - 1], allow_multiple=allow_multiple)
        print("Please enter a valid directory number.")


def default_poscar_source(project: Project, context: MenuContext) -> Path:
    inputs = project.path("inputs")
    return inputs if inputs.exists() else context.cwd


def resolve_project_source(project: Project, source: str | Path) -> Path:
    path = Path(source)
    return path if path.is_absolute() else project.root / path


def choose_project_poscars(project: Project, context: MenuContext) -> list[Path]:
    mode = choose_poscar_source_mode()
    if mode == "current":
        return select_poscars_from_directory(context.cwd)
    if mode == "recursive":
        return select_directory_then_poscars(dirs_with_poscars([project.path("inputs")]))
    raw = ask_text("Manual POSCAR file or directory path", str(default_poscar_source(project, context))).strip()
    if not raw:
        return []
    path = resolve_project_source(project, raw)
    if path.is_file():
        return [path]
    if path.is_dir():
        return select_poscars_from_directory(path)
    print("[ERROR] No POSCAR files were found.")
    print("Please check the input path.")
    return []


def select_generated_surface_slab_poscar(project: Project) -> Path | None:
    records = discover_generated_surface_slab_poscars(project)
    if not records:
        print("[WARN] No standard generated surface slab POSCAR files were found.")
        print(f"Expected layout: {project.path('generated', 'surface', 'surface_*', 'termination_*', '*_layers', '*', 'POSCAR')}")
        return None
    print("\nGenerated surface slab POSCARs")
    print("------------------------------")
    print("  No.  surface  term  layers  supercell          atoms  metadata")
    for index, record in enumerate(records, start=1):
        atoms = str(record.get("n_atoms", "") or "-")
        print(
            f" {index:>4}  {str(record.get('surface_hkl', '') or '-'):>7}  "
            f"{str(record.get('termination_index', '') or '-'):>4}  "
            f"{str(record.get('requested_layers', '') or '-'):>6}  "
            f"{str(record.get('supercell_label', '') or '-'): <17}  "
            f"{atoms:>5}  {record.get('metadata_source', '')}"
        )
        print(f"       {record.get('poscar', '')}")
    while True:
        raw = ask_text("Select one generated slab number", "1").strip()
        if raw.isdigit() and 1 <= int(raw) <= len(records):
            selected = Path(str(records[int(raw) - 1]["poscar"]))
            return selected if selected.is_file() else None
        print("Please enter one valid generated slab number.")


def choose_surface_slip_poscar(
    project: Project,
    context: MenuContext,
    *,
    recursive_current: bool = False,
) -> Path | None:
    while True:
        print("\nSlab POSCAR source mode")
        print("  1  Generated surface slabs recursive search [recommended]")
        current_label = "Current directory recursive search" if recursive_current else "Current directory POSCAR files"
        print(f"  2  {current_label}")
        print("  3  Inputs recursive search")
        print("  4  Manual POSCAR file or directory path")
        print("  0  Cancel")
        choice = ask_text("Mode", "1").strip().lower()
        if choice in {"0", "cancel", "back"}:
            return None
        if choice in {"1", "generated", "generated_surface", "surface"}:
            selected = select_generated_surface_slab_poscar(project)
            if selected:
                return selected
            continue
        if choice in {"2", "current"}:
            if recursive_current:
                selected = select_directory_then_poscars(
                    dirs_with_poscars([context.cwd]),
                    allow_multiple=False,
                )
            else:
                selected = select_poscars_from_directory(context.cwd, allow_multiple=False)
            if selected:
                return selected[0]
            continue
        if choice in {"3", "inputs", "recursive"}:
            selected = select_directory_then_poscars(
                dirs_with_poscars([project.path("inputs")]),
                allow_multiple=False,
            )
            if selected:
                return selected[0]
            continue
        if choice in {"4", "manual"}:
            default = project.path("generated", "surface")
            if not default.exists():
                default = context.cwd
            raw = ask_text("Manual POSCAR file or directory path", str(default)).strip()
            if not raw:
                return None
            path = resolve_project_source(project, raw).expanduser()
            if path.is_file():
                return path
            if path.is_dir():
                selected = select_directory_then_poscars(
                    dirs_with_poscars([path]),
                    allow_multiple=False,
                )
                if selected:
                    return selected[0]
                continue
            print(f"[ERROR] Slab POSCAR path not found: {path}")
            continue
        print("Please enter 1, 2, 3, 4, or 0.")


def is_project_output_path(project: Project, path: Path) -> bool:
    try:
        resolved = path.resolve()
    except Exception:
        resolved = path
    output_roots = [
        project.generated_root,
        project.runs_root,
        project.analysis_root,
        project.path("generated_surface_slabs"),
        project.path("generated_clusters"),
        project.path("generated", "clusters"),
    ]
    for root in output_roots:
        try:
            resolved.relative_to(root.resolve())
            return True
        except ValueError:
            continue
    return False


def surface_latest_poscar_status(project: Project, paths: list[Path]) -> list[tuple[Path, str]]:
    status: list[tuple[Path, str]] = []
    for path in paths:
        if not path.is_file():
            status.append((path, "missing"))
        elif is_project_output_path(project, path):
            status.append((path, "generated-output"))
        else:
            status.append((path, "usable"))
    return status


def print_poscar_analysis_summary(payload: dict[str, object], title: str) -> None:
    records = list(payload.get("records", [])) if isinstance(payload.get("records"), list) else []
    files = payload.get("files", {}) if isinstance(payload.get("files"), dict) else {}
    valid_records = [record for record in records if isinstance(record, dict)]
    report = format_poscar_analysis_report(valid_records, title, limit=20)
    encoding = getattr(sys.stdout, "encoding", None) or "utf-8"
    try:
        report.encode(encoding)
    except (LookupError, UnicodeEncodeError):
        try:
            sys.stdout.reconfigure(encoding="utf-8")  # type: ignore[attr-defined]
            report.encode("utf-8")
        except (AttributeError, LookupError, UnicodeError):
            report = report.replace("Å³", "angstrom^3").replace("Å", "angstrom")
    print()
    print(report, end="")
    text_path = files.get("text")
    csv_path = files.get("csv")
    if text_path or csv_path:
        print("\nDetailed files:")
        if text_path:
            print(f"  text: {text_path}")
        if csv_path:
            print(f"  csv:  {csv_path}")
    if payload.get("task_record_warning"):
        print(f"[WARN] {payload['task_record_warning']}")


def print_surface_analysis_summary(payload: dict[str, object]) -> None:
    print_poscar_analysis_summary(payload, "Surface POSCAR analysis summary")


def _configured_kspacing_default(project: Project, profile: str, fallback: float) -> float:
    value = project.config.vasp_profiles.get(profile, {}).get("kspacing", fallback)
    try:
        return float(value)
    except (TypeError, ValueError):
        return float(fallback)


def print_kspacing_guidance(include_vacuum: bool = False) -> None:
    print("Convention: reciprocal lattice vectors include 2*pi; kspacing is in A^-1.")
    print(f"Semiconductor relaxation: L_i*N_i ~= 15 -> kspacing ~= {SEMICONDUCTOR_RELAX_KSPACING:.3f} A^-1 (suggest 0.42).")
    print(f"Metal relaxation:         L_i*N_i ~= 25 -> kspacing ~= {METAL_RELAX_KSPACING:.3f} A^-1 (suggest 0.25).")
    print("Smaller kspacing produces a denser KPOINTS mesh.")
    if include_vacuum:
        print("For surface slabs, the vacuum direction is automatically assigned k = 1.")


def ask_surface_kspacing(default: float = DEFAULT_RELAX_KSPACING) -> float:
    print("\nKPOINTS reciprocal-space spacing kspacing (A^-1)")
    print_kspacing_guidance(include_vacuum=True)
    if any(abs(float(default) - old) < 1e-12 for old in (0.20, 0.30)):
        print(f"[INFO] Current workflow.toml uses historical kspacing={float(default):.2f}; the current conservative metal default is 0.25.")
    while True:
        try:
            value = float(ask_text("kspacing", f"{float(default):.2f}"))
            if value <= 0:
                raise ValueError("kspacing must be positive")
            return value
        except ValueError as exc:
            print(f"[ERROR] {exc}")


def ask_slab_generation_cell() -> str:
    print("\nSlab generation cell")
    print("  1  primitive: recommended for minimal 1x1 slabs, e.g. Cu(111) has one Cu per layer")
    print("  2  input: use the POSCAR lattice directly")
    while True:
        choice = ask_text("Cell mode", "1").strip().lower()
        if choice in {"1", "primitive", "primitive_standard"}:
            return "primitive"
        if choice in {"2", "input", "input_like", "original"}:
            return "input"
        if choice in {"3", "conventional", "conventional_standard"}:
            print("Conventional slab cell mode is no longer shown in the interactive menu. Please choose 1 or 2.")
            continue
        print("Please enter 1 or 2.")


def print_surface_generation_summary(payloads: list[dict[str, object]], kspacing: float, prepare_lsf: bool = False) -> None:
    created = sum(int(payload.get("created", 0)) for payload in payloads)
    skipped = sum(int(payload.get("skipped_existing", 0)) for payload in payloads)
    errors = sum(len(payload.get("errors", [])) for payload in payloads if isinstance(payload.get("errors", []), list))
    roots: list[str] = []
    generation_cells: list[str] = []
    for payload in payloads:
        root = str(payload.get("output_root", ""))
        if root and root not in roots:
            roots.append(root)
        cell = str(payload.get("slab_generation_cell", ""))
        if cell and cell not in generation_cells:
            generation_cells.append(cell)
    print("\nSurface slab generation summary")
    print("-------------------------------")
    print(f"Created slabs: {created}")
    print(f"Skipped existing: {skipped}")
    if errors:
        print(f"Errors: {errors}")
    if generation_cells:
        print(f"Slab generation cell: {', '.join(generation_cells)}")
    print(f"KPOINTS kspacing: {kspacing:.3f} A^-1")
    print("KPOINTS convention: reciprocal lattice vectors include 2*pi")
    print("KPOINTS mode: surface_relax, vacuum direction k = 1")
    print("Output roots:")
    for root in roots:
        print(f"  {root}")
    print("\nGenerated files: POSCAR, INCAR, KPOINTS, POTCAR")
    if not prepare_lsf:
        print("vasp.lsf is not generated here; use 08 VASP Job Management before submit.")


def print_surface_vasp_convergence_summary(payload: dict[str, object], limit: int = 10) -> None:
    counts = payload.get("counts") if isinstance(payload.get("counts"), dict) else {}
    rows = payload.get("rows") if isinstance(payload.get("rows"), list) else []
    converged = payload.get("converged_sorted_by_energy") if isinstance(payload.get("converged_sorted_by_energy"), list) else []
    print("\nSurface slab VASP convergence summary")
    print("-------------------------------------")
    print(f"Root: {payload.get('root', '')}")
    print(f"VASP workdirs: {payload.get('workdir_count', 0)}")
    print(f"Complete input dirs: {payload.get('complete_input_count', 0)}")
    print(f"Converged: {counts.get('CONVERGED', 0)}")
    print(f"Not started: {counts.get('NOT_STARTED', 0)}")
    print(f"Failed: {counts.get('FAILED', 0)}")
    print(f"Running/unknown: {counts.get('RUNNING_OR_UNKNOWN', 0)}")
    print(f"Missing inputs: {counts.get('MISSING_INPUTS', 0)}")
    if converged:
        print("\nLowest-energy converged slabs:")
        for idx, row in enumerate(converged[:limit], start=1):
            if not isinstance(row, dict):
                continue
            print(
                f"  {idx:2d}. E={row.get('energy')}  "
                f"hkl={row.get('surface_hkl')} term={row.get('termination_index')} "
                f"layers={row.get('requested_layers')} cell={row.get('supercell_label')}  "
                f"{row.get('relative_workdir')}"
            )
    problem_rows = [
        row for row in rows
        if isinstance(row, dict) and str(row.get("status")) not in {"CONVERGED", "NOT_STARTED"}
    ]
    if problem_rows:
        print("\nFailed / incomplete / unclear slabs:")
        for row in problem_rows[:limit]:
            print(f"  {row.get('status')}: {row.get('relative_workdir')} | {row.get('reason')}")
    files = payload.get("files") if isinstance(payload.get("files"), dict) else {}
    if files:
        print("\nDetailed files:")
        print(f"  JSON: {files.get('json', '')}")
        print(f"  CSV:  {files.get('csv', '')}")


def ask_surface_selection_detailed(available_hkls: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    print("\n请输入要生成的表面类型。")
    print("例如：100")
    print("或者：100 111 211")
    print("若某个指数大于 9，请使用逗号形式，例如：10,1,0")
    print("如果想全部生成，可输入：all")
    while True:
        raw = ask_text("请输入表面类型", "111").strip()
        try:
            return parse_surface_selection(raw, available_hkls)
        except Exception as exc:
            print(f"输入错误: {exc}")


def ask_matrix2d_for_surface(ref_slab: object, mode: str = "matrix2d") -> dict[str, object]:
    info = classify_surface_2d_lattice(ref_slab)
    print("\n当前 1x1 表面面内晶格信息：")
    print(f"  类型: {info['type']}")
    print(f"  |a1| = {info['a_length']:.6f} A, |a2| = {info['b_length']:.6f} A, angle = {info['angle']:.3f} deg")
    if info["type"] == "hexagonal-like":
        print("matrix2d 输入默认按常用的 60° 六角基矢记号解释。")
        if info["angle_tag"] == "120":
            print("当前 1x1 表面基矢夹角接近 120°，脚本会自动转换为当前基矢下的等价矩阵。")
    while True:
        raw = ask_text("请输入 m11 m12 m21 m22，例如 2 1 -1 3").split()
        if len(raw) != 4:
            print("请输入 4 个整数。")
            continue
        try:
            standard = [[int(raw[0]), int(raw[1])], [int(raw[2]), int(raw[3])]]
            applied = convert_hex_matrix_from_canonical_60_to_current_basis(
                standard,
                info["angle_tag"] if info["type"] == "hexagonal-like" else None,
            )
            applied, det = validate_matrix2d(applied)
            print(f"standard = {matrix_label(standard)}   -> applied = {matrix_label(applied)}")
            convention = "current_basis_direct"
            if info["type"] == "hexagonal-like":
                convention = "canonical_hex_60"
                if info["angle_tag"] == "120":
                    convention = "canonical_hex_60 -> current 120 basis"
            preview = preview_surface_supercell(
                ref_slab,
                standard,
                applied,
                convention=convention,
            )
            print(format_supercell_preview(preview))
            if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                print("请重新输入 supercell 矩阵。")
                continue
            return {
                "enabled": True,
                "mode": mode,
                "label": "matrix",
                "matrix2d": applied,
                "standard_matrix2d": standard,
                "input_matrix2d": standard,
                "input_convention": preview["input_convention"],
                "determinant": det,
                "surface_lattice": info,
                "preview": preview,
            }
        except Exception as exc:
            print(f"输入错误: {exc}")


def ask_named_for_surface(ref_slab: object) -> dict[str, object]:
    info = classify_surface_2d_lattice(ref_slab)
    print("\n当前 1x1 表面面内晶格判断为：")
    print(f"  类型: {info['type']}")
    print(f"  |a1| = {info['a_length']:.6f} A, |a2| = {info['b_length']:.6f} A, angle = {info['angle']:.3f} deg")
    if info["type"] == "general":
        print("当前表面不是典型 hexagonal-like 或 square-like，named_surface_cell 不可自动推导。")
        print("请改用 matrix2d 输入具体二维超胞矩阵。")
        return ask_matrix2d_for_surface(ref_slab, mode="matrix2d")
    options = get_named_supercell_options(str(info["type"]))
    print("\n可选命名超胞：")
    if info["type"] == "hexagonal-like":
        print("以下标准矩阵按表面科学中常用的 60° 六角基矢记号给出。")
        if info["angle_tag"] == "120":
            print("当前 1x1 表面基矢夹角接近 120°，脚本会自动转换为当前基矢下的等价矩阵。")
    for key, (name, standard) in options.items():
        applied = convert_hex_matrix_from_canonical_60_to_current_basis(
            standard,
            info["angle_tag"] if info["type"] == "hexagonal-like" else None,
        )
        print(f"  {key}. {name}   standard = {matrix_label(standard)}   -> applied = {matrix_label(applied)}")
    if info["type"] == "hexagonal-like":
        print("也可以输入 rNxrN，例如 r111xr111；若该 sqrtNxsqrtN 六角超胞不存在，会提示重新输入。")
    print(f"  {len(options) + 1}. custom_matrix")
    while True:
        choice = ask_text("请输入编号或命名超胞", "1").strip()
        if choice == str(len(options) + 1):
            return ask_matrix2d_for_surface(ref_slab, mode="matrix2d")
        rn = parse_custom_hex_rn(choice)
        if rn is not None and info["type"] == "hexagonal-like" and hex_rn_matrix(rn) is None:
            print("该超胞不存在，请重新检查或返回。")
            continue
        try:
            resolved = resolve_named_supercell(ref_slab, choice)
            standard = resolved.get("standard_matrix2d", resolved["matrix2d"])
            print(f"standard = {matrix_label(standard)}   -> applied = {matrix_label(resolved['matrix2d'])}")
            print(format_supercell_preview(resolved["preview"]))
            if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                print("请重新选择超胞。")
                continue
            return resolved
        except Exception as exc:
            print(f"输入错误: {exc}")


def ask_surface_supercell_mode() -> tuple[str, tuple[int, int] | None]:
    enabled = ask_yes_no("\n是否需要生成表面 supercell？请输入 yes 或 no", False)
    if not enabled:
        return "none", None
    print("\n请选择超胞输入模式：")
    print("1. diagonal")
    print("2. named_surface_cell")
    print("3. matrix2d")
    while True:
        choice = ask_text("请输入模式编号（1/2/3）", "2").strip()
        if choice == "1":
            while True:
                parts = ask_text("请输入 n1 n2，例如 3 3", "2 2").split()
                try:
                    n1, n2 = int(parts[0]), int(parts[1])
                    if n1 <= 0 or n2 <= 0:
                        raise ValueError("n1 和 n2 必须为正整数")
                    return "diagonal", (n1, n2)
                except Exception as exc:
                    print(f"输入错误: {exc}")
        if choice == "2":
            return "named_surface_cell", None
        if choice == "3":
            return "matrix2d", None
        print("请输入 1、2 或 3。")


def ask_terminations_detailed(candidates: list[dict[str, object]], hkl: tuple[int, int, int]) -> str:
    print(f"\n表面 {hkl_to_str(hkl)} 的可能终结面如下：")
    for item in candidates:
        print(f"  {item['index']}. {item['label']}")
    print("请输入要选择的终结面编号。")
    print("例如：1")
    print("或者：1 2")
    print("或者：all")
    return ask_text("请输入要选择的终结面编号", "all")


def ask_fixed_layers_detailed() -> int:
    print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
    print("输入 0 表示不固定任何层")
    print("输入 1 表示固定最下面 1 层")
    print("输入 2 表示固定最下面 2 层")
    while True:
        try:
            value = int(ask_text("请输入固定底部层数", "0"))
            if value < 0:
                raise ValueError("固定层数不能为负数")
            return value
        except Exception as exc:
            print(f"输入错误: {exc}")


def show_miller_selection_for_bulk(poscar: str | Path, symprec: float) -> tuple[int, list[tuple[int, int, int]], list[tuple[int, int, int]], object]:
    print("\n请输入需要列出的最大 Miller 指数")
    print("例如输入 3，则会分析到 (3 3 3) 范围内的对称不等价表面")
    max_miller = int(ask_text("max_miller", "3"))
    miller_info = inequivalent_miller_indices(poscar, max_miller=max_miller, symprec=symprec)
    available_hkls = [tuple(hkl) for hkl in miller_info["hkls"]]
    print("\n对称性分析结果：")
    print(f"  空间群: {miller_info['symmetry']['space_group_symbol']} ({miller_info['symmetry']['space_group_number']})")
    print(f"  晶系:   {miller_info['symmetry']['crystal_system']}")
    print("\n对称不等价表面列表：")
    for hkl in available_hkls:
        print(f"  {hkl_to_str(hkl)}   -> {hkl}")
    chosen_hkls = ask_surface_selection_detailed(available_hkls)

    from pymatgen.core import Structure

    structure = Structure.from_file(str(poscar))
    conv_structure, _, _ = standardize_bulk_structure(structure, symprec=symprec)
    return max_miller, available_hkls, chosen_hkls, conv_structure


def project_menu(project: Project, context: MenuContext) -> None:
    def show_config() -> None:
        cfg = project.config
        print_payload(
            {
                "root": project.root,
                "potcar_root": cfg.potcar_root,
                "scheduler": cfg.scheduler_type,
                "default_queue": cfg.default_queue,
                "default_nodes": cfg.default_nodes,
                "dry_run": cfg.dry_run,
                "directories": {
                    "material_library": project.material_library_root,
                    "mp_library": project.mp_library_root,
                    "inputs_root": project.inputs_root,
                    "generated_root": project.generated_root,
                    "runs_root": project.runs_root,
                    "analysis_root": project.analysis_root,
                },
            }
        )
        print("\nNote: workflow.toml controls default profiles and paths; menu inputs are one-time overrides.")

    def generate_config() -> None:
        path = write_default_config(project.root / "workflow.toml", overwrite=False)
        print(f"Config ready: {path}")
        if ask_yes_no("是否现在编辑 workflow.toml？请输入 yes 或 no", True):
            edit_file(path)
        try:
            project.config = load_config(path)
            print("Config loaded.")
        except Exception as exc:
            print(f"[WARN] workflow.toml could not be loaded after edit: {exc}")

    def generate_config() -> None:
        while True:
            path = write_default_config(project.root / "workflow.toml", overwrite=False)
            print("\nworkflow.toml")
            print("-------------")
            print(f"Config file: {path}")
            print("workflow.toml controls default profiles and paths; menu inputs are one-time overrides.")
            print("\n 01  Edit workflow.toml with editor")
            print(" 02  Update workflow.toml to current SiMatKit defaults")
            print(" 03  Reload workflow.toml")
            print("  0  Back")
            choice = ask_text("Selection", "0").strip()
            if choice in {"0", "q", "Q"}:
                return
            if choice in {"1", "01"}:
                edit_file(path)
                try:
                    project.config = load_config(path)
                    print("Config loaded.")
                except Exception as exc:
                    print(f"[WARN] workflow.toml could not be loaded after edit: {exc}")
            elif choice in {"2", "02"}:
                try:
                    result = sync_workflow_defaults(path)
                    project.config = load_config(path)
                except Exception as exc:
                    print(f"[ERROR] Could not update workflow.toml: {exc}")
                    continue
                print(f"[OK] Checked current defaults: {result['path']}")
                changed = list(result.get("changed") or [])
                if changed:
                    print("Updated stale defaults:")
                    for item in changed:
                        print(f"  - {item}")
                else:
                    print("No stale defaults needed updating.")
                preserved = list(result.get("preserved") or [])
                if preserved:
                    print("Preserved customized values:")
                    for item in preserved[:12]:
                        print(f"  - {item}")
                    if len(preserved) > 12:
                        print(f"  ... {len(preserved) - 12} more")
            elif choice in {"3", "03"}:
                try:
                    project.config = load_config(path)
                    print("Config reloaded.")
                except Exception as exc:
                    print(f"[ERROR] Could not reload workflow.toml: {exc}")
            else:
                print("Unknown selection.")

    def reload_config() -> None:
        project.config = load_config(project.root / "workflow.toml")

    def save_potcar_config(updates: dict[tuple[str, str], str | bool]) -> None:
        cfg_path = project.root / "workflow.toml"
        merged = dict(updates)
        family = str(merged.get(("vasp", "potcar_family"), project.config.potcar_family)).upper()
        pbe_root = str(merged.get(("paths", "potcar_pbe_root"), project.config.potcar_pbe_root))
        lda_root = str(merged.get(("paths", "potcar_lda_root"), project.config.potcar_lda_root))
        merged[("paths", "potcar_root")] = lda_root if family == "LDA" else pbe_root
        update_config_values(cfg_path, merged)
        reload_config()
        print(f"Updated: {cfg_path}")

    def print_potcar_status() -> None:
        cfg = project.config
        root = effective_potcar_root(cfg)
        print("\nPOTCAR settings")
        print("---------------")
        print(f"Current family: {cfg.potcar_family}")
        print(f"Effective root: {root}")
        print(f"PBE root:      {cfg.potcar_pbe_root}  [{'OK' if cfg.potcar_pbe_root.is_dir() else 'NOT FOUND'}]")
        print(f"LDA root:      {cfg.potcar_lda_root}  [{'OK' if cfg.potcar_lda_root.is_dir() else 'NOT FOUND'}]")
        print(f"PBE policy:    {cfg.potcar_pbe_policy}")
        print(f"Fallback:      {'yes' if cfg.potcar_allow_fallback else 'no'}")

    def check_potcar() -> None:
        while True:
            print_potcar_status()
            print("\n 01  Set PBE POTCAR root")
            print(" 02  Set LDA POTCAR root")
            print(" 03  Switch active POTCAR family")
            print(" 04  Toggle fallback when recommended PBE POTCAR is missing")
            print(" 05  Check POTCAR folders for elements")
            print("  0  Back")
            choice = ask_text("Selection", "0").strip()
            if choice in {"0", "q", "Q"}:
                return
            if choice in {"1", "01"}:
                value = ask_text("PBE POTCAR root", str(project.config.potcar_pbe_root)).strip()
                save_potcar_config({("paths", "potcar_pbe_root"): value})
            elif choice in {"2", "02"}:
                value = ask_text("LDA POTCAR root", str(project.config.potcar_lda_root)).strip()
                save_potcar_config({("paths", "potcar_lda_root"): value})
            elif choice in {"3", "03"}:
                value = ask_text("Active POTCAR family (PBE or LDA)", project.config.potcar_family).strip().upper()
                if value not in {"PBE", "LDA"}:
                    print("Please enter PBE or LDA.")
                    continue
                save_potcar_config({("vasp", "potcar_family"): value})
            elif choice in {"4", "04"}:
                new_value = not project.config.potcar_allow_fallback
                save_potcar_config({("vasp", "potcar_allow_fallback"): new_value})
            elif choice in {"5", "05"}:
                raw = ask_text("Elements to check, for example: Cu O P", "Cu").strip()
                try:
                    elements = parse_elements(raw)
                except ValueError as exc:
                    print(f"Input error: {exc}")
                    continue
                root = effective_potcar_root(project.config)
                for element in elements:
                    try:
                        folder = choose_potcar_folder(element, project.config)
                        path = root / folder / "POTCAR"
                        print(f"{element}: {folder} -> {path} [{'OK' if path.is_file() else 'NOT FOUND'}]")
                    except Exception as exc:
                        print(f"{element}: [ERROR] {exc}")
            else:
                print("Unknown selection.")

    def check_scheduler() -> None:
        def reload_scheduler_config() -> None:
            project.config = load_config(project.root / "workflow.toml")

        def save_scheduler_config(updates: dict[tuple[str, str], str | bool | int]) -> None:
            path = update_config_values(project.root / "workflow.toml", updates)
            reload_scheduler_config()
            print(f"Updated: {path}")

        def print_scheduler_status() -> None:
            cfg = project.config
            per_node = cfg.queue_cores.get(cfg.default_queue, cfg.queue_cores.get("mem64", 24))
            total = per_node * max(1, cfg.default_nodes)
            print("\nScheduler settings")
            print("------------------")
            print(f"Scheduler:       {cfg.scheduler_type}")
            print(f"Default queue:   {cfg.default_queue}")
            print(f"Default nodes:   {cfg.default_nodes}")
            print(f"Dry run:         {'yes' if cfg.dry_run else 'no'}")
            print(f"Auto queue:      {'yes' if cfg.auto_queue_select else 'no'}")
            print(f"VASP module:     {cfg.vasp_module}")
            print(f"Resource preview: queue={cfg.default_queue}, nodes={cfg.default_nodes}, total cores={total}, ptile={per_node}")
            print("Queues (cores per node):")
            for name, cores in sorted(cfg.queue_cores.items()):
                selectors = ", ".join(cfg.queue_host_selectors.get(name, ())) or "auto"
                print(f"  {name}: {cores}, hosts={selectors}")

        def print_lsf_result(result: object) -> None:
            command = " ".join(getattr(result, "command"))
            status = getattr(result, "status")
            output = getattr(result, "output")
            print(f"\n$ {command}")
            print(f"Status: {status}")
            print(output or "(no output)")

        while True:
            print_scheduler_status()
            print("\n 01  Set default queue")
            print(" 02  Set default node count")
            print(" 03  Toggle dry-run / live-submit")
            print(" 04  Set or update queue cores-per-node")
            print(" 05  Query LSF queues with bqueues")
            print(" 06  Query one LSF queue with bqueues -l")
            print(" 07  Query LSF hosts with bhosts")
            print(" 08  Toggle auto queue select flag")
            print("  0  Back")
            choice = ask_text("Selection", "0").strip()
            if choice in {"0", "q", "Q"}:
                return
            if choice in {"1", "01"}:
                queue = ask_text("Default queue", project.config.default_queue).strip()
                if not queue:
                    print("Queue cannot be empty.")
                    continue
                if queue not in project.config.queue_cores:
                    print(f"[WARN] Queue {queue} is not in scheduler.queues; set its cores-per-node with option 04.")
                save_scheduler_config({("scheduler", "default_queue"): queue})
            elif choice in {"2", "02"}:
                try:
                    nodes = max(1, int(ask_text("Default node count", str(project.config.default_nodes))))
                except ValueError:
                    print("Please enter a positive integer.")
                    continue
                save_scheduler_config({("scheduler", "default_nodes"): nodes})
            elif choice in {"3", "03"}:
                save_scheduler_config({("scheduler", "dry_run"): not project.config.dry_run})
            elif choice in {"4", "04"}:
                queue = ask_text("Queue name", project.config.default_queue).strip()
                try:
                    cores = max(1, int(ask_text("Cores per node", str(project.config.queue_cores.get(queue, 24)))))
                except ValueError:
                    print("Please enter a positive integer.")
                    continue
                save_scheduler_config({("scheduler.queues", queue): cores})
            elif choice in {"5", "05"}:
                print_lsf_result(query_lsf_queues())
            elif choice in {"6", "06"}:
                queue = ask_text("Queue name", project.config.default_queue).strip()
                print_lsf_result(query_lsf_queues(queue=queue, long=True))
            elif choice in {"7", "07"}:
                print_lsf_result(query_lsf_hosts())
            elif choice in {"8", "08"}:
                save_scheduler_config({("scheduler", "auto_queue_select"): not project.config.auto_queue_select})
            else:
                print("Unknown selection.")

    def vasp_profiles_menu() -> None:
        def choose_profile(default: str = "bulk_relax_isif2") -> str | None:
            names = sorted(project.config.vasp_profiles)
            print("\nAvailable profiles")
            print("------------------")
            for index, name in enumerate(names, start=1):
                print(f" {index:>2}  {name}")
            raw = ask_text("Profile name or number", default).strip()
            if raw.isdigit() and 1 <= int(raw) <= len(names):
                return names[int(raw) - 1]
            if raw in project.config.vasp_profiles:
                return raw
            print(f"[ERROR] Unknown profile: {raw}")
            return None

        def edit_one_profile_parameter() -> None:
            profile = choose_profile()
            if profile is None:
                return
            key = ask_text("INCAR parameter name, for example SIGMA, NPAR, EDIFFG", "SIGMA").strip()
            if not key:
                print("[ERROR] Parameter name cannot be empty.")
                return
            current = project.config.vasp_profiles.get(profile, {}).get(key.lower(), project.config.vasp_profiles.get(profile, {}).get(key.upper(), ""))
            value_text = ask_text(f"New value for {profile}.{key.upper()}", str(current)).strip()
            value = parse_toml_scalar(value_text)
            path = update_config_values(project.root / "workflow.toml", {(f"vasp.profiles.{profile}", key.lower()): value})
            project.config = load_config(path)
            print(f"Updated {profile}.{key.upper()} = {value}")

        def _profile_kspacing_source(profile: str, mode: str, values: dict[str, object]) -> tuple[object, str]:
            if "kspacing" in values:
                return values["kspacing"], "profile value"
            if mode == "surface":
                return (
                    project.config.kspacing_adsorption if "adsorption" in profile.lower() else project.config.kspacing_surface,
                    "global fallback",
                )
            if mode == "gamma":
                return project.config.kspacing_cluster, "gamma default"
            return project.config.kspacing_bulk, "global fallback"

        def _warn_old_kspacing(label: str, value: object) -> None:
            try:
                old = any(abs(float(value) - item) < 1e-12 for item in (0.20, 0.30))
            except (TypeError, ValueError):
                old = False
            if old:
                print(f"  [INFO] {label}={float(value):.2f} is a historical default; current conservative metal default is 0.25.")

        def print_effective_vasp_defaults() -> None:
            print("\nEffective VASP input defaults")
            print("-----------------------------")
            print("workflow.toml is the default source; workflow menu inputs are one-time overrides.")
            print("\nPOTCAR policy")
            print(f"  family: {project.config.potcar_family}")
            print(f"  effective root: {effective_potcar_root(project.config)}")
            print(f"  PBE policy: {project.config.potcar_pbe_policy}")
            print(f"  fallback allowed: {'yes' if project.config.potcar_allow_fallback else 'no'}")
            print("\nENCUT")
            print(f"  mode: {project.config.encut_mode} (auto from POTCAR ENMAX when profile encut is auto)")
            print(f"  round step: {project.config.encut_round_step} eV")
            print("\nKPOINTS fallbacks")
            print(f"  vasp.kspacing = {project.config.kspacing}")
            print(f"  vasp.kspacing_bulk = {project.config.kspacing_bulk}")
            print(f"  vasp.kspacing_surface = {project.config.kspacing_surface}")
            print(f"  vasp.kspacing_adsorption = {project.config.kspacing_adsorption}")
            print(f"  vasp.kspacing_cluster = {project.config.kspacing_cluster}")
            print(f"  bulk_scan_kpoints_mode = {project.config.bulk_scan_kpoints_mode}")
            for label, value in (
                ("vasp.kspacing", project.config.kspacing),
                ("vasp.kspacing_bulk", project.config.kspacing_bulk),
                ("vasp.kspacing_surface", project.config.kspacing_surface),
                ("vasp.kspacing_adsorption", project.config.kspacing_adsorption),
            ):
                _warn_old_kspacing(label, value)
            print("\nProfiles")
            for name, values in sorted(project.config.vasp_profiles.items()):
                lower_values = {str(key).lower(): value for key, value in values.items()}
                mode = str(lower_values.get("kpoints_mode", "auto"))
                kspacing, source = _profile_kspacing_source(name, mode, lower_values)
                encut = lower_values.get("encut", "(not set)")
                print(f"  {name}")
                print(f"    INCAR source: [vasp.profiles.{name}], ENCUT={encut}")
                print(f"    KPOINTS: mode={mode}, kspacing={kspacing} ({source})")
                if mode == "surface":
                    print(f"    vacuum_axis={lower_values.get('vacuum_axis', 'auto')}")
                if mode == "manual":
                    print(f"    kmesh={lower_values.get('kmesh', '(missing)')}")
                _warn_old_kspacing(f"vasp.profiles.{name}.kspacing", kspacing)
            print("\nTo update historical 0.20/0.30 defaults, use Project / Configuration -> Edit / generate workflow.toml -> Update workflow.toml to current SiMatKit defaults.")

        def print_vasp_preview_summary(preview: dict[str, object]) -> None:
            print("\nVASP input package preview")
            print("--------------------------")
            print(f"workdir: {preview.get('workdir')}")
            print(f"POSCAR: {preview.get('poscar')}")
            print(f"profile: {preview.get('profile')}")
            print("\nINCAR")
            incar = preview.get("incar")
            if isinstance(incar, dict):
                for key in sorted(incar):
                    print(f"  {key} = {incar[key]}")
            print(f"  ENCUT source: {preview.get('encut_mode')} / POTCAR ENMAX when ENCUT is auto")
            print("\nKPOINTS")
            print(f"  mode: {preview.get('kpoints_mode')}")
            print(f"  kspacing: {preview.get('kspacing')}")
            print(f"  vacuum_axis: {preview.get('vacuum_axis')}")
            print(f"  kmesh: {preview.get('kmesh')}")
            if preview.get("kpoints_file_preview"):
                print("  file preview:")
                for line in str(preview.get("kpoints_file_preview")).splitlines():
                    print(f"    {line}")
            print("\nPOTCAR")
            print(f"  elements: {', '.join(str(x) for x in preview.get('elements', []))}")
            folders = preview.get("potcar_folders")
            if isinstance(folders, list) and folders:
                print(f"  folders: {', '.join(str(x) for x in folders)}")
            enmax_rows = preview.get("potcar_enmax")
            if isinstance(enmax_rows, list) and enmax_rows:
                for row in enmax_rows:
                    if isinstance(row, dict):
                        print(f"  {row.get('element')}: {row.get('folder')} ENMAX={row.get('enmax')}")
            errors = list(preview.get("potcar_errors") or []) + list(preview.get("kpoints_errors") or [])
            if errors:
                print("\nWarnings / errors")
                for item in errors:
                    print(f"  - {item}")

        def print_kpoints_summary() -> None:
            print("\nCurrent KPOINTS settings")
            print("------------------------")
            print_kspacing_guidance(include_vacuum=True)
            print(f" global kspacing = {project.config.kspacing}")
            print(f" bulk kspacing = {project.config.kspacing_bulk}")
            print(f" surface kspacing = {project.config.kspacing_surface}")
            print(f" adsorption kspacing = {project.config.kspacing_adsorption}")
            for name, values in sorted(project.config.vasp_profiles.items()):
                mode = values.get("kpoints_mode", "(auto)")
                spacing = values.get("kspacing", "")
                vacuum = values.get("vacuum_axis", "")
                kmesh = values.get("kmesh", "")
                detail = f"mode={mode}"
                if spacing != "":
                    detail += f", kspacing={spacing}"
                if vacuum != "":
                    detail += f", vacuum_axis={vacuum}"
                if kmesh != "":
                    detail += f", kmesh={kmesh}"
                print(f" {name}: {detail}")

        def ask_positive_float(label: str, default: str = "0.25") -> float:
            while True:
                try:
                    value = float(ask_text(label, default))
                    if value <= 0:
                        raise ValueError("value must be positive")
                    return value
                except ValueError as exc:
                    print(f"[ERROR] {exc}")

        def ask_kmesh() -> list[int]:
            while True:
                raw = ask_text("Manual kmesh, for example 4 4 4 or 4 4 1", "4 4 4").strip()
                try:
                    value = parse_toml_scalar(raw)
                    if not isinstance(value, list) or len(value) != 3 or any(int(item) <= 0 for item in value):
                        raise ValueError("kmesh must contain exactly three positive integers")
                    return [int(item) for item in value]
                except Exception as exc:
                    print(f"[ERROR] {exc}")

        def edit_kpoints_settings() -> None:
            while True:
                print_kpoints_summary()
                print("\nKPOINTS settings")
                print("----------------")
                print(" 01  Edit global kspacing values")
                print(" 02  Set all bulk/surface/adsorption profile kspacing")
                print(" 03  Edit one profile kpoints_mode / kmesh / vacuum_axis")
                print("  0  Back")
                choice = ask_text("Selection", "0").strip()
                if choice in {"0", "q", "Q"}:
                    return
                if choice in {"1", "01"}:
                    bulk = ask_positive_float("vasp.kspacing_bulk", str(project.config.kspacing_bulk))
                    surface = ask_positive_float("vasp.kspacing_surface", str(project.config.kspacing_surface))
                    adsorption = ask_positive_float("vasp.kspacing_adsorption", str(project.config.kspacing_adsorption))
                    global_spacing = ask_positive_float("vasp.kspacing", str(project.config.kspacing))
                    path = update_config_values(
                        project.root / "workflow.toml",
                        {
                            ("vasp", "kspacing"): global_spacing,
                            ("vasp", "kspacing_bulk"): bulk,
                            ("vasp", "kspacing_surface"): surface,
                            ("vasp", "kspacing_adsorption"): adsorption,
                        },
                    )
                    project.config = load_config(path)
                    print("[OK] Updated global KPOINTS spacing values.")
                elif choice in {"2", "02"}:
                    spacing = ask_positive_float("Profile kspacing for bulk/surface/adsorption", "0.25")
                    updates = {
                        ("vasp.profiles.bulk_relax_isif2", "kspacing"): spacing,
                        ("vasp.profiles.bulk_static", "kspacing"): spacing,
                        ("vasp.profiles.surface_relax", "kspacing"): spacing,
                        ("vasp.profiles.adsorption_relax", "kspacing"): spacing,
                    }
                    path = update_config_values(project.root / "workflow.toml", updates)
                    project.config = load_config(path)
                    print(f"[OK] Updated profile kspacing to {spacing}.")
                elif choice in {"3", "03"}:
                    profile = choose_profile()
                    if profile is None:
                        continue
                    mode = ask_text("kpoints_mode (bulk/surface/gamma/manual)", str(project.config.vasp_profiles.get(profile, {}).get("kpoints_mode", "bulk"))).strip().lower()
                    if mode not in {"bulk", "surface", "gamma", "manual"}:
                        print("[ERROR] kpoints_mode must be bulk, surface, gamma, or manual.")
                        continue
                    updates: dict[tuple[str, str], str | bool | int | float | list[int]] = {(f"vasp.profiles.{profile}", "kpoints_mode"): mode}
                    if mode in {"bulk", "surface"}:
                        updates[(f"vasp.profiles.{profile}", "kspacing")] = ask_positive_float(f"{profile}.kspacing", str(project.config.vasp_profiles.get(profile, {}).get("kspacing", project.config.kspacing)))
                    if mode == "surface":
                        vacuum_axis = ask_text("vacuum_axis (auto/a/b/c)", str(project.config.vasp_profiles.get(profile, {}).get("vacuum_axis", "auto"))).strip().lower()
                        if vacuum_axis not in {"auto", "a", "b", "c"}:
                            print("[ERROR] vacuum_axis must be auto, a, b, or c.")
                            continue
                        updates[(f"vasp.profiles.{profile}", "vacuum_axis")] = vacuum_axis
                    if mode == "manual":
                        updates[(f"vasp.profiles.{profile}", "kmesh")] = ask_kmesh()
                    path = update_config_values(project.root / "workflow.toml", updates)
                    project.config = load_config(path)
                    print(f"[OK] Updated KPOINTS settings for {profile}.")
                else:
                    print("Unknown selection.")

        while True:
            print("\nVASP input profiles")
            print("-------------------")
            print("workflow.toml controls default profiles; workflow menu inputs are one-time overrides.")
            print("\n 01  View effective VASP input defaults")
            print(" 02  Edit INCAR profile parameter")
            print(" 03  Edit KPOINTS settings")
            print(" 04  Edit POTCAR policy / paths")
            print(" 05  Preview VASP input package from POSCAR")
            print("  0  Back")
            choice = ask_text("Selection", "0").strip()
            if choice in {"0", "q", "Q"}:
                return
            if choice in {"1", "01"}:
                print_effective_vasp_defaults()
            elif choice in {"2", "02"}:
                edit_one_profile_parameter()
            elif choice in {"3", "03"}:
                edit_kpoints_settings()
            elif choice in {"4", "04"}:
                check_potcar()
            elif choice in {"5", "05"}:
                poscar = resolve_menu_path(context, ask_text("POSCAR path", "POSCAR"))
                workdir = poscar.parent
                profile = choose_profile() or "bulk_relax_isif2"
                queue = ask_text("Queue", project.config.default_queue)
                try:
                    nodes = max(1, int(ask_text("Nodes", str(project.config.default_nodes))))
                except ValueError:
                    print("Please enter a positive integer.")
                    continue
                prepare_potcar = ask_yes_no("Check POTCAR mapping?", True)
                try:
                    print_vasp_preview_summary(
                        vasp_package_preview(workdir, poscar, project.config, profile=profile, queue=queue, nodes=nodes, prepare_potcar=prepare_potcar)
                    )
                except Exception as exc:
                    print(f"[ERROR] {exc}")
            else:
                print("Unknown selection.")

    def db_status() -> None:
        db_path = project.db_path
        db = project.db()
        try:
            total = int(db.conn.execute("SELECT COUNT(*) FROM tasks").fetchone()[0])
            by_type = db.conn.execute(
                "SELECT task_type, COUNT(*) AS count FROM tasks GROUP BY task_type ORDER BY count DESC, task_type"
            ).fetchall()
            by_status = db.conn.execute(
                "SELECT status, COUNT(*) AS count FROM tasks GROUP BY status ORDER BY count DESC, status"
            ).fetchall()
            recent = db.conn.execute(
                """
                SELECT id, task_type, name, status, updated_at, output_path
                FROM tasks
                ORDER BY id DESC
                LIMIT 5
                """
            ).fetchall()
        finally:
            db.close()

        print("\nProject database status")
        print("-----------------------")
        print(f"Database: {db_path}")
        print(f"Exists:   {'yes' if db_path.exists() else 'no'}")
        print(f"Size:     {db_path.stat().st_size if db_path.exists() else 0} bytes")
        print(f"Tasks:    {total}")
        if total == 0:
            print("\nNo workflow records yet. The database is initialized and ready.")
            return

        print("\nBy task type")
        for row in by_type:
            print(f"  {row['task_type']:<36} {row['count']:>5}")

        print("\nBy status")
        for row in by_status:
            print(f"  {row['status']:<20} {row['count']:>5}")

        print("\nRecent records")
        for row in recent:
            output = row["output_path"] or ""
            if len(output) > 70:
                output = "..." + output[-67:]
            print(f"  #{row['id']}  {row['task_type']}  {row['name']}  [{row['status']}]")
            print(f"       updated: {row['updated_at']}")
            if output:
                print(f"       output:  {output}")

    run_loop(
        project,
        "01 Project / Configuration",
        [
            MenuItem("01", "Show current config", show_config),
            MenuItem("02", "Edit / generate workflow.toml", generate_config),
            MenuItem("03", "Check / configure POTCAR paths", check_potcar),
            MenuItem("04", "Check scheduler / queue settings", check_scheduler),
            MenuItem("05", "View / edit VASP input profiles", vasp_profiles_menu),
            MenuItem("06", "Show project database status", db_status),
        ],
        context,
    )


def mp_menu(project: Project, context: MenuContext) -> None:
    def prompt_elements() -> str:
        while True:
            raw = ask_text("请输入目标元素（用空格或逗号分隔，例如: Cu P O 或 Cu, P, O）", "Cu P O")
            try:
                elements = parse_elements(raw)
            except ValueError as exc:
                print(f"输入错误: {exc}")
                continue
            print(f"已识别元素: {' '.join(elements)}")
            return " ".join(elements)

    def prompt_energy_max() -> float:
        print("\n请输入 energy_above_hull 的最大值 e_max（最小值默认 0）")
        print("提示：e_max 需为 0 到 0.5 之间的数字")
        while True:
            try:
                return validate_energy_max(float(ask_text("请输入最大值 e_max", "0.2")))
            except ValueError as exc:
                print(f"输入错误: {exc}")

    def prompt_num_sites_max() -> int:
        print("\n请输入体系所包含的最大原子数目 num_sites（要求 1 到 200）")
        while True:
            try:
                return validate_num_sites_max(int(ask_text("请输入 num_sites 最大值", "200")))
            except ValueError as exc:
                print(f"输入错误: {exc}")

    def prompt_query_mode() -> str:
        print("\n请选择 MP 查询方式")
        print("  1  组合查询：查询输入元素的所有非空组合，例如 Cu, P, O, Cu-P, Cu-O, P-O, Cu-P-O")
        print("  2  全元素查询：只查询同时包含所有输入元素的完整体系，例如 Cu-P-O")
        while True:
            choice = ask_text("请选择查询方式", "1").strip()
            if choice == "1":
                return QUERY_MODE_COMBINATIONS
            if choice == "2":
                return QUERY_MODE_FULL_SYSTEM
            try:
                return normalize_query_mode(choice)
            except ValueError:
                print("请输入 1 或 2。")

    def show_api_status() -> None:
        print_payload(get_mp_api_status(project))

    def show_library() -> None:
        status = mp_library_status(project)
        print("\nMP POSCAR library status")
        print("------------------------")
        print(f"Material library:        {status['material_library']}")
        print(f"MP library config value: {status['mp_library_config_value']}")
        print(f"MP library resolved:     {status['mp_library']}")
        print(f"MP library exists:       {'yes' if status['mp_library_exists'] else 'no'}")
        print(f"Total MP POSCAR files:   {status['mp_library_poscar_count']}")
        print(f"MP output directories:   {status['mp_output_directory_count']}")
        print(f"POSCAR leaf directories: {status['mp_poscar_leaf_directory_count']}")
        print(f"Latest MP output dir:    {status['latest_mp_output_dir'] or '(none)'}")
        warnings = status.get("warnings", [])
        if warnings:
            print("\nWarnings:")
            for warning in warnings:
                print(f"  - {warning}")

        print("\nMP output directories")
        print("---------------------")
        output_dirs = list(status.get("mp_output_directories", []))
        if not output_dirs:
            print("(none)")
        else:
            for index, row in enumerate(output_dirs, start=1):
                summary = "summary=yes" if row.get("has_materials_summary") else "summary=no"
                print(
                    f" {index:>3}  {row['directory']}  "
                    f"({row['poscar_count']} POSCAR, {row['leaf_directory_count']} leaf dirs, {summary})"
                )

        print("\nPOSCAR leaf directories")
        print("-----------------------")
        leaf_dirs = list(status.get("mp_library_poscar_directories", []))
        if not leaf_dirs:
            print("(none)")
        else:
            for index, row in enumerate(leaf_dirs, start=1):
                print(f" {index:>3}  {row['directory']}  ({row['poscar_count']} POSCAR files)")

    def set_library() -> None:
        print("\nMaterials Project POSCAR library")
        print("--------------------------------")
        print(f"Current MP library: {project.mp_library_root}")
        value = ask_text("New MP library path", str(project.config.mp_library)).strip()
        if not value:
            print("MP library path was not changed.")
            return
        path = update_config_values(project.root / "workflow.toml", {("directories", "mp_library"): value})
        project.config = load_config(path)
        project.mp_library_root.mkdir(parents=True, exist_ok=True)
        print(f"Updated MP library: {project.mp_library_root}")

    def choose_mp_poscar_directory() -> Path | None:
        rows = list_mp_output_directories(project)
        label = "MP output directories"
        if not rows:
            rows = list_mp_poscar_directories(project)
            label = "MP POSCAR leaf directories"
        if not rows:
            print("[ERROR] No MP POSCAR directories were found in the MP library or legacy inputs.")
            return None
        show_all = False
        while True:
            visible = rows if show_all else rows[:10]
            print(f"\n{label}")
            print("-" * len(label))
            for index, row in enumerate(visible, start=1):
                leaf_text = ""
                if "leaf_directory_count" in row:
                    leaf_text = f", {row['leaf_directory_count']} leaf dirs"
                print(f" {index:>3}  {row['directory']}  ({row['poscar_count']} POSCAR files{leaf_text})")
            if not show_all and len(rows) > len(visible):
                print(" more  Show all directories")
            print(" path  Enter a directory path manually")
            raw = ask_text("Select MP output directory number, more, or path", "1").strip()
            if raw.lower() == "more":
                show_all = True
                continue
            if raw.lower() == "path":
                manual = ask_text("Directory path", str(project.mp_library_root)).strip()
                if not manual:
                    return None
                return Path(manual).expanduser()
            if raw.isdigit() and 1 <= int(raw) <= len(visible):
                return Path(str(visible[int(raw) - 1]["directory"]))
            print("Please enter a valid directory number, more, or path.")

    def choose_poscars_in_directory(directory: Path) -> list[Path]:
        poscars = sorted(path for path in directory.rglob("POSCAR*") if path.is_file())
        if not poscars:
            print(f"[ERROR] No POSCAR files found in {directory}")
            return []
        print("\nPOSCAR files")
        print("------------")
        for index, poscar in enumerate(poscars, start=1):
            print(f" {index:>3}  {poscar}")
        while True:
            raw = ask_text("Select POSCAR numbers, for example 1 or 1 3, or all", "all").strip()
            if raw.lower() == "all":
                return poscars
            try:
                indexes = [int(token) for token in raw.replace(",", " ").split()]
                chosen = [poscars[index - 1] for index in indexes if 1 <= index <= len(poscars)]
            except Exception:
                chosen = []
            if chosen:
                return chosen
            print("Please enter valid POSCAR numbers or all.")

    def set_api_key() -> None:
        api_key = getpass("Materials Project API key（保存到当前系统用户的项目私有设置）: ")
        print_payload(save_mp_api_key(project, api_key))

    def print_mp_import_summary(payload: dict) -> None:
        print("\nMP POSCAR import summary")
        print("------------------------")
        print(f"Mode: {payload.get('mode')}")
        print(f"Imported files: {payload.get('count', 0)}")
        print(f"Target directory: {payload.get('target_dir')}")
        records = list(payload.get("records") or [])
        for index, row in enumerate(records[:20], start=1):
            name = row.get("poscar_filename") or Path(str(row.get("source", ""))).name
            print(f"\n  {index}. {name}")
            print(f"     source: {row.get('source')}")
            if payload.get("mode") == "reference":
                print(f"     reference: {row.get('source')}")
            else:
                print(f"     target: {row.get('target')}")
            formula = row.get("poscar_formula_reduced") or row.get("formula") or ""
            atoms = row.get("poscar_num_atoms") or row.get("nsites") or ""
            elements = row.get("poscar_elements") or row.get("elements_in_material") or ""
            print(f"     formula: {formula}, atoms: {atoms}, elements: {elements}")
            print(f"     space group: {row.get('space_group_symbol', 'unknown')} ({row.get('space_group_number', 'unknown')}), crystal system: {row.get('crystal_system', 'unknown')}")
            print(f"     cell type: {row.get('poscar_cell_type_estimate', 'unknown')}")
            if row.get("symmetry_warning"):
                print(f"     warning: {row.get('symmetry_warning')}")
        if len(records) > 20:
            print(f"\n  ... {len(records) - 20} more POSCAR records")
        if payload.get("manifest"):
            print(f"\nFull record: {payload.get('manifest')}")

    def download() -> None:
        elements = prompt_elements()
        energy = prompt_energy_max()
        nsites = prompt_num_sites_max()
        query_mode = prompt_query_mode()
        print(f"\nDefault MP library: {project.mp_library_root}")
        output_name = ask_text("输出目录名（留空则自动生成）", "")
        print_payload(download_mp_poscars(project, elements, energy, nsites, query_mode=query_mode, output_name=output_name or None))

    def import_from_library() -> None:
        source = choose_mp_poscar_directory()
        if source is None:
            return
        selected_poscars = choose_poscars_in_directory(source)
        if not selected_poscars:
            return
        print("\nImport mode")
        print("  1  copy: copy POSCAR files into inputs/bulk/from_mp")
        print("  2  reference: record source paths without copying POSCAR files")
        choice = ask_text("Mode", "1").strip()
        mode = "reference" if choice in {"2", "reference"} else "copy"
        payload = import_mp_poscars_to_project(project, source_dir=source, mode=mode, poscar_files=selected_poscars)
        print_mp_import_summary(payload)

    def summarize() -> None:
        source = choose_mp_poscar_directory()
        if source is None:
            return
        print_payload(summarize_downloaded_poscars(project, source_dir=source))
        return
        latest = find_latest_mp_output_dir(project)
        default = str(latest if latest is not None else project.mp_library_root)
        source_dir = ask_text("请输入需要统计的 POSCAR 目录", default)
        print_payload(summarize_downloaded_poscars(project, source_dir=source_dir))

    run_loop(
        project,
        "02 Materials Project / Structure Input",
        [
            MenuItem("01", "Show / check MP API key status", show_api_status),
            MenuItem("02", "Set or update MP API key", set_api_key),
            MenuItem("03", "Show MP POSCAR library status", show_library),
            MenuItem("04", "Set MP POSCAR library path", set_library),
            MenuItem("05", "Download POSCAR files from MP library", download),
            MenuItem("06", "Import MP library POSCARs into current project", import_from_library),
            MenuItem("07", "Summarize downloaded POSCAR files", summarize),
        ],
        context,
    )


def bulk_menu(project: Project, context: MenuContext) -> None:
    latest_bulk_path = project.path(".swf", "latest_bulk_poscars.json")

    def choose_poscar_mode() -> str:
        print("\nPOSCAR source mode")
        print("  1  Current directory POSCAR files")
        print("  2  Inputs recursive search")
        print("  3  Manual POSCAR file or directory path")
        while True:
            choice = ask_text("Mode", "1").strip()
            if choice == "1":
                return "current"
            if choice == "2":
                return "recursive"
            if choice == "3":
                return "manual"
            if choice in {"current", "recursive", "manual"}:
                return choice
            print("Please enter 1, 2, or 3.")

    def choose_lattice_basis() -> str:
        print("\nLattice basis for generated scan POSCAR files")
        print("  1  preserve_input: keep the input POSCAR lattice-vector directions")
        print("  2  conventional: pymatgen conventional standard cell")
        print("  3  refined: pymatgen refined cell")
        print("  4  primitive: pymatgen primitive standard cell")
        mapping = {"1": "preserve_input", "2": "conventional", "3": "refined", "4": "primitive"}
        while True:
            choice = ask_text("Lattice basis", "1").strip()
            if choice in mapping:
                return mapping[choice]
            if choice in set(mapping.values()):
                return choice
            print("Please enter 1, 2, 3, or 4.")

    def current_dir_poscars() -> list[Path]:
        return sorted(path for path in context.cwd.glob("POSCAR*") if path.is_file())

    def dirs_with_poscars(roots: list[Path]) -> list[Path]:
        seen: set[Path] = set()
        dirs: list[Path] = []
        for root in roots:
            if not root.exists():
                continue
            for poscar in root.rglob("POSCAR*"):
                if not poscar.is_file():
                    continue
                directory = poscar.parent.resolve()
                if directory not in seen:
                    seen.add(directory)
                    dirs.append(directory)
        return sorted(dirs, key=lambda path: str(path))

    def parse_poscar_selection(raw: str, poscars: list[Path]) -> list[Path]:
        if raw.strip().lower() == "all":
            return poscars
        selected: list[Path] = []
        for token in raw.replace(",", " ").split():
            index = int(token)
            if not 1 <= index <= len(poscars):
                raise ValueError(f"Selection out of range: {index}")
            selected.append(poscars[index - 1])
        return selected

    def select_poscars_from_directory(directory: Path) -> list[Path]:
        poscars = sorted(path for path in directory.glob("POSCAR*") if path.is_file())
        if not poscars:
            print("[ERROR] 未找到 POSCAR 文件。")
            print("请检查输入路径，或确认该目录中存在 POSCAR 或 POSCAR* 文件。")
            return []
        print("\nPOSCAR files")
        print("------------")
        for index, poscar in enumerate(poscars, start=1):
            print(f" {index:>3}  {poscar.name}")
        while True:
            raw = ask_text("Select POSCAR numbers, for example 1 or 1 3, or all", "all").strip()
            try:
                return parse_poscar_selection(raw, poscars)
            except Exception as exc:
                print(f"Input error: {exc}")

    def select_directory_then_poscars(directories: list[Path]) -> list[Path]:
        if not directories:
            print("[ERROR] 未找到 POSCAR 文件。")
            print("请检查 inputs/ 及其子目录中是否存在 POSCAR 或 POSCAR* 文件。")
            return []
        print("\nDirectories containing POSCAR files")
        print("-----------------------------------")
        for index, directory in enumerate(directories, start=1):
            count = len([path for path in directory.glob("POSCAR*") if path.is_file()])
            print(f" {index:>3}  {directory}  ({count} POSCAR files)")
        while True:
            raw = ask_text("Select directory number", "1").strip()
            if raw.isdigit() and 1 <= int(raw) <= len(directories):
                return select_poscars_from_directory(directories[int(raw) - 1])
            print("Please enter a valid directory number.")

    def choose_bulk_poscars() -> list[Path]:
        return choose_project_poscars(project, context)
        mode = choose_poscar_mode()
        if mode == "current":
            return select_poscars_from_directory(context.cwd)
        if mode == "recursive":
            return select_directory_then_poscars(dirs_with_poscars([project.path("inputs")]))
        raw = ask_text("Manual POSCAR file or directory path", str(default_bulk_poscar_source())).strip()
        if not raw:
            return []
        path = resolve_bulk_source(raw)
        if path.is_file():
            return [path]
        if path.is_dir():
            return select_poscars_from_directory(path)
        print("[ERROR] 未找到 POSCAR 文件。")
        print("请检查输入路径。")
        return []

    def save_latest_bulk_poscars(poscars: list[Path], symprec: float) -> None:
        payload = {"poscars": [str(path) for path in poscars], "symprec": symprec}
        latest_bulk_path.parent.mkdir(parents=True, exist_ok=True)
        latest_bulk_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    def load_latest_bulk_poscars() -> dict[str, object] | None:
        if not latest_bulk_path.exists():
            return None
        try:
            return json.loads(latest_bulk_path.read_text(encoding="utf-8"))
        except Exception:
            return None

    def default_bulk_poscar_source() -> Path:
        inputs = project.path("inputs")
        return inputs if inputs.exists() else context.cwd

    def resolve_bulk_source(source: str | Path) -> Path:
        path = Path(source)
        return path if path.is_absolute() else project.root / path

    def check_bulk_poscars(source: str | Path, mode: str) -> list[Path] | None:
        try:
            files = find_poscar_files(resolve_bulk_source(source), mode=mode)
        except Exception:
            print("[ERROR] 未找到 POSCAR 文件。")
            print("请检查输入路径，或确认 inputs/ 及其子目录中存在 POSCAR 或 POSCAR* 文件。")
            return None
        print(f"Found {len(files)} POSCAR file(s).")
        for poscar in files[:20]:
            print(f"  {poscar}")
        if len(files) > 20:
            print(f"  ... {len(files) - 20} more")
        return files

    def ask_bulk_scale_range() -> list[float]:
        print("\n请输入 bulk 晶格扫描的缩放范围。")
        print("最小值和最大值必须为正数，最大值必须大于最小值。")
        print("插值点数表示包含最小值和最大值在内的总点数，例如 5 -> 0.98 0.99 1.00 1.01 1.02。")
        while True:
            try:
                min_value = float(ask_text_multiline("请输入最小 scale factor", "0.98"))
                max_value = float(ask_text_multiline("请输入最大 scale factor", "1.02"))
                count = int(ask_text_multiline("请输入插值点数", "5"))
                scales = make_interpolated_scale_factors(min_value, max_value, count)
            except Exception as exc:
                print(f"输入错误: {exc}")
                print("请按要求重新输入：最小值 > 0，最大值 > 最小值，点数为不少于 2 的整数。")
                continue
            print("将生成以下 scale factors:")
            print("  " + " ".join(f"{value:.3f}" for value in scales))
            return scales

    def ask_bulk_kspacing() -> float:
        default = _configured_kspacing_default(project, "bulk_relax_isif2", project.config.kspacing_bulk)
        print("\nKPOINTS reciprocal-space spacing kspacing (A^-1)")
        print_kspacing_guidance()
        if any(abs(float(default) - old) < 1e-12 for old in (0.20, 0.30)):
            print(f"[INFO] Current workflow.toml uses historical kspacing={float(default):.2f}; the current conservative metal default is 0.25.")
        while True:
            try:
                value = float(ask_text("kspacing", f"{float(default):.2f}"))
                if value <= 0:
                    raise ValueError("kspacing must be positive")
                return value
            except ValueError as exc:
                print(f"[ERROR] {exc}")

    def ask_kmesh(default: str = "4 4 4") -> tuple[int, int, int]:
        while True:
            raw = ask_text("Manual KPOINTS kmesh, for example 4 4 4", default).replace(",", " ")
            parts = raw.split()
            try:
                if len(parts) != 3:
                    raise ValueError("please enter exactly 3 integers")
                return tuple(max(1, int(part)) for part in parts)  # type: ignore[return-value]
            except ValueError as exc:
                print(f"[ERROR] Invalid kmesh: {exc}")

    def ask_bulk_kpoints_mode() -> tuple[str, tuple[int, int, int] | None]:
        print("\nBulk scan KPOINTS mode")
        print("  1  fixed_kmesh_for_scan: recommended; all scan structures use one fixed KPOINTS mesh")
        print("  2  per_structure_kspacing: each scaled POSCAR gets KPOINTS from kspacing")
        print("  3  manual_kmesh: manually enter one fixed kmesh, for example 4 4 4")
        default_mode = str(getattr(project.config, "bulk_scan_kpoints_mode", BULK_KPOINTS_FIXED) or BULK_KPOINTS_FIXED)
        default_choice = {"fixed_kmesh_for_scan": "1", "per_structure_kspacing": "2", "manual_kmesh": "3"}.get(default_mode, "1")
        while True:
            choice = ask_text("Mode", default_choice).strip()
            if choice in {"1", BULK_KPOINTS_FIXED}:
                return BULK_KPOINTS_FIXED, None
            if choice in {"2", BULK_KPOINTS_PER_STRUCTURE}:
                return BULK_KPOINTS_PER_STRUCTURE, None
            if choice in {"3", BULK_KPOINTS_MANUAL}:
                return BULK_KPOINTS_MANUAL, ask_kmesh()
            print("Please enter 1, 2, or 3.")

    def print_bulk_generation_summary(payload: dict[str, object], kspacing: float) -> None:
        rows = list(payload.get("rows") or [])
        created = sum(1 for row in rows if isinstance(row, dict) and row.get("status") in {"created", "dry_run", "submitted"})
        skipped = sum(1 for row in rows if isinstance(row, dict) and row.get("status") == "skipped_existing")
        fixed_meshes = sorted({tuple(row.get("fixed_kmesh", [])) for row in rows if isinstance(row, dict) and row.get("fixed_kmesh")})
        print("\nBulk scan inputs generated")
        print("--------------------------")
        print(f"Created structures: {created}")
        print(f"Skipped existing: {skipped}")
        print(f"KPOINTS mode: {payload.get('bulk_kpoints_mode') or BULK_KPOINTS_PER_STRUCTURE}")
        print(f"KPOINTS kspacing used for estimate: {kspacing:.3f} A^-1")
        print("KPOINTS convention: reciprocal lattice vectors include 2*pi")
        if fixed_meshes:
            print("Fixed kmesh: " + ", ".join(" ".join(str(value) for value in mesh) for mesh in fixed_meshes))
        elif payload.get("manual_kmesh"):
            print("Manual kmesh: " + " ".join(str(value) for value in payload["manual_kmesh"]))  # type: ignore[index]
        roots = list(payload.get("roots") or [])
        if roots:
            print("Output roots:")
            for root in roots:
                print(f"  {root}")
        print("\nGenerated files: POSCAR, INCAR, KPOINTS, POTCAR")
        print("vasp.lsf is not generated here; use 08 VASP Job Management before submit.")
        if payload.get("task_record_warning"):
            print(f"[WARN] {payload['task_record_warning']}")

    def _print_lattice(metrics: dict) -> None:
        if not metrics:
            return
        print(
            "  lattice: "
            f"a={float(metrics.get('a', 0.0)):.6f}, b={float(metrics.get('b', 0.0)):.6f}, c={float(metrics.get('c', 0.0)):.6f}, "
            f"alpha={float(metrics.get('alpha', 0.0)):.3f}, beta={float(metrics.get('beta', 0.0)):.3f}, gamma={float(metrics.get('gamma', 0.0)):.3f}, "
            f"V={float(metrics.get('volume', 0.0)):.6f}"
        )

    def print_bulk_analysis_compact(payload: dict) -> None:
        print("\nBulk scan analysis summary")
        print("--------------------------")
        print(f"Scan root: {payload.get('scan_root')}")
        analyses = list(payload.get("analyses") or [])
        if not analyses:
            print("No bulk scan roots were analyzed.")
            return
        for item in analyses:
            results = list(item.get("results") or [])
            position = classify_best_volume_position(results)
            best = position.get("best")
            eos = item.get("eos") or {}
            response = item.get("lattice_response_fit") or {}
            print(f"\nRoot: {item.get('root')}")
            print(f"  calculation folders: {item.get('case_count', 0)}")
            print(f"  converged points: {item.get('converged_count', 0)}")
            if best:
                print(f"  lowest energy: {best.get('directory')}  E={float(best.get('energy')):.8f} eV")
                _print_lattice(best.get("metrics") or {})
                parameter_position = classify_best_parameter_boundaries(results) if response.get("applicable") else position
                if parameter_position.get("is_boundary"):
                    side = "smaller-volume" if position.get("extension_side") == "lower_volume" else "larger-volume"
                    detail = parameter_position.get("boundaries") or side
                    print(f"  [WARN] lowest-energy point is at the scan boundary ({detail}); run 04 to extend the affected parameter axis.")
            else:
                print("  lowest energy: unavailable")
            if response.get("applicable"):
                print(f"  lattice response: {response.get('method')}  reliable={'yes' if response.get('reliable') else 'no'}")
                if response.get("success"):
                    print(f"  fit quality: RMSE={float(response.get('rmse_meV_per_atom', 0.0)):.4f} meV/atom, R2={float(response.get('r_squared', 0.0)):.6f}")
                if response.get("reliable") and response.get("optimum_lattice"):
                    print("  fitted optimum:")
                    _print_lattice(response.get("optimum_lattice") or {})
                for warning in response.get("warnings") or []:
                    print(f"  [WARN] {warning}")
            elif eos.get("success"):
                print(f"  EOS fitting: success  v0={float(eos.get('v0')):.6f}  e0={float(eos.get('e0')):.8f}")
            else:
                print(f"  EOS fitting: not available ({eos.get('message', 'not enough data')})")
            kpoints = item.get("kpoints") or {}
            if kpoints.get("warning"):
                print(f"  [WARN] {kpoints['warning']}")
            elif kpoints:
                meshes = kpoints.get("unique_meshes") or []
                if meshes:
                    mesh = meshes[0].get("kmesh") if isinstance(meshes[0], dict) else None
                    if mesh:
                        print("  KPOINTS mesh: " + " ".join(str(value) for value in mesh))
        if payload.get("task_record_warning"):
            print(f"[WARN] {payload['task_record_warning']}")

    def print_bulk_optimization_compact(payload: dict) -> None:
        rows = list(payload.get("rows") or [])
        created = sum(1 for row in rows if row.get("status") == "created")
        skipped = sum(1 for row in rows if str(row.get("status", "")).startswith("skipped"))
        eos_created = sum(1 for row in rows if row.get("method") == "eos_fitted" and row.get("status") == "created")
        eos_skipped = sum(1 for row in rows if row.get("method") == "eos_fitted" and str(row.get("status", "")).startswith("skipped"))
        response_created = sum(1 for row in rows if row.get("method") == "response_surface_fitted" and row.get("status") == "created")
        response_skipped = sum(1 for row in rows if row.get("method") == "response_surface_fitted" and str(row.get("status", "")).startswith("skipped"))
        boundary_created = sum(1 for row in rows if row.get("method") == "boundary_volume_extension" and row.get("status") == "created")
        boundary_skipped = sum(1 for row in rows if row.get("method") == "boundary_volume_extension" and str(row.get("status", "")).startswith("skipped"))
        refine_created = sum(1 for row in rows if row.get("method") == "low_energy_linear_interpolation" and row.get("status") == "created")
        refine_skipped = sum(1 for row in rows if row.get("method") == "low_energy_linear_interpolation" and str(row.get("status", "")).startswith("skipped"))
        print("\nBulk lattice optimization inputs")
        print("--------------------------------")
        print(f"Created structures: {created}")
        print(f"Skipped existing: {skipped}")
        print(f"EOS fitted: created={eos_created}, skipped={eos_skipped}")
        print(f"Response-surface fitted: created={response_created}, skipped={response_skipped}")
        print(f"Boundary extension: created={boundary_created}, skipped={boundary_skipped}")
        print(f"Low-energy interpolation: created={refine_created}, skipped={refine_skipped}")
        roots = sorted({str(row.get("root")) for row in rows if row.get("root")})
        if roots:
            print("Output roots:")
            for root in roots:
                print(f"  {root}")
        shown = 0
        for row in rows:
            if row.get("status") != "created":
                continue
            print(f"  - {row.get('label')} ({row.get('method')})")
            _print_lattice(row.get("metrics") or {})
            shown += 1
            if shown >= 8:
                remaining = max(0, created - shown)
                if remaining:
                    print(f"  ... {remaining} more created structures")
                break
        print("vasp.lsf is not generated here; use 08 VASP Job Management before submit.")
        if payload.get("task_record_warning"):
            print(f"[WARN] {payload['task_record_warning']}")

    def print_optimized_bulk_export_summary(payload: dict) -> None:
        outputs = list(payload.get("outputs") or [])
        print("\nOptimized bulk POSCAR export")
        print("----------------------------")
        print(f"Exported or updated: {payload.get('exported', 0)}")
        print(f"Skipped: {payload.get('skipped', 0)}")
        for index, row in enumerate(outputs[:20], start=1):
            if not isinstance(row, dict):
                continue
            info = row.get("structure_info") if isinstance(row.get("structure_info"), dict) else {}
            formula = info.get("reduced_formula") or info.get("formula") or "unknown"
            sg_symbol = info.get("space_group_symbol", "unknown")
            sg_number = info.get("space_group_number", "unknown")
            cell_type = info.get("cell_type_estimate", "unknown")
            print(f"\n {index}. {row.get('status', '')}  method={row.get('method', '')}")
            print(f"    POSCAR: {row.get('poscar', '')}")
            print(f"    formula: {formula}, space group: {sg_symbol} ({sg_number}), cell type: {cell_type}")
            archive = row.get("library_archive")
            if archive:
                print(f"    Calculation archive: {archive.get('status')}  {archive.get('archive_dir', '')}")
                if archive.get('error'):
                    print(f"    [WARN] Archive failed (local export retained): {archive['error']}")
                for warning in archive.get('warnings', []):
                    print(f"    [WARN] {warning}")
                for name, path in archive.get('plots', {}).items():
                    print(f"    {name}: {path}")
            if row.get("boundary_risk"):
                print(f"    [WARN] exported from boundary minimum; side={row.get('boundary_side', '')}")
        if len(outputs) > 20:
            print(f"\n... {len(outputs) - 20} more records omitted from screen output.")
        print(f"\nManifest summary: {project.path('inputs', 'bulk', 'optimized_bulk_exports.json')}")
        if payload.get("task_record_warning"):
            print(f"[WARN] {payload['task_record_warning']}")

    def parse_bulk_system_selection(raw: str, systems: list[dict]) -> list[Path]:
        text = raw.strip().lower()
        if text in {"all", "*"}:
            return [Path(str(system["root"])) for system in systems]
        selected: list[Path] = []
        seen: set[Path] = set()
        for token in text.replace(",", " ").split():
            if not token.isdigit():
                raise ValueError(f"invalid selection token: {token}")
            index = int(token)
            if not 1 <= index <= len(systems):
                raise ValueError(f"selection out of range: {token}")
            path = Path(str(systems[index - 1]["root"]))
            if path not in seen:
                seen.add(path)
                selected.append(path)
        return selected

    def choose_bulk_scan_system_roots() -> list[Path]:
        payload = discover_bulk_scan_systems(project)
        systems = list(payload.get("systems") or [])
        print("\nBulk scan systems")
        print("-----------------")
        if payload.get("message"):
            print(payload["message"])
        for index, system in enumerate(systems, start=1):
            analysis = "missing" if system.get("analysis_missing") else "ready"
            if system.get("analysis_error"):
                analysis = "error"
            best = system.get("best_directory") or "-"
            energy = system.get("best_energy")
            energy_text = f"{float(energy):.8f}" if energy is not None else "-"
            boundary = "yes" if system.get("boundary_risk") else "no"
            print(
                f" {index:>3}  {system['name']:<45} "
                f"cases={system['case_count']}  analysis={analysis}  "
                f"conv={system.get('converged_count', 0)}  best={best}  E={energy_text}  boundary={boundary}"
            )
            print(f"      {system['root']}")
        print("  m  manual path")
        raw = ask_text("Select bulk systems, for example 1 or 1 2 or all", "1" if systems else "m").strip().lower()
        if raw in {"m", "manual"}:
            root = resolve_menu_path(context, ask_text("Bulk scan root", str(project.path("generated", "bulk"))))
            if not root.exists():
                print(f"[ERROR] Bulk scan root not found: {root}")
                return []
            return [root]
        try:
            return parse_bulk_system_selection(raw, systems)
        except ValueError as exc:
            print(f"[ERROR] Invalid bulk system selection: {exc}")
            return []

    def analyze_poscar_info() -> None:
        poscars = choose_bulk_poscars()
        if not poscars:
            return
        symprec = float(ask_text("symprec", "0.01"))
        payload = analyze_poscar_files(project, poscars, symprec=symprec)
        save_latest_bulk_poscars(poscars, symprec)
        print_poscar_analysis_summary(payload, "Bulk POSCAR analysis summary")
        return
        print("\n可以输入单个 POSCAR 文件，也可以输入包含多层子目录的 inputs 目录。")
        source = ask_text("POSCAR file or directory", str(default_bulk_poscar_source()))
        mode = choose_poscar_mode()
        if check_bulk_poscars(source, mode) is None:
            return
        symprec = float(ask_text("symprec", "0.01"))
        print_payload(analyze_poscars(project, source=source, mode=mode, symprec=symprec))

    def generate_scan() -> None:
        latest = load_latest_bulk_poscars()
        poscars: list[Path] = []
        symprec_default = "0.01"
        if latest and latest.get("poscars"):
            print("\nLatest analyzed bulk POSCAR files")
            print("---------------------------------")
            for index, path in enumerate(list(latest.get("poscars") or []), start=1):
                print(f" {index:>3}  {path}")
            if ask_yes_no("Use the latest analyzed POSCAR files?", True):
                poscars = [Path(str(path)) for path in latest.get("poscars", [])]
                symprec_default = str(latest.get("symprec", 0.01))
        if not poscars:
            poscars = choose_bulk_poscars()
        if not poscars:
            return
        scales = ask_bulk_scale_range()
        lattice_basis = choose_lattice_basis()
        symprec = float(ask_text("symprec", symprec_default))
        kspacing = ask_bulk_kspacing()
        bulk_kpoints_mode, manual_kmesh = ask_bulk_kpoints_mode()
        payload = generate_symmetry_bulk_scan_from_poscars(
            project,
            poscars,
            scales=scales,
            lattice_basis=lattice_basis,
            symprec=symprec,
            queue=None,
            nodes=None,
            submit=False,
            prepare_potcar=True,
            prepare_lsf=False,
            kspacing=kspacing,
            bulk_kpoints_mode=bulk_kpoints_mode,
            manual_kmesh=manual_kmesh,
        )
        print_bulk_generation_summary(payload, kspacing)
        return
        print("\n可以输入单个 POSCAR 文件，也可以输入包含多层子目录的 inputs 目录。")
        source = ask_text("POSCAR file or directory", str(default_bulk_poscar_source()))
        mode = choose_poscar_mode()
        if check_bulk_poscars(source, mode) is None:
            return
        scales = ask_bulk_scale_range()
        symmetry_mode = choose_symmetry_mode()
        symprec = float(ask_text("symprec", "0.01"))
        queue = ask_text("Queue", project.config.default_queue)
        print_payload(
            generate_symmetry_bulk_scan(
                project,
                source=source,
                scales=scales,
                mode=mode,
                symmetry_mode=symmetry_mode,
                symprec=symprec,
                queue=queue,
                submit=False,
                prepare_potcar=True,
            )
        )

    def analyze_results() -> None:
        roots = choose_bulk_scan_system_roots()
        if not roots:
            return
        for root in roots:
            payload = analyze_bulk(project, root=root)
            print_bulk_analysis_compact(payload)

    def _optimize_lattice_legacy_unused() -> None:
        roots = choose_bulk_scan_system_roots()
        if not roots:
            return
        print("\nBulk lattice optimization mode")
        print("  1  Extend the scan boundary along affected lattice parameter(s)")
        print("  2  Refine near the fitted/calculated minimum")
        print("  3  Run both when applicable")
        mode_choice = ask_text("Mode", "3").strip()
        if mode_choice == "1":
            run_boundary = True
            run_interpolation = False
        elif mode_choice == "2":
            run_boundary = False
            run_interpolation = True
        elif mode_choice == "3":
            run_boundary = True
            run_interpolation = True
        else:
            print("Please enter 1, 2, or 3.")
            return
        print("\nBulk lattice optimization summary")
        print("---------------------------------")
        optimization_roots: list[tuple[Path, int]] = []
        for selected_root in roots:
            analysis = load_or_analyze_bulk_scan_results(project, root=selected_root)
            for item in analysis.get("analyses", []):
                root_dir = Path(str(item.get("root")))
                boundary_count = 0
                results = item.get("results", [])
                response = item.get("lattice_response_fit") or {}
                position = classify_best_parameter_boundaries(results) if response.get("applicable") else classify_best_volume_position(results)
                best = position.get("best")
                eos = item.get("eos", {})
                print(f"Root: {root_dir}")
                print(f"  converged points: {item.get('converged_count', 0)}")
                if best:
                    print(f"  best calculated: {best.get('directory')}  E = {float(best.get('energy')):.8f}")
                    _print_lattice(best.get("metrics") or {})
                    if position.get("is_boundary"):
                        side = position.get("boundaries") or ("smaller-volume" if position.get("extension_side") == "lower_volume" else "larger-volume")
                        print(f"  [WARN] best calculated point is on the scan boundary: {side}.")
                        if run_boundary and ask_yes_no(f"Generate extra scan points for {root_dir.name} along the missing parameter side(s)?", True):
                            try:
                                boundary_count = max(1, int(ask_text_multiline(f"Number of boundary extension structures for {root_dir.name}", "3")))
                            except ValueError:
                                print("Please enter an integer value.")
                                return
                    else:
                        print("  best calculated point is bracketed by lower/higher volume data.")
                if response.get("applicable"):
                    print(f"  response surface: reliable={'yes' if response.get('reliable') else 'no'}, RMSE={float(response.get('rmse_meV_per_atom', 0.0)):.4f} meV/atom")
                elif eos.get("success"):
                    print(f"  EOS fitted: success  v0 = {float(eos['v0']):.6f}  e0 = {float(eos['e0']):.6f}")
                else:
                    print(f"  EOS fitted: not available ({eos.get('message', 'not enough data')})")
                optimization_roots.append((root_dir, boundary_count))
        if not optimization_roots:
            print("[ERROR] No bulk scan systems were available for optimization.")
            return
        try:
            low_count = max(2, int(ask_text_multiline("请输入最低能量附近用于加密的能量点数量", "5")))
            insertions = max(0, int(ask_text_multiline("请输入每两个相邻点之间插入几个新缩放点", "1")))
        except ValueError:
            print("Please enter integer values.")
            return
        for root_dir, boundary_count in optimization_roots:
            payload = optimize_bulk_lattice_from_analysis(
                project,
                root=root_dir,
                low_energy_point_count=low_count,
                insertions_per_segment=insertions,
                boundary_extension_count=boundary_count,
            )
            print_bulk_optimization_compact(payload)
        return
        for item in analysis.get("analyses", []):
            results = item.get("results", [])
            position = classify_best_volume_position(results)
            best = position.get("best")
            eos = item.get("eos", {})
            print(f"Root: {item.get('root')}")
            print(f"  converged points: {item.get('converged_count', 0)}")
            if best:
                print(f"  best calculated: {best.get('directory')}  E = {float(best.get('energy')):.8f}")
                _print_lattice(best.get("metrics") or {})
                if position.get("is_boundary"):
                    has_boundary = True
                    side = "smaller-volume" if position.get("extension_side") == "lower_volume" else "larger-volume"
                    print(f"  [WARN] best calculated point is on the volume boundary; missing {side} data.")
            if eos.get("success"):
                print(f"  EOS fitted: success  v0 = {float(eos['v0']):.6f}  e0 = {float(eos['e0']):.6f}")
            else:
                print(f"  EOS fitted: not available ({eos.get('message', 'not enough data')})")
        boundary_count = 0
        if has_boundary and ask_yes_no("Generate extra scan points on the missing volume side?", True):
            try:
                boundary_count = max(1, int(ask_text_multiline("Number of boundary extension structures", "3")))
            except ValueError:
                print("Please enter an integer value.")
                return
        try:
            low_count = max(2, int(ask_text_multiline("请输入最低能量附近用于加密的能量点数量", "5")))
            insertions = max(0, int(ask_text_multiline("请输入每两个相邻点之间插入几个新缩放点", "1")))
        except ValueError:
            print("Please enter integer values.")
            return
        payload = optimize_bulk_lattice_from_analysis(
            project,
            root=scan_root,
            low_energy_point_count=low_count,
            insertions_per_segment=insertions,
            boundary_extension_count=boundary_count,
        )
        print_bulk_optimization_compact(payload)

    def optimize_lattice() -> None:
        roots = choose_bulk_scan_system_roots()
        if not roots:
            return
        print("\nBulk lattice optimization mode")
        print("  1  Boundary extension for volume-boundary minimum")
        print("  2  Low-energy interpolation near bracketed minimum")
        print("  3  Run both when applicable")
        mode_choice = ask_text("Mode", "3").strip()
        if mode_choice == "1":
            run_boundary = True
            run_interpolation = False
        elif mode_choice == "2":
            run_boundary = False
            run_interpolation = True
        elif mode_choice == "3":
            run_boundary = True
            run_interpolation = True
        else:
            print("Please enter 1, 2, or 3.")
            return

        print("\nBulk lattice optimization summary")
        print("---------------------------------")
        optimization_roots: list[tuple[Path, int]] = []
        for selected_root in roots:
            analysis = load_or_analyze_bulk_scan_results(project, root=selected_root)
            for item in analysis.get("analyses", []):
                root_dir = Path(str(item.get("root")))
                boundary_count = 0
                results = item.get("results", [])
                position = classify_best_volume_position(results)
                best = position.get("best")
                eos = item.get("eos", {})
                print(f"Root: {root_dir}")
                print(f"  converged points: {item.get('converged_count', 0)}")
                if best:
                    print(f"  best calculated: {best.get('directory')}  E = {float(best.get('energy')):.8f}")
                    _print_lattice(best.get("metrics") or {})
                    if position.get("is_boundary"):
                        side = "smaller-volume" if position.get("extension_side") == "lower_volume" else "larger-volume"
                        print(f"  [WARN] best calculated point is on the volume boundary; missing {side} data.")
                        if run_boundary and ask_yes_no(f"Generate extra scan points for {root_dir.name} on the missing volume side?", True):
                            try:
                                boundary_count = max(1, int(ask_text_multiline(f"Number of boundary extension structures for {root_dir.name}", "3")))
                            except ValueError:
                                print("Please enter an integer value.")
                                return
                    else:
                        print("  best calculated point is bracketed by lower/higher volume data.")
                if eos.get("success"):
                    print(f"  EOS fitted: success  v0 = {float(eos['v0']):.6f}  e0 = {float(eos['e0']):.6f}")
                else:
                    print(f"  EOS fitted: not available ({eos.get('message', 'not enough data')})")
                optimization_roots.append((root_dir, boundary_count))
        if not optimization_roots:
            print("[ERROR] No bulk scan systems were available for optimization.")
            return

        low_count = 2
        insertions = 0
        if run_interpolation:
            try:
                low_count = max(2, int(ask_text_multiline("请输入最低能量附近用于加密的能量点数量", "5")))
                insertions = max(0, int(ask_text_multiline("请输入每两个相邻点之间插入几个新缩放点", "1")))
            except ValueError:
                print("Please enter integer values.")
                return
        for root_dir, boundary_count in optimization_roots:
            payload = optimize_bulk_lattice_from_analysis(
                project,
                root=root_dir,
                low_energy_point_count=low_count,
                insertions_per_segment=insertions,
                boundary_extension_count=boundary_count,
            )
            print_bulk_optimization_compact(payload)

    def export_optimized_inputs() -> None:
        roots = choose_bulk_scan_system_roots()
        if not roots:
            return
        allow_boundary = True
        boundary_roots: list[str] = []
        for selected_root in roots:
            analysis = load_or_analyze_bulk_scan_results(project, root=selected_root)
            for item in analysis.get("analyses", []):
                response = item.get("lattice_response_fit") or {}
                position = classify_best_parameter_boundaries(item.get("results", [])) if response.get("applicable") else classify_best_volume_position(item.get("results", []))
                if position.get("is_boundary"):
                    boundary_roots.append(str(item.get("root")))
        if boundary_roots:
            print("\n[WARN] The best calculated point is on the volume boundary for these systems:")
            for root in boundary_roots:
                print(f"  {root}")
            print("These optimized POSCARs may need extra boundary scan points before final slab generation.")
            allow_boundary = ask_yes_no("Export boundary-risk optimized POSCARs anyway?", False)
        for root in roots:
            payload = export_optimized_bulk_to_inputs(project, root=root, prefer="eos_fitted", allow_boundary_export=allow_boundary,
                                                    archive_to_library=True)
            print_optimized_bulk_export_summary(payload)

    def show_bulk_summary() -> None:
        scan_root = ask_text("Bulk scan root", str(project.path("generated", "bulk")))
        payload = summarize_bulk_workflow(project, root=scan_root)
        print("\nBulk workflow summary")
        print("---------------------")
        if payload.get("message"):
            print(payload["message"])
        for item in payload.get("roots", []):
            print(f"Root: {item.get('root')}")
            print(f"  calculation folders: {item.get('case_count', 0)}")
            if item.get("analysis_missing"):
                print("  analysis: missing; run 03 Analyze bulk scan results and run EOS fitting")
            else:
                counts = item.get("status_counts", {})
                status_text = ", ".join(f"{key}={value}" for key, value in sorted(counts.items())) or "none"
                print(f"  status: {status_text}")
                best = item.get("best_calculated") or {}
                metrics = best.get("metrics") or {}
                if best:
                    print(f"  lowest energy: {best.get('directory')}  E={float(best.get('energy')):.8f} eV")
                    print(
                        "  lattice: "
                        f"a={float(metrics.get('a', 0.0)):.6f}, b={float(metrics.get('b', 0.0)):.6f}, c={float(metrics.get('c', 0.0)):.6f}, "
                        f"alpha={float(metrics.get('alpha', 0.0)):.3f}, beta={float(metrics.get('beta', 0.0)):.3f}, gamma={float(metrics.get('gamma', 0.0)):.3f}, "
                        f"V={float(metrics.get('volume', 0.0)):.6f}"
                    )
                eos = item.get("eos") or {}
                if eos.get("success"):
                    print(f"  EOS: v0={float(eos.get('v0')):.6f}, e0={float(eos.get('e0')):.8f}, b0_GPa={float(eos.get('b0_GPa')):.3f}")
                    print(f"  EOS fitted POSCAR: {item.get('eos_fitted_poscar') or 'not exported yet'}")
                else:
                    print(f"  EOS: not available ({eos.get('message') or 'not enough data'})")
            opt = item.get("lattice_optimization") or {}
            print(f"  refinement inputs: created={opt.get('refinement_created', 0)}, skipped={opt.get('refinement_skipped', 0)}")
            print("")
        print(f"Summary JSON: {project.path('analysis', 'bulk_workflow_summary.json')}")

    run_loop(
        project,
        "03 Bulk Workflow",
        [
            MenuItem("01", "Analyze POSCAR symmetry / lattice information", analyze_poscar_info),
            MenuItem("02", "Generate symmetry-aware ISIF=2 bulk scan inputs", generate_scan),
            MenuItem("03", "Analyze bulk scan results and run EOS fitting", analyze_results),
            MenuItem("04", "Optimize lattice constants / export refined bulk inputs", optimize_lattice),
            MenuItem("05", "Export optimized bulk to inputs/bulk and opt_bulk library", export_optimized_inputs),
            MenuItem("06", "List bulk workflow records", show_bulk_summary),
        ],
        context,
    )


def choose_surface_seam_output(report: dict[str, Any]) -> tuple[bool, list[int] | None]:
    from ..workflows.surface_slip_output import parse_seam_counts

    print("\nOutput filter: atoms in EACH of the three seam bands (not the total).")
    print("Excludes ideal-domain perimeter atoms; includes retained/reconstructed seam atoms.")
    print("Corner-neighbour seam atoms are assigned once to a neighbouring band.")
    print("Available count -> candidate structures:")
    for count, number in report["candidates_by_count"].items():
        print(f"  {count} -> {number}")
    while True:
        raw = ask_text("Atoms per band: all, 0, 0 1 3, or inclusive range 0-3 (q cancels)", "all")
        if raw.strip().lower() == "q":
            print("[INFO] Cancelled; no output files were written.")
            return False, None
        try:
            chosen = parse_seam_counts(raw, report["available_counts"])
            break
        except ValueError as exc:
            print(f"[WARN] {exc}")
    count = sum(number for value, number in report["candidates_by_count"].items()
                if chosen is None or int(value) in chosen)
    print(f"Selected atoms per band: {chosen if chosen is not None else 'all'}; "
          f"write {count}/{report['searched_candidate_count']} candidates; search is not repeated.")
    return True, chosen


def surface_menu(project: Project, context: MenuContext) -> None:
    def choose_poscar_mode() -> str:
        print("\nPOSCAR source mode")
        print("  1  auto: use POSCAR if present, otherwise all POSCAR* files")
        print("  2  single: analyze POSCAR only")
        print("  3  all: all POSCAR* files in the source directory")
        while True:
            choice = ask_text("Mode", "1").strip()
            if choice == "1":
                return "auto"
            if choice == "2":
                return "single"
            if choice == "3":
                return "all"
            if choice in {"auto", "single", "all"}:
                return choice
            print("Please enter 1, 2, or 3.")

    def analyze_poscar_info() -> None:
        poscars = choose_project_poscars(project, context)
        if not poscars:
            return
        symprec = float(ask_text("symprec", "0.01"))
        payload = analyze_surface_poscar_files(project, poscars, symprec=symprec)
        print_surface_analysis_summary(payload)

    def choose_latest_or_path() -> tuple[str, float]:
        latest = load_latest_surface_analysis(project)
        if latest and latest.get("poscars"):
            print("\n最近一次 01 分析得到的 POSCAR:")
            for idx, path in enumerate(latest["poscars"], start=1):
                print(f"  {idx}  {path}")
            default = "1"
            raw = ask_text("POSCAR path or analysis number", default).strip()
            if raw.isdigit() and 1 <= int(raw) <= len(latest["poscars"]):
                return str(latest["poscars"][int(raw) - 1]), float(latest.get("symprec", 0.01))
            return raw, float(latest.get("symprec", 0.01))
        return ask_text("Bulk POSCAR path", str(context.cwd / "POSCAR")), 0.01

    def choose_surface_poscar_for_generation() -> tuple[str, float, dict[str, object]] | None:
        def choose_manual_surface_poscar(default: str | Path | None = None) -> tuple[str, float, dict[str, object]] | None:
            raw = ask_text("Manual POSCAR file or directory path", str(default or default_poscar_source(project, context))).strip()
            if not raw:
                return None
            path = resolve_project_source(project, raw)
            if path.is_file():
                return str(path), 0.01, {"bulk_source_type": "manual"}
            if path.is_dir():
                poscars = select_poscars_from_directory(path)
                if not poscars:
                    return None
                if len(poscars) > 1:
                    print(f"[WARN] Surface slab generation currently uses one POSCAR at a time. Using the first selected file: {poscars[0]}")
                return str(poscars[0]), 0.01, {"bulk_source_type": "manual"}
            print("[ERROR] No POSCAR files were found.")
            print("Please check the input path.")
            return None

        optimized = discover_optimized_bulk_poscars(project)
        optimized_records = list(optimized.get("records") or [])
        if optimized_records:
            print("\nOptimized bulk POSCAR library")
            print("-----------------------------")
            for index, record in enumerate(optimized_records, start=1):
                formula = record.get("formula") or "unknown"
                sg_symbol = record.get("space_group_symbol") or "unknown"
                sg_number = record.get("space_group_number") or "unknown"
                cell_type = record.get("cell_type_estimate") or "unknown"
                method = record.get("method") or "unknown"
                risk = "  [boundary-risk]" if record.get("boundary_risk") else ""
                print(f" {index:>3}  {formula}  {sg_symbol} ({sg_number})  {cell_type}  method={method}{risk}")
                print(f"      {record.get('poscar', '')}")
            if ask_yes_no("Use optimized bulk POSCAR library?", True):
                while True:
                    raw = ask_text("Optimized bulk POSCAR number", "1").strip()
                    if raw.isdigit() and 1 <= int(raw) <= len(optimized_records):
                        record = optimized_records[int(raw) - 1]
                        poscar = Path(str(record.get("poscar", "")))
                        if poscar.is_file():
                            return (
                                str(poscar),
                                0.01,
                                {
                                    "bulk_source_type": "optimized_bulk",
                                    "optimized_bulk_method": str(record.get("method", "")),
                                    "optimized_bulk_manifest": str(record.get("manifest", "")),
                                    "optimized_bulk_directory": str(record.get("directory", "")),
                                    "optimized_bulk_source_scan_root": str(record.get("source_scan_root", "")),
                                    "optimized_bulk_source_workdir": str(record.get("source_workdir", "")),
                                },
                            )
                        print(f"[WARN] Optimized POSCAR file is missing: {poscar}")
                    else:
                        print("Please enter a valid optimized bulk POSCAR number.")
            print("\nManual POSCAR input")
            print("-------------------")
            if ask_yes_no("Manually enter a POSCAR file or directory now?", True):
                manual = choose_manual_surface_poscar(project.path("inputs", "bulk"))
                if manual:
                    return manual
        latest = load_latest_surface_analysis(project)
        if latest and latest.get("poscars"):
            latest_paths = [Path(str(path)) for path in latest.get("poscars", [])]
            latest_status = surface_latest_poscar_status(project, latest_paths)
            usable_paths = [path for path, status in latest_status if status == "usable"]
            print("\nLatest analyzed surface POSCAR files")
            print("------------------------------------")
            for idx, (path, status) in enumerate(latest_status, start=1):
                state = ""
                if status == "missing":
                    state = "  [missing]"
                elif status == "generated-output":
                    state = "  [generated output; ignored by default]"
                print(f" {idx:>3}  {path}{state}")
            if ask_yes_no("Use the latest analyzed POSCAR files?", True):
                if not usable_paths:
                    print("[WARN] Latest surface POSCAR files are missing or are generated outputs. Please select POSCAR files again.")
                else:
                    while True:
                        raw = ask_text("POSCAR analysis number or path", "1").strip()
                        if raw.isdigit() and 1 <= int(raw) <= len(latest_paths):
                            selected = latest_paths[int(raw) - 1]
                            if selected in usable_paths:
                                return str(selected), float(latest.get("symprec", 0.01)), {"bulk_source_type": "raw_input"}
                            if not selected.is_file():
                                print(f"[WARN] Selected POSCAR is missing: {selected}")
                            else:
                                print("[WARN] Selected POSCAR is under generated/runs/analysis output directories.")
                                print("Please choose no and use Manual POSCAR file or directory path if you really want this file.")
                            continue
                        selected = resolve_project_source(project, raw)
                        if selected.is_file() and not is_project_output_path(project, selected):
                            return str(selected), float(latest.get("symprec", 0.01)), {"bulk_source_type": "raw_input"}
                        if selected.is_file() and is_project_output_path(project, selected):
                            print("[WARN] This path is under generated/runs/analysis output directories.")
                            print("Please choose no and use Manual POSCAR file or directory path if you really want this file.")
                            continue
                        print("[WARN] Please enter a valid analysis number or POSCAR path.")
        poscars = choose_project_poscars(project, context)
        if not poscars:
            return None
        if len(poscars) > 1:
            print(f"[WARN] Surface slab generation currently uses one POSCAR at a time. Using the first selected file: {poscars[0]}")
        return str(poscars[0]), 0.01, {"bulk_source_type": "raw_input"}

    def ask_surface_selection(available_hkls: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
        print("\n请输入要生成的表面类型。")
        print("例如：100")
        print("或者：100 111 211")
        print("若某个指数大于 9，请使用逗号形式，例如：10,1,0")
        print("如果想全部生成，可输入：all")
        while True:
            raw = ask_text("请输入表面类型", "111").strip()
            try:
                return parse_surface_selection(raw, available_hkls)
            except Exception as exc:
                print(f"输入错误: {exc}")

    def ask_matrix2d_for_surface(ref_slab: object, mode: str = "matrix2d") -> dict[str, object]:
        info = classify_surface_2d_lattice(ref_slab)
        print("\n当前 1x1 表面面内晶格信息：")
        print(f"  类型: {info['type']}")
        print(f"  |a1| = {info['a_length']:.6f} A, |a2| = {info['b_length']:.6f} A, angle = {info['angle']:.3f} deg")
        if info["type"] == "hexagonal-like":
            print("matrix2d 输入默认按常用的 60° 六角基矢记号解释。")
            if info["angle_tag"] == "120":
                print("当前 1x1 表面基矢夹角接近 120°，脚本会自动转换为当前基矢下的等价矩阵。")
        while True:
            raw = ask_text("请输入 m11 m12 m21 m22，例如 2 1 -1 3").split()
            if len(raw) != 4:
                print("请输入 4 个整数。")
                continue
            try:
                standard = [[int(raw[0]), int(raw[1])], [int(raw[2]), int(raw[3])]]
                applied = convert_hex_matrix_from_canonical_60_to_current_basis(standard, info["angle_tag"] if info["type"] == "hexagonal-like" else None)
                applied, det = validate_matrix2d(applied)
                print(f"standard = {matrix_label(standard)}   -> applied = {matrix_label(applied)}")
                convention = "current_basis_direct"
                if info["type"] == "hexagonal-like":
                    convention = "canonical_hex_60"
                    if info["angle_tag"] == "120":
                        convention = "canonical_hex_60 -> current 120 basis"
                preview = preview_surface_supercell(ref_slab, standard, applied, convention=convention)
                print(format_supercell_preview(preview))
                if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                    print("请重新输入 supercell 矩阵。")
                    continue
                return {"enabled": True, "mode": mode, "label": "matrix", "matrix2d": applied, "standard_matrix2d": standard, "input_matrix2d": standard, "input_convention": preview["input_convention"], "determinant": det, "surface_lattice": info, "preview": preview}
            except Exception as exc:
                print(f"输入错误: {exc}")

    def ask_named_for_surface(ref_slab: object) -> dict[str, object]:
        info = classify_surface_2d_lattice(ref_slab)
        print("\n当前 1x1 表面面内晶格判断为：")
        print(f"  类型: {info['type']}")
        print(f"  |a1| = {info['a_length']:.6f} A, |a2| = {info['b_length']:.6f} A, angle = {info['angle']:.3f} deg")
        if info["type"] == "general":
            print("当前表面不是典型 hexagonal-like 或 square-like，named_surface_cell 不可自动推导。")
            print("请改用 matrix2d 输入具体二维超胞矩阵。")
            return ask_matrix2d_for_surface(ref_slab, mode="matrix2d")
        options = get_named_supercell_options(str(info["type"]))
        print("\n可选命名超胞：")
        if info["type"] == "hexagonal-like":
            print("以下标准矩阵按表面科学中常用的 60° 六角基矢记号给出。")
            if info["angle_tag"] == "120":
                print("当前 1x1 表面基矢夹角接近 120°，脚本会自动转换为当前基矢下的等价矩阵。")
        for key, (name, standard) in options.items():
            applied = convert_hex_matrix_from_canonical_60_to_current_basis(standard, info["angle_tag"] if info["type"] == "hexagonal-like" else None)
            if info["type"] == "hexagonal-like" and info["angle_tag"] == "120":
                print(f"  {key}. {name}   standard = {matrix_label(standard)}   -> applied = {matrix_label(applied)}")
            else:
                print(f"  {key}. {name}   matrix = {matrix_label(applied)}")
        if info["type"] == "hexagonal-like":
            print("也可以输入 rNxrN，例如 r111xr111；若该 sqrtNxsqrtN 六角超胞不存在，会提示重新输入。")
        print(f"  {len(options) + 1}. custom_matrix")
        while True:
            choice = ask_text("请输入编号或命名超胞", "1").strip()
            if choice == str(len(options) + 1):
                return ask_matrix2d_for_surface(ref_slab, mode="matrix2d")
            rn = parse_custom_hex_rn(choice)
            if rn is not None and info["type"] == "hexagonal-like" and hex_rn_matrix(rn) is None:
                print("该超胞不存在，请再次检查或返回。")
                continue
            try:
                resolved = resolve_named_supercell(ref_slab, choice)
                standard = resolved.get("standard_matrix2d", resolved["matrix2d"])
                print(f"standard = {matrix_label(standard)}   -> applied = {matrix_label(resolved['matrix2d'])}")
                print(format_supercell_preview(resolved["preview"]))
                if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                    print("请重新选择超胞。")
                    continue
                return resolved
            except Exception as exc:
                print(f"输入错误: {exc}")

    def choose_supercell_mode() -> tuple[str, tuple[int, int] | None, object | None]:
        enabled = ask_yes_no("\n是否需要生成表面 supercell？请输入 yes 或 no", False)
        if not enabled:
            return "none", None, None
        print("\n请选择超胞输入模式：")
        print("1. diagonal")
        print("2. named_surface_cell")
        print("3. matrix2d")
        while True:
            choice = ask_text("请输入模式编号（1/2/3）", "2").strip()
            if choice == "1":
                while True:
                    parts = ask_text("请输入 n1 n2，例如 3 3", "2 2").split()
                    try:
                        n1, n2 = int(parts[0]), int(parts[1])
                        if n1 <= 0 or n2 <= 0:
                            raise ValueError("n1 和 n2 必须为正整数")
                        return "diagonal", (n1, n2), None
                    except Exception as exc:
                        print(f"输入错误: {exc}")
            if choice == "2":
                return "named_surface_cell", None, None
            if choice == "3":
                return "matrix2d", None, None
            print("请输入 1、2 或 3。")

    def ask_terminations(candidates: list[dict[str, object]], hkl: tuple[int, int, int]) -> str:
        print(f"\n表面 {hkl_to_str(hkl)} 的可能终结面如下：")
        for item in candidates:
            print(f"  {item['index']}. {item['label']}")
        print("请输入要选择的终结面编号。")
        print("例如：1")
        print("或者：1 2")
        print("或者：all")
        return ask_text("请输入要选择的终结面编号", "all")

    def ask_fixed_layers() -> int:
        print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
        print("输入 0 表示不固定任何层")
        print("输入 1 表示固定最下面 1 层")
        print("输入 2 表示固定最下面 2 层")
        while True:
            try:
                value = int(ask_text("请输入固定底部层数", "0"))
                if value < 0:
                    raise ValueError("固定层数不能为负数")
                return value
            except Exception as exc:
                print(f"输入错误: {exc}")

    def generate_slabs() -> None:
        selected = choose_surface_poscar_for_generation()
        if not selected:
            return
        poscar, latest_symprec, bulk_source_metadata = selected
        symprec = float(ask_text("symprec", str(latest_symprec)))
        print("\n请输入需要列出的最大 Miller 指数")
        print("例如输入 3，则会分析到 (3 3 3) 范围内的对称不等价表面")
        max_miller = int(ask_text("max_miller", "3"))
        miller_info = inequivalent_miller_indices(poscar, max_miller=max_miller, symprec=symprec)
        available_hkls = [tuple(hkl) for hkl in miller_info["hkls"]]
        print("\n对称性分析结果：")
        print(f"  空间群: {miller_info['symmetry']['space_group_symbol']} ({miller_info['symmetry']['space_group_number']})")
        print(f"  晶系:   {miller_info['symmetry']['crystal_system']}")
        print("\n对称不等价表面列表：")
        for hkl in available_hkls:
            print(f"  {hkl_to_str(hkl)}   -> {hkl}")
        chosen_hkls = ask_surface_selection(available_hkls)
        slab_generation_cell = ask_slab_generation_cell()
        kspacing = ask_surface_kspacing(_configured_kspacing_default(project, "surface_relax", project.config.kspacing_surface))
        mode, diagonal, _ = choose_supercell_mode()
        fixed_bottom_layers = ask_fixed_layers()
        output_root = ask_text("输出目录", str(project.path("generated", "surface")))

        from pymatgen.core import Structure

        structure = Structure.from_file(poscar)
        conv_structure, prim_structure, _ = standardize_bulk_structure(structure, symprec=symprec)
        slab_bulk_structure = select_slab_generation_structure(structure, conv_structure, prim_structure, slab_generation_cell)

        payloads = []
        first = True

        def resolver_for(mode_name: str):
            if mode_name == "diagonal":
                def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 预览 diagonal supercell。")
                    resolved = resolve_supercell_info(
                        conv,
                        _hkl,
                        mode="diagonal",
                        diagonal=diagonal,
                        vacuum=project.config.vacuum_thickness,
                        bottom_surface_z=project.config.bottom_surface_z,
                    )
                    print(format_supercell_preview(resolved["preview"]))
                    if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                        raise ValueError("Supercell was not confirmed.")
                    return resolved

                return resolve
            if mode_name == "named_surface_cell":
                def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    ref = build_reference_slab_for_supercell(conv, hkl, vacuum=project.config.vacuum_thickness, bottom_surface_z=project.config.bottom_surface_z)
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                    return ask_named_for_surface(ref)

                return resolve
            if mode_name == "matrix2d":
                def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    ref = build_reference_slab_for_supercell(conv, hkl, vacuum=project.config.vacuum_thickness, bottom_surface_z=project.config.bottom_surface_z)
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                    return ask_matrix2d_for_surface(ref, mode="matrix2d")

                return resolve
            return None

        supercell_resolver = resolver_for(mode)
        for hkl in chosen_hkls:
            hkl_generation = resolve_generation_hkl(hkl, conv_structure, slab_bulk_structure, slab_generation_cell)
            candidates = get_termination_candidates(slab_bulk_structure, hkl_generation, probe_layers=8, vacuum=project.config.vacuum_thickness)
            term_text = ask_terminations(candidates, hkl)
            layer_text = ask_text("请输入 slab 层数（例如 6 或 4-8）", "6")
            payload = generate_surface_slabs(
                project,
                poscar=poscar,
                max_miller=max_miller,
                surfaces=[hkl],
                layers=layer_text,
                terminations=term_text,
                symprec=symprec,
                supercell_mode=mode,
                diagonal=diagonal,
                supercell_resolver=supercell_resolver,
                fixed_bottom_layers=fixed_bottom_layers,
                slab_generation_cell=slab_generation_cell,
                kspacing=kspacing,
                queue=None,
                submit=False,
                prepare_potcar=True,
                prepare_lsf=False,
                output_root=output_root,
                bulk_source_metadata=bulk_source_metadata,
                reset_summary=first,
            )
            first = False
            payloads.append(payload)
        print_surface_generation_summary(payloads, kspacing, prepare_lsf=False)

    def analyze_slab_vasp_convergence() -> None:
        root = ask_text("Slab output root", str(project.path("generated", "surface")))
        payload = analyze_generated_slab_vasp_results(project, root=root)
        print_surface_vasp_convergence_summary(payload)

    def generate_local_registry_slip() -> None:
        from pymatgen.io.vasp import Poscar

        source_path = choose_surface_slip_poscar(project, context)
        if source_path is None:
            print("[INFO] No slab POSCAR was selected.")
            return
        print(f"Selected slab POSCAR: {source_path}")
        print("\nLayer grouping tolerance")
        print("  Atoms whose heights along the a x b surface normal differ by no more")
        print("  than this value are assigned to the same layer. 0.35 A is normally")
        print("  suitable for a mildly relaxed close-packed slab; too small splits a")
        print("  rumpled layer and too large merges adjacent layers.")
        print("  Values shown in [brackets] are defaults: press Enter to accept them.")
        layer_tolerance = ask_float("Layer grouping tolerance (A)", 0.35, minimum=0.01)
        try:
            poscar_data = Poscar.from_file(str(source_path), check_for_potcar=False)
            analysis = analyze_close_packed_surface(poscar_data.structure, layer_tolerance_A=layer_tolerance)
        except Exception as exc:
            print(f"[ERROR] Close-packed surface analysis failed: {exc}")
            return
        top_indices = [int(index) for index in analysis["top_indices_1based"]]
        default_center = min(
            top_indices,
            key=lambda index: (
                abs(float(poscar_data.structure[index - 1].frac_coords[0]) % 1.0 - 0.5)
                + abs(float(poscar_data.structure[index - 1].frac_coords[1]) % 1.0 - 0.5),
                index,
            ),
        )
        print("\nDetected close-packed surface")
        print(f"  registry: {analysis['registry']}")
        print(f"  top-layer atoms: {len(top_indices)}")
        print(f"  d_NN: {float(analysis['d_nn_A']):.6f} A")
        shown = " ".join(str(index) for index in top_indices[:40])
        print(f"  top-layer POSCAR indices: {shown}")
        if len(top_indices) > 40:
            print(f"  ... and {len(top_indices) - 40} more")
        center_atom = ask_int("Center top-layer atom index (1-based)", default_center, minimum=1, maximum=len(poscar_data.structure))

        print("\nRegistry-domain topology")
        print("  1  patch [recommended]: exact triangle/parallelogram/hexagon registry core")
        print("     with only the smallest outer boundary shell reconstructed")
        print("  2  periodic_stripe_pair [advanced]: shifted band with two periodic soliton walls")
        domain_topology = ask_choice(
            "Domain topology",
            ["patch", "periodic_stripe_pair"],
            "patch",
            aliases={"1": "patch", "2": "periodic_stripe_pair"},
        )
        u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
        v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
        print("\nSurface triangular basis fitted from this POSCAR")
        print(f"  u (nearest-neighbor direction closest to +a): ({u[0]:.6f}, {u[1]:.6f}, {u[2]:.6f}) A")
        print(f"  v (about +60 degree from u):                 ({v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}) A")
        if domain_topology == "periodic_stripe_pair":
            shape = "stripe"
            print("A stripe pair is the periodic representation of two parallel registry-domain walls.")
            size = ask_int("Full-shift band width in atomic rows", 5, minimum=1)
            print("Orientation 1/2/3 selects the three fitted high-symmetry stripe directions.")
            orientation = ask_int("Stripe orientation (1..3)", 1, minimum=1, maximum=3)
        else:
            print("\nSlip region shape")
            print("  1  triangle")
            print("  2  parallelogram")
            print("  3  hexagon")
            shape = ask_choice(
                "Shape",
                ["triangle", "parallelogram", "hexagon"],
                "triangle",
                aliases={"1": "triangle", "2": "parallelogram", "3": "hexagon"},
            )
        if domain_topology == "patch" and shape == "parallelogram":
            triangle_orientation = None
            size = ask_int_tuple("Size n1 n2", 2, "5 5", minimum=1)
            print("Orientation is viewed from the vacuum side: 1/2/3 rotate the two")
            print("parallelogram edges by 0/60/120 degree relative to u.")
            orientation = ask_int("Orientation (1..3)", 1, minimum=1, maximum=3)
        elif domain_topology == "patch":
            size = ask_int("Edge atom count", 6, minimum=1)
            if shape == "hexagon":
                triangle_orientation = None
                orientation = 1
                print("A regular hexagon is rotation-equivalent; orientation is fixed to 1.")
            else:
                print("For an exact-C3 triangle only two orientations are inequivalent.")
                print("  1  up: compatible with legacy orientations 1/3/5")
                print("  2  down: compatible with legacy orientations 2/4/6")
                triangle_orientation = ask_choice(
                    "Triangle orientation", ["up", "down"], "up", aliases={"1": "up", "2": "down"}
                )
                orientation = 1 if triangle_orientation == "up" else 2
        else:
            triangle_orientation = None

        fast_c3 = domain_topology == "patch" and shape == "triangle"
        deterministic_fast = domain_topology == "patch" and shape != "triangle"
        fast_patch = fast_c3 or deterministic_fast

        normal = np.asarray(analysis["surface_normal"], dtype=float)
        u_unit = u / np.linalg.norm(u)
        print("\nSlip direction candidates derived from this POSCAR")
        print("  dir   Cartesian vector (A)                       length (A)   angle from u")
        for number, vector_raw in enumerate(analysis["slip_vectors_cart_A"], start=1):
            vector = np.asarray(vector_raw, dtype=float)
            x = float(np.dot(vector, u_unit))
            y = float(np.dot(np.cross(u_unit, vector), normal))
            angle = math.degrees(math.atan2(y, x)) % 360.0
            print(f"   {number}    ({vector[0]:>9.6f}, {vector[1]:>9.6f}, {vector[2]:>9.6f})  {np.linalg.norm(vector):>10.6f}   {angle:>8.2f} deg")
        if fast_c3:
            print("  Exact C3 uses all three lattice-equivalent branches as one direction star.")
            print("  No single 1/2/3 Burgers-vector branch is selected.")
            direction = "auto"
        elif deterministic_fast:
            print("  The bounded deterministic template uses direction 1 as a reproducible seed.")
            print("  Direction enumeration is available only through the advanced exhaustive CLI/API path.")
            direction = "1"
        else:
            print("  auto evaluates all three actual hollow-to-hollow shifts and selects")
            print("  the lowest geometry cost; 1/2/3 force the corresponding row above.")
            direction = ask_choice("Slip direction", ["auto", "1", "2", "3"], "auto")

        print("\nBoundary construction")
        if fast_c3:
            print("  triangle_c3_fast [recommended]: bounded multi-composition C3-orbit templates")
            print("  MILP, Delaunay enumeration, per-candidate symmetry assignment and ASE pre-relaxation are skipped.")
            print("  The exhaustive research search remains available from CLI/Python API only.")
            construction_mode = "boundary_ensemble"
        elif deterministic_fast:
            print("  deterministic_fast: one bounded non-C3 template without MILP/Delaunay enumeration")
            print("  Exact C3 is available only for triangle; exhaustive research search is CLI/API only.")
            construction_mode = "boundary_ensemble"
        elif domain_topology == "periodic_stripe_pair":
            print("  periodic_stripe_pair uses ideal-core boundary_ensemble by default.")
            construction_mode = "boundary_ensemble"
        else:
            print("  1  boundary_ensemble [advanced]: exact patch core; search only its minimal outer shell")
            print("  2  continuous_wall [compatible]: one continuous disregistry seed family")
            print("  3  rigid_overlap [Legacy]: rigid shift plus collision deletion only")
            construction_mode = ask_choice(
                "Construction mode",
                ["boundary_ensemble", "continuous_wall", "rigid_overlap"],
                "boundary_ensemble",
                aliases={"1": "boundary_ensemble", "2": "continuous_wall", "3": "rigid_overlap"},
            )
        conflict_alpha = 0.75
        gap_alpha = 1.30
        transition_width: str | int = "auto"
        density_deltas = [-1, 0, 1]
        max_candidates = 54 if fast_c3 else 100
        search_preset = "balanced"
        core_policy = "staged"
        wall_pairing = "equivalent"
        delta_n_per_wall = [-1, 0, 1]
        c3_delta_range = (-6, 18)
        c3_candidates_per_delta = 6
        c3_height_mode = "both"
        include_c3_exchange = False
        height_policy = "planar_and_outward"
        buckling_max_ratio = 0.30
        bridge_adatom_max_ratio = 0.75
        symmetry_mode = "both"
        output_policy = "funnel"
        output_layout = "flat_constrained" if fast_c3 else "staged_legacy"
        complete_vasp_for_all = bool(fast_c3)
        vasp_shortlist_per_delta = 2 if fast_c3 else 5
        pre_relax_per_delta = 3
        write_full_release_validation = False
        boundary_element: str | None = None
        boundary_mode = "preserve_shifted"
        compact_patch = construction_mode == "boundary_ensemble" and domain_topology == "patch"

        def ask_transition_width(default: str | int = "auto") -> str | int:
            while True:
                if compact_patch:
                    prompt = "Mutable outer boundary shell (auto or 1..3 rows)"
                    maximum_width = 3
                else:
                    prompt = "Transition width in atomic rows (auto or 1..6)"
                    maximum_width = 6
                raw = ask_text(prompt, str(default)).strip().lower()
                if raw == "auto":
                    return "auto"
                try:
                    value = int(raw)
                except ValueError:
                    print(f"Please enter auto or an integer from 1 to {maximum_width}.")
                    continue
                if 1 <= value <= maximum_width:
                    if not compact_patch and value not in transition_capacity.get("feasible_widths", []):
                        print(
                            f"Width {value} is unavailable: selected depth="
                            f"{transition_capacity.get('selected_max_depth_rows')}, unshifted depth="
                            f"{transition_capacity.get('unshifted_max_depth_rows')}; feasible widths="
                            f"{transition_capacity.get('feasible_widths') or 'none'}."
                        )
                        print(str(transition_capacity.get("size_guidance", "Increase the patch/band or lateral supercell.")))
                        continue
                    return value
                print(f"Value must be between 1 and {maximum_width}.")

        def ask_density_deltas(default: list[int]) -> list[int]:
            while True:
                try:
                    values = sorted(
                        set(
                            int(value)
                            for value in ask_text("Delta N values (-3..3)", " ".join(map(str, default)))
                            .replace(",", " ")
                            .split()
                        )
                    )
                except ValueError:
                    print("Please enter integer delta-N values.")
                    continue
                if values and all(-3 <= value <= 3 for value in values):
                    return values
                print("Delta-N values must be between -3 and 3.")

        def ask_c3_delta_range(default: tuple[int, int]) -> tuple[int, int]:
            while True:
                lower = ask_int("Minimum total delta N", int(default[0]))
                upper = ask_int("Maximum total delta N", int(default[1]))
                if lower > upper:
                    print("Minimum delta N cannot exceed maximum delta N.")
                    continue
                return lower, upper

        transition_capacity: dict[str, object] = {}

        def refresh_transition_capacity() -> dict[str, object]:
            capacity = analyze_transition_width_capacity(
                poscar_data.structure,
                analysis,
                center_atom=center_atom,
                shape=shape,
                size=size,
                orientation=orientation,
                domain_topology=domain_topology,
            )
            print("\nTransition-width feasibility for this POSCAR")
            print(
                f"  selected/top atoms: {capacity['selected_atom_count']}/{capacity['top_layer_atom_count']}; "
                f"selected depth={capacity['selected_max_depth_rows']}, "
                f"unshifted depth={capacity['unshifted_max_depth_rows']} row(s)"
            )
            for width in range(1, 7):
                state = "feasible" if width in capacity["feasible_widths"] else "unavailable"
                print(f"  w={width}: {state}")
            if not capacity["feasible_widths"]:
                print(f"  [WARN] {capacity['size_guidance']}")
            return capacity

        if construction_mode in {"boundary_ensemble", "continuous_wall"}:
            if fast_c3:
                transition_width = 1
                print("\nFast exact-C3 search")
                print("  The ordinary menu uses exactly one active seam row; delta-N bounds never widen it.")
                print("  Values outside the real one-row capacity are reported and skipped.")
                print("  Ordinary seam changes use complete three-site C3 orbits, so allowed total delta N values")
                print("  are separated by 3. A one-site C3 rotation-center orbit can shift the series away")
                print("  from multiples of 3; the exact orientation-specific values are shown in the preview.")
                print("  The lower and upper bounds are independent integers; an asymmetric range is allowed.")
                c3_delta_range = ask_c3_delta_range((-6, 18))
                c3_candidates_per_delta = ask_int("Candidates per delta N", 6, minimum=1)
                max_candidates = len(range(c3_delta_range[0], c3_delta_range[1] + 1, 3)) * c3_candidates_per_delta
                print("\nBoundary-added atom height mode")
                print("  1  planar: remain in the original top-layer plane")
                print("  2  outward: support-fitted buckled/bridge positions above the plane")
                print("  3  both [recommended]: generate both planar and outward families")
                c3_height_mode = ask_choice(
                    "Boundary-added atom height mode",
                    ["planar", "outward", "both"],
                    "both",
                    aliases={"1": "planar", "2": "outward", "3": "both"},
                )
                print(f"  Up to {max_candidates} candidates will be generated; every candidate receives a complete constrained VASP input package.")
                print("  No expensive fallback search is run.")
            elif deterministic_fast:
                transition_width = 0
                print("\nFast deterministic non-triangular patch")
                print("  One bounded template is generated without MILP, Delaunay or symmetry enumeration.")
            elif compact_patch:
                print("\nCompact ideal-patch boundary")
                print("  Every requested patch atom receives the complete slip vector.")
                print("  All atoms beyond the outer shell remain at the original ideal registry.")
                print("  auto starts with one mutable outside row and widens only if no valid candidate exists.")
            else:
                transition_capacity = refresh_transition_capacity()
                if not transition_capacity["feasible_widths"]:
                    print("[ERROR] This domain/supercell cannot retain both registry cores. Increase the size and rerun.")
                    return
            if not fast_patch:
                transition_width = ask_transition_width("auto")
            if construction_mode == "boundary_ensemble" and not fast_patch:
                print("\nBoundary search preset")
                if compact_patch:
                    print("  conservative: total boundary delta N = 0; few deterministic candidates")
                    print("  balanced [recommended]: total boundary delta N = -1/0/+1; up to 100 candidates")
                    print("  broad: total boundary delta N = -2..+2; larger search")
                else:
                    print("  conservative: delta N per wall = 0; few deterministic candidates")
                    print("  balanced [recommended]: delta N per wall = -1/0/+1; up to 100 candidates")
                    print("  broad: delta N per wall = -2..+2; larger search")
                search_preset = ask_choice(
                    "Search preset", ["conservative", "balanced", "broad"], "balanced"
                )
                defaults = {"conservative": [0], "balanced": [-1, 0, 1], "broad": [-2, -1, 0, 1, 2]}
                delta_n_per_wall = ask_density_deltas(defaults[search_preset])
                wall_pairing = ask_choice(
                    "Two-wall relation", ["equivalent", "independent"], "equivalent"
                ) if domain_topology == "periodic_stripe_pair" else "equivalent"
                max_candidates = ask_int("Maximum candidate structures", 100, minimum=1)
                density_deltas = [0]
                if compact_patch:
                    print("\nBoundary height search")
                    print("  planar: added/repositioned atom remains in the original top plane")
                    print("  buckled_outward: support-fitted height up to 0.30*dNN")
                    print("  bridge_adatom: same-element connector from 0.30 to 0.75*dNN")
                    print("  All height variants remain geometry-screened relaxation seeds.")
                    print("\nSymmetry search")
                    print("  The actual stabilizer of slab + patch + slip vector is detected.")
                    print("  C3-related slip directions are not mislabeled as C3 symmetry of one candidate.")
            elif construction_mode != "boundary_ensemble" and ask_yes_no("Generate variable top-layer atom-count candidates?", True):
                density_deltas = ask_density_deltas([-1, 0, 1])
                max_candidates = ask_int("Maximum candidate structures", 50, minimum=1)
            else:
                density_deltas = [0]
            top_elements = {poscar_data.structure[index - 1].specie.symbol for index in top_indices}
            if len(top_elements) > 1:
                boundary_element = ask_text("Boundary element for added atoms", poscar_data.structure[center_atom - 1].specie.symbol)
        else:
            print("[WARN] rigid_overlap only removes too-short contacts. It does not repair")
            print("       long boundary gaps, dangling bonds, or construct a relaxed interface.")
            print("  1  preserve_shifted: keep the complete selected patch")
            print("  2  minimum_delete: exact minimum collision-cover deletion")
            boundary_mode = ask_choice(
                "Legacy overlap policy",
                ["preserve_shifted", "minimum_delete"],
                "preserve_shifted",
                aliases={"1": "preserve_shifted", "2": "minimum_delete"},
            )
        if ask_yes_no("Change advanced boundary thresholds?", False):
            conflict_alpha = ask_float("Short-contact alpha", conflict_alpha, minimum=0.01, maximum=0.99)
            if construction_mode in {"boundary_ensemble", "continuous_wall"}:
                gap_alpha = ask_float("Long-edge alpha", gap_alpha, minimum=1.01)
        kspacing = ask_surface_kspacing(_configured_kspacing_default(project, "surface_relax", project.config.kspacing_surface))
        output_root = ask_text("Output root", str(project.path("generated", "surface_slip")))
        pre_relax_enabled = False
        if construction_mode in {"boundary_ensemble", "continuous_wall"} and not fast_patch:
            factory = project.config.surface_slip_calculator_factory
            if factory:
                grid = int(project.config.surface_slip_registry_grid)
                print("\nExternal-potential pre-relaxation")
                print(f"  calculator factory: {factory}")
                print(f"  registry grid: {grid} x {grid} ({grid * grid} registry points)")
                print(f"  only the shortlist (up to {pre_relax_per_delta} per Delta N) runs constrained FIRE")
                print("  full-release validation is prepared separately after constrained relaxation")
                print("  this runs in the current process; it does not submit an LSF job")
                pre_relax_enabled = ask_yes_no(
                    "Run registry-energy sampling and shortlisted constrained ASE pre-relaxation?",
                    False,
                )
            else:
                print("[INFO] No [surface_slip.calculator] factory is configured; geometry seeds only.")

        while True:
            print("\nSurface registry-slip parameters")
            print("--------------------------------")
            print(f"  domain topology: {domain_topology}")
            summary_rows = [
                ("1", "center atom", center_atom),
                ("2", "shape", shape),
                ("3", "size", size),
                ("4", "orientation", triangle_orientation if fast_c3 else orientation),
                ("5", "slip direction", "C3 direction star 1/2/3" if fast_c3 else direction),
                ("6", "construction", "triangle_c3_fast" if fast_c3 else construction_mode),
                ("7", "boundary shell width (fixed in menu)" if fast_c3 else ("boundary shell width" if compact_patch else "transition width"), transition_width if construction_mode in {"boundary_ensemble", "continuous_wall"} else "not applicable"),
                ("8", "C3 total delta N bounds" if fast_c3 else ("total boundary delta N" if compact_patch else ("delta N per wall" if construction_mode == "boundary_ensemble" else "delta N")), c3_delta_range if fast_c3 else (delta_n_per_wall if construction_mode == "boundary_ensemble" else (density_deltas if construction_mode == "continuous_wall" else "not applicable"))),
                ("9", "candidates per delta N" if fast_c3 else "maximum candidates", c3_candidates_per_delta if fast_c3 else (max_candidates if construction_mode in {"boundary_ensemble", "continuous_wall"} else 1)),
                ("10", "layer tolerance (A)", layer_tolerance),
                ("11", "short-contact alpha", conflict_alpha),
                ("12", "long-edge alpha", gap_alpha if construction_mode in {"boundary_ensemble", "continuous_wall"} else "not applicable"),
                ("13", "C3 added-atom height mode", c3_height_mode if fast_c3 else "not applicable"),
                ("14", "include simultaneous C3 delete/add exchange", include_c3_exchange if fast_c3 else "not applicable"),
            ]
            for number, label, value in summary_rows:
                print(f"  {number}  {label}: {value}")
            edit = ask_text("Parameter number to edit, or Enter to continue", None).strip()
            if not edit:
                break
            if edit == "1":
                center_atom = ask_int("Center top-layer atom index (1-based)", center_atom, minimum=1, maximum=len(poscar_data.structure))
            elif edit == "3":
                size = ask_int_tuple("Size n1 n2", 2, f"{size[0]} {size[1]}", minimum=1) if shape == "parallelogram" else ask_int("Edge atom count", int(size), minimum=1)
            elif edit == "4" and fast_c3:
                triangle_orientation = ask_choice(
                    "Triangle orientation", ["up", "down"], str(triangle_orientation), aliases={"1": "up", "2": "down"}
                )
                orientation = 1 if triangle_orientation == "up" else 2
            elif edit == "4" and shape != "hexagon":
                orientation = ask_int(
                    "Orientation",
                    orientation,
                    minimum=1,
                    maximum=3 if shape in {"parallelogram", "stripe"} else 6,
                )
            elif edit == "5" and not fast_patch:
                direction = ask_choice("Slip direction", ["auto", "1", "2", "3"], str(direction))
            elif edit == "7" and construction_mode in {"boundary_ensemble", "continuous_wall"} and not fast_c3:
                transition_width = ask_transition_width(transition_width)
            elif edit == "8" and fast_c3:
                c3_delta_range = ask_c3_delta_range(c3_delta_range)
                max_candidates = len(range(c3_delta_range[0], c3_delta_range[1] + 1, 3)) * c3_candidates_per_delta
            elif edit == "8" and construction_mode in {"boundary_ensemble", "continuous_wall"} and not fast_c3:
                if construction_mode == "boundary_ensemble":
                    delta_n_per_wall = ask_density_deltas(delta_n_per_wall)
                else:
                    density_deltas = ask_density_deltas(density_deltas)
            elif edit == "9" and fast_c3:
                c3_candidates_per_delta = ask_int("Candidates per delta N", c3_candidates_per_delta, minimum=1)
                max_candidates = len(range(c3_delta_range[0], c3_delta_range[1] + 1, 3)) * c3_candidates_per_delta
            elif edit == "9" and construction_mode in {"boundary_ensemble", "continuous_wall"} and not fast_c3:
                max_candidates = ask_int("Maximum candidate structures", max_candidates, minimum=1)
            elif edit == "10":
                layer_tolerance = ask_float("Layer grouping tolerance (A)", layer_tolerance, minimum=0.01)
            elif edit == "11":
                conflict_alpha = ask_float("Short-contact alpha", conflict_alpha, minimum=0.01, maximum=0.99)
            elif edit == "12" and construction_mode in {"boundary_ensemble", "continuous_wall"}:
                gap_alpha = ask_float("Long-edge alpha", gap_alpha, minimum=1.01)
            elif edit == "13" and fast_c3:
                c3_height_mode = ask_choice(
                    "Boundary-added atom height mode",
                    ["planar", "outward", "both"],
                    c3_height_mode,
                    aliases={"1": "planar", "2": "outward", "3": "both"},
                )
            elif edit == "14" and fast_c3:
                include_c3_exchange = ask_yes_no(
                    "Include simultaneous delete/add exchange candidates inside the active seam?",
                    include_c3_exchange,
                )
            else:
                print("That parameter is fixed here or requires restarting shape/construction selection.")
            if construction_mode in {"boundary_ensemble", "continuous_wall"} and not compact_patch and edit in {"1", "3", "4"}:
                try:
                    transition_capacity = refresh_transition_capacity()
                    if transition_width != "auto" and int(transition_width) not in transition_capacity["feasible_widths"]:
                        print("[WARN] The previous explicit transition width is no longer feasible; reset to auto.")
                        transition_width = "auto"
                except Exception as exc:
                    print(f"[WARN] Updated domain is not feasible: {exc}")
        try:
            if construction_mode in {"boundary_ensemble", "continuous_wall"}:
                preview = generate_surface_registry_boundary_ensemble(
                    project, poscar=source_path, shape=shape, center_atom=center_atom, size=size,
                    orientation=orientation, slip_direction=direction, transition_width_rows=transition_width,
                    conflict_alpha=conflict_alpha, gap_alpha=gap_alpha, density_deltas=density_deltas,
                    max_candidates=max_candidates, boundary_element=boundary_element,
                    layer_tolerance_A=layer_tolerance, kspacing=kspacing, output_root=output_root,
                    domain_topology=domain_topology, pre_relax=pre_relax_enabled, preview_only=True,
                    construction_mode=construction_mode, search_preset=search_preset,
                    core_policy=core_policy, wall_pairing=wall_pairing,
                    delta_n_per_wall=delta_n_per_wall,
                    height_policy=height_policy, buckling_max_ratio=buckling_max_ratio,
                    bridge_adatom_max_ratio=bridge_adatom_max_ratio,
                    symmetry_mode=symmetry_mode, output_policy=output_policy,
                    vasp_shortlist_per_delta=vasp_shortlist_per_delta,
                    pre_relax_per_delta=pre_relax_per_delta,
                    write_full_release_validation=write_full_release_validation,
                    search_engine="c3_fast" if fast_c3 else ("deterministic_fast" if deterministic_fast else "exhaustive"),
                    triangle_orientation=triangle_orientation,
                    c3_center="auto",
                    c3_delta_n=None,
                    c3_delta_range=c3_delta_range if fast_c3 else None,
                    c3_candidates_per_delta=c3_candidates_per_delta,
                    c3_max_boundary_shell_rows=1,
                    c3_boundary_shell_rows=1,
                    c3_connection_zone_policy="cross_domain_seam",
                    c3_height_mode=c3_height_mode,
                    include_c3_exchange=include_c3_exchange,
                    output_layout=output_layout,
                    complete_vasp_for_all=complete_vasp_for_all,
                    return_ensemble_object=True,
                )
            else:
                preview = generate_surface_local_slip(
                    project, poscar=source_path, shape=shape, center_atom=center_atom, size=size,
                    orientation=orientation, slip_direction=direction, boundary_mode=boundary_mode,
                    conflict_alpha=conflict_alpha, layer_tolerance_A=layer_tolerance, kspacing=kspacing,
                    output_root=output_root, preview_only=True,
                )
        except Exception as exc:
            print(f"[ERROR] Surface-slip preview failed: {exc}")
            return
        print("\n" + str(preview["preview"]))
        print("\n[WARN] These are geometry-screened relaxation starting points, not predicted stable structures.")
        if construction_mode in {"boundary_ensemble", "continuous_wall"}:
            print("Output stages:")
            if fast_c3:
                print("  each candidate directory: constrained-ready POSCAR plus complete INCAR/KPOINTS/POTCAR/CIF/XYZ/JSON")
                print("  no duplicate seed/ or boundary_relax_constrained/ subdirectory is created")
            else:
                print("  seed: lightweight POSCAR/CIF/XYZ and audit metadata for every candidate")
                print(f"  boundary_relax_constrained: complete VASP input for up to {vasp_shortlist_per_delta} candidates per Delta N")
            print("  full_release_validation: not written by default; prepare it after constrained VASP converges")
        else:
            print("Files to write: POSCAR, CIF, XYZ, INCAR, KPOINTS, POTCAR, and JSON audit data.")
        print("No vasp.lsf will be created and no VASP job will be submitted; use 08 VASP Job Management later.")
        seam_atoms_per_band = None
        if fast_c3 and preview.get("seam_output_filter"):
            proceed, seam_atoms_per_band = choose_surface_seam_output(preview["seam_output_filter"])
            if not proceed:
                return
        if not ask_yes_no("Generate candidate structures and VASP input files only (no job submission)?", True):
            print("[INFO] Cancelled after preview; no output files were written.")
            return
        try:
            if construction_mode in {"boundary_ensemble", "continuous_wall"}:
                prepared_ensemble = preview.get("_ensemble_object")
                payload = generate_surface_registry_boundary_ensemble(
                    project, poscar=source_path, shape=shape, center_atom=center_atom, size=size,
                    orientation=orientation, slip_direction=direction, transition_width_rows=transition_width,
                    conflict_alpha=conflict_alpha, gap_alpha=gap_alpha, density_deltas=density_deltas,
                    max_candidates=max_candidates, boundary_element=boundary_element,
                    layer_tolerance_A=layer_tolerance, kspacing=kspacing, output_root=output_root,
                    domain_topology=domain_topology, pre_relax=pre_relax_enabled,
                    construction_mode=construction_mode, search_preset=search_preset,
                    core_policy=core_policy, wall_pairing=wall_pairing,
                    delta_n_per_wall=delta_n_per_wall,
                    height_policy=height_policy, buckling_max_ratio=buckling_max_ratio,
                    bridge_adatom_max_ratio=bridge_adatom_max_ratio,
                    symmetry_mode=symmetry_mode, output_policy=output_policy,
                    vasp_shortlist_per_delta=vasp_shortlist_per_delta,
                    pre_relax_per_delta=pre_relax_per_delta,
                    write_full_release_validation=write_full_release_validation,
                    prepare_potcar=True, preview_only=False,
                    search_engine="c3_fast" if fast_c3 else ("deterministic_fast" if deterministic_fast else "exhaustive"),
                    triangle_orientation=triangle_orientation,
                    c3_center="auto",
                    c3_delta_n=None,
                    c3_delta_range=c3_delta_range if fast_c3 else None,
                    c3_candidates_per_delta=c3_candidates_per_delta,
                    c3_max_boundary_shell_rows=1,
                    c3_boundary_shell_rows=1,
                    c3_connection_zone_policy="cross_domain_seam",
                    c3_height_mode=c3_height_mode,
                    include_c3_exchange=include_c3_exchange,
                    output_layout=output_layout,
                    complete_vasp_for_all=complete_vasp_for_all,
                    prepared_ensemble=prepared_ensemble,
                    seam_atoms_per_band=seam_atoms_per_band,
                )
            else:
                payload = generate_surface_local_slip(
                    project, poscar=source_path, shape=shape, center_atom=center_atom, size=size,
                    orientation=orientation, slip_direction=direction, boundary_mode=boundary_mode,
                    conflict_alpha=conflict_alpha, layer_tolerance_A=layer_tolerance, kspacing=kspacing,
                    output_root=output_root, prepare_potcar=True, preview_only=False,
                )
        except Exception as exc:
            print(f"[ERROR] Surface-slip generation failed: {exc}")
            return
        print("\nSurface local registry slip generated")
        print("-------------------------------------")
        print(f"Output: {payload.get('ensemble_dir') or payload.get('workdir', '')}")
        if construction_mode in {"boundary_ensemble", "continuous_wall"}:
            print(f"Candidates: {payload.get('candidate_count', 0)}")
            print(f"Lightweight seeds: {payload.get('lightweight_seed_count', 0)}")
            print(f"Complete constrained VASP workdirs: {payload.get('constrained_vasp_count', 0)}")
            print(f"Selected direction: {payload['ensemble']['selected_direction']}")
            print(f"Summary CSV: {payload.get('summary_csv', '')}")
            print(
                "Recommended VASP stage: candidate directory itself"
                if fast_c3
                else "Recommended VASP stage: shortlisted candidate/boundary_relax_constrained"
            )
            print("After it converges, use 'surface local-slip-release' for optional full-release validation.")
        else:
            print(f"POSCAR: {payload.get('poscar', '')}")
            print(f"Selected direction: {payload['result']['selected_direction']}")
            print(f"Deleted atoms: {len(payload['result']['deleted_indices_1based'])}")
        if construction_mode in {"boundary_ensemble", "continuous_wall"}:
            print(
                "Complete constrained VASP inputs were generated for every accepted candidate."
                if fast_c3
                else "Complete VASP inputs were generated only for the constrained shortlist."
            )
        else:
            print("Generated VASP inputs: POSCAR, INCAR, KPOINTS, POTCAR")
        print("Use 08 VASP Job Management to create vasp.lsf and submit the job.")
        if construction_mode in {"boundary_ensemble", "continuous_wall"}:
            print("For external-adsorbate stabilization, continue with 05 -> 03 Boundary-aware adsorption")
            print(f"and select a candidate under: {payload.get('ensemble_dir', '')}")


    def generate_c3_triangle_contraction_slip() -> None:
        source = choose_surface_slip_poscar(project, context, recursive_current=True)
        if source is None:
            return
        try:
            from pymatgen.io.vasp import Poscar

            slab = Poscar.from_file(str(source), check_for_potcar=False).structure
            analysis = analyze_close_packed_surface(slab)
        except Exception as exc:
            print(f"[ERROR] Unsupported close-packed slab POSCAR: {exc}")
            return
        top = analysis["top_indices_1based"]
        print(f"Detected {len(top)} top-layer atoms. Example valid center indices: {top[:20]}")
        center_atom = ask_int("Center top-layer atom index (1-based)", int(top[0]), minimum=1, maximum=len(slab))
        print("Orientation: 1 up / 2 down")
        orientation = ask_choice("Orientation", ["up", "down"], "up", aliases={"1": "up", "2": "down"})
        from ..workflows.surface_slip import _select_exact_c3_triangle_sites, _validate_c3_compatible_centers

        compatible_sizes: set[int] = set()
        try:
            centers, _ = _validate_c3_compatible_centers(slab, analysis, center_atom - 1, "auto")
            coords = [slab[index - 1].coords + np.asarray(analysis['slip_vectors_cart_A'][0]) for index in top]
            u = np.asarray(analysis["basis_u_cart_A"])
            v = np.asarray(analysis["basis_v_cart_A"])
            maximum = int((math.sqrt(8 * len(top) + 1) - 1) // 2)
            for option in centers:
                available = []
                for size in range(3, maximum + 1):
                    try:
                        _select_exact_c3_triangle_sites(
                            slab, coords, option["center_cart_A"], u, v,
                            orientation, size, 1.0e-6,
                        )
                        available.append(size)
                    except ValueError:
                        pass
                compatible_sizes.update(size for size in available if size*(size+1)//2 < len(top)-3)
        except Exception as exc:
            print(f"[WARN] Could not pre-list exact triangle sizes: {exc}")
        if compatible_sizes:
            print(f"Complete slipped target triangle sizes (no exact outer-shell requirement): {sorted(compatible_sizes)}")
        default_n = min(compatible_sizes, key=lambda value: (abs(value - 6), value)) if compatible_sizes else 6
        n = ask_int("Inner triangle edge atom count n", default_n, minimum=3)
        print("Both triangular cores keep exact rows and the SAME contraction (0-30%). Flexible mode also searches finite peripheral rows/clusters.")
        print("  1  default bounded scan (2–30%)")
        print("  2  one specified fraction")
        print("  3  specified inclusive range")
        mode = ask_choice("Compression mode", ["default", "single", "range"], "default",
                          aliases={"1": "default", "2": "single", "3": "range"})
        if mode == "single":
            compressions = (ask_float("Compression fraction", 0.10, minimum=0.0, maximum=0.30),)
        elif mode == "range":
            lower = ask_float("Minimum compression fraction", 0.02, minimum=0.0, maximum=0.30)
            upper = ask_float("Maximum compression fraction", 0.20, minimum=lower, maximum=0.30)
            step = ask_float("Compression fraction step", 0.02, minimum=0.001, maximum=0.30)
            compressions = tuple(round(lower + index * step, 8)
                                 for index in range(int((upper - lower) / step + 1.0e-8) + 1))
        else:
            compressions = DEFAULT_COMPRESSIONS
        print("Two short-slip target registries are searched with strict C3. Three continuous channels contain NO top-layer atoms.")
        g0 = 2*analysis['d_nn_A']/math.sqrt(3)
        print(f"Channel width is the perpendicular edge-row separation: g0={g0:.4f} A; default {0.9*g0:.4f}..{1.1*g0:.4f} A.")
        print("Target registry branch: 1 auto / 2 branch-1 / 3 branch-2")
        branch = ask_choice("Translation branch", ["auto", "1", "2"], "auto",
                            aliases={"1": "auto", "2": "1", "3": "2"})
        max_edits, max_trials = 9, 128
        construction, width, symmetry, corner_tolerance = 'flexible_triangle_channels', 'auto', 'strict_then_corner_relaxed', .10
        row_lengths, corner_atoms, net_added, decoration_trials, output_limit = 'auto', 9, 9, 2000, 50
        outer_n, channel_bounds = 'max', (.9,1.1)
        print("Default: complete triangular cores + finite C3 edge rows / vertex clusters; net addition at most 9 atoms.")
        print("Both cores and fixed lower layers are protected. Occupied facing intervals must keep empty channels.")
        if ask_yes_no("Open advanced triangle/channel options?", False):
            print('Construction: 1 complete triangles / 2 historical redistribution / 3 historical rigid / 4 cores + finite rows/clusters [recommended]')
            construction = ask_choice('Construction', ['paired_triangle_channels','boundary_redistributed', 'legacy_rigid','flexible_triangle_channels'], 'flexible_triangle_channels',
                                      aliases={'1':'paired_triangle_channels','2':'boundary_redistributed', '3':'legacy_rigid','4':'flexible_triangle_channels'})
            if construction in ('paired_triangle_channels','flexible_triangle_channels'):
                if not ask_yes_no('Search the largest feasible outer triangle?', True):
                    outer_n = ask_int('Outer triangle edge atom count', n, minimum=3)
                lower = ask_float('Minimum channel width / g0', .9, minimum=.01)
                upper = ask_float('Maximum channel width / g0', 1.1, minimum=lower)
                channel_bounds = (lower,upper)
                if construction == 'flexible_triangle_channels':
                    row_lengths = ask_text('Outer row lengths: auto / 0 / comma-separated integers', 'auto')
                    corner_atoms = 3*ask_int('Maximum vertex C3 triples (both domains total)', 3, minimum=0)
                    net_added = 3*ask_int('Maximum net additional C3 triples', 3, minimum=0)
                    decoration_trials = ask_int('Maximum decoration trials', 2000, minimum=1)
                    output_limit = ask_int('Maximum output structures', 50, minimum=1)
            else:
                width = ask_choice('Boundary rows: auto / 1 / 2 / 3', ['auto','1','2','3'], 'auto')
                symmetry = ask_choice('Symmetry: 1 strict first, then bounded corners / 2 strict only',
                                      ['strict_then_corner_relaxed','strict'], 'strict_then_corner_relaxed',
                                      aliases={'1':'strict_then_corner_relaxed','2':'strict'})
                corner_tolerance = ask_float('Maximum corner C3 residual / dNN', .10, minimum=.001, maximum=.10)
                max_edits = ask_int("Maximum edited top-layer atoms", 9, minimum=0, maximum=30)
                max_trials = ask_int("Maximum composition trials", 128, minimum=1)

        def progress(event: dict[str, object]) -> None:
            eta = event.get("eta_seconds")
            eta_text = "--" if eta is None else f"{eta:.1f}s"
            print(f"[05:{event['stage']}] {event['completed']}/{event['total_upper_bound']} "
                  f"accepted={event['accepted']} provisional={event['provisional']} "
                  f"rejected={event['rejected']} elapsed={event['elapsed_seconds']:.1f}s "
                  f"ETA={eta_text}", flush=True)

        options = dict(
            center_atom=center_atom, edge_atom_count=n, orientation=orientation,
            compression_fractions=compressions, translation_branch=branch,
            max_vertex_edit_atoms=max_edits, max_composition_trials=max_trials,
            construction_mode=construction, boundary_width_rows=width,
            symmetry_policy=symmetry, corner_c3_tolerance_ratio=corner_tolerance,
            outer_edge_atom_count=outer_n, channel_width_ratio_bounds=channel_bounds,
            edge_row_lengths=row_lengths, max_corner_atoms=corner_atoms, max_net_added_atoms=net_added,
            max_decoration_trials=decoration_trials, max_output_structures=output_limit,
            progress_callback=progress,
            output_root=project.path("generated", "surface_triangle_contraction"),
        )
        print("[INFO] Starting geometry search: complete rows, equal scales, empty channel widths, contacts and C3 are audited.", flush=True)
        try:
            preview = generate_surface_c3_triangle_contraction(project, source, preview_only=True, **options)
        except Exception as exc:
            print(f"[ERROR] Triangle-contraction preview failed: {exc}")
            return
        print("\n" + str(preview["preview"]))
        if preview["accepted_count"]:
            if not ask_yes_no("Write accepted relaxation seeds and constrained VASP inputs?", True):
                return
            diagnostic = False
        else:
            if not ask_yes_no("Write diagnostic structures only (no runnable VASP inputs)?", True):
                return
            diagnostic = True
        try:
            result = generate_surface_c3_triangle_contraction(
                project, source, prepared_ensemble=preview["_ensemble_object"],
                write_provisional=diagnostic, **options,
            )
        except Exception as exc:
            print(f"[ERROR] Triangle-contraction output failed: {exc}")
            return
        print(f"Output: {result['output_dir']}")
        print(f"Accepted: {result['accepted_count']}; complete VASP inputs: {result['constrained_vasp_count']}")
        print("No job was submitted. These are geometry-screened relaxation initial structures, not stable phases.")

    def surface_unavailable() -> None:
        print("[INFO] This function is under development and is temporarily unavailable.")
        print("功能待开发，暂不可用。")

    run_loop(
        project,
        "04 Surface Slab Workflow",
        [
            MenuItem("01", "Analyze bulk POSCAR symmetry / lattice information", analyze_poscar_info),
            MenuItem("02", "Generate slab models from POSCAR", generate_slabs),
            MenuItem("03", "Analyze generated slab VASP convergence", surface_unavailable),
            MenuItem("04", "Local surface registry slip from slab POSCAR", generate_local_registry_slip),
            MenuItem("05", "Strain-distributed registry slip with three empty channels", generate_c3_triangle_contraction_slip),
        ],
        context,
    )


def symmetry_menu(project: Project, context: MenuContext) -> None:
    latest: dict[str, object] = {}

    def symmetry_unavailable() -> None:
        print("[INFO] This function is under development and is temporarily unavailable.")
        print("功能待开发，暂不可用。")

    def choose_source() -> dict[str, object]:
        print("\n请选择结构输入模式：")
        print("  1  slab_mode  : 直接读取已有表面 POSCAR")
        print("  2  bulk_mode  : 从 bulk POSCAR 临时生成 slab 后分析")
        while True:
            choice = ask_text("Mode", "1").strip().lower()
            if choice in {"1", "slab", "slab_mode"}:
                source = ask_text("slab POSCAR 文件或目录", str(context.cwd))
                slab_name = ask_text("表面后缀或文件名（例如 111 或 POSCAR111；留空则自动）", "") or None
                return {"source_mode": "slab", "source": source, "slab_name": slab_name}
            if choice in {"2", "bulk", "bulk_mode"}:
                source = ask_text("bulk POSCAR path", str(context.cwd / "POSCAR"))
                symprec = float(ask_text("symprec", "0.01"))
                _, _, chosen_hkls, _ = show_miller_selection_for_bulk(source, symprec)
                hkl = hkl_to_str(chosen_hkls[0])
                if len(chosen_hkls) > 1:
                    print(f"06 对称分析一次只处理一个 slab，本次使用第一个表面: {hkl}")
                layers = ask_text("请输入 slab 层数（例如 6 或 4-8）", "6")
                terminations = ask_text("请输入要选择的终结面编号（例如 1、1 2 或 all）", "all")
                return {"source_mode": "bulk", "source": source, "bulk_miller": hkl, "bulk_layers": layers, "bulk_terminations": terminations, "symprec": symprec}
            print("请输入 1 或 2。")

    def choose_parent_group(default: str = "p1", candidates: list[str] | None = None) -> str:
        if candidates:
            print("\n可选择的 wallpaper groups：")
            for idx, group in enumerate(candidates, start=1):
                marker = " (recommended)" if group == default else ""
                print(f"  {idx}. {group}{marker}")
        raw = ask_text("请输入 parent wallpaper group 或编号", default).strip()
        if candidates and raw.isdigit() and 1 <= int(raw) <= len(candidates):
            return candidates[int(raw) - 1]
        return raw or default

    def show_wallpaper_analysis(payload: dict[str, object]) -> None:
        info = payload.get("surface_info") or {}
        if isinstance(info, dict):
            print("\n表面二维晶格 / wallpaper group 候选分析结果：")
            print(f"  二维晶格类型: {info.get('lattice_class', '')}")
            print(f"  |a1| = {info.get('a', '')} A")
            print(f"  |a2| = {info.get('b', '')} A")
            print(f"  angle = {info.get('gamma_deg', '')} deg")
            print(f"  primitive cell angle tag = {info.get('angle_tag', '')}")
        recommended = str(payload.get("recommended_parent_group") or "p1")
        rows = payload.get("metric_candidates") or []
        if isinstance(rows, list) and rows:
            print("\n可兼容 wallpaper groups：")
            for idx, row in enumerate(rows, start=1):
                if not isinstance(row, dict):
                    continue
                group = str(row.get("group") or "")
                flags: list[str] = []
                if row.get("metric_ok"):
                    flags.append("metric ok")
                if row.get("build_ok"):
                    flags.append("ASU ok")
                if group == recommended:
                    flags.append("recommended")
                suffix = f"  ({', '.join(flags)})" if flags else ""
                print(f"  {idx}. {group}{suffix}")
        else:
            candidates = payload.get("wallpaper_candidates") or []
            if isinstance(candidates, list) and candidates:
                print("\n可兼容 wallpaper groups：")
                for idx, group in enumerate(candidates, start=1):
                    marker = " (recommended)" if str(group) == recommended else ""
                    print(f"  {idx}. {group}{marker}")

    def groups_from_bundle(bundle: dict[str, object], parent: str) -> list[str]:
        groups: list[str] = []
        if parent:
            groups.append(parent)
        for item in bundle.get("candidate_subgroups", []) if isinstance(bundle, dict) else []:
            if isinstance(item, dict) and item.get("ok", True):
                group = str(item.get("group") or "")
                if group and group not in groups:
                    groups.append(group)
        return groups

    def choose_wallpaper_group(prompt: str, default: str, candidates: list[str] | None = None) -> str:
        if candidates:
            print("\n可选择的 wallpaper groups / subgroups：")
            for idx, group in enumerate(candidates, start=1):
                marker = " (default)" if group == default else ""
                print(f"  {idx}. {group}{marker}")
        raw = ask_text(prompt, default).strip()
        if candidates and raw.isdigit() and 1 <= int(raw) <= len(candidates):
            return candidates[int(raw) - 1]
        return raw or default

    def ask_existing_slab_supercell_kwargs(slab_path: str | Path) -> dict[str, object]:
        if not ask_yes_no("\n是否需要在该表面 slab 上生成 supercell 后再进行 ASU/exhaustive search？请输入 yes 或 no", False):
            return {}
        try:
            from pymatgen.core import Structure
        except ModuleNotFoundError as exc:
            raise ModuleNotFoundError("pymatgen is required for slab supercell generation.") from exc
        slab = Structure.from_file(str(slab_path))
        print("\n请选择超胞输入模式：")
        print("1. diagonal")
        print("2. named_surface_cell")
        print("3. matrix2d")
        mode_choice = ask_text("请输入模式编号（1/2/3）", "2").strip()

        def confirm(resolved: dict[str, object]) -> dict[str, object] | None:
            standard = resolved.get("standard_matrix2d", resolved["matrix2d"])
            applied = resolved["matrix2d"]
            if resolved.get("mode") in {"named_surface_cell", "matrix2d"}:
                print(f"standard = {matrix_label(standard)}   -> applied = {matrix_label(applied)}")
            if resolved.get("preview"):
                print(format_supercell_preview(resolved["preview"]))
            if ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                return {"supercell_mode": str(resolved.get("mode")), "supercell_info": resolved}
            print("请重新输入 supercell。")
            return None

        if mode_choice == "1":
            while True:
                raw = ask_text("请输入 diagonal supercell，例如 2 2", "2 2")
                parts = [int(x) for x in raw.replace(",", " ").split()]
                if len(parts) != 2:
                    print("请输入两个正整数，例如 2 2。")
                    continue
                resolved = resolve_slab_supercell_info(slab, mode="diagonal", diagonal=(parts[0], parts[1]))
                out = confirm(resolved)
                if out:
                    return out
        if mode_choice == "2":
            resolved = ask_named_for_surface(slab)
            return {"supercell_mode": str(resolved.get("mode")), "supercell_info": resolved}
        if mode_choice == "3":
            resolved = ask_matrix2d_for_surface(slab, mode="matrix2d")
            return {"supercell_mode": str(resolved.get("mode")), "supercell_info": resolved}
        print("请输入 1、2 或 3。")
        return ask_existing_slab_supercell_kwargs(slab_path)

    def analyze() -> None:
        source_kwargs = choose_source()
        output_root = ask_text("输出目录（留空则自动生成）", "") or None
        payload = analyze_surface_wallpaper(project, output_root=output_root, **source_kwargs)
        latest.clear()
        latest.update({"source": payload["source_poscar"], "parent_group": payload["recommended_parent_group"], "candidates": payload["wallpaper_candidates"], "output_root": output_root})
        print_payload(payload)

    def asymmetric_unit() -> None:
        source = ask_text("Surface POSCAR path", str(latest.get("source") or context.cwd / "POSCAR"))
        parent = choose_parent_group(str(latest.get("parent_group") or "p1"), list(latest.get("candidates") or []))
        include = ask_yes_no("是否同时生成 parent group 的所有兼容 subgroups？请输入 yes 或 no", True)
        output_root = ask_text("输出目录（留空则自动生成）", str(latest.get("output_root") or "")) or None
        payload = build_asymmetric_unit_bundle(project, source=source, parent_group=parent, include_subgroups=include, output_root=output_root)
        latest.update({"source": payload.get("source_poscar", source), "parent_group": parent, "output_root": output_root, "bundle": payload.get("bundle")})
        print_payload(payload)

    def subgroup_bundle() -> None:
        source = ask_text("Surface POSCAR path", str(latest.get("source") or context.cwd / "POSCAR"))
        parent = choose_parent_group(str(latest.get("parent_group") or "p1"), list(latest.get("candidates") or []))
        output_root = ask_text("输出目录（留空则自动生成）", str(latest.get("output_root") or "")) or None
        payload = build_asymmetric_unit_bundle(project, source=source, parent_group=parent, include_subgroups=True, output_root=output_root)
        latest.update({"source": payload.get("source_poscar", source), "parent_group": parent, "output_root": output_root, "bundle": payload.get("bundle")})
        print_payload(payload)

    def choose_wyckoff_mode() -> str:
        print("\n请选择 Wyckoff 吸附结构生成模式：")
        print("  1  wyckoff_special_only：只使用 Wyckoff 特殊高对称点")
        print("  2  wyckoff_special_plus_lines：特殊点 + mirror/glide 特殊线离散采样")
        choice = ask_text("Mode", "1").strip()
        return {"1": "wyckoff_special_only", "2": "wyckoff_special_plus_lines"}.get(choice, choice)
    def seed_sites() -> None:
        has_latest = bool(latest.get("source"))
        if not has_latest:
            print("\n没有找到最近一次 01/02/03 的 ASU/subgroup 结果，需要重新选择结构并进行 wallpaper group 分析。")
        use_latest = has_latest and ask_yes_no("是否使用最近一次 01/02/03 的 ASU/subgroup 结果？请输入 yes 或 no", True)
        analysis_payload: dict[str, object] | None = None
        bundle_payload: dict[str, object] | None = None
        bundle_groups: list[str] = []
        if use_latest:
            source_kwargs: dict[str, object] = {"source_mode": "slab", "source": str(latest["source"]), "slab_name": None}
            output_root = latest.get("output_root") or None
            parent_default = str(latest.get("parent_group") or "p1")
            reuse_bundle = True
            if latest.get("bundle"):
                bundle_payload = latest.get("bundle") if isinstance(latest.get("bundle"), dict) else None
                bundle_groups = groups_from_bundle(bundle_payload or {}, parent_default)
            supercell_kwargs = ask_existing_slab_supercell_kwargs(str(latest["source"]))
            if supercell_kwargs:
                print("\n正在对 supercell slab 进行 wallpaper group 候选分析...")
                analysis_payload = analyze_surface_wallpaper(project, source=str(latest["source"]), source_mode="slab", output_root=output_root, **supercell_kwargs)
                show_wallpaper_analysis(analysis_payload)
                source_kwargs = {"source_mode": "slab", "source": str(analysis_payload["source_poscar"]), "slab_name": None}
                parent_default = str(analysis_payload.get("recommended_parent_group") or "p1")
                reuse_bundle = False
                bundle_payload = None
                bundle_groups = []
                latest.update({"source": analysis_payload["source_poscar"], "parent_group": parent_default, "candidates": analysis_payload.get("wallpaper_candidates") or [], "output_root": output_root})
        else:
            source_kwargs = choose_source()
            output_root = ask_text("输出目录（留空则自动生成）", str(latest.get("output_root") or "")) or None
            reuse_bundle = ask_yes_no("如果已有 subgroup_bundle.json，是否直接复用？请输入 yes 或 no", True)
            print("\n正在准备并分析当前 1x1 slab...")
            base_analysis = analyze_surface_wallpaper(project, output_root=output_root, **source_kwargs)
            supercell_kwargs = ask_existing_slab_supercell_kwargs(str(base_analysis["source_poscar"]))
            if supercell_kwargs:
                print("\n正在对 supercell slab 进行 wallpaper group 候选分析...")
                analysis_payload = analyze_surface_wallpaper(project, source=str(base_analysis["source_poscar"]), source_mode="slab", output_root=output_root, **supercell_kwargs)
                reuse_bundle = False
            else:
                analysis_payload = base_analysis
            show_wallpaper_analysis(analysis_payload)
            source_kwargs = {"source_mode": "slab", "source": str(analysis_payload["source_poscar"]), "slab_name": None}
            parent_default = str(analysis_payload.get("recommended_parent_group") or latest.get("parent_group") or "p1")
            latest.update({"source": analysis_payload["source_poscar"], "parent_group": parent_default, "candidates": analysis_payload.get("wallpaper_candidates") or [], "output_root": output_root})
        candidates = list(latest.get("candidates") or [])
        parent = choose_parent_group(parent_default, candidates)
        if not bundle_groups:
            print("\n正在生成或读取 ASU/subgroup bundle，用于列出可撒点的 parent group/subgroups...")
            bundle_result = build_asymmetric_unit_bundle(project, source=str(source_kwargs["source"]), parent_group=parent, include_subgroups=True, output_root=output_root)
            bundle_payload = bundle_result.get("bundle") if isinstance(bundle_result.get("bundle"), dict) else None
            bundle_groups = groups_from_bundle(bundle_payload or {}, parent)
            latest.update({"bundle": bundle_payload, "source": bundle_result.get("source_poscar", source_kwargs["source"]), "parent_group": parent, "output_root": output_root})
            source_kwargs = {"source_mode": "slab", "source": str(bundle_result.get("source_poscar", source_kwargs["source"])), "slab_name": None}
        group = choose_wallpaper_group("用于 exhaustive search 撒点的 wallpaper group（可为 subgroup）", parent, bundle_groups or [parent])
        mode = "fixed_spacing"
        print("\n04 将执行 exhaustive search of asymmetric unit：在 ASU 内按 fixed spacing 均匀撒点。")
        spacing = float(ask_text("候选位点固定间距 site_spacing（A）", "2.0"))
        domain = ask_text("用于撒点的 domain（search_domain / validation_domain）", "search_domain")
        ads = ask_text("吸附元素（仅用于记录 seed 生成配置，例如 H 或 H O）", "H")
        height = float(ask_text("吸附高度（A）", "2.0"))
        allow_special = ask_yes_no("是否允许 special positions（镜面线、旋转中心、边界点）？请输入 yes 或 no", False)
        print("\n04 将根据 fixed-spacing ASU seed 批量生成吸附 POSCAR。")
        max_out = int(ask_text("最大输出吸附结构数", "100"))
        min_ads_ads = float(ask_text("吸附原子之间最小距离（A）", "1.2"))
        min_ads_slab = float(ask_text("吸附原子与 slab 原子最小距离（A）", "1.0"))
        payload = generate_asu_exhaustive_search_seeds(project, parent_group=parent, wallpaper_group=group, domain_kind=domain, adsorbate_elements=ads, site_spacing=spacing, adsorption_height=height, allow_special_positions=allow_special, max_output_structures=max_out, min_ads_ads_dist=min_ads_ads, min_ads_slab_dist=min_ads_slab, output_root=output_root, reuse_bundle=reuse_bundle, **source_kwargs)
        latest.update({"source": payload["source_poscar"], "parent_group": parent, "output_root": output_root, "bundle": bundle_payload})
        print_payload(payload)

    def generate_adsorption() -> None:
        source = ask_text("Surface POSCAR path", str(latest.get("source") or context.cwd / "POSCAR"))
        parent = ask_text("parent wallpaper group", str(latest.get("parent_group") or "p1"))
        group = ask_text("用于生成吸附结构的 wallpaper group（可为 subgroup）", parent)
        mode = choose_wyckoff_mode()
        ads = ask_text("请输入吸附元素（可输入 1~5 种，例如 H 或 H O）", "H")
        line_spacing = None
        if mode == "wyckoff_special_plus_lines":
            line_spacing = float(ask_text("Wyckoff 特殊线离散采样步长 line_spacing（A）", "1.0"))
        height = float(ask_text("吸附高度（A）", "2.0"))
        max_out = int(ask_text("最大输出结构数", "100"))
        min_ads_ads = float(ask_text("吸附原子之间最小距离（A）", "1.2"))
        min_ads_slab = float(ask_text("吸附原子与 slab 原子最小距离（A）", "1.0"))
        payload = generate_symmetry_adsorption_structures(project, source=source, parent_group=parent, wallpaper_group=group, seed_mode=mode, adsorbate_elements=ads, wyckoff_line_spacing=line_spacing, adsorption_height=height, max_output_structures=max_out, min_ads_ads_dist=min_ads_ads, min_ads_slab_dist=min_ads_slab)
        latest.update({"source": source, "parent_group": parent})
        print_payload(payload)

    def summarize() -> None:
        root = ask_text("Surface symmetry output root", str(project.path("analysis", "surface_symmetry")))
        print_payload(summarize_symmetry_outputs(project, root=root))

    run_loop(
        project,
        "06 Surface Symmetry / Wallpaper Group",
        [
            MenuItem("01", "Analyze slab POSCAR / detect wallpaper group candidates", symmetry_unavailable),
            MenuItem("02", "Generate asymmetric surface unit for selected wallpaper group", symmetry_unavailable),
            MenuItem("03", "Generate subgroup asymmetric-unit bundle", symmetry_unavailable),
            MenuItem("04", "Exhaustive search of asymmetric unit / fixed-spacing adsorption seeds", symmetry_unavailable),
            MenuItem("05", "Generate adsorption structures from symmetry seeds", symmetry_unavailable),
            MenuItem("06", "Summarize / visualize symmetry workflow outputs", symmetry_unavailable),
            MenuItem("07", "List surface symmetry workflow records", symmetry_unavailable),
        ],
        context,
    )


def adsorption_menu(project: Project, context: MenuContext) -> None:
    def ask_adsorption_supercell_kwargs(ref_slab: object | None = None) -> dict[str, object]:
        enabled = ask_yes_no("是否需要生成表面 supercell？请输入 yes 或 no", False)
        if not enabled:
            return {"supercell_mode": "none"}
        print("\n请选择超胞输入模式：")
        print("1. diagonal")
        print("2. named_surface_cell")
        print("3. matrix2d")
        choice = ask_text("请输入模式编号（1/2/3）", "2").strip()
        if choice == "1":
            parts = ask_text("请输入 n1 n2，例如 3 3", "2 2").split()
            diagonal = (int(parts[0]), int(parts[1]))
            if ref_slab is not None:
                resolved = resolve_slab_supercell_info(ref_slab, mode="diagonal", diagonal=diagonal)
                print(format_supercell_preview(resolved["preview"]))
                if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                    raise ValueError("Supercell was not confirmed.")
                return {"supercell_mode": "diagonal", "diagonal": diagonal, "supercell_info": resolved}

            def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                print("\n" + "-" * 60)
                print(f"为表面 {hkl_to_str(hkl)} 预览 diagonal supercell。")
                resolved = resolve_supercell_info(
                    conv,
                    hkl,
                    mode="diagonal",
                    diagonal=diagonal,
                    vacuum=project.config.vacuum_thickness,
                    bottom_surface_z=project.config.bottom_surface_z,
                )
                print(format_supercell_preview(resolved["preview"]))
                if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                    raise ValueError("Supercell was not confirmed.")
                return resolved

            return {"supercell_mode": "diagonal", "diagonal": diagonal, "supercell_resolver": resolve}
        if choice == "2":
            if ref_slab is not None:
                resolved = ask_named_for_surface(ref_slab)
                return {"supercell_mode": "named_surface_cell", "named_choice": resolved.get("label"), "supercell_info": resolved}

            def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                ref = build_reference_slab_for_supercell(
                    conv,
                    hkl,
                    vacuum=project.config.vacuum_thickness,
                    bottom_surface_z=project.config.bottom_surface_z,
                )
                print("\n" + "-" * 60)
                print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                return ask_named_for_surface(ref)

            return {"supercell_mode": "named_surface_cell", "supercell_resolver": resolve}
        if choice == "3":
            if ref_slab is not None:
                resolved = ask_matrix2d_for_surface(ref_slab, mode="matrix2d")
                return {"supercell_mode": "matrix2d", "matrix2d": resolved.get("standard_matrix2d", resolved["matrix2d"]), "supercell_info": resolved}
            parts = ask_text("请输入 m11 m12 m21 m22，例如 2 1 -1 3", "2 1 -1 3").replace(",", " ").split()
            matrix2d = [[int(parts[0]), int(parts[1])], [int(parts[2]), int(parts[3])]]

            def resolve(hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                ref = build_reference_slab_for_supercell(
                    conv,
                    hkl,
                    vacuum=project.config.vacuum_thickness,
                    bottom_surface_z=project.config.bottom_surface_z,
                )
                print("\n" + "-" * 60)
                print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                return ask_matrix2d_for_surface(ref, mode="matrix2d")

            return {"supercell_mode": "matrix2d", "matrix2d": matrix2d, "supercell_resolver": resolve}
        raise ValueError("请输入 1、2 或 3。")

    def choose_optimized_bulk_for_adsorption() -> tuple[str, dict[str, object]] | None:
        optimized = discover_optimized_bulk_poscars(project)
        records = list(optimized.get("records") or [])
        if not records:
            print("[WARN] No optimized bulk POSCAR files were found in inputs/bulk/opt_*.")
            return None
        print("\nOptimized bulk POSCAR library")
        print("-----------------------------")
        for index, record in enumerate(records, start=1):
            formula = record.get("formula") or "unknown"
            sg_symbol = record.get("space_group_symbol") or "unknown"
            sg_number = record.get("space_group_number") or "unknown"
            cell_type = record.get("cell_type_estimate") or "unknown"
            method = record.get("method") or "unknown"
            risk = "  [boundary-risk]" if record.get("boundary_risk") else ""
            print(f" {index:>3}  {formula}  {sg_symbol} ({sg_number})  {cell_type}  method={method}{risk}")
            print(f"      {record.get('poscar', '')}")
        while True:
            raw = ask_text("Optimized bulk POSCAR number", "1").strip()
            if raw.isdigit() and 1 <= int(raw) <= len(records):
                record = records[int(raw) - 1]
                poscar = Path(str(record.get("poscar", "")))
                if poscar.is_file():
                    return str(poscar), {
                        "adsorption_source_type": "optimized_bulk",
                        "bulk_source_type": "optimized_bulk",
                        "optimized_bulk_method": str(record.get("method", "")),
                        "optimized_bulk_manifest": str(record.get("manifest", "")),
                        "optimized_bulk_directory": str(record.get("directory", "")),
                        "optimized_bulk_source_scan_root": str(record.get("source_scan_root", "")),
                        "optimized_bulk_source_workdir": str(record.get("source_workdir", "")),
                    }
                print(f"[WARN] Optimized POSCAR file is missing: {poscar}")
                continue
            print("Please enter a valid optimized bulk POSCAR number.")

    def choose_existing_slab_poscar_for_adsorption() -> tuple[str, dict[str, object]] | None:
        path = choose_surface_slip_poscar(project, context, recursive_current=True)
        if path is None:
            return None
        return str(path), {"adsorption_source_type": "slab_poscar", "source_slab_poscar": str(path)}

    def choose_manual_bulk_poscar_for_adsorption() -> tuple[str, dict[str, object]] | None:
        raw = ask_text("Bulk POSCAR file path", str(context.cwd / "POSCAR")).strip()
        if not raw:
            return None
        path = resolve_project_source(project, raw)
        if not path.is_file():
            print(f"[ERROR] Bulk POSCAR file not found: {path}")
            return None
        return str(path), {"adsorption_source_type": "manual_bulk", "bulk_source_type": "manual_bulk"}

    def choose_adsorption_source() -> tuple[str, str, dict[str, object]] | None:
        print("\n请选择 adsorption 结构来源：")
        print("  1  Optimized bulk POSCAR: 从 inputs/bulk/opt_* 选择优化后的 bulk POSCAR，并自动切 slab")
        print("  2  Manual bulk POSCAR: 手动输入 bulk POSCAR，并自动切 slab")
        print("  3  Existing surface slab POSCAR: 递归查找并读取已有表面 slab POSCAR")
        default = "1" if discover_optimized_bulk_poscars(project).get("count") else "3"
        while True:
            choice = ask_text("Source mode", default).strip().lower()
            if choice in {"1", "optimized", "optimized_bulk"}:
                selected = choose_optimized_bulk_for_adsorption()
                if selected:
                    source, metadata = selected
                    return "bulk", source, metadata
                continue
            if choice in {"2", "bulk", "manual_bulk"}:
                selected = choose_manual_bulk_poscar_for_adsorption()
                if selected:
                    source, metadata = selected
                    return "bulk", source, metadata
                continue
            if choice in {"3", "slab", "slab_poscar", "surface"}:
                selected = choose_existing_slab_poscar_for_adsorption()
                if selected:
                    source, metadata = selected
                    return "slab", source, metadata
                continue
            print("请输入 1、2 或 3。")

    def ask_common_kwargs(*, single_atom_selective_options: bool = False) -> dict[str, object]:
        selected_source = choose_adsorption_source()
        if not selected_source:
            raise ValueError("No adsorption source was selected.")
        mode, source, source_metadata = selected_source
        kwargs: dict[str, object] = {
            "mode": mode,
            "source": source,
            "prepare_potcar": True,
            "prepare_lsf": False,
            "queue": None,
            "submit": False,
            "adsorption_source_metadata": source_metadata,
        }
        if mode == "slab" and single_atom_selective_options:
            print("\nSelective Dynamics policy for the existing slab")
            print("  1  preserve existing settings [recommended]")
            print("  2  redefine settings by fixed bottom-layer count")
            sd_policy = ask_choice(
                "Selective Dynamics policy",
                ["preserve_source", "bottom_layers"],
                "preserve_source",
                aliases={"1": "preserve_source", "2": "bottom_layers"},
            )
            kwargs["selective_dynamics_policy"] = sd_policy
            kwargs["fixed_bottom_layers"] = ask_fixed_layers_detailed() if sd_policy == "bottom_layers" else 0
        else:
            kwargs["fixed_bottom_layers"] = ask_fixed_layers_detailed()
        kwargs["kspacing"] = ask_surface_kspacing(_configured_kspacing_default(project, "adsorption_relax", project.config.kspacing_adsorption))
        if mode == "slab":
            kwargs["slab_name"] = None
            print("\n将对该 slab 做可选的表面 supercell 扩展。")
            from pymatgen.core import Structure

            poscar = find_slab_poscar(source, slab_name=None)
            ref_slab = Structure.from_file(str(poscar))
            ref_slab = orthogonalize_slab_cell_and_set_vacuum(
                ref_slab,
                vacuum_thickness=project.config.vacuum_thickness,
                bottom_surface_z=project.config.bottom_surface_z,
            )
            kwargs.update(ask_adsorption_supercell_kwargs(ref_slab=ref_slab))
            return kwargs

        symprec = float(ask_text("symprec", "0.01"))
        max_miller, _, chosen_hkls, conv_structure = show_miller_selection_for_bulk(source, symprec)
        from pymatgen.core import Structure

        input_structure = Structure.from_file(str(source))
        conv_structure, prim_structure, _ = standardize_bulk_structure(input_structure, symprec=symprec)
        slab_generation_cell = "primitive"
        slab_bulk_structure = select_slab_generation_structure(input_structure, conv_structure, prim_structure, slab_generation_cell)
        kwargs["symprec"] = symprec
        kwargs["max_miller"] = max_miller
        kwargs["surfaces"] = " ".join(hkl_to_str(hkl) for hkl in chosen_hkls)
        supercell_mode, diagonal = ask_surface_supercell_mode()

        def resolver_for_hkl(hkl: tuple[int, int, int]) -> object | None:
            if supercell_mode == "diagonal":
                def resolve(_hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 预览 diagonal supercell。")
                    resolved = resolve_supercell_info(
                        conv,
                        _hkl,
                        mode="diagonal",
                        diagonal=diagonal,
                        vacuum=project.config.vacuum_thickness,
                        bottom_surface_z=project.config.bottom_surface_z,
                    )
                    print(format_supercell_preview(resolved["preview"]))
                    if not ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no", True):
                        raise ValueError("Supercell was not confirmed.")
                    return resolved

                return resolve
            if supercell_mode == "named_surface_cell":
                def resolve(_hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    ref = build_reference_slab_for_supercell(
                        conv,
                        _hkl,
                        vacuum=project.config.vacuum_thickness,
                        bottom_surface_z=project.config.bottom_surface_z,
                    )
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                    return ask_named_for_surface(ref)

                return resolve
            if supercell_mode == "matrix2d":
                def resolve(_hkl: tuple[int, int, int], conv: object) -> dict[str, object]:
                    ref = build_reference_slab_for_supercell(
                        conv,
                        hkl,
                        vacuum=project.config.vacuum_thickness,
                        bottom_surface_z=project.config.bottom_surface_z,
                    )
                    print("\n" + "-" * 60)
                    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")
                    return ask_matrix2d_for_surface(ref, mode="matrix2d")

                return resolve
            return None

        surface_plans = []
        for hkl in chosen_hkls:
            hkl_generation = resolve_generation_hkl(hkl, conv_structure, slab_bulk_structure, slab_generation_cell)
            candidates = get_termination_candidates(slab_bulk_structure, hkl_generation, probe_layers=8, vacuum=project.config.vacuum_thickness)
            term_text = ask_terminations_detailed(candidates, hkl)
            layer_text = ask_text("请输入 slab 层数（例如 6 或 4-8）", "6")
            prompt_resolver = resolver_for_hkl(hkl)
            confirmed_supercell = prompt_resolver(hkl_generation, slab_bulk_structure) if prompt_resolver is not None else None
            replay_resolver = (lambda _hkl, _conv, info=confirmed_supercell: info) if confirmed_supercell is not None else None
            surface_plans.append(
                {
                    "max_miller": max_miller,
                    "surfaces": [hkl],
                    "layers": layer_text,
                    "terminations": term_text,
                    "supercell_mode": supercell_mode,
                    "diagonal": diagonal,
                    "supercell_resolver": replay_resolver,
                    "slab_generation_cell": slab_generation_cell,
                }
            )
        kwargs["surface_plans"] = surface_plans
        return kwargs

    def choose_reference_poscars_for_adsorption_height() -> list[Path]:
        default = project.mp_library_root
        print("\nReference POSCAR selection for automatic adsorption height")
        print("Use a bulk compound POSCAR containing the adsorbate element and likely substrate element.")
        raw = ask_text("Reference POSCAR file or directory", str(default)).strip()
        if not raw:
            return []
        path = resolve_project_source(project, raw).expanduser()
        if path.is_file():
            return [path]
        if path.is_dir():
            directories = dirs_with_poscars([path])
            if directories:
                return select_directory_then_poscars(directories)
            return select_poscars_from_directory(path)
        print(f"[ERROR] Reference POSCAR path not found: {path}")
        return []

    def ask_single_atom_height_settings() -> tuple[float, dict[str, object]]:
        print("\nAdsorption height mode")
        print("  1  radius_scan [recommended]: fit support bonds from ASE covalent radii")
        print("  2  manual height")
        print("  3  auto from reference POSCAR bond length")
        while True:
            choice = ask_text("Height mode", "1").strip().lower()
            if choice in {"1", "radius", "radius_scan"}:
                print("\nInitial-height sampling")
                print("  1  recommended [default]: one structure at the 1.00 radius estimate")
                print("  2  scan: three height variants at 0.95/1.00/1.05")
                sampling = ask_choice(
                    "Height sampling",
                    ["recommended", "scan"],
                    "recommended",
                    aliases={"1": "recommended", "2": "scan"},
                )
                return 2.0, {"height_mode": "radius_scan", "height_sampling_policy": sampling}
            if choice in {"2", "manual", "manual_height"}:
                height = float(ask_text("Initial adsorption height (A)", "2.0"))
                return height, {"height_mode": "manual", "generate_angle_variant": False}
            if choice in {"3", "auto", "reference", "reference_bond"}:
                fallback = float(ask_text("Fallback/manual adsorption height if reference bonds are unavailable (A)", "2.0"))
                refs = choose_reference_poscars_for_adsorption_height()
                if not refs:
                    print("[WARN] No reference POSCAR was selected. Falling back to manual height.")
                    return fallback, {"height_mode": "manual", "generate_angle_variant": False}
                print("默认只生成 bond_length_matched 结构，避免同一位点产生 standard/bond/angle 多份重复结构。")
                generate_angle = ask_yes_no("Also generate extra bond-angle-guided variants when reference angles are available?", False)
                return fallback, {
                    "height_mode": "reference_bond",
                    "reference_poscars": [str(path) for path in refs],
                    "generate_angle_variant": generate_angle,
                }
            print("Please enter 1, 2, or 3.")

    def print_single_adsorption_summary(payload: dict[str, object]) -> None:
        rows = list(payload.get("rows") or [])
        errors = list(payload.get("errors") or [])
        counts: dict[str, int] = {}
        variants: dict[str, int] = {}
        for row in rows:
            if not isinstance(row, dict):
                continue
            operations = row.get("operations")
            op = str(operations[0]) if isinstance(operations, list) and operations else str(operations or "unknown")
            counts[op] = counts.get(op, 0) + 1
            variant = str(row.get("geometry_variant", "standard"))
            variants[variant] = variants.get(variant, 0) + 1
        print("\nSingle-atom adsorption summary")
        print("------------------------------")
        print(f"Generated structures: {len(rows)}")
        print(f"Errors: {len(errors)}")
        surface_rows = [
            row for row in rows
            if isinstance(row, dict)
            and ((isinstance(row.get("operations"), list) and "surface_adsorption" in row.get("operations", [])) or row.get("operations") == "surface_adsorption")
        ]
        if surface_rows:
            all_above = all(str(row.get("coordinate_validation_status", "")) == "above_top_surface" and float(row.get("z_clearance_A", 0.0)) > 0 for row in surface_rows)
            print(f"All adsorbates placed above top surface: {'yes' if all_above else 'no'}")
        if counts:
            print("Operations:")
            for op, count in sorted(counts.items()):
                print(f"  {op}: {count}")
        if variants:
            print("Geometry variants:")
            for name, count in sorted(variants.items()):
                print(f"  {name}: {count}")
        summary_csv = payload.get("summary_csv")
        if summary_csv:
            print(f"Summary CSV: {summary_csv}")
        if rows:
            print("Sample structures:")
            for index, row in enumerate(rows[:10], start=1):
                if not isinstance(row, dict):
                    continue
                operations = row.get("operations")
                op = str(operations[0]) if isinstance(operations, list) and operations else str(operations or "")
                print(f"  {index}. {op}  {row.get('site_label', '')}")
                print(f"     {row.get('workdir', '')}")
            if len(rows) > 10:
                print(f"  ... {len(rows) - 10} more structures")
        if errors:
            print("Warnings/errors:")
            for item in errors[:5]:
                print(f"  {item}")

    def print_embedding_summary(payload: dict[str, object]) -> None:
        rows = list(payload.get("rows") or [])
        errors = list(payload.get("errors") or [])
        by_pair: dict[str, int] = {}
        by_mode: dict[str, int] = {}
        for row in rows:
            if not isinstance(row, dict):
                continue
            pair = str(row.get("layer_pair", "unknown"))
            by_pair[pair] = by_pair.get(pair, 0) + 1
            for mode_name in row.get("embedding_modes", []) or ["unknown"]:
                mode_key = str(mode_name)
                by_mode[mode_key] = by_mode.get(mode_key, 0) + 1
        print("\nInterlayer embedding summary")
        print("----------------------------")
        print(f"Generated structures: {len(rows)}")
        print(f"Errors: {len(errors)}")
        if rows:
            all_inside = all(str(row.get("layer_pair_validation_status", "")) == "inside_selected_layer_interval" for row in rows if isinstance(row, dict))
            print(f"All embedded atoms inside selected layer interval: {'yes' if all_inside else 'no'}")
        if by_pair:
            print("Layer pairs:")
            for pair, count in sorted(by_pair.items()):
                print(f"  {pair}: {count}")
        if by_mode:
            print("Embedding modes:")
            for mode_name, count in sorted(by_mode.items()):
                print(f"  {mode_name}: {count}")
        summary_csv = payload.get("summary_csv")
        if summary_csv:
            print(f"Summary CSV: {summary_csv}")
        if rows:
            print("Sample structures:")
            for index, row in enumerate(rows[:10], start=1):
                if not isinstance(row, dict):
                    continue
                print(f"  {index}. {row.get('layer_pair', '')}  {row.get('site_label', '')}")
                print(f"     {row.get('workdir', '')}")
            if len(rows) > 10:
                print(f"  ... {len(rows) - 10} more structures")
        if errors:
            print("Warnings/errors:")
            for item in errors[:5]:
                print(f"  {item}")

    def single_atom() -> None:
        kwargs = ask_common_kwargs(single_atom_selective_options=True)
        ads = ask_text("Adsorbate element, for example O, P, or H", "H")
        print("\nSingle-atom operation type")
        print("  1  Surface adsorption (ontop / bridge / hollow)")
        print("  2  Substitute surface or subsurface atoms")
        print("  3  Top-second interlayer embedded atom (one atom, void_far, up to 3 structures)")
        print("Enter one or more choices, for example 1, 1 2, or 1 2 3.")
        print("Use all to generate all operation types.")
        while True:
            try:
                operations = parse_integrated_single_atom_operation_choices(ask_text("Operation type", "1"))
                break
            except ValueError as exc:
                print(f"[ERROR] {exc}")

        regular_operations = [
            operation for operation in operations
            if operation in {"surface_adsorption", "substitution"}
        ]
        regular_payload: dict[str, object] | None = None
        embedding_payload: dict[str, object] | None = None
        if regular_operations:
            if "surface_adsorption" in regular_operations:
                height, height_kwargs = ask_single_atom_height_settings()
            else:
                height, height_kwargs = 2.0, {"height_mode": "manual"}
            regular_payload = generate_single_atom_adsorption(
                project,
                adsorbate_element=ads,
                operation=" ".join(regular_operations),
                adsorption_height=height,
                **height_kwargs,
                **kwargs,
            )
            print_single_adsorption_summary(regular_payload)

        if "top_second_embedding" in operations:
            print("\nTop-second interlayer embedding")
            print("  One atom only; void_far sites; at most 3 geometry-ranked structures.")
            print("  Multi-atom and deeper-layer embedding are not available in the normal 05->01 menu.")
            embedding_payload = generate_interlayer_embedding(
                project,
                embedded_element=ads,
                layer_pair="top_second",
                embedding_mode="void_far",
                n_embedded_atoms=1,
                arrangement_mode="all_ranked",
                max_output_structures=3,
                **kwargs,
            )
            print_embedding_summary(embedding_payload)

        regular_created = int((regular_payload or {}).get("created", 0))
        embedded_created = int((embedding_payload or {}).get("created", 0))
        regular_errors = len(list((regular_payload or {}).get("errors") or []))
        embedded_errors = len(list((embedding_payload or {}).get("errors") or []))
        print("\nIntegrated single-atom operation summary")
        print("----------------------------------------")
        print(f"Selected operations: {', '.join(operations)}")
        print(f"Surface adsorption / substitution structures: {regular_created}")
        print(f"Top-second embedded structures: {embedded_created}")
        print(f"Total structures: {regular_created + embedded_created}")
        print(f"Total errors: {regular_errors + embedded_errors}")

    def interlayer_embedding() -> None:
        kwargs = ask_common_kwargs()
        element = ask_text("Embedded atom element, for example O, P, or H", "H")
        print("\nEmbedding layer pair")
        print("  1  top_second: between first and second surface layers")
        print("  2  second_third: between second and third layers")
        print("  3  both")
        layer_pair = ask_text("Layer pair", "1")
        print("\nEmbedding site mode")
        print("  1  void_far: prefer interlayer voids far from surrounding atoms")
        print("  2  reference_bond: guide positions using reference POSCAR bond/angle statistics")
        print("  3  combined")
        embedding_mode = ask_text("Embedding site mode", "1")
        reference_kwargs: dict[str, object] = {}
        if embedding_mode.strip().lower() in {"2", "3", "reference", "reference_bond", "combined", "all"}:
            refs = choose_reference_poscars_for_adsorption_height()
            if refs:
                reference_kwargs["reference_poscars"] = [str(path) for path in refs]
            else:
                print("[WARN] No reference POSCAR was selected. reference_bond mode will fall back to void-like scoring.")
        n_atoms = int(ask_text("Number of embedded atoms", "1"))
        print("\nMulti-atom arrangement mode")
        print("  random      random valid combinations")
        print("  near        prefer closer embedded atoms")
        print("  far         prefer more separated embedded atoms")
        print("  all_ranked  top-ranked combinations")
        arrangement = ask_text("Arrangement mode", "all_ranked").strip() or "all_ranked"
        min_dist = float(ask_text("Minimum embedded-embedded distance (A)", "1.0"))
        max_out = int(ask_text("Maximum output structures", "50"))
        random_seed = int(ask_text("Random seed", "42")) if arrangement.lower() == "random" else 42
        payload = generate_interlayer_embedding(
            project,
            embedded_element=element,
            layer_pair=layer_pair,
            embedding_mode=embedding_mode,
            n_embedded_atoms=n_atoms,
            arrangement_mode=arrangement,
            min_embedded_embedded_dist=min_dist,
            max_output_structures=max_out,
            random_seed=random_seed,
            **reference_kwargs,
            **kwargs,
        )
        print_embedding_summary(payload)

    def boundary_aware_adsorption(compressed: bool = False) -> None:
        from ..workflows.adsorption_boundary_batch import boundary_candidate_sources, parse_candidate_selection
        source_dir = "surface_triangle_contraction" if compressed else "surface_slip"
        info_name = "surface_triangle_contraction_info.json" if compressed else "surface_slip_info.json"
        if compressed:
            from ..workflows.adsorption_compressed import compressed_candidate_sources
            boundary_candidate_sources = compressed_candidate_sources
        print("\nCompressed triangle candidate source" if compressed else "\nRegistry-boundary candidate source")
        print("  1  Generated compressed triangle candidates [recommended]" if compressed else "  1  Generated registry-slip candidates [recommended]")
        print(f"  2  Manual candidate workdir, parent directory or {info_name}")
        mode = ask_choice("Source mode", ["generated", "manual"], "generated", aliases={"1": "generated", "2": "manual"})
        try:
            manual = ask_text(f"Candidate workdir, parent directory or {info_name}",
                              str(project.path("generated", source_dir))) if mode == "manual" else None
            records = boundary_candidate_sources(project, manual)
            if not records:
                print("[ERROR] No accepted audited compressed candidates found." if compressed else "[ERROR] No audited registry-slip candidates found.")
                return
            print("\nGenerated compressed-triangle candidates" if compressed else "\nGenerated registry-boundary candidates")
            for index, record in enumerate(records, start=1):
                print(f" {index:>3}  {record.get('candidate_id')}  deltaN={record.get('delta_n')}  {record['workdir']}")
            while True:
                try:
                    selection = parse_candidate_selection(ask_text("Candidate numbers (1, 1 3, 1,3-6 or all)", "1"), len(records))
                    break
                except ValueError as exc:
                    print(f"[ERROR] {exc}")
            sources = [str(records[i]["workdir"]) for i in selection]
            source = sources[0]
        except (ValueError, OSError) as exc:
            print(f"[ERROR] {exc}")
            return
        element = ask_text("Adsorbate element", "H")
        print("\nAdsorption mode: 1 regional [default] / 2 coordinated whole-surface r3")
        adsorption_mode = ask_choice("Adsorption mode", ["regional", "coordinated_r3"], "regional",
                                     aliases={"1": "regional", "2": "coordinated_r3"})
        shifted_recipe = unshifted_recipe = None
        boundary_adsorbates = 0
        boundary_height_mode = "outward"
        junction_spacing = (0.9 * math.sqrt(3), 2.2)
        if adsorption_mode == "coordinated_r3":
            print("Strict C3: four-support edges (two used, one skipped), full r3 domains, maximal junction combinations.")
            print("Also includes C3-related local r3 sectors with disjoint substrate supports; phase-interface vacancies are audited.")
            if ask_yes_no("Advanced: change junction nearest-neighbour bounds?", False):
                lower = ask_float("Minimum junction spacing / dNN", junction_spacing[0], minimum=0.01)
                upper = ask_float("Maximum junction spacing / dNN", junction_spacing[1], minimum=lower)
                junction_spacing = (lower, upper)
        if adsorption_mode == "regional":
            print("\nStrict-C3 adsorption regions")
            print("  1  Shifted interior (inside the triangular slip domain)")
            print("  2  Unshifted interior (outside the slip domain)")
            print("  3  Boundary corridor (three C3-related edges) [default]")
            print("  Select one or more numbers, for example: 1 3, 1,3, or all.")
    
            while True:
                raw_regions = ask_text("Adsorption regions", "3").strip().lower()
                tokens = [token for token in re.split(r"[\s,;]+", raw_regions) if token]
                if raw_regions == "all":
                    selected_regions = {"1", "2", "3"}
                elif tokens and set(tokens) <= {"1", "2", "3"}:
                    selected_regions = set(tokens)
                else:
                    print("[ERROR] Enter 1, 2, 3, a combination such as '1 3', or all.")
                    continue
                if selected_regions:
                    break
    
            print("\nStrict-C3 adsorption patterns")
            print("  A pattern defines allowed sites; the exact atom count is controlled separately.")
            print("  1  single: one C3-fixed site (exactly 1 atom)")
            print("  2  one_c3_orbit: one complete three-site C3 orbit (exactly 3 atoms)")
            print("  3  exact C3 orbit combination: C3 only; NOT a 2x2 or sqrt(3) template")
            print("  4  2x2-compatible sublattice")
            print("  5  sqrt(3)xsqrt(3)-R30-compatible sublattice")
            print("  For 2x2/sqrt(3), every occupied atom remains on one ideal template phase;")
            print("  unused compatible sites may remain vacant, and all exact strict-C3 subsets are generated.")
            print("  Finite-domain selections use complete C3 orbits and never enter the boundary corridor.")
            coverage_choices = ["single", "one_c3_orbit", "c3_orbit_subset", "2x2", "sqrt3xsqrt3_R30"]
            site_choices = ["top", "bridge", "fcc_hollow", "hcp_hollow"]
    
            def ask_domain_recipe(label: str) -> DomainAdsorptionRecipe:
                coverage = ask_choice(
                    f"{label} adsorption pattern",
                    coverage_choices,
                    "one_c3_orbit",
                    aliases={
                        "1": "single", "2": "one_c3_orbit", "3": "c3_orbit_subset",
                        "4": "2x2", "5": "sqrt3xsqrt3_R30",
                    },
                )
                print(f"\n{label} adsorption site type")
                print("  1  top")
                print("  2  bridge")
                print("  3  fcc_hollow [default]")
                print("  4  hcp_hollow")
                site_type = ask_choice(
                    f"{label} site type",
                    site_choices,
                    "fcc_hollow",
                    aliases={"1": "top", "2": "bridge", "3": "fcc_hollow", "4": "hcp_hollow"},
                )
                required = 1 if coverage == "single" else (3 if coverage == "one_c3_orbit" else None)
                target_count = ask_int(
                    f"{label} exact adsorbate count",
                    required or 3,
                    minimum=required or 1,
                    maximum=required,
                )
                return DomainAdsorptionRecipe(site_type, coverage, target_count)
    
            print(
                "  Note: the same fcc_hollow label in shifted and unshifted regions denotes the same local\n"
                "        stacking class, not the same Cartesian coordinate; each registry is enumerated separately."
            )
            shifted_recipe = (
                ask_domain_recipe("Shifted-interior") if "1" in selected_regions
                else DomainAdsorptionRecipe("top", "off", 0)
            )
            unshifted_recipe = (
                ask_domain_recipe("Unshifted-interior") if "2" in selected_regions
                else DomainAdsorptionRecipe("top", "off", 0)
            )
            boundary_adsorbates = 0
            if "3" in selected_regions:
                print("\nBoundary exact atom count")
                print("  3 atoms = one complete C3 orbit, normally one symmetry-related site near each of the three edges.")
                print("  Enter the total number of boundary adsorbates: 3, 6, 9, ...")
                while True:
                    boundary_adsorbates = ask_int("Boundary exact adsorbate count", 3, minimum=3)
                    if boundary_adsorbates % 3 == 0:
                        break
                    print("[ERROR] Boundary adsorbate count must be a multiple of 3.")
            boundary_height_mode = "both"
            if boundary_adsorbates:
                print("\nBoundary height family")
                print("  1  planar: connector in the local boundary support plane")
                print("  2  outward: support-fitted adsorption above the surface")
                print("  3  both [recommended]: generate both families")
                boundary_height_mode = ask_choice(
                    "Boundary height mode", ["planar", "outward", "both"], "both",
                    aliases={"1": "planar", "2": "outward", "3": "both"},
                )
        print("\nInitial adsorbate-support bond estimate")
        print("  1  radius_scan [recommended]: ASE covalent-radius sum")
        print("  2  reference_bond: derive from user-selected reference POSCAR files")
        print("  3  manual_bond: enter a target support bond length")
        print("  4  manual_height: advanced fixed height above the top surface")
        bond_mode = ask_choice(
            "Bond-length mode",
            ["radius_scan", "reference_bond", "manual_bond", "manual_height"],
            "radius_scan",
            aliases={"1": "radius_scan", "2": "reference_bond", "3": "manual_bond", "4": "manual_height"},
        )
        height = 2.0
        manual_bond = None
        reference_poscars: list[str] = []
        height_sampling = "recommended"
        if bond_mode == "radius_scan":
            print("\nInitial-height sampling")
            print("  1  recommended [default]: one structure at the 1.00 radius estimate")
            print("  2  scan: three height variants at 0.95/1.00/1.05")
            height_sampling = ask_choice(
                "Height sampling", ["recommended", "scan"], "recommended",
                aliases={"1": "recommended", "2": "scan"},
            )
        if bond_mode == "manual_height":
            height = ask_float("Initial adsorption height (A)", 2.0, minimum=0.01)
        elif bond_mode == "manual_bond":
            manual_bond = ask_float("Target adsorbate-support bond length (A)", 2.0, minimum=0.01)
        elif bond_mode == "reference_bond":
            reference_poscars = [str(path) for path in choose_reference_poscars_for_adsorption_height()]
            if not reference_poscars:
                print("[ERROR] reference_bond mode requires at least one reference POSCAR.")
                return
        min_text = ask_text("Minimum adsorbate-adsorbate distance (A, or auto)", "auto").strip().lower()
        min_distance = None if min_text in {"", "auto"} else float(min_text)
        if min_distance is not None and min_distance <= 0:
            print("[ERROR] Minimum adsorbate distance must be positive.")
            return
        large_output_threshold = ask_int("Large-output confirmation threshold", 100, minimum=1)
        kspacing = ask_surface_kspacing(_configured_kspacing_default(project, "adsorption_relax", project.config.kspacing_adsorption))
        output_root = ask_text("Output root", str(project.path("generated", "adsorption", "compressed_boundary" if compressed else "boundary_aware")))
        if compressed or len(sources) > 1 or adsorption_mode == "coordinated_r3":
            from ..workflows.adsorption_boundary_batch import generate_boundary_adsorption_batch
            if compressed:
                from ..workflows.adsorption_compressed import generate_compressed_adsorption_batch
                generate_boundary_adsorption_batch = generate_compressed_adsorption_batch
            options = dict(adsorbate_element=element, adsorption_mode=adsorption_mode,
                junction_spacing_ratios=junction_spacing,
                adsorption_height=height, reference_poscars=reference_poscars,
                min_adsorbate_distance_A=min_distance, large_output_threshold=large_output_threshold,
                max_output_structures=large_output_threshold, template_subset_policy="all",
                fixed_bottom_layers=0, kspacing=kspacing, pre_relax=False,
                shifted_recipe=shifted_recipe, unshifted_recipe=unshifted_recipe,
                boundary_adsorbate_count=boundary_adsorbates, boundary_height_mode=boundary_height_mode,
                symmetry_policy="strict_c3", source_structure_policy="audited_poscar",
                bond_length_mode=bond_mode, manual_bond_A=manual_bond,
                height_sampling_policy=height_sampling)
            preview = generate_boundary_adsorption_batch(project, sources, preview_only=True,
                output_root=output_root, **options)
            for record in preview["sources"]:
                item = record.get("preview", {})
                audit = item.get("strict_c3_audit") or {}
                print(f"{record['source']}: combinations={item.get('combination_count', 0)} "
                      f"edge phases={audit.get('edge_layout_count', 'regional')} "
                      f"domain phases={audit.get('shifted_pattern_count', 0)}/{audit.get('unshifted_pattern_count', 0)}")
                if record.get("error"): print(f"[SKIP] {record['error']}")
                if audit.get("rejection_counts"): print(f"Rejected: {audit['rejection_counts']}")
                if audit.get("candidate_family_counts"): print(f"Candidate families: {audit['candidate_family_counts']}")
            if compressed:
                from ..workflows.adsorption_compressed_filter import prompt_compressed_output_filter
                preview = prompt_compressed_output_filter(preview, ask_text, ask_choice)
            print(f"Total outputs: {preview['combination_count']}; estimated {preview['estimated_output_disk_MiB']} MiB")
            if preview["large_output_confirmation_required"] and not ask_yes_no("Write ALL outputs above the safety threshold?", False):
                return
            if not ask_yes_no("Write batch outputs (diagnostic manifest only if no valid structures)?", True):
                return
            result = generate_boundary_adsorption_batch(project, sources,
                prepared_batch=preview["_prepared_batch"], allow_large_output=True)
            print(f"Batch output: {result['output_dir']}; no LSF or submission.")
            return
        while True:
            try:
                preview = generate_boundary_aware_adsorption(
                    project,
                    source=source,
                    adsorbate_element=element,
                    adsorption_height=height,
                    reference_poscars=reference_poscars,
                    min_adsorbate_distance_A=min_distance,
                    max_output_structures=large_output_threshold,
                    template_subset_policy="all",
                    large_output_threshold=large_output_threshold,
                    fixed_bottom_layers=0,
                    kspacing=kspacing,
                    output_root=output_root,
                    pre_relax=False,
                    shifted_recipe=shifted_recipe,
                    unshifted_recipe=unshifted_recipe,
                    boundary_adsorbate_count=boundary_adsorbates,
                    boundary_height_mode=boundary_height_mode,
                    symmetry_policy="strict_c3",
                    source_structure_policy="audited_poscar",
                    bond_length_mode=bond_mode,
                    manual_bond_A=manual_bond,
                    height_sampling_policy=height_sampling,
                    preview_only=True,
                    return_prepared_plan=True,
                )
                break
            except Exception as exc:
                message = str(exc)
                print(f"[ERROR] Boundary-aware adsorption preview failed: {message}")
                if not isinstance(exc, InfeasibleDomainAdsorptionError):
                    return
                region_name = exc.region
                feasible = exc.feasible_counts
                if feasible:
                    print(f"[INFO] Feasible exact counts for the original recipe: {feasible}")
                suggestions = exc.suggestions
                if suggestions:
                    print("\nCompatible exact-count alternatives in the same region")
                    for suggestion_index, suggestion in enumerate(suggestions, start=1):
                        minimum_value = suggestion.get("minimum_pair_distance_A")
                        minimum_label = "n/a" if minimum_value is None else f"{float(minimum_value):.3f} A"
                        print(
                            f"  {suggestion_index}  {suggestion.get('site_type')} + {suggestion.get('coverage')}  "
                            f"count={suggestion.get('target_count')}  orbits={suggestion.get('c3_orbit_composition') or 'audited'}  "
                            f"lateral={suggestion.get('unique_lateral_configuration_count')}  min-distance={minimum_label}"
                        )
                        print(f"      {suggestion.get('reason')}")
                print("  c  change the exact count while keeping the original site/pattern")
                print("  e  edit the site/pattern for this region")
                print("  q  cancel and return")
                choice = ask_text("Select an alternative", "1" if suggestions else ("c" if feasible else "e")).strip().lower()
                active_recipe = shifted_recipe if region_name == "shifted_interior" else unshifted_recipe
                if choice.isdigit() and 1 <= int(choice) <= len(suggestions):
                    suggestion = suggestions[int(choice) - 1]
                    revised_recipe = DomainAdsorptionRecipe(
                        str(suggestion["site_type"]), str(suggestion["coverage"]), int(suggestion["target_count"])
                    )
                elif choice == "c" and feasible:
                    while True:
                        revised = ask_int(f"Re-enter exact adsorbate count for {region_name}", feasible[0], minimum=1)
                        if revised in feasible:
                            break
                        print(f"[ERROR] Choose one of the feasible counts: {feasible}")
                    revised_recipe = DomainAdsorptionRecipe(active_recipe.site_type, active_recipe.coverage, revised)
                elif choice == "e":
                    revised_recipe = ask_domain_recipe(
                        "Shifted-interior" if region_name == "shifted_interior" else "Unshifted-interior"
                    )
                else:
                    print("[INFO] Cancelled; no output files were written.")
                    return
                if region_name == "shifted_interior":
                    shifted_recipe = revised_recipe
                else:
                    unshifted_recipe = revised_recipe
        print("\nBoundary-aware adsorption preview")
        print("---------------------------------")
        print(f"Source structure: {preview.get('source_structure')}")
        print("Source policy: audited POSCAR (slab atoms are not moved)")
        print(f"Strict-C3 adsorption sites: {preview.get('site_count', 0)}")
        print(f"Valid C3 combinations: {preview.get('combination_count', 0)}")
        print(
            f"Unique lateral configurations / output variants: "
            f"{preview.get('unique_lateral_configuration_count', 0)} / {preview.get('output_variant_count', 0)}"
        )
        print(f"Estimated output size: about {preview.get('estimated_output_disk_MiB', 0.0)} MiB")
        audit = preview.get("strict_c3_audit") or {}
        print(f"Shifted/unshifted adsorption patterns: {audit.get('shifted_pattern_count', 0)} / {audit.get('unshifted_pattern_count', 0)}")
        print(
            "Available/requested boundary C3 orbits: "
            f"{audit.get('boundary_c3_orbit_count_available', 0)} / {audit.get('boundary_orbit_count_requested', 0)}"
        )
        print(
            "Requested boundary adsorbates: "
            f"{audit.get('boundary_adsorbate_count_requested', 0)} total "
            "(3 atoms per boundary orbit)"
        )
        print(f"Minimum adsorbate distance: {audit.get('minimum_adsorbate_distance_A', min_distance)} A")
        print(f"Height sampling: {preview.get('height_sampling_policy')} {preview.get('height_sampling_scales')}")
        print(f"Source/final strict-C3 mapping residual preview: {(audit.get('c3_context') or {}).get('mapping_residual_A')} A")
        for label, key in (("Shifted", "shifted_patterns"), ("Unshifted", "unshifted_patterns")):
            patterns = audit.get(key, [])
            if patterns and patterns[0].get("coverage") != "off":
                counts = sorted({int(item.get("adsorbate_count", 0)) for item in patterns})
                coverages = sorted({round(float(item.get("actual_local_coverage", 0.0)), 6) for item in patterns})
                clipped = sorted({int(item.get("edge_clipped_site_count", 0)) for item in patterns})
                feasible = sorted({
                    int(value)
                    for item in patterns for value in item.get("feasible_adsorbate_counts", [])
                })
                requested = sorted({item.get("target_count") for item in patterns})
                print(
                    f"{label} requested/actual/feasible adsorbate counts: "
                    f"{requested} / {counts} / {feasible}"
                )
                print(f"{label} local coverage/edge-clipped sites: {coverages} / {clipped}")
                orbit_compositions = sorted({str(item.get("c3_orbit_composition") or "") for item in patterns})
                fixed_usage = any(bool(item.get("contains_c3_fixed_site")) for item in patterns)
                print(f"{label} C3 orbit compositions / uses fixed center: {orbit_compositions} / {fixed_usage}")
                template_rows = [item for item in patterns if item.get("template_available_site_count") is not None]
                if template_rows:
                    phases = len({str(item.get("phase")) for item in template_rows})
                    available = sorted({int(item.get("template_available_site_count", 0)) for item in template_rows})
                    vacant = sorted({int(item.get("template_vacant_site_count", 0)) for item in template_rows})
                    spacing = sorted({round(float(item.get("template_ideal_nearest_spacing_A", 0.0)), 6) for item in template_rows})
                    print(
                        f"{label} template phases / available sites / vacant sites / ideal spacing: "
                        f"{phases} / {available} / {vacant} / {spacing} A"
                    )
        for warning in preview.get("warnings", []):
            print(f"[WARN] {warning}")
        prepared_plan = preview.pop("_prepared_plan", None)
        allow_large_output = False
        if int(preview.get("combination_count", 0)) > large_output_threshold:
            print(
                f"[WARN] {preview.get('combination_count')} structures exceed the confirmation threshold "
                f"{large_output_threshold}. Exact template subsets will not be truncated."
            )
            if not ask_yes_no("Write every strict template combination?", False):
                print("[INFO] Cancelled after large-output preview; no output files were written.")
                return
            allow_large_output = True
        print("Files to write per candidate: POSCAR, INCAR, KPOINTS, POTCAR, and JSON/CSV audit data.")
        print("No vasp.lsf will be created and no VASP job will be submitted; use 08 VASP Job Management later.")
        if not ask_yes_no("Generate adsorption structures and VASP input files only (no job submission)?", True):
            print("[INFO] Cancelled after preview; no output files were written.")
            return
        payload = generate_boundary_aware_adsorption(
            project,
            source=source,
            adsorbate_element=element,
            adsorption_height=height,
            reference_poscars=reference_poscars,
            min_adsorbate_distance_A=min_distance,
            max_output_structures=large_output_threshold,
            template_subset_policy="all",
            allow_large_output=allow_large_output,
            large_output_threshold=large_output_threshold,
            fixed_bottom_layers=0,
            kspacing=kspacing,
            prepare_potcar=True,
            output_root=output_root,
            pre_relax=False,
            shifted_recipe=shifted_recipe,
            unshifted_recipe=unshifted_recipe,
            boundary_adsorbate_count=boundary_adsorbates,
            boundary_height_mode=boundary_height_mode,
            symmetry_policy="strict_c3",
            source_structure_policy="audited_poscar",
            bond_length_mode=bond_mode,
            manual_bond_A=manual_bond,
            height_sampling_policy=height_sampling,
            prepared_plan=prepared_plan,
            preview_only=False,
        )
        print(f"Generated structures: {len(payload.get('rows', []))}")
        print(f"Summary CSV: {payload.get('summary_csv', '')}")
        print("Use 08 VASP Job Management to create vasp.lsf and submit selected candidates.")

    def collective_adsorption() -> None:
        kwargs = ask_common_kwargs(single_atom_selective_options=True)
        if str(kwargs.get("mode", "slab")) == "bulk":
            kwargs["selective_dynamics_policy"] = "bottom_layers"
        element = ask_text("Adsorbate element", "H")
        print("\nEquivalent high-symmetry adsorption sites")
        print("  1  top")
        print("  2  bridge")
        print("  3  fcc_hollow")
        print("  4  hcp_hollow")
        print("Enter one or more choices (for example 1 3), or all.")
        while True:
            try:
                site_types = parse_collective_site_types(ask_text("Site types", "all"))
                break
            except ValueError as exc:
                print(f"[ERROR] {exc}")

        print("\nCoverage input")
        print("  1  common templates: 2x2 (0.25 ML), sqrt3xsqrt3-R30 (1/3 ML), or both")
        print("  2  one or more m x n repeat cells")
        print("  3  coverage values (decimal, fraction, or percent)")
        print("  4  coverage range (minimum / maximum / step)")
        print("You may select more than one mode, for example 1 3.")
        modes = ask_text("Coverage modes", "1").replace(",", " ").split()
        if not modes or any(mode not in {"1", "2", "3", "4"} for mode in modes):
            raise ValueError("Coverage modes must contain only 1, 2, 3, or 4.")
        templates: list[str] = []
        repeats: list[tuple[int, int]] = []
        values: list[float] = []
        coverage_range = None
        if "1" in modes:
            common = ask_choice(
                "Common templates",
                ["2x2", "sqrt3xsqrt3_R30", "all"],
                "all",
                aliases={"1": "2x2", "2": "sqrt3xsqrt3_R30", "3": "all"},
            )
            templates.extend(["2x2", "sqrt3xsqrt3_R30"] if common == "all" else [common])
        if "2" in modes:
            raw = ask_text("Repeat cells, for example 2x3 3x4", "2x2")
            for token in re.split(r"[\s,;]+", raw.strip().lower().replace("×", "x")):
                match = re.fullmatch(r"(\d+)x(\d+)", token)
                if not match:
                    raise ValueError(f"Invalid repeat cell: {token}. Use m x n, for example 2x3.")
                repeats.append((int(match.group(1)), int(match.group(2))))
        if "3" in modes:
            values.extend(parse_coverage_values(ask_text("Coverage values, e.g. 0.25 1/3 50%", "0.25 1/3")))
        if "4" in modes:
            minimum = float(ask_text("Minimum coverage", "0.10"))
            maximum = float(ask_text("Maximum coverage", "0.50"))
            step = float(ask_text("Coverage step", "0.10"))
            coverage_range = (minimum, maximum, step)

        height, height_kwargs = ask_single_atom_height_settings()
        height_mode = str(height_kwargs.get("height_mode", "radius_scan"))
        reference_poscars = height_kwargs.get("reference_poscars")
        sampling = str(height_kwargs.get("height_sampling_policy", "recommended"))
        preview = generate_collective_adsorption(
            project,
            adsorbate_element=element,
            site_types=site_types,
            coverage_templates=templates,
            repeat_cells=repeats,
            coverage_values=values,
            coverage_range=coverage_range,
            adsorption_height=height,
            height_mode=height_mode,
            height_sampling_policy=sampling,
            reference_poscars=reference_poscars if isinstance(reference_poscars, list) else None,
            preview_only=True,
            **kwargs,
        )
        print("\nCollective adsorption preview")
        print("-----------------------------")
        for group in preview.get("preview_groups", []):
            print(
                f"  {group['site_type']:<10} {group['coverage_request']:<20} "
                f"Nads={group['adsorbate_count']:<4} theta={group['actual_coverage']:.6f} "
                f"cases={group['candidate_count']}  {group['generation_mode']}"
            )
            if group.get("fallback_reason"):
                print(f"    fallback: {group['fallback_reason']}")
        total = int(preview.get("candidate_count", 0))
        print(f"Total structures: {total}; estimated disk use: {preview.get('estimated_disk_MiB', 0)} MiB")
        if total > 100 and not ask_yes_no("More than 100 structures will be written. Continue?", False):
            print("[INFO] Cancelled; no collective adsorption structures were written.")
            return
        print("Each case contains POSCAR, INCAR, KPOINTS, POTCAR, CIF, XYZ, and case_info.json.")
        print("No vasp.lsf is created and no job is submitted; use module 08 later.")
        if not ask_yes_no("Generate all previewed collective adsorption structures?", True):
            print("[INFO] Cancelled; no collective adsorption structures were written.")
            return
        payload = generate_collective_adsorption(
            project,
            adsorbate_element=element,
            site_types=site_types,
            coverage_templates=templates,
            repeat_cells=repeats,
            coverage_values=values,
            coverage_range=coverage_range,
            adsorption_height=height,
            height_mode=height_mode,
            height_sampling_policy=sampling,
            reference_poscars=reference_poscars if isinstance(reference_poscars, list) else None,
            preview_only=False,
            allow_large_output=total > 100,
            **kwargs,
        )
        print(f"Generated structures: {payload.get('created', 0)}")
        print(f"Summary CSV: {payload.get('summary_csv', '')}")

    def adsorption_unavailable() -> None:
        print("[INFO] This function is under development and is temporarily unavailable.")
        print("功能待开发，暂不可用。")

    def two_atom() -> None:
        kwargs = ask_common_kwargs()
        ads = ask_text("请输入吸附原子的元素（例如 O，或 O P）", "H")
        print("\n两个原子的吸附形式：")
        print("  1  分开吸附")
        print("  2  dimer 形式吸附")
        form_choice = ask_text("请选择", "1").strip()
        form = "dimer" if form_choice == "2" else "separate"
        if form == "dimer":
            orientations = ask_text("dimer 取向（flat / vertical / tilted / all）", "vertical")
            payload = generate_two_atom_adsorption(project, adsorbate_elements=ads, adsorption_form="dimer", orientations=orientations, adsorption_height=float(ask_text("dimer 锚定原子的初始吸附高度（A）", "2.0")), bond_length=float(ask_text("dimer 初始键长（A）", "1.5")), include_swapped_order=ask_yes_no("异元素时是否同时生成交换上下顺序？", False), **kwargs)
        else:
            operation = ask_text("两个原子的操作类型（1/2/3/4；可输入两个，例如 1 2）", "1")
            min_distance = float(ask_text("两个引入原子之间允许的最小初始距离（A）", "1.0"))
            payload = generate_two_atom_adsorption(project, adsorbate_elements=ads, adsorption_form="separate", operation=operation, adsorption_height=float(ask_text("表面吸附初始高度（A）", "2.0")), min_distance=min_distance, **kwargs)
        print_payload(payload)

    def collective_placeholder() -> None:
        print_payload(create_adsorption_placeholder(project, "collective_equivalent_sites", "整体 slab 等价位点的集体吸附后续开发，本轮只保留入口和记录。"))

    def more_placeholder() -> None:
        print_payload(create_adsorption_placeholder(project, "more_adsorption_cases", "更多吸附可能情况后续开发，本轮只保留入口和记录。"))

    def summarize() -> None:
        root = ask_text("Adsorption output root", str(project.path("generated", "adsorption")))
        print_payload(summarize_adsorption_outputs(project, root=root))

    run_loop(
        project,
        "05 Adsorption Structure Generation",
        [
            MenuItem("01", "Generate single-atom adsorption structures", single_atom),
            MenuItem("02", "Collective adsorption on equivalent slab sites", collective_adsorption),
            MenuItem("03", "Boundary-aware adsorption on registry-slip slab", boundary_aware_adsorption),
            MenuItem("04", "Boundary-aware adsorption on compressed triangles", lambda: boundary_aware_adsorption(True)),
            MenuItem("05", "More adsorption cases", adsorption_unavailable),
            MenuItem("06", "Summarize generated adsorption structures", adsorption_unavailable),
            MenuItem("07", "List adsorption workflow records", adsorption_unavailable),
        ],
        context,
    )


def cluster_menu(project: Project, context: MenuContext) -> None:
    def prompt_elements() -> str:
        print("请输入需要生成 cluster 的元素，例如：Cu P")
        return ask_text("元素", "Cu P")

    def choose_combos(elements_text: str) -> tuple[str, str | None, list[str]]:
        elements = parse_elements(elements_text)
        print("\n请选择 clusters 组合生成方式：")
        print("  1  生成各种可能的 clusters（单元素 + 多元素全部非空组合）")
        print("  2  只生成化合物组合（只包含多元素组合）")
        print("  3  只生成含有特定元素的组合")
        choice = ask_text("请选择组合方式", "1").strip()
        if choice == "2":
            mode, containing = COMBO_COMPOUNDS, None
        elif choice == "3":
            containing = ask_text("请输入必须包含的元素（例如 Cu 或 Cu P）", elements[0])
            mode = COMBO_CONTAINING
        else:
            mode, containing = COMBO_ALL, None
        combos = select_cluster_combinations(elements, mode, containing)
        print("\n将生成以下组合：")
        for combo in combos:
            print(f"  {combo}")
        return mode, containing, combos

    def prompt_sizes(combos: list[str]) -> str:
        print("\n请按组合顺序输入每种组合的原子数范围或单个原子数。")
        print("例如：1-10 2-8 3-15")
        print("若组合为 Cu P Cu-P，则分别对应 Cu、P、Cu-P")
        print("若输入 10 8 15，则分别仅生成 10、8、15 原子体系\n")
        print("组合顺序如下：")
        for idx, combo in enumerate(combos, start=1):
            print(f"  {idx}. {combo}")
        while True:
            raw = ask_text("请输入每个组合对应的原子数设置", "10 " * len(combos)).strip()
            if len(raw.split()) == len(combos):
                return raw
            print(f"输入错误：需要提供 {len(combos)} 个设置。")

    def prompt_bulk(combos: list[str]) -> tuple[bool, int | None, str]:
        print("\n如选择参考 bulk POSCAR，请将相关文件直接放在当前目录或指定目录。")
        print("当前版本最多支持 5 元体系。")
        print("命名格式建议：")
        print("  Cu.vasp")
        print("  P.vasp")
        print("  Cu3P2.vasp")
        print("也兼容旧格式：")
        print("  Cu-P.vasp")
        print("其中 Cu3P2.vasp 或 Cu-P.vasp 表示 Cu-P 组合的某个 bulk POSCAR。")
        print("若某些组合没有对应 bulk POSCAR，程序会对这些组合自动退回原有 cluster 生成策略。")
        use_bulk = ask_yes_no("\n是否在结构生成时参考 bulk POSCAR 文件？", False)
        bulk_dir = ask_text("bulk POSCAR 所在目录", str(context.cwd))
        if not use_bulk:
            return False, None, bulk_dir
        from ..workflows.cluster import find_bulk_reference_files

        found, missing = find_bulk_reference_files(combos, bulk_dir)
        if found:
            print("\n检测到以下 bulk POSCAR 文件：")
            for combo, path in found:
                print(f"  {combo} -> {path}")
        if missing:
            print("\n以下组合当前目录下未检测到对应 bulk POSCAR，将自动使用原有 cluster 生成策略：")
            for combo in missing:
                print(f"  {combo}")
        threshold = int(ask_text("请输入从多少个原子开始参考 bulk 结构（整数，例如 8）", "8"))
        return True, threshold, bulk_dir

    def choose_optimized_bulk_poscars_for_cluster() -> list[Path]:
        optimized = discover_optimized_bulk_poscars(project)
        records = list(optimized.get("records") or [])
        if not records:
            print("[WARN] No optimized bulk POSCAR files were found in inputs/bulk/opt_*.")
            return []
        print("\nOptimized bulk POSCAR library")
        print("-----------------------------")
        for index, record in enumerate(records, start=1):
            formula = record.get("formula") or "unknown"
            sg_symbol = record.get("space_group_symbol") or "unknown"
            sg_number = record.get("space_group_number") or "unknown"
            cell_type = record.get("cell_type_estimate") or "unknown"
            method = record.get("method") or "unknown"
            risk = "  [boundary-risk]" if record.get("boundary_risk") else ""
            print(f" {index:>3}  {formula}  {sg_symbol} ({sg_number})  {cell_type}  method={method}{risk}")
            print(f"      {record.get('poscar', '')}")
        while True:
            raw = ask_text("Select optimized bulk POSCAR numbers, for example 1 or 1 3, or all", "all").strip()
            try:
                if raw.lower() == "all":
                    selected = records
                else:
                    indexes = [int(token) for token in raw.replace(",", " ").split()]
                    if not indexes or any(index < 1 or index > len(records) for index in indexes):
                        raise ValueError("selection out of range")
                    selected = [records[index - 1] for index in indexes]
                paths = [Path(str(record.get("poscar", ""))) for record in selected]
                existing = [path for path in paths if path.is_file()]
                for path in paths:
                    if not path.is_file():
                        print(f"[WARN] Optimized POSCAR file is missing: {path}")
                return existing
            except Exception as exc:
                print(f"Input error: {exc}")

    def choose_mp_library_poscars_for_cluster() -> list[Path]:
        print("\nMP/material POSCAR library")
        print("-------------------------")
        raw = ask_text("Reference POSCAR file or directory", str(project.mp_library_root)).strip()
        if not raw:
            return []
        path = resolve_project_source(project, raw).expanduser()
        if path.is_file():
            return [path]
        if path.is_dir():
            directories = dirs_with_poscars([path])
            if directories:
                return select_directory_then_poscars(directories)
            return select_poscars_from_directory(path)
        print(f"[ERROR] Reference POSCAR path not found: {path}")
        return []

    def choose_manual_bulk_poscars_for_cluster() -> list[Path]:
        raw = ask_text("Manual POSCAR file or directory path", str(context.cwd)).strip()
        if not raw:
            return []
        path = resolve_project_source(project, raw).expanduser()
        if path.is_file():
            return [path]
        if path.is_dir():
            return select_poscars_from_directory(path)
        print(f"[ERROR] Reference POSCAR path not found: {path}")
        return []

    def choose_cluster_reference_poscars() -> list[Path]:
        print("\nCluster bulk reference POSCAR source")
        print("  1  Optimized bulk POSCAR: choose from inputs/bulk/opt_*")
        print("  2  MP/material POSCAR library: choose from configured MP/material library")
        print("  3  Manual POSCAR file or directory")
        default = "1" if discover_optimized_bulk_poscars(project).get("count") else "2"
        while True:
            choice = ask_text("Reference source mode", default).strip().lower()
            if choice in {"1", "optimized", "optimized_bulk"}:
                return choose_optimized_bulk_poscars_for_cluster()
            if choice in {"2", "mp", "library", "material", "materials"}:
                return choose_mp_library_poscars_for_cluster()
            if choice in {"3", "manual"}:
                return choose_manual_bulk_poscars_for_cluster()
            print("Please enter 1, 2, or 3.")

    def cluster_reference_combo_key(path: Path) -> str | None:
        try:
            elements = read_poscar_elements(path)
        except Exception:
            elements = parse_elements(path.stem.replace("_", " ").replace("-", " "))
        unique = sorted({str(element) for element in elements})
        return "-".join(unique) if unique else None

    def stage_cluster_reference_poscars(combos: list[str], poscars: list[Path]) -> tuple[Path, list[dict[str, str]], list[str]]:
        run_id = datetime.now().strftime("%Y%m%d-%H%M%S")
        stage_dir = project.path(".swf", "cluster_bulk_refs", run_id)
        stage_dir.mkdir(parents=True, exist_ok=True)
        candidates: dict[str, list[Path]] = {combo: [] for combo in combos}
        for poscar in sorted({path.resolve() for path in poscars}, key=lambda path: str(path)):
            key = cluster_reference_combo_key(poscar)
            if not key:
                continue
            elems = set(key.split("-"))
            for combo in combos:
                if elems == set(combo.split("-")):
                    candidates[combo].append(poscar)
        staged: list[dict[str, str]] = []
        missing: list[str] = []
        for combo in combos:
            matches = candidates.get(combo) or []
            if not matches:
                missing.append(combo)
                continue
            source = matches[0]
            if len(matches) > 1:
                print(f"[WARN] Multiple reference POSCAR files match {combo}; using {source}")
            target = stage_dir / f"{combo}.vasp"
            shutil.copy2(source, target)
            staged.append({"combo": combo, "source": str(source), "staged": str(target)})
        manifest = {
            "created_at": datetime.now().isoformat(timespec="seconds"),
            "combos": combos,
            "selected_poscars": [str(path) for path in poscars],
            "staged": staged,
            "missing": missing,
        }
        (stage_dir / "cluster_bulk_refs_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
        return stage_dir, staged, missing

    def prompt_bulk(combos: list[str]) -> tuple[bool, int | None, str]:
        print("\nBulk-guided cluster generation can use reference bulk POSCAR files.")
        print("Reference structures provide bond length, angle, and coordination hints for larger clusters.")
        use_bulk = ask_yes_no("Use reference bulk POSCAR files for cluster generation?", False)
        if not use_bulk:
            return False, None, str(context.cwd)
        selected = choose_cluster_reference_poscars()
        if not selected:
            print("[WARN] No reference POSCAR was selected. Falling back to ordinary cluster generation.")
            return False, None, str(context.cwd)
        stage_dir, staged, missing = stage_cluster_reference_poscars(combos, selected)
        if staged:
            print("\nCluster bulk references staged")
            print("------------------------------")
            for row in staged:
                print(f"  {row['combo']} -> {row['staged']}")
        if missing:
            print("\nNo matching reference POSCAR was found for these combinations; they will fall back to ordinary generation:")
            for combo in missing:
                print(f"  {combo}")
        threshold = int(ask_text("Start bulk-guided generation from atom count >=", "8"))
        return True, threshold, str(stage_dir)

    def generate() -> None:
        elements = prompt_elements()
        combo_mode, containing, combos = choose_combos(elements)
        sizes = prompt_sizes(combos)
        use_bulk, threshold, bulk_dir = prompt_bulk(combos)
        output_root = ask_text("输出目录", str(project.path("generated", "cluster")))
        print_payload(
            generate_cluster_structures(
                project,
                elements=elements,
                sizes=sizes,
                combo_mode=combo_mode,
                containing=containing,
                use_bulk=use_bulk,
                bulk_threshold=threshold,
                bulk_dir=bulk_dir,
                output_root=output_root,
                queue=None,
                submit=False,
                prepare_vasp=True,
                prepare_lsf=False,
                write_seed_references=True,
            )
        )

    def summarize() -> None:
        root = ask_text("Cluster output root", str(project.path("generated", "cluster")))
        print_payload(summarize_cluster_outputs(project, root=root))

    run_loop(
        project,
        "07 Cluster Workflow",
        [
            MenuItem("01", "Generate cluster structures", generate),
            MenuItem("02", "Summarize generated cluster outputs", summarize),
            MenuItem("03", "List cluster workflow records", lambda: print_payload(list_recorded_jobs(project, limit=20))),
        ],
        context,
    )


def jobs_menu(project: Project, context: MenuContext) -> None:
    def ask_nodes(default: int | None = None, offer_save_default: bool = False) -> int:
        while True:
            try:
                nodes = int(ask_text("Node count", str(default if default is not None else project.config.default_nodes)))
            except ValueError:
                print("Please enter a positive integer.")
                continue
            if nodes <= 0:
                print("Please enter a positive integer.")
                continue
            if offer_save_default and nodes != project.config.default_nodes:
                if ask_yes_no(f"Save {nodes} as the project default node count?", False):
                    config_path = update_config_values(
                        project.root / "workflow.toml", {("scheduler", "default_nodes"): nodes}
                    )
                    project.config = load_config(config_path)
                    print(f"Default node count updated: {nodes}")
            return nodes

    def print_resource_preview(queue: str, nodes: int, label: str = "Requested resources") -> None:
        per_node = project.config.queue_cores.get(
            queue, project.config.queue_cores.get(project.config.default_queue, 24)
        )
        print(f"\n{label}")
        print("-" * len(label))
        print(
            f"queue={queue}, node count={nodes}, cores/node={per_node}, "
            f"total cores={per_node * nodes}, ptile={per_node}"
        )

    def print_lsf_resources(resources: dict[str, object]) -> None:
        print("\nExisting vasp.lsf resources")
        print("---------------------------")
        print(f"queue:          {resources.get('queue') or 'unknown'}")
        print(f"total cores:    {resources.get('total_cores') if resources.get('total_cores') is not None else 'unknown'}")
        print(f"ptile:          {resources.get('ptile') if resources.get('ptile') is not None else 'unknown'}")
        print(f"inferred nodes: {resources.get('inferred_nodes') if resources.get('inferred_nodes') is not None else 'unknown'}")
        print(f"inference:      {resources.get('node_inference') or 'unavailable'}")
        for warning in resources.get("warnings", []):
            print(f"[WARN] {warning}")

    def ask_job_user() -> str:
        return ask_text("LSF username", os.environ.get("USER") or os.environ.get("USERNAME") or "example_user").strip() or "example_user"

    def print_queue_recommendations(payload: dict[str, object]) -> None:
        query = payload.get("query") or {}
        if isinstance(query, dict):
            print("\nRaw bqueues output")
            print("------------------")
            print(query.get("output") or query.get("status") or "")
        recommendations = list(payload.get("recommendations") or [])
        print("\nRecommended mem queues")
        print("----------------------")
        if not recommendations:
            print("No mem64/mem128/mem256/mem384 queue information was parsed.")
            return
        for index, row in enumerate(recommendations, start=1):
            if not isinstance(row, dict):
                continue
            capacity = str(row.get("availability") or "unknown")
            can_run = row.get("can_run_now")
            fit = "yes" if can_run is True else "no" if can_run is False else "unknown"
            fit_text = "" if payload.get("query_mode") == "capacity_snapshot" else f", fits={fit}"
            print(
                f" {index:>2}  {row['queue']}: cores/node={row['cores_per_node']}, "
                f"PEND={row['pend']}, RUN={row['run']}, NJOBS={row['njobs']}, "
                f"PEND/RUN={float(row['pending_per_running']):.3f}, "
                f"hosts(ok/total)={row.get('ok_hosts', 0)}/{row.get('total_hosts', 0)}, "
                f"ready_hosts={row.get('ready_hosts', 0)}, free_slots={row.get('free_slots', 0)}, "
                f"availability={capacity}{fit_text}"
            )
        print("Recommendation is a live snapshot. Shared hosts, fair-share, user limits, and resource requirements may still delay dispatch.")

    def query_queues() -> dict[str, object]:
        payload = query_lsf_queues_with_recommendation(project.config, required_nodes=None)
        print_queue_recommendations(payload)
        return payload

    def choose_vasp_module() -> str:
        payload = query_available_vasp_modules()
        modules = list(payload.get("modules") or [])
        if modules:
            print("\nAvailable VASP modules")
            print("----------------------")
            for index, name in enumerate(modules, start=1):
                marker = " [OMP: verify launcher manually]" if "_omp" in str(name).lower() else ""
                print(f" {index:>2}  {name}{marker}")
        else:
            print(f"[WARN] VASP module discovery unavailable: {payload.get('output') or payload.get('status')}")
            print("Enter a module name manually; the configured default is retained as the prompt default.")
        while True:
            raw = ask_text("VASP module name or number", project.config.vasp_module).strip()
            if raw.isdigit() and 1 <= int(raw) <= len(modules):
                raw = str(modules[int(raw) - 1])
            if raw.startswith("vasp/") and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+/-]*", raw):
                return raw
            print("[ERROR] Enter a valid vasp/* module name or a displayed number.")

    def choose_vasp_executable(workdir: Path) -> str:
        recommended, inspection = default_vasp_executable(workdir)
        print("\nKPOINTS executable recommendation")
        print("--------------------------------")
        print(f"Detection: {inspection.get('reason')}")
        print(f"Recommended executable: {recommended}")
        choices = ["vasp_std", "vasp_gam", "vasp_ncl"]
        for index, name in enumerate(choices, start=1):
            marker = " [recommended]" if name == recommended else ""
            print(f" {index}  {name}{marker}")
        while True:
            raw = ask_text("VASP executable name or number", recommended).strip()
            if raw.isdigit() and 1 <= int(raw) <= len(choices):
                raw = choices[int(raw) - 1]
            if raw in choices:
                return raw
            print("[ERROR] Choose vasp_std, vasp_gam, or vasp_ncl.")

    def confirm_omp_module(module_name: str) -> bool:
        if "_omp" not in module_name.lower():
            return True
        print("[WARN] The selected module appears to be an OpenMP build.")
        print("SurfaceKit will retain the current MPI launcher template; MPI ranks, OMP_NUM_THREADS, and resource layout must be checked manually.")
        return ask_yes_no("Continue with this OMP module?", False)

    def prepare_edit_lsf() -> None:
        workdir = resolve_menu_path(context, ask_text("VASP workdir", str(context.cwd)))
        module_name = choose_vasp_module()
        if not confirm_omp_module(module_name):
            print("vasp.lsf generation cancelled.")
            return
        executable = choose_vasp_executable(workdir)
        queue = ask_text("Queue", project.config.default_queue)
        nodes = ask_nodes()
        per_node = project.config.queue_cores.get(queue, project.config.queue_cores.get(project.config.default_queue, 24))
        print(f"Preview: module={module_name}, executable={executable}, queue={queue}, nodes={nodes}, total_cores={per_node * nodes}, ptile={per_node}")
        path = write_or_refresh_vasp_lsf(
            project,
            workdir,
            queue=queue,
            nodes=nodes,
            overwrite=True,
            vasp_module=module_name,
            vasp_executable=executable,
        )
        config_path = update_config_values(project.root / "workflow.toml", {("scheduler", "vasp_module"): module_name})
        project.config = load_config(config_path)
        print(f"vasp.lsf ready: {path}")
        print(f"Default VASP module updated: {module_name}")
        if ask_yes_no("Edit vasp.lsf now?", True):
            edit_file(path)

    def select_complete_workdirs(
        roots: list[Path],
        *,
        single: bool,
        auto_select_only: bool = False,
    ) -> list[Path]:
        complete_rows: list[dict[str, object]] = []
        skipped_rows: list[dict[str, object]] = []
        seen: set[str] = set()
        for root in roots:
            scan = find_complete_vasp_workdirs(project, root=root, recursive=True)
            for row in scan["complete"]:
                key = str(Path(str(row["workdir"])).resolve())
                if key not in seen:
                    seen.add(key)
                    complete_rows.append(row)
            skipped_rows.extend(scan["skipped"])
        workdirs = [Path(str(row["workdir"])) for row in complete_rows]
        if not workdirs:
            print("[ERROR] No complete VASP workdirs were found.")
            if skipped_rows:
                print(f"Skipped incomplete directories: {len(skipped_rows)}")
            return []
        print("\nComplete VASP workdirs")
        print("----------------------")
        for index, workdir in enumerate(workdirs, start=1):
            print(f" {index:>3}  {workdir}")
        if skipped_rows:
            print(f"Skipped incomplete directories: {len(skipped_rows)}")
        if single and auto_select_only and len(workdirs) == 1:
            print(f"Selected the only complete workdir: {workdirs[0]}")
            return workdirs
        default = "1" if single else "all"
        prompt = "Select exactly one workdir number" if single else "Select workdir numbers, for example 1 or 1 3, or all"
        raw = ask_text(prompt, default).strip().lower()
        try:
            indexes = _parse_number_selection(raw, len(workdirs))
        except ValueError as exc:
            print(f"[ERROR] Invalid selection: {exc}")
            return []
        if single and len(indexes) != 1:
            print("[ERROR] Submit one requires exactly one selected workdir.")
            return []
        return [workdirs[index] for index in indexes]

    def submit_one() -> None:
        print("Node count and queue will be selected after the workdir status check; the project default is one node unless configured otherwise.")
        scan_root = resolve_menu_path(context, ask_text("VASP scan root", str(context.cwd)))
        selected = select_complete_workdirs([scan_root], single=True, auto_select_only=True)
        if not selected:
            return
        workdir = selected[0]
        completion = classify_vasp_completion(workdir)
        allow_converged = False
        allow_existing = False
        if completion["status"] == "missing_inputs":
            print(f"[ERROR] Missing VASP input files in {workdir}: {', '.join(completion.get('missing', []))}")
            return
        if completion["status"] == "converged":
            print(f"[WARN] This workdir already appears converged: {workdir}")
            print(f"Reason: {completion.get('reason')}")
            if not ask_yes_no("Resubmit this converged VASP job anyway?", False):
                print("Skipped converged workdir.")
                return
            allow_converged = True
        elif completion["status"] == "existing_unconverged_or_failed":
            print(f"[WARN] OUTCAR already exists but convergence was not confirmed: {workdir}")
            print("Recommended path: use 07 Resubmit failed jobs from CONTCAR when appropriate.")
            if not ask_yes_no("Submit this existing unconverged/failed workdir directly anyway?", False):
                print("Skipped existing unconverged/failed workdir.")
                return
            allow_existing = True
        elif completion["status"] == "not_started":
            print(f"Ready to submit: {workdir}")
        else:
            print(f"[ERROR] Unsupported submit status: {completion['status']}")
            return
        queue = ask_text("Queue", project.config.default_queue)
        nodes = ask_nodes(offer_save_default=True)
        print_resource_preview(queue, nodes)
        refresh_lsf = ask_yes_no("Refresh or create vasp.lsf before submit?", True)
        allow_lsf_resource_mismatch = False
        if refresh_lsf:
            if not confirm_omp_module(project.config.vasp_module):
                print("Submission cancelled before rewriting vasp.lsf.")
                return
            lsf = write_or_refresh_vasp_lsf(project, workdir, queue=queue, nodes=nodes, overwrite=True)
            print(f"vasp.lsf ready: {lsf}")
            if ask_yes_no("Edit vasp.lsf before submit?", False):
                edit_file(lsf)
            resources = inspect_vasp_lsf_resources(lsf, project.config)
            assessment = assess_vasp_lsf_resources(resources, queue, nodes)
            if assessment["requires_confirmation"]:
                print_lsf_resources(resources)
                print("[ERROR] The refreshed vasp.lsf does not match the requested resources:")
                for reason in assessment["reasons"]:
                    print(f"  - {reason}")
                print("Submission cancelled; correct vasp.lsf or choose the requested resources again.")
                return
        else:
            resources = inspect_vasp_lsf_resources(workdir / "vasp.lsf", project.config)
            print_lsf_resources(resources)
            if not resources["exists"]:
                print("[ERROR] vasp.lsf does not exist. Refresh/create it before submission.")
                return
            assessment = assess_vasp_lsf_resources(resources, queue, nodes)
            if assessment["requires_confirmation"]:
                print("[WARN] The selected resources will not replace the existing vasp.lsf resources:")
                for reason in assessment["reasons"]:
                    print(f"  - {reason}")
                if not ask_yes_no("Submit using the existing vasp.lsf resources anyway?", False):
                    print("Submission cancelled because existing LSF resources were not accepted.")
                    return
                allow_lsf_resource_mismatch = True
            else:
                print("[OK] Existing vasp.lsf resources match the requested queue and node count.")
        if not ask_yes_no("Submit this VASP job now?", False):
            return
        payload = submit_vasp_workdir(
            project,
            workdir,
            queue=queue,
            nodes=nodes,
            refresh_lsf=False,
            allow_resubmit_converged=allow_converged,
            allow_submit_existing_unconverged=allow_existing,
            allow_lsf_resource_mismatch=allow_lsf_resource_mismatch,
        )
        print(f"Submit status: {payload.get('status')}  job_id={payload.get('job_id') or ''}")
        print(
            f"Effective resources: queue={payload.get('effective_queue') or 'unknown'}, "
            f"nodes={payload.get('effective_nodes') if payload.get('effective_nodes') is not None else 'unknown'}, "
            f"total cores={payload.get('effective_total_cores') if payload.get('effective_total_cores') is not None else 'unknown'}"
        )

    def _parse_number_selection(raw: str, count: int) -> list[int]:
        text = raw.strip().lower()
        if text in {"all", "*"}:
            return list(range(count))
        values: list[int] = []
        for token in text.replace(",", " ").split():
            if not token.isdigit():
                raise ValueError(f"invalid selection token: {token}")
            index = int(token) - 1
            if index < 0 or index >= count:
                raise ValueError(f"selection out of range: {token}")
            if index not in values:
                values.append(index)
        return values

    def choose_submit_system_roots() -> list[Path]:
        payload = discover_vasp_submit_groups(project)
        categories = list(payload.get("categories") or [])
        print("\nVASP submit categories")
        print("----------------------")
        if not categories:
            print("No generated VASP submit categories were found.")
        for index, category in enumerate(categories, start=1):
            print(
                f" {index:>2}  {category['category']:<20} "
                f"systems={category['system_count']}  ready={category['ready']}  "
                f"converged={category['converged']}  existing={category['existing']}  "
                f"incomplete={category['incomplete']}"
            )
        print("  m  manual path")
        raw_category = ask_text("Select category", "1" if categories else "m").strip().lower()
        if raw_category in {"m", "manual"}:
            root = resolve_menu_path(context, ask_text("Root directory", str(project.path("generated"))))
            if not root.exists():
                print(f"[ERROR] Directory not found: {root}")
                return []
            return [root]
        if not raw_category.isdigit() or not (1 <= int(raw_category) <= len(categories)):
            print("[ERROR] Invalid category selection.")
            return []
        category = categories[int(raw_category) - 1]
        systems = list(category.get("systems") or [])
        if not systems:
            print("[ERROR] No systems were found in this category.")
            return []
        print(f"\n{category['category']} systems")
        print("-" * (len(str(category["category"])) + 8))
        for index, system in enumerate(systems, start=1):
            print(
                f" {index:>3}  {system['name']:<45} "
                f"ready={system['ready']}  converged={system['converged']}  "
                f"existing={system['existing']}  incomplete={system['incomplete']}"
            )
            print(f"      {system['root']}")
        raw_systems = ask_text("Select systems, for example 1 or 1 2 or all", "1").strip()
        try:
            selected_indexes = _parse_number_selection(raw_systems, len(systems))
        except ValueError as exc:
            print(f"[ERROR] Invalid system selection: {exc}")
            return []
        return [Path(str(systems[index]["root"])) for index in selected_indexes]

    def submit_under_directory() -> None:
        print("All workdirs selected in this batch will use one node count; resource selection follows workdir filtering.")
        roots = choose_submit_system_roots()
        if not roots:
            return
        selected = select_complete_workdirs(roots, single=False)
        if not selected:
            return
        partition = partition_vasp_submit_candidates(project, selected)
        ready = [Path(str(row["workdir"])) for row in partition["ready_to_submit"]]
        converged = [Path(str(row["workdir"])) for row in partition["already_converged"]]
        existing = [Path(str(row["workdir"])) for row in partition["existing_unconverged_or_failed"]]
        incomplete = list(partition["incomplete_inputs"])
        print("\nSubmit candidate status")
        print("-----------------------")
        print(f"Ready to submit: {len(ready)}")
        print(f"Already converged: {len(converged)}")
        print(f"Existing OUTCAR but not confirmed converged: {len(existing)}")
        print(f"Incomplete inputs: {len(incomplete)}")
        if converged:
            print("\nAlready converged workdirs will be skipped by default:")
            for workdir in converged[:10]:
                print(f"  {workdir}")
            if len(converged) > 10:
                print(f"  ... {len(converged) - 10} more")
        if existing:
            print("\nExisting unconverged/failed workdirs will be skipped by default.")
            print("Recommended path: use 07 Resubmit failed jobs from CONTCAR when appropriate.")
            for workdir in existing[:10]:
                print(f"  {workdir}")
            if len(existing) > 10:
                print(f"  ... {len(existing) - 10} more")
        if incomplete:
            print(f"\nIncomplete input directories skipped: {len(incomplete)}")
        allow_converged = False
        allow_existing = False
        final_selected = list(ready)
        if converged and ask_yes_no("Also resubmit already converged workdirs?", False):
            allow_converged = True
            final_selected.extend(converged)
        if existing and ask_yes_no("Also submit existing unconverged/failed workdirs directly?", False):
            allow_existing = True
            final_selected.extend(existing)
        if not final_selected:
            print("[ERROR] No VASP workdirs selected for submission after status filtering.")
            return
        nodes = ask_nodes(offer_save_default=True)
        queue_payload = query_lsf_queues_with_recommendation(project.config, required_nodes=nodes)
        recommendation_rows = [row for row in queue_payload.get("recommendations", []) if isinstance(row, dict)]
        recommendations = [str(row["queue"]) for row in recommendation_rows]
        split_recommendations = [
            str(row["queue"])
            for row in recommendation_rows
            if bool(row.get("active")) and row.get("availability") == "available"
        ]
        if recommendations:
            print_queue_recommendations(queue_payload)
        queue = ask_text("Queue", recommendations[0] if recommendations else project.config.default_queue)
        split_by_queue = False
        if len(final_selected) > 1 and len(split_recommendations) > 1:
            split_by_queue = ask_yes_no("Split jobs across recommended queues?", False)
        if split_by_queue:
            for use_queue in split_recommendations:
                print_resource_preview(use_queue, nodes, label=f"Batch resources for queue {use_queue}")
        else:
            print_resource_preview(queue, nodes, label="Batch resources per VASP job")
        if not confirm_omp_module(project.config.vasp_module):
            print("Batch submission cancelled before rewriting vasp.lsf files.")
            return
        if not ask_yes_no(f"Submit {len(final_selected)} VASP workdir(s)?", False):
            return
        if split_by_queue:
            submitted = []
            skipped = []
            skipped_converged = []
            skipped_existing = []
            skipped_missing = []
            skipped_resources = []
            for index, workdir in enumerate(final_selected):
                use_queue = split_recommendations[index % len(split_recommendations)]
                payload = submit_vasp_workdirs(
                    project,
                    [workdir],
                    queue=use_queue,
                    nodes=nodes,
                    refresh_lsf=True,
                    allow_resubmit_converged=allow_converged,
                    allow_submit_existing_unconverged=allow_existing,
                )
                submitted.extend(payload["submitted"])
                skipped.extend(payload["skipped"])
                skipped_converged.extend(payload.get("skipped_converged", []))
                skipped_existing.extend(payload.get("skipped_existing_unconverged", []))
                skipped_missing.extend(payload.get("skipped_missing_inputs", []))
                skipped_resources.extend(payload.get("skipped_lsf_resource_mismatch", []))
            payload = {
                "submitted": submitted,
                "skipped": skipped,
                "skipped_converged": skipped_converged,
                "skipped_existing_unconverged": skipped_existing,
                "skipped_missing_inputs": skipped_missing,
                "skipped_lsf_resource_mismatch": skipped_resources,
            }
        else:
            payload = submit_vasp_workdirs(
                project,
                final_selected,
                queue=queue,
                nodes=nodes,
                refresh_lsf=True,
                summary_root=roots[0] if len(roots) == 1 else project.path("generated"),
                allow_resubmit_converged=allow_converged,
                allow_submit_existing_unconverged=allow_existing,
            )
        print(f"Submitted: {len(payload.get('submitted', []))}")
        print(f"Skipped: {len(payload.get('skipped', []))}")
        print(f"  skipped converged: {len(payload.get('skipped_converged', []))}")
        print(f"  skipped existing unconverged/failed: {len(payload.get('skipped_existing_unconverged', []))}")
        print(f"  skipped missing inputs: {len(payload.get('skipped_missing_inputs', []))}")
        print(f"  skipped LSF resource mismatch: {len(payload.get('skipped_lsf_resource_mismatch', []))}")
        if payload.get("summary"):
            print(f"Summary: {payload['summary']}")

    def analyze_running() -> None:
        payload = query_running_vasp_jobs(ask_job_user())
        print("\nbusers")
        print("------")
        print(payload["busers"].get("output", ""))
        print("\nbjobs")
        print("-----")
        print(payload["bjobs"].get("output", ""))

    def find_failed() -> None:
        root = ask_text("Scan root", str(project.path("generated")))
        payload = find_failed_vasp_jobs(project, root=root)
        failed = payload.get("failed", [])
        print("\nFailed VASP jobs")
        print("----------------")
        print(f"Failed count: {len(failed)}")
        for row in failed:
            print(f"  {row.get('workdir')} | {row.get('reason')} | valid CONTCAR={row.get('has_valid_contcar')}")
        print(f"Summary JSON: {payload.get('summary')}")

    def resubmit_failed() -> None:
        root = ask_text("Scan root", str(project.path("generated")))
        queue = ask_text("Queue", project.config.default_queue)
        nodes = ask_nodes()
        if not ask_yes_no("Copy valid CONTCAR to POSCAR and resubmit failed jobs?", False):
            return
        payload = resubmit_failed_jobs_from_contcar(project, root=root, queue=queue, nodes=nodes, refresh_lsf=True)
        print(f"Resubmitted: {len(payload.get('submitted', []))}")
        print(f"Skipped: {len(payload.get('skipped', []))}")

    def kill_by_id() -> None:
        raw = ask_text("Job id(s), for example 12345 or 12345 12346 or 12345-12350", "")
        try:
            job_ids = parse_job_id_spec(raw)
        except ValueError as exc:
            print(f"[ERROR] {exc}")
            return
        if not job_ids:
            print("[ERROR] No job ids were provided.")
            return
        print("Will kill job ids: " + " ".join(job_ids))
        if not ask_yes_no("Kill these jobs?", False):
            return
        for row in kill_lsf_jobs(job_ids, dry_run=False):
            print(f"  {row['job_id']}: {row['status']} {row.get('output', '')}")

    def kill_all_user() -> None:
        user = ask_job_user()
        running = query_running_vasp_jobs(user)
        print("\nbjobs")
        print("-----")
        print(running["bjobs"].get("output", ""))
        if not ask_yes_no(f"Kill all jobs for user {user}?", False):
            return
        payload = kill_all_user_jobs(user, dry_run=False)
        print(f"Killed/requested: {len(payload.get('results', []))}")
        for row in payload.get("results", []):
            print(f"  {row['job_id']}: {row['status']}")

    run_loop(
        project,
        "08 VASP Job Management",
        [
            MenuItem("01", "Query LSF queues and recommend queue", query_queues),
            MenuItem("02", "Prepare / edit vasp.lsf template", prepare_edit_lsf),
            MenuItem("03", "Submit one VASP workdir", submit_one),
            MenuItem("04", "Submit VASP jobs under selected directory", submit_under_directory),
            MenuItem("05", "Analyze running VASP jobs", analyze_running),
            MenuItem("06", "Find failed VASP jobs", find_failed),
            MenuItem("07", "Resubmit failed jobs from CONTCAR", resubmit_failed),
            MenuItem("08", "Kill LSF jobs by job id or range", kill_by_id),
            MenuItem("09", "Kill all running jobs for user", kill_all_user),
        ],
        context,
    )


def results_menu(project: Project, context: MenuContext) -> None:
    def parse_result_selection(raw: str, count: int, multiple: bool) -> list[int]:
        text = raw.strip().lower()
        if multiple and text in {"all", "*"}:
            return list(range(count))
        indexes: list[int] = []
        for token in text.replace(",", " ").split():
            if not token.isdigit() or not (1 <= int(token) <= count):
                raise ValueError(f"selection out of range: {token}")
            index = int(token) - 1
            if index not in indexes:
                indexes.append(index)
        if not indexes:
            raise ValueError("no workdir was selected")
        if not multiple and len(indexes) != 1:
            raise ValueError("exactly one workdir is required")
        return indexes

    def choose_result_workdirs(label: str, default_root: Path, multiple: bool) -> list[Path]:
        try:
            root = resolve_menu_path(context, ask_text(f"{label} scan root or workdir", str(default_root)))
            rows = find_vasp_workdirs(project, root=root, recursive=True, limit=5000)
        except (FileNotFoundError, ValueError) as exc:
            print(f"[ERROR] {exc}")
            return []
        workdirs = list(dict.fromkeys(Path(str(row["workdir"])) for row in rows))
        if not workdirs:
            print(f"[ERROR] No VASP workdirs found under {root}.")
            return []
        print(f"\n{label}")
        print("-" * len(label))
        for index, workdir in enumerate(workdirs, start=1):
            print(f" {index:>3}  {workdir}")
        if len(workdirs) == 1:
            print(f"Selected the only workdir: {workdirs[0]}")
            return workdirs
        prompt = "Select one workdir number" if not multiple else "Select workdir numbers, for example 1 3 or all"
        try:
            indexes = parse_result_selection(ask_text(prompt, "1" if not multiple else "all"), len(workdirs), multiple)
        except ValueError as exc:
            print(f"[ERROR] Invalid selection: {exc}")
            return []
        return [workdirs[index] for index in indexes]

    def ask_positive_count(prompt: str, default: int) -> int:
        while True:
            raw = ask_text(prompt, str(default)).strip()
            if raw.isdigit() and int(raw) > 0:
                return int(raw)
            print("[ERROR] Enter a positive integer.")

    def analyze_adsorption_and_surface_energies() -> None:
        from .surface_thermodynamics_menu import run_surface_thermodynamics_menu

        run_surface_thermodynamics_menu(project, context)

    run_loop(
        project,
        "09 Result Analysis",
        [
            MenuItem("01", "Summarize OUTCAR energies", lambda: print_payload(summarize_results(project))),
            MenuItem("05", "Analyze adsorption and surface energies", analyze_adsorption_and_surface_energies),
            MenuItem("07", "Compare structures", not_implemented("Compare structures")),
        ],
        context,
    )


def legacy_menu(project: Project, context: MenuContext) -> None:
    script_items = [
        ("01", "Run old bulk scan script", "bulk_scan"),
        ("02", "Run old lattice optimization script", "bulk_analyze"),
        ("03", "Run old surface slab script", "surface_build"),
        ("04", "Run old symmetry script", "surface_symmetry"),
        ("05", "Run old adsorption script", "adsorption_generate"),
        ("06", "Run old cluster script", "cluster_generate"),
        ("07", "Run old job analyzer", "job_info"),
    ]

    def run_script(key: str) -> Callable[[], None]:
        def action() -> None:
            rel = LEGACY_SCRIPTS[key]
            path = project.root / rel
            if not path.exists():
                raise FileNotFoundError(f"Legacy script not found in current project root: {rel}")
            print(f"Running legacy script: {path}")
            subprocess.run([sys.executable, str(path)], cwd=str(project.root), check=False)

        return action

    run_loop(project, "10 Legacy Tools", [MenuItem(code, label, run_script(key)) for code, label, key in script_items], context)


def help_menu(project: Project) -> None:
    print(f"\nSiMatKit {DISPLAY_VERSION} quick help")
    print("---------------------")
    print("Run `surfacekit` in any calculation directory to open this numbered workflow menu.")
    print(f"Current {DISPLAY_VERSION} focuses on surface, bulk, adsorption, cluster, and VASP workflow tasks; interface features will be added later.")
    print("Reserved modules show their legacy reference and will be migrated step by step.")
    print("\nBatch commands are still available, for example:")
    print("  surfacekit bulk generate --poscar POSCAR --scales \"0.98 1.00 1.02\"")
    print("  surfacekit jobs status")
    print("  surfacekit results summarize")
    print("\nLegacy inventory:")
    print_payload(inventory(project.root))


def main_menu(project: Project, interactive_setup: bool = True) -> None:
    auto_prepare_project(project, interactive=interactive_setup)
    context = MenuContext(root=project.root, cwd=project.root)
    items = [
        MenuItem("01", "Project / Configuration", lambda: project_menu(project, context)),
        MenuItem("02", "Materials Project / Structure Input", lambda: mp_menu(project, context)),
        MenuItem("03", "Bulk Workflow", lambda: bulk_menu(project, context)),
        MenuItem("04", "Surface Slab Workflow", lambda: surface_menu(project, context)),
        MenuItem("05", "Adsorption Structure Generation", lambda: adsorption_menu(project, context)),
        MenuItem("06", "Surface Symmetry / Wallpaper Group", lambda: symmetry_menu(project, context)),
        MenuItem("07", "Cluster Workflow", lambda: cluster_menu(project, context)),
        MenuItem("08", "VASP Job Management", lambda: jobs_menu(project, context)),
        MenuItem("09", "Result Analysis", lambda: results_menu(project, context)),
        MenuItem("99", "Help / Documentation", lambda: help_menu(project)),
    ]
    while True:
        print_header(project, context)
        for item in items:
            print(f" {item.code:>2}  {item.label}")
        print("  0  Exit")
        print("-" * 60)
        choice = read_menu_choice(context)
        if choice in {"0", "q", "Q"}:
            print("Bye.")
            return
        try:
            if handle_global_command(context, choice):
                pause()
                continue
        except Exception as exc:
            print(f"[ERROR] {exc}")
            pause()


        match = next((item for item in items if item.code == choice.zfill(2) or item.code == choice), None)
        if match is None:
            print("Unknown selection.")
            continue
        try:
            match.action()
        except Exception as exc:
            print(f"[ERROR] {exc}")
            pause()


# Clean native v0.1.26 menu.  This late definition intentionally supersedes the
# mojibake legacy draft above while leaving unrelated menu modules untouched.
def symmetry_menu(project: Project, context: MenuContext) -> None:
    latest: dict[str, object] = {}

    def unavailable() -> None:
        print("[INFO] This function remains under development and is unavailable in v0.1.28.")

    def choose_optimized_bulk() -> Path | None:
        records = list(discover_optimized_bulk_poscars(project).get("records") or [])
        if not records:
            print("[WARN] No optimized bulk POSCAR files were found under inputs/bulk/opt_*.")
            return None
        print("\nOptimized bulk POSCAR library")
        print("-----------------------------")
        for index, record in enumerate(records, 1):
            print(f" {index:>3}  {record.get('formula') or 'unknown'}  "
                  f"{record.get('space_group_symbol') or 'unknown'} "
                  f"({record.get('space_group_number') or 'unknown'})  method={record.get('method') or 'unknown'}")
            print(f"      {record.get('poscar', '')}")
        while True:
            raw = ask_text("Select one optimized bulk POSCAR", "1").strip()
            if raw.isdigit() and 1 <= int(raw) <= len(records):
                path = Path(str(records[int(raw) - 1].get("poscar", "")))
                if path.is_file():
                    return path
                print(f"[WARN] Optimized bulk POSCAR is missing: {path}")
                return None
            print("Please enter one valid number.")

    def choose_manual_bulk() -> Path | None:
        raw = ask_text("Manual bulk POSCAR path", str(context.cwd / "POSCAR")).strip()
        if not raw:
            return None
        path = resolve_project_source(project, raw).expanduser()
        if not path.is_file():
            print(f"[ERROR] Bulk POSCAR not found: {path}")
            return None
        return path

    def configure_bulk_slab(bulk: Path, source_type: str) -> dict[str, object]:
        symprec = 0.01
        miller = inequivalent_miller_indices(bulk, max_miller=3, symprec=symprec)
        hkls = [tuple(value) for value in miller["hkls"]]
        print("\nSymmetry-inequivalent surface orientations (max Miller index = 3)")
        for index, hkl in enumerate(hkls, 1):
            print(f" {index:>3}  {hkl_to_str(hkl)}  {hkl}")
        while True:
            raw = ask_text("Select one surface orientation", "1").strip()
            if raw.isdigit() and 1 <= int(raw) <= len(hkls):
                hkl = hkls[int(raw) - 1]
                break
            matches = [value for value in hkls if hkl_to_str(value) == raw.replace(" ", "").replace("(", "").replace(")", "")]
            if matches:
                hkl = matches[0]
                break
            print("Please select one displayed surface orientation.")
        from pymatgen.core import Structure
        original = Structure.from_file(str(bulk))
        conventional, primitive, _ = standardize_bulk_structure(original, symprec=symprec)
        slab_bulk = select_slab_generation_structure(original, conventional, primitive, "primitive")
        generation_hkl = resolve_generation_hkl(hkl, conventional, slab_bulk, "primitive")
        terminations = get_termination_candidates(slab_bulk, generation_hkl, probe_layers=8,
                                                  vacuum=project.config.vacuum_thickness)
        print(f"\nAvailable terminations for surface {hkl_to_str(hkl)}")
        for item in terminations:
            print(f"  {item['index']}. {item['label']}")
        while True:
            termination = ask_text("Select one termination", "1").strip()
            if termination.isdigit() and any(int(termination) == int(item["index"]) for item in terminations):
                break
            print("Please select one displayed termination number.")
        layers = ask_text("Slab layers", "6").strip() or "6"
        return {"source_mode": "bulk", "source": str(bulk), "bulk_miller": hkl_to_str(hkl),
                "bulk_layers": layers, "bulk_terminations": termination, "symprec": symprec,
                "source_metadata": {"slab_source_type": source_type, "bulk_poscar": str(bulk),
                                    "surface_hkl": hkl_to_str(hkl), "termination": int(termination),
                                    "layers": layers}}

    def choose_slab_source() -> dict[str, object]:
        print("\n请选择 slab 结构来源：")
        print("  1  Optimized bulk POSCAR: 从 inputs/bulk/opt_* 选择优化后的 bulk POSCAR，并自动切 slab")
        print("  2  Manual bulk POSCAR: 手动输入 bulk POSCAR，并自动切 slab")
        print("  3  Existing surface slab POSCAR: 递归查找并读取已有表面 slab POSCAR")
        default = "1" if discover_optimized_bulk_poscars(project).get("count") else "3"
        while True:
            choice = ask_text("Slab source mode", default).strip().lower()
            if choice in {"1", "optimized", "optimized_bulk"}:
                path = choose_optimized_bulk()
                if path is not None:
                    return configure_bulk_slab(path, "optimized_bulk")
            elif choice in {"2", "bulk", "manual_bulk"}:
                path = choose_manual_bulk()
                if path is not None:
                    return configure_bulk_slab(path, "manual_bulk")
            elif choice in {"3", "slab", "surface", "existing"}:
                path = choose_surface_slip_poscar(project, context, recursive_current=True)
                if path is not None:
                    return {"source_mode": "slab", "source": str(path),
                            "source_metadata": {"slab_source_type": "existing_surface_slab",
                                                "source_slab_poscar": str(path)}}
            else:
                print("Please enter 1, 2, or 3.")

    def default_analysis_options() -> dict[str, object]:
        return {"atom_scope": "top", "top_layers": 1, "elements": None,
                "xy_tolerance_A": 0.05, "z_tolerance_A": 0.05,
                "layer_tolerance_A": 0.20, "output_root": None,
                "analysis_basis": "input_cell_metric"}

    def edit_atom_scope(options: dict[str, object]) -> None:
        print("\nSurface atoms used for wallpaper-group validation")
        print("  1  top layer (recommended)")
        print("  2  top N layers")
        print("  3  entire slab")
        current = {"top": "1", "top_n": "2", "all": "3"}.get(str(options["atom_scope"]), "1")
        choice = ask_text("Atom scope", current).strip()
        scope = {"1": "top", "2": "top_n", "3": "all"}.get(choice, choice)
        if scope not in {"top", "top_n", "all"}:
            raise ValueError("Atom scope must be 1, 2, or 3.")
        options["atom_scope"] = scope
        options["top_layers"] = int(ask_text(
            "Number of top layers", str(options.get("top_layers") or 2),
        )) if scope == "top_n" else 1

    def edit_advanced_options(options: dict[str, object]) -> None:
        print("\n[NOTE] Element filter limits symmetry validation to selected chemical elements.")
        print("Use it for decorated/alloy surfaces when only a chosen sublattice should define the wallpaper group.")
        print("For ordinary clean slabs, leave it blank so all elements in the selected layers are validated.")
        options["elements"] = ask_text(
            "Surface element filter, space separated", str(options.get("elements") or ""),
        ).strip() or None
        options["xy_tolerance_A"] = ask_float(
            "In-plane matching tolerance (A)", float(options["xy_tolerance_A"]), minimum=1e-8,
        )
        options["z_tolerance_A"] = ask_float(
            "Layer-height matching tolerance (A)", float(options["z_tolerance_A"]), minimum=1e-8,
        )
        options["layer_tolerance_A"] = ask_float(
            "Layer clustering tolerance (A)", float(options["layer_tolerance_A"]), minimum=1e-8,
        )
        options["output_root"] = ask_text(
            "Output directory (blank = analysis/surface_symmetry/...)",
            str(options.get("output_root") or ""),
        ).strip() or None

    def analysis_setup() -> tuple[dict[str, object], dict[str, object]] | None:
        source_config = choose_slab_source()
        options = default_analysis_options()
        while True:
            scope = str(options["atom_scope"])
            scope_label = f"top {options['top_layers']} layers" if scope == "top_n" else scope
            print("\nWallpaper-group analysis setup")
            print("--------------------------------")
            print(f"  slab source: {source_config['source']}")
            print(f"  source mode: {source_config['source_mode']}")
            print(f"  analysis basis: {options['analysis_basis']}"
                  f"{' [recommended]' if options['analysis_basis'] == 'input_cell_metric' else ''}")
            print(f"  atom scope: {scope_label}")
            print(f"  element filter: {options.get('elements') or 'all selected-layer elements'}")
            print(f"  tolerances: xy={float(options['xy_tolerance_A']):g} A, "
                  f"z={float(options['z_tolerance_A']):g} A, "
                  f"layer={float(options['layer_tolerance_A']):g} A")
            print(f"  output: {options.get('output_root') or 'automatic analysis/surface_symmetry/...'}")
            print("\n  1  Start analysis")
            print("  2  Change surface atom scope")
            print("  3  Configure advanced analysis options")
            print("  4  Reselect slab structure source")
            print("  5  Change analysis basis (atomic primitive / input POSCAR cell)")
            print("  0  Cancel and return to menu 06")
            choice = ask_text("Analysis setup selection", "1").strip()
            if choice == "1":
                return source_config, options
            if choice == "2":
                edit_atom_scope(options)
            elif choice == "3":
                edit_advanced_options(options)
            elif choice == "4":
                source_config = choose_slab_source()
            elif choice == "5":
                print("\nWallpaper-group analysis basis")
                print("  1  Atomic primitive periodicity: detect the actual surface motif group")
                print("  2  Input POSCAR surface cell: groups allowed by supplied a/b vectors [recommended]")
                selected = ask_text("Analysis basis", "2").strip()
                if selected not in {"1", "2"}:
                    print("Please enter 1 or 2.")
                else:
                    options["analysis_basis"] = {"1": "atomic_primitive", "2": "input_cell_metric"}[selected]
            elif choice == "0":
                print("[INFO] Wallpaper-group analysis canceled.")
                return None
            else:
                print("Please enter 0, 1, 2, 3, 4, or 5.")

    def progress_reporter() -> Callable[[dict[str, object]], None]:
        started = time.perf_counter()

        def report(event: dict[str, object]) -> None:
            stage = event.get("stage")
            if stage == "load_start":
                print("[INFO] Reading the selected structure...", flush=True)
            elif stage == "slab_generation_start":
                print("[INFO] Generating the selected slab from bulk...", flush=True)
            elif stage == "load_done":
                print(f"[INFO] Structure ready: {event.get('atoms')} atoms.", flush=True)
            elif stage == "selection":
                lattice = event.get("lattice") or {}
                print(f"[INFO] Selected {event.get('selected_atoms')} atoms; lattice={lattice.get('family')}; "
                      f"candidate groups={len(event.get('candidates') or [])}.", flush=True)
            elif stage == "metric_groups":
                print("[INFO] Input-cell metric mode: allowed groups follow from the supplied a/b vectors only: "
                      f"{', '.join(event.get('groups') or [])}.", flush=True)
            elif stage == "translations_start":
                print("[INFO] Detecting internal surface translations...", flush=True)
            elif stage == "translation":
                current, total = int(event.get("current") or 0), int(event.get("total") or 0)
                if current == 1 or current == total or current % 10 == 0:
                    print(f"[INFO] Internal translations: {current}/{total}", flush=True)
            elif stage == "translations_done":
                print(f"[INFO] Internal translation multiplicity: {event.get('count')}.", flush=True)
            elif stage == "group_start":
                print(f"[INFO] Wallpaper group {event.get('current')}/{event.get('total')}: "
                      f"{event.get('group')}...", flush=True)
            elif stage == "group_done":
                status = "confirmed" if event.get("confirmed") else "rejected"
                print(f"[INFO]   {event.get('group')}: {status}", flush=True)
            elif stage == "write_start":
                print("[INFO] Writing analysis tables and visualization...", flush=True)
            elif stage == "write_done":
                print(f"[INFO] Analysis files written in {time.perf_counter() - started:.2f} s.", flush=True)
            elif stage == "analysis_reused":
                print("[INFO] Reusing the matching 06->01 analysis.", flush=True)
            elif stage == "asu_geometry_start":
                print(f"[INFO] Building the {event.get('group')} asymmetric unit and atom orbits...", flush=True)
            elif stage == "asu_write_done":
                print("[INFO] ASU tables and visualizations written.", flush=True)
            elif stage == "seed_enumeration_start":
                print(f"[INFO] Enumerating {event.get('mode')} adsorption seeds...", flush=True)
            elif stage == "physical_group_selected":
                if event.get("downgraded"):
                    print(f"[INFO] Compatibility API selected subgroup: "
                          f"{event.get('requested_group')} -> {event.get('effective_group')}.", flush=True)
                else:
                    print(f"[INFO] Requested wallpaper group kept exactly: "
                          f"{event.get('effective_group')}.", flush=True)
            elif stage == "seed_dedup_done":
                print(f"[INFO] Symmetry reduction complete: {event.get('accepted')} accepted, "
                      f"{event.get('rejected')} rejected.", flush=True)
            elif stage == "seed_metric_filter":
                fraction = event.get("median_match_fraction")
                fraction_text = "n/a" if fraction is None else f"{float(fraction):.0%}"
                print(f"[INFO] Physical-site orbit check: {event.get('kept')} kept, "
                      f"{event.get('newly_rejected')} dropped; {event.get('exact')} orbit(s) exactly "
                      f"on same-type sites; median image match {fraction_text}"
                      f"{' [strict]' if event.get('strict') else ''}.", flush=True)
            elif stage in {"seed_fast_dedup_start", "decoration_fast_dedup_start"}:
                print(f"[INFO] Fast wallpaper-fingerprint deduplication: "
                      f"{event.get('total')} candidate(s)...", flush=True)
            elif stage in {"seed_fast_dedup_done", "decoration_fast_dedup_done"}:
                print(f"[INFO] Fast deduplication complete: {event.get('kept')} kept, "
                      f"{event.get('duplicates')} duplicate(s), "
                      f"{float(event.get('elapsed_seconds') or 0.0):.3f} s.", flush=True)
            elif stage == "decoration_candidate_start":
                mode = event.get("occupancy_selection")
                requested = ("pending catalog review" if event.get("occupancy_pending") else
                             (f"N={event.get('target_adsorbate_count')}" if mode == "total_adsorbates"
                              else f"K={event.get('independent_orbit_count')}"))
                print(f"[INFO] Preparing the feasible seed catalog from {event.get('seed_count')} orbit(s), "
                      f"requested={requested}, elements={event.get('element_count')}...", flush=True)
            elif stage == "decoration_orbit_cache_start":
                print(f"[INFO] Fitting shared heights for {event.get('total')} unique seed-element pair(s)...",
                      flush=True)
            elif stage == "decoration_orbit_cache_done":
                print(f"[INFO] Orbit cache ready: {event.get('accepted')} variants accepted, "
                      f"{event.get('rejected')} height fit(s) rejected, "
                      f"{event.get('self_conflicts')} self-conflict(s).", flush=True)
            elif stage == "decoration_combination_start":
                print(f"[INFO] Enumerating {event.get('raw_assignments')} element assignment(s) "
                      f"over {event.get('orbit_sets')} orbit subset(s)...", flush=True)
            elif stage == "decoration_combination_progress":
                print(f"[INFO] Streaming search: {int(event.get('branches') or 0):,} branches, "
                      f"{int(event.get('accepted') or 0):,} accepted, "
                      f"{int(event.get('duplicates') or 0):,} duplicates, "
                      f"{int(event.get('conflicts') or 0):,} conflicts, "
                      f"{float(event.get('elapsed_seconds') or 0.0):.1f} s...", flush=True)
            elif stage == "decoration_combination_done":
                print(f"[INFO] Combination screening complete: {event.get('accepted')} accepted, "
                      f"{event.get('rejected')} rejected.", flush=True)
            elif stage == "seed_structure":
                print(f"[INFO] Writing seed structure {event.get('current')}/{event.get('total')}...", flush=True)
            elif stage == "decoration_structure":
                current, total = int(event.get("current") or 0), int(event.get("total") or 0)
                if current == 1 or current == total or current % 10 == 0:
                    print(f"[INFO] Writing complete adsorption workdir {current}/{total}...", flush=True)
            elif stage == "seed_write_done":
                print("[INFO] Seed catalog and visualizations written.", flush=True)

        return report

    def show_analysis(payload: dict[str, object]) -> None:
        lattice = payload.get("lattice", {})
        metric_mode = payload.get("analysis_basis") == "input_cell_metric"
        print("\nWallpaper-group analysis")
        print(f"  lattice: {lattice.get('family')}  a={lattice.get('a_A'):.6f} A  "
              f"b={lattice.get('b_A'):.6f} A  angle={lattice.get('angle_deg'):.6f} deg")
        print(f"  analysis basis: {payload.get('analysis_basis', 'atomic_primitive')}")
        if metric_mode:
            print(f"  metric-allowed groups (all available, decided only by the input a/b cell): "
                  f"{', '.join(payload.get('metric_allowed_groups', payload.get('metric_candidates', [])))}")
            print("  substrate atomic symmetry: not evaluated (this mode ignores the surface atom arrangement)")
            print("  symmetry target: added-atom decoration")
        else:
            print(f"  metric-compatible: {', '.join(payload.get('metric_candidates', []))}")
            print(f"  atomically confirmed substrate groups: "
                  f"{', '.join(payload.get('substrate_atomically_confirmed_groups', payload.get('confirmed_groups', [])))}")
        print(f"  recommended: {payload.get('recommended_parent_group')}")
        print(f"  output: {payload.get('output_dir')}")
        if metric_mode:
            return
        rejected = [row for row in payload.get("candidate_results", []) if not row.get("confirmed")]
        if rejected:
            print("  rejected by atomic motif:")
            for row in rejected:
                print(f"    {row['group']}: max residual={row['max_residual_A']:.6f} A; "
                      f"unmatched={row['unmatched_indices_1based']}")

    def analyze() -> dict[str, object] | None:
        setup = analysis_setup()
        if setup is None:
            return None
        source_config, configured_options = setup
        options = dict(configured_options)
        output = options.pop("output_root")
        source_config = dict(source_config)
        source_metadata = source_config.pop("source_metadata")
        payload = analyze_surface_wallpaper(project, output_root=output, source_metadata=source_metadata,
                                            progress=progress_reporter(), **source_config, **options)
        latest.clear(); latest.update({"source": payload["source_poscar"], "analysis": payload,
                                       "group": payload["recommended_parent_group"], "output": output,
                                       "options": options, "source_metadata": source_metadata})
        show_analysis(payload)
        return payload

    def ensure_analysis() -> dict[str, object] | None:
        if latest.get("analysis") and ask_yes_no("Use the latest 06->01 analysis?", True):
            return latest["analysis"]  # type: ignore[return-value]
        return analyze()

    def select_group(analysis: dict[str, object]) -> tuple[str, bool]:
        metric = list(analysis.get("metric_allowed_groups", analysis.get("metric_candidates", [])))
        metric_mode = analysis.get("analysis_basis") == "input_cell_metric"
        confirmed: list[object] = []
        if metric_mode:
            print("\nAvailable groups (all metric-allowed by the input a/b cell)")
            for index, group in enumerate(metric, 1):
                print(f"  {index:2d}  {group}")
        else:
            confirmed = list(analysis.get("substrate_atomically_confirmed_groups", analysis.get("confirmed_groups", [])))
            print("\nAvailable groups (* = atomically confirmed)")
            for index, group in enumerate(metric, 1):
                print(f"  {index:2d}  {group}{' *' if group in confirmed else ''}")
        raw = ask_text("Wallpaper group or number", str(analysis.get("recommended_parent_group", "p1"))).strip()
        group = metric[int(raw) - 1] if raw.isdigit() and 1 <= int(raw) <= len(metric) else raw
        if group not in metric:
            raise ValueError(f"{group} is not compatible with this surface lattice.")
        override = group not in confirmed and not metric_mode
        if override and not ask_yes_no(f"{group} failed atomic motif validation. Override anyway?", False):
            raise ValueError("Unconfirmed wallpaper group was not accepted.")
        return str(group), override

    def select_embedding(analysis: dict[str, object], group: str,
                         allow_auto: bool = False) -> tuple[tuple[float, float] | None, str]:
        if analysis.get("analysis_basis", "atomic_primitive") != "input_cell_metric":
            return (0.0, 0.0), "standard"
        from pymatgen.core import Structure
        from ..symmetry2d import equivalent_basis_orientations
        slab = Structure.from_file(str(analysis["source_poscar"]))
        names = [name for name, _ in equivalent_basis_orientations(slab.lattice)]
        print("\nSymmetry origin")
        print("  1  POSCAR fractional origin (0,0) [recommended]")
        print("  2  input-cell center (0.5,0.5)")
        print("  3  selected surface atom projection")
        print("  4  manual fractional (u,v)")
        if allow_auto:
            print("  5  auto: pick the origin whose group operations best match real adsorption sites")
            print("     (recommended for physical top/bridge/fcc/hcp seeds)")
        choice = ask_text("Origin mode", "1").strip()
        origin: tuple[float, float] | None
        if choice == "5" and allow_auto:
            origin = None
        elif choice == "2": origin = (0.5, 0.5)
        elif choice == "3":
            index = ask_int("Surface atom index (1-based)", 1, minimum=1, maximum=len(slab)) - 1
            origin = tuple(float(value % 1.0) for value in slab[index].frac_coords[:2])
        elif choice == "4":
            values = ask_text("Fractional origin u v", "0 0").replace(",", " ").split()
            if len(values) != 2: raise ValueError("Enter exactly two fractional coordinates.")
            origin = (float(values[0]) % 1.0, float(values[1]) % 1.0)
        else: origin = (0.0, 0.0)
        print("\nMetric-compatible basis orientations")
        for index, name in enumerate(names, 1): print(f"  {index:2d}  {name}")
        raw = ask_text("Basis orientation", "1").strip()
        orientation = names[int(raw) - 1] if raw.isdigit() and 1 <= int(raw) <= len(names) else raw
        if orientation not in names: raise ValueError("Select one displayed basis orientation.")
        return origin, orientation

    def asymmetric_unit() -> None:
        analysis = ensure_analysis()
        if analysis is None:
            return
        group, override = select_group(analysis)
        origin, orientation = select_embedding(analysis, group)
        options = dict(latest.get("options") or {})
        payload = build_asymmetric_unit_bundle(project, source=str(analysis["source_poscar"]),
            parent_group=group, output_root=latest.get("output") or None, allow_override=override,
            progress=progress_reporter(), analysis_payload=analysis, symmetry_origin=origin,
            basis_orientation=orientation, **options)
        latest.update({"group": group, "bundle": payload["bundle"], "origin": origin,
                       "orientation": orientation})
        bundle = payload["bundle"]
        asu = bundle["asymmetric_unit"]
        print("\nAsymmetric surface unit created")
        print(f"  group: {group}{' (override)' if override else ''}")
        print(f"  area fraction: {asu['area_fraction']:.10f} (expected {asu['expected_area_fraction']:.10f})")
        if str(bundle.get("analysis_basis")) == "input_cell_metric":
            print("  substrate atoms used to define ASU: not evaluated")
            print("  decoration seeds are generated in 06->03")
        else:
            print(f"  independent atoms: {len(bundle['independent_atoms'])}")
        print(f"  output: {payload['output_dir']}")

    def generate_symmetry_adsorption() -> None:
        analysis = ensure_analysis()
        if analysis is None:
            return
        group, override = select_group(analysis)
        origin, orientation = select_embedding(analysis, group, allow_auto=True)
        print("\nSeed source")
        print("  1  Standard physical top/bridge/fcc/hcp sites [recommended]")
        print("  2  Spacing-sampled sites snapped to standard physical sites")
        print("  3  Substrate-independent lattice-aligned ASU grid")
        mode_choice = ask_text("Seed mode", "1").strip()
        mode = {"1": "physical_sites", "2": "physical_snap_grid",
                "3": "lattice_aligned_grid"}.get(mode_choice, mode_choice)
        if mode not in {"physical_sites", "physical_snap_grid", "lattice_aligned_grid"}:
            raise ValueError("Seed mode must be 1, 2, or 3.")
        physical_site_types = ["top", "bridge", "fcc_hollow", "hcp_hollow"]
        if mode in {"physical_sites", "physical_snap_grid"}:
            print("\nStandard physical site families")
            print("  1 top   2 bridge   3 fcc_hollow   4 hcp_hollow   all")
            physical_site_types = parse_collective_site_types(
                ask_text("Physical site types", "all"))
        print("\nAdsorbate elements")
        print("  Enter 1-5 element symbols, separated by spaces or commas.")
        print("  The list is an element palette; the orbit count below controls how many")
        print("  independent adsorption orbits are occupied in each structure.")
        adsorbate = ask_text("Adsorbate elements", "H")
        try:
            parsed_adsorbates = parse_elements(adsorbate)
        except ValueError as exc:
            raise ValueError(f"Invalid adsorbate element list: {exc}") from exc
        if len(parsed_adsorbates) > 5:
            raise ValueError(f"At most 5 adsorbate elements are supported; received {len(parsed_adsorbates)}.")
        seed_settings: dict[str, object] = {
            "site_spacing": 2.0, "adsorption_height": 2.0,
            "allow_special_positions": True,
            "min_ads_ads_dist": 1.2, "min_ads_slab_dist": 1.0,
            "distance_policy": "element_aware",
            "pair_distance_overrides": None,
            "chemistry_profile": ("p_au_au111" if set(parsed_adsorbates) == {"P", "Au"} else None),
            "topology_policy": "guided",
            "pair_reference_poscars": [],
            "strict_physical_orbits": mode in {"physical_sites", "physical_snap_grid"},
            "physical_site_policy": ("strict_same_site"
                                     if mode in {"physical_sites", "physical_snap_grid"}
                                     else "symmetry_priority"),
            "physical_group_policy": "keep_requested_group",
            "hollow_orbit_policy": "merge_fcc_hcp",
            "symmetry_target": "added_atom_decoration",
            "physical_site_types": physical_site_types,
            "grid_support_policy": "nearest_surface_support",
            "lateral_spacing_mode": "covalent_radius", "lateral_spacing_A": None,
            "spacing_reference_poscars": [],
            "grid_catalog": None, "grid_reuse_policy": "prefer_locked",
            "write_count_report": True,
            "height_mode": "radius_scan", "height_sampling_policy": "recommended",
            "reference_poscars": [], "manual_bond_A": None,
            "bond_length_tolerance": 0.10, "bond_length_steps": 5,
        }
        configure_spacing = mode in {"physical_snap_grid", "lattice_aligned_grid"}
        if mode == "lattice_aligned_grid":
            output_base = Path(str(latest.get("output") or ""))
            latest_grid = output_base / "grid_catalogs" / f"group_{group}" / "latest.json"
            if latest_grid.is_file():
                print("\nLocked lateral grid")
                print(f"  latest compatible-candidate index: {latest_grid}")
                print("  1  Reuse the locked grid [recommended]")
                print("  2  Create and lock a new grid")
                grid_choice = ask_text("Grid catalog action", "1").strip()
                if grid_choice == "1":
                    seed_settings["grid_catalog"] = str(latest_grid.parent / json.loads(
                        latest_grid.read_text(encoding="utf-8"))["grid_id"] / "grid_catalog.json")
                    seed_settings["grid_reuse_policy"] = "require_locked"
                    configure_spacing = False
                elif grid_choice == "2":
                    seed_settings["grid_reuse_policy"] = "create_new"
                else:
                    raise ValueError("Grid catalog action must be 1 or 2.")
            else:
                print("\nNo locked grid exists for this group; a new grid will be created and locked.")
                seed_settings["grid_reuse_policy"] = "create_new"
        if configure_spacing:
            print("\nLateral grid spacing")
            print("  1  covalent-radius estimate [recommended]")
            print("  2  manual spacing [2.0 A]")
            print("  3  reference POSCAR nearest-neighbour distance")
            spacing_choice = ask_text("Spacing mode", "1").strip()
            if spacing_choice == "2":
                seed_settings["lateral_spacing_mode"] = "manual"
                seed_settings["lateral_spacing_A"] = ask_float("Lateral spacing (A)", 2.0, minimum=0.01)
            elif spacing_choice == "3":
                seed_settings["lateral_spacing_mode"] = "reference"
                raw_spacing_reference = ask_text(
                    "Spacing reference POSCAR file or directory", str(project.mp_library_root)).strip()
                spacing_reference = resolve_project_source(project, raw_spacing_reference).expanduser()
                if spacing_reference.exists():
                    seed_settings["spacing_reference_poscars"] = [str(spacing_reference)]
                else:
                    print("[WARN] Spacing reference not found; missing element pairs will use covalent radii.")
            else:
                seed_settings["lateral_spacing_mode"] = "covalent_radius"
        print("\nAdsorption height mode")
        print("  1  radius_scan [recommended]: fit support bonds from covalent radii")
        print("  2  manual height")
        print("  3  auto from reference POSCAR bond length")
        height_choice = ask_text("Height mode", "1").strip().lower()
        if height_choice in {"1", "radius", "radius_scan"}:
            seed_settings["height_mode"] = "radius_scan"
            print("  1  recommended [default]: one structure at the 1.00 radius estimate")
            print("  2  scan: three variants at 0.95/1.00/1.05")
            seed_settings["height_sampling_policy"] = {
                "2": "scan", "scan": "scan",
            }.get(ask_text("Height sampling", "1").strip().lower(), "recommended")
        elif height_choice in {"2", "manual", "manual_height"}:
            seed_settings["height_mode"] = "manual_height"
            seed_settings["adsorption_height"] = ask_float(
                "Initial adsorption height (A)", 2.0, minimum=0.01)
        elif height_choice in {"3", "auto", "reference", "reference_bond"}:
            seed_settings["height_mode"] = "reference_bond"
            seed_settings["adsorption_height"] = ask_float(
                "Fallback height if reference bonds are unavailable (A)", 2.0, minimum=0.01)
            raw_reference = ask_text(
                "Reference POSCAR file or directory", str(project.mp_library_root)).strip()
            reference = resolve_project_source(project, raw_reference).expanduser()
            if reference.is_file():
                seed_settings["reference_poscars"] = [str(reference)]
            elif reference.is_dir():
                directories = dirs_with_poscars([reference])
                selected = (select_directory_then_poscars(directories)
                            if directories else select_poscars_from_directory(reference))
                seed_settings["reference_poscars"] = [str(path) for path in selected]
            else:
                print("[WARN] Reference path not found; the fallback height will be used.")
        else:
            raise ValueError("Height mode must be 1, 2, or 3.")
        print("\nDefault geometry checks: minimum adsorbate-slab distance=1.0 A; "
              "element-aware adsorbate pair minima with a 1.2 A absolute floor.")
        if seed_settings["chemistry_profile"]:
            print("  P/Au/Au(111) chemistry profile enabled; topology is guidance, not a ground-state assertion.")
        if ask_yes_no("Configure advanced symmetry-adsorption options?", False):
            seed_settings["allow_special_positions"] = ask_yes_no(
                "Include special positions and ASU boundaries?", mode == "physical_sites")
            if mode in {"physical_sites", "physical_snap_grid"}:
                print("\nPhysical-site orbit policy")
                print("  The requested wallpaper group is kept exactly; it is never reduced.")
                print("  top/bridge images must remain standard sites; fcc/hcp may form one mixed_hollow orbit.")
            seed_settings["min_ads_slab_dist"] = ask_float(
                "Minimum adsorbate-slab distance (A)", 1.0, minimum=0.0)
            seed_settings["min_ads_ads_dist"] = ask_float(
                "Absolute adsorbate-pair distance floor (A)", 1.2, minimum=0.0)
            print("\nAdsorbate pair-distance policy")
            print("  1  element-aware pair minima [recommended]")
            print("  2  legacy shared global minimum")
            seed_settings["distance_policy"] = {
                "2": "legacy_global", "legacy": "legacy_global", "legacy_global": "legacy_global",
            }.get(ask_text("Distance policy", "1").strip().lower(), "element_aware")
            print("\nAdsorbate bond-topology policy")
            print("  1  guided: audit and rank without rejecting unknown topology [recommended]")
            print("  2  off   : collision checks only")
            print("  3  strict: reject candidates that violate the selected chemistry profile")
            seed_settings["topology_policy"] = {
                "2": "off", "off": "off", "3": "strict", "strict": "strict",
            }.get(ask_text("Topology policy", "1").strip().lower(), "guided")
            default_profile = str(seed_settings.get("chemistry_profile") or "none")
            profile_value = ask_text(
                "Chemistry profile (none, p_au_au111, or JSON path)", default_profile).strip()
            seed_settings["chemistry_profile"] = None if profile_value.lower() in {"", "none", "off"} else profile_value
            pair_reference = ask_text("Pair-distance reference POSCAR/file directory (blank = none)", "").strip()
            if pair_reference:
                reference_path = resolve_project_source(project, pair_reference).expanduser()
                if not reference_path.exists():
                    raise ValueError(f"Pair-distance reference path not found: {reference_path}")
                seed_settings["pair_reference_poscars"] = [str(reference_path)]
            raw_pair_rules = ask_text(
                "Pair overrides PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]], separated by semicolons", "").strip()
            if raw_pair_rules:
                parsed_rules: dict[str, dict[str, float]] = {}
                for token in raw_pair_rules.split(";"):
                    if "=" not in token:
                        raise ValueError("Each pair override must use PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]].")
                    pair, values = token.split("=", 1)
                    fields = values.split(":")
                    if not 1 <= len(fields) <= 4 or not fields[0].strip():
                        raise ValueError("Each pair override must use PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]].")
                    names = ("hard_min_A", "target_A", "bond_min_A", "bond_max_A")
                    parsed_rules[pair.strip()] = {
                        name: float(value) for name, value in zip(names, fields) if value.strip()
                    }
                seed_settings["pair_distance_overrides"] = parsed_rules
        options = dict(latest.get("options") or {})
        orbit_count = 1
        target_adsorbate_count = None
        occupancy_selection = "independent_orbits"
        def choose_occupancy(catalog_summary: dict[str, object]) -> dict[str, object]:
            print("\nAvailable inequivalent ASU adsorption seeds")
            requested_group = catalog_summary.get("requested_wallpaper_group")
            effective_group = catalog_summary.get("effective_wallpaper_group")
            if requested_group:
                print(f"  requested wallpaper group: {requested_group}")
                print(f"  generation group (kept exact): {effective_group}")
                audit = catalog_summary.get("physical_group_audit") or {}
                if audit.get("selected_embedding_audit"):
                    selected = audit["selected_embedding_audit"]
                    print(f"  selected physical embedding: origin={selected.get('origin_frac')}, "
                          f"orientation={selected.get('basis_orientation')}")
            spacing_info = catalog_summary.get("lateral_spacing") or {}
            if spacing_info:
                print(f"  lateral spacing source: {spacing_info.get('source')}")
                print(f"  candidate sampling spacing: {float(spacing_info.get('requested_spacing_A', 0.0)):.3f} A")
            pair_rules = catalog_summary.get("pair_distance_rules") or {}
            if pair_rules:
                print(f"  pair-distance policy: {catalog_summary.get('pair_distance_policy')}")
                print("  pair       hard min (A)   bond target/window (A)   source")
                for pair, rule in pair_rules.items():
                    print(f"  {str(pair):<9} {float(rule.get('hard_min_A', 0.0)):>8.3f}       "
                          f"{float(rule.get('target_A', 0.0)):.3f} / "
                          f"{float(rule.get('bond_min_A', 0.0)):.3f}-"
                          f"{float(rule.get('bond_max_A', 0.0)):.3f}   "
                          f"{rule.get('target_source')}")
                print(f"  topology policy: {catalog_summary.get('topology_policy')}")
            grid_info = catalog_summary.get("lattice_aligned_grid") or {}
            if grid_info:
                print(f"  locked grid ID: {grid_info.get('grid_id')}")
                print(f"  grid reused: {'yes' if grid_info.get('reused') else 'no (newly created)'}")
                print(f"  aligned grid divisions: {grid_info.get('grid_divisions')}")
                print(f"  actual minimum grid spacing: {float(grid_info.get('actual_minimum_spacing_A', 0.0)):.3f} A")
                print("  lateral coordinates are fixed; elements and occupancy do not move the grid")
            print("  Each row is one inequivalent representative site in the ASU; selecting it creates")
            print("  'orbit multiplicity' atoms in the full input POSCAR cell.")
            print("  seed  site family        orbit multiplicity  u          v          element feasibility")
            for row in catalog_summary.get("orbit_catalog", []):
                availability = row.get("element_availability", {})
                status = ", ".join(
                    (f"{element}=yes(z={float(info['recommended_height_A']):.3f},"
                     f" h={float(info.get('height_above_top_surface_A') or 0.0):.3f})"
                     if info.get("available") else
                     f"{element}=no({info.get('unavailable_reason', 'unavailable')})")
                    for element, info in availability.items())
                frac = row.get("frac_coord") or [0.0, 0.0]
                family = ((row.get("site_label") or row.get("raw_site_type") or row.get("position_class"))
                          if mode in {"physical_sites", "physical_snap_grid"}
                          else (row.get("position_class") or "general"))
                extra = ""
                if row.get("snap_distance_A") is not None:
                    extra = f" snap={float(row['snap_distance_A']):.3f}A"
                elif row.get("grid_index") is not None:
                    extra = f" grid={row['grid_index']}"
                print(f"  {int(row['seed_id']):4d}  {str(family):<17}"
                      f" {int(row.get('orbit_multiplicity', 0)):8d}  {float(frac[0]):.6f}  {float(frac[1]):.6f}"
                      f"{extra}  {status}")
            source_catalog = list(catalog_summary.get("orbit_catalog", []))
            def parse_seed_ids(raw: str, *, all_means_none: bool) -> set[int] | None:
                value = raw.strip().lower()
                if not value or value == "all":
                    return None if all_means_none else set()
                parsed: set[int] = set()
                for token in re.split(r"[\s,]+", value):
                    if not token:
                        continue
                    if "-" in token:
                        first, last = token.split("-", 1)
                        lower, upper = int(first), int(last)
                        if lower < 1 or upper < lower:
                            raise ValueError(f"Invalid seed ID range: {token}")
                        parsed.update(range(lower, upper + 1))
                    else:
                        parsed.add(int(token))
                return parsed
            print("\nASU orbit pool")
            print("  No orbit is required by symmetry; an entire orbit may remain empty.")
            allowed_raw = ask_text("Allowed seed IDs", "all")
            excluded_raw = ask_text("Excluded seed IDs", "none")
            family_raw = ask_text("Excluded site families", "none")
            allowed_ids = parse_seed_ids(allowed_raw, all_means_none=True)
            excluded_ids = (set() if excluded_raw.strip().lower() in {"", "none"}
                            else (parse_seed_ids(excluded_raw, all_means_none=False) or set()))
            excluded_families = ({value.lower() for value in re.split(r"[\s,]+", family_raw.strip()) if value}
                                 if family_raw.strip().lower() not in {"", "none"} else set())
            known_ids = {int(row["seed_id"]) for row in source_catalog}
            unknown = ((allowed_ids or set()) | excluded_ids) - known_ids
            if unknown:
                raise ValueError(f"Seed IDs are not present in the catalog: {sorted(unknown)}")
            def row_family(row: dict[str, object]) -> str:
                return str(row.get("orbit_site_family") or row.get("site_label") or
                           row.get("raw_site_type") or row.get("position_class") or "unknown").lower()
            filtered_catalog = [row for row in source_catalog
                                if (allowed_ids is None or int(row["seed_id"]) in allowed_ids)
                                and int(row["seed_id"]) not in excluded_ids
                                and row_family(row) not in excluded_families]
            print(f"  Fixed catalog M: {len(source_catalog)}; eligible after filtering: {len(filtered_catalog)}")
            if not filtered_catalog:
                print("  [NOTE] The orbit filter leaves no available seed.")
                return {"occupancy_selection": "catalog_only",
                        "allowed_seed_ids": None if allowed_ids is None else sorted(allowed_ids),
                        "excluded_seed_ids": sorted(excluded_ids),
                        "excluded_site_families": sorted(excluded_families)}
            available_counts = {
                element: sum(bool((row.get("element_availability") or {}).get(element, {}).get("available"))
                             for row in filtered_catalog)
                for element in parsed_adsorbates
            }
            print("\n  Individually available ASU seed ranges: " + ", ".join(
                f"{element}=0..{count}" for element, count in available_counts.items()))
            multiplicities = sorted({int(row.get("orbit_multiplicity", 0))
                                     for row in filtered_catalog if row.get("orbit_multiplicity")})
            print("  Orbit multiplicities present: " + (", ".join(map(str, multiplicities)) or "none"))
            expanded_capacity = sum(int(row.get("orbit_multiplicity", 0)) for row in filtered_catalog)
            print(f"  Expanded input-cell capacity from this pool: 0..{expanded_capacity} atoms "
                  "(only orbit-multiplicity sums are reachable)")
            print("  General count polynomial:")
            print("    P({x_e},y) = product_s (1 + sum_{e in A_s} x_e y^m_s)")
            print(f"\n  detailed catalog: {catalog_summary.get('seed_feasibility_json')}")
            print(f"  plot: {catalog_summary.get('seed_visualization_png')}")
            if mode in {"physical_sites", "physical_snap_grid"} and not catalog_summary.get("orbit_catalog"):
                print("  [NOTE] No standard physical-site orbit closes under the requested wallpaper group.")
                print("         The group was not reduced. Select other site families/group, or use the free grid.")
                return {"occupancy_selection": "catalog_only"}
            print("\nASU adsorption occupancy")
            print("  0  Seed catalog only")
            print("  1  Total independent ASU site count K [recommended]")
            print("  2  Independent ASU site count for each element")
            print("  3  Exact final input-cell adsorbate count N [advanced/compatible]")
            print("  4  Multiple/range of independent ASU site counts K")
            print("  5  Multiple/range of final input-cell adsorbate counts N")
            def with_output_policy(request: dict[str, object], theoretical: int) -> dict[str, object]:
                request["allowed_seed_ids"] = None if allowed_ids is None else sorted(allowed_ids)
                request["excluded_seed_ids"] = sorted(excluded_ids)
                request["excluded_site_families"] = sorted(excluded_families)
                print("\nOutput selection")
                print("  1  ranked_limit: keep the requested number of best, diverse structures [recommended]")
                print("  2  exhaustive  : stream every unique valid structure to disk")
                output_choice = ask_text("Output selection", "1").strip()
                if output_choice == "2":
                    request["output_selection_policy"] = "exhaustive"
                    print(f"  theoretical assignment upper bound: {theoretical:,}")
                    if theoretical > 100000:
                        print("  [WARN] Exhaustive output may require substantial time and disk space.")
                        if not ask_yes_no("Stream this large exhaustive search to disk?", False):
                            raise ValueError("Large exhaustive output was not authorized.")
                        request["allow_large_output"] = True
                else:
                    raw_limit = ask_text("Maximum unique structures to write (required)").strip()
                    if not raw_limit or int(raw_limit) < 1:
                        raise ValueError("Enter a positive maximum output structure count.")
                    request["output_selection_policy"] = "ranked_limit"
                    request["max_output_structures"] = int(raw_limit)
                return request
            choice = ask_text("Occupancy mode", "1").strip()
            if choice == "0":
                return {"occupancy_selection": "catalog_only",
                        "allowed_seed_ids": None if allowed_ids is None else sorted(allowed_ids),
                        "excluded_seed_ids": sorted(excluded_ids),
                        "excluded_site_families": sorted(excluded_families)}
            if choice == "1":
                count = ask_int("Total independent ASU sites K", 1, minimum=1)
                if count > len(filtered_catalog):
                    divisions = list(grid_info.get("grid_divisions") or [])
                    suggestion = ""
                    if len(divisions) == 2 and filtered_catalog:
                        factor = math.sqrt(count / len(filtered_catalog))
                        proposed = [max(value + 1, int(math.ceil(value * factor))) for value in divisions]
                        suggestion = f" Suggested denser grid divisions: {proposed[0]}x{proposed[1]}."
                    raise ValueError(
                        f"Requested K={count}, but the filtered grid has only {len(filtered_catalog)} ASU seeds."
                        + suggestion + " The locked grid was not changed."
                    )
                theoretical = (math.comb(len(filtered_catalog), count)
                               * len(parsed_adsorbates) ** count
                               if count <= len(filtered_catalog) else 0)
                print(f"  N_raw = C({len(filtered_catalog)},{count}) * {len(parsed_adsorbates)}^{count} = {theoretical:,}")
                if count == len(filtered_catalog):
                    families = sorted({row_family(row) for row in filtered_catalog})
                    print("  [WARN] K equals every eligible orbit: all eligible orbits will be occupied.")
                    print("         Unavoidable site families: " + ", ".join(families))
                return with_output_policy({"occupancy_selection": "independent_orbits",
                                           "independent_orbit_count": count}, theoretical)
            if choice == "2":
                print("  Enter an exact count (3), an inclusive range (1..3), or all.")
                bounds: dict[str, tuple[int, int]] = {}
                exact: dict[str, int] = {}
                all_exact = True
                for element in parsed_adsorbates:
                    maximum = int(available_counts[element])
                    raw_count = ask_text(
                        f"Independent ASU sites for {element} (allowed 0..{maximum})", "0").strip().lower()
                    if raw_count == "all":
                        bounds[element] = (0, maximum); all_exact = False
                    elif ".." in raw_count:
                        parts = raw_count.split("..", 1)
                        lower, upper = int(parts[0]), int(parts[1])
                        if lower < 0 or upper < lower or upper > maximum:
                            raise ValueError(f"{element} range must be within 0..{maximum}.")
                        bounds[element] = (lower, upper); all_exact = False
                    else:
                        value = int(raw_count)
                        if value < 0 or value > maximum:
                            raise ValueError(f"{element} count must be within 0..{maximum}.")
                        exact[element] = value; bounds[element] = (value, value)
                if not any(upper > 0 for _, upper in bounds.values()):
                    raise ValueError("At least one per-element ASU site request must allow a positive count.")
                requested_minimum = sum(lower for lower, _ in bounds.values())
                if requested_minimum > len(filtered_catalog):
                    divisions = list(grid_info.get("grid_divisions") or [])
                    suggestion = ""
                    if len(divisions) == 2 and filtered_catalog:
                        factor = math.sqrt(requested_minimum / len(filtered_catalog))
                        proposed = [max(value + 1, int(math.ceil(value * factor))) for value in divisions]
                        suggestion = f" Suggested denser grid divisions: {proposed[0]}x{proposed[1]}."
                    raise ValueError(
                        f"Requested at least {requested_minimum} occupied ASU seeds, but only "
                        f"{len(filtered_catalog)} are available." + suggestion +
                        " The locked grid was not changed."
                    )
                request: dict[str, object] = {
                    "occupancy_selection": "per_element_orbits",
                    "occupancy_count_policy": "exact" if all_exact else "ranges",
                    "independent_orbit_count": sum(exact.values()) if all_exact else 1,
                    "independent_orbit_counts_by_element": exact if all_exact else None,
                    "independent_orbit_ranges_by_element": None if all_exact else bounds,
                }
                seed_total = len(filtered_catalog)
                ways_by_used = {0: 1}
                for element in parsed_adsorbates:
                    lower, upper = bounds[element]
                    updated: dict[int, int] = {}
                    for used, ways in ways_by_used.items():
                        for value in range(lower, min(upper, seed_total - used) + 1):
                            updated[used + value] = updated.get(used + value, 0) + ways * math.comb(
                                seed_total - used, value)
                    ways_by_used = updated
                theoretical = sum(ways for used, ways in ways_by_used.items() if used > 0)
                if all_exact:
                    k_total = sum(exact.values())
                    denominator = math.prod(math.factorial(value) for value in exact.values())
                    closed_form = (math.factorial(seed_total) // math.factorial(seed_total - k_total) // denominator
                                   if k_total <= seed_total else 0)
                    print(f"  N_raw = {seed_total}! / (({seed_total}-{k_total})! * product(k_e!)) = {closed_form:,}")
                    if k_total == seed_total:
                        families = sorted({row_family(row) for row in filtered_catalog})
                        print("  [WARN] Requested counts occupy every eligible orbit.")
                        print("         Unavoidable site families: " + ", ".join(families))
                return with_output_policy(request, theoretical)
            if choice == "3":
                target = ask_int("Exact final input-cell adsorbate count N", 1, minimum=1)
                raw_dp = {0: 1}
                for row in filtered_catalog:
                    multiplicity = int(row.get("orbit_multiplicity", 0))
                    updated = dict(raw_dp)
                    for total_value, ways in raw_dp.items():
                        updated[total_value + multiplicity] = updated.get(total_value + multiplicity, 0) + ways * len(parsed_adsorbates)
                    raw_dp = updated
                return with_output_policy({"occupancy_selection": "total_adsorbates",
                                           "target_adsorbate_count": target}, int(raw_dp.get(target, 0)))
            if choice == "4":
                raw = ask_text("ASU K values (e.g. 1,3,5; 1..5; 1..9:2; all)", "1..3")
                spec = CountSpec.parse(raw, maximum=len(filtered_catalog))
                theoretical = sum(
                    math.comb(len(filtered_catalog), value) * len(parsed_adsorbates) ** value
                    for value in spec.values)
                return with_output_policy({"occupancy_selection": "independent_orbits",
                                           "independent_orbit_counts": list(spec.values)}, theoretical)
            if choice == "5":
                expanded_maximum = sum(int(row.get("orbit_multiplicity", 0)) for row in filtered_catalog)
                raw = ask_text("Final N values (e.g. 3,6,9; 3..12:3; all)", "all")
                spec = CountSpec.parse(raw, maximum=expanded_maximum)
                raw_dp = {0: 1}
                for row in filtered_catalog:
                    multiplicity = int(row.get("orbit_multiplicity", 0))
                    updated = dict(raw_dp)
                    for total_value, ways in raw_dp.items():
                        updated[total_value + multiplicity] = updated.get(
                            total_value + multiplicity, 0) + ways * len(parsed_adsorbates)
                    raw_dp = updated
                theoretical = sum(int(raw_dp.get(value, 0)) for value in spec.values)
                return with_output_policy({"occupancy_selection": "total_adsorbates",
                                           "target_adsorbate_counts": list(spec.values)}, theoretical)
            raise ValueError("Occupancy mode must be 0, 1, 2, 3, 4, or 5.")
        common = dict(project=project, source=str(analysis["source_poscar"]), parent_group=group,
            wallpaper_group=group, analysis_basis=str(analysis.get("analysis_basis", "atomic_primitive")),
            symmetry_origin=origin, basis_orientation=orientation, site_pool=mode,
            independent_orbit_count=orbit_count, occupancy_selection=occupancy_selection,
            target_adsorbate_count=target_adsorbate_count, adsorbate_elements=adsorbate,
            occupancy_request=choose_occupancy, include_special_grid_positions=True,
            dedup_basis="top_layer_plus_adsorbates",
            output_root=latest.get("output") or None, analysis_payload=analysis,
            progress=progress_reporter(), **seed_settings)
        def confirm(summary: dict[str, object]) -> bool:
            from collections import Counter

            print("\nSymmetry adsorption preview")
            print(f"  selection: {summary['occupancy_selection']}")
            if summary["occupancy_selection"] == "independent_orbits":
                requested_k = summary.get("independent_orbit_counts")
                print("  requested independent orbits K: " +
                      (", ".join(map(str, requested_k)) if requested_k else str(summary['independent_orbit_count'])))
            elif summary["occupancy_selection"] == "per_element_orbits":
                print("  requested independent ASU sites by element: " + ", ".join(
                    f"{key}={value}" for key, value in
                    (summary.get("independent_orbit_counts_by_element") or {}).items()))
            else:
                requested_n = summary.get("target_adsorbate_counts")
                print("  requested final adsorbate atoms N: " +
                      (", ".join(map(str, requested_n)) if requested_n else str(summary['target_adsorbate_count'])))
                print("  composition-allowed counts: " + ", ".join(
                    str(value) for value in summary.get("composition_allowed_counts", [])))
            print("\n  Available independent orbits")
            print("    seed   family              multiplicity   physical fidelity")
            for row in summary.get("orbit_catalog", []):
                fraction = row.get("orbit_image_match_fraction")
                fidelity = ("n/a" if fraction is None else f"{float(fraction):.3f}")
                print(f"    {str(row.get('seed_id')):>4}   {str(row.get('raw_site_type')):<18}"
                      f" {str(row.get('orbit_multiplicity')):>6}          {fidelity}")
            print(f"\n  theoretical assignment upper bound: {int(summary.get('raw_assignment_count', 0)):,}")
            if summary.get("availability_adjusted_assignment_count") is not None:
                print(f"  availability-adjusted formula count: "
                      f"{int(summary['availability_adjusted_assignment_count']):,}")
            print(f"  streamed search branches: {int(summary.get('searched_branch_count', 0)):,}")
            print(f"  unique orbit-height fits: {summary.get('height_fit_evaluations', 0)}")
            print(f"  orbit-height failures: {summary.get('orbit_variant_rejection_count', 0)}")
            print(f"  single-orbit self conflicts: {summary.get('self_conflict_rejection_count', 0)}")
            print(f"  unavailable seed-element pairs: {summary.get('unavailable_seed_element_count', 0)}")
            print(f"  orbit-pair conflicts: {summary.get('orbit_pair_conflict_assignment_count', 0)}")
            print(f"  top-layer joint fingerprint duplicates: {summary.get('fingerprint_duplicate_count', 0)}")
            label = ("unique combinations" if summary.get("configuration_search_exhaustive")
                     else "unique combinations discovered before ranked pruning")
            print(f"  {label}: {int(summary.get('unique_candidate_count_before_output_limit', 0)):,}")
            print(f"  score-bound branches pruned: {int(summary.get('bounded_score_prune_count', 0)):,}")
            print(f"  structures selected for writing: {int(summary['candidate_count']):,} "
                  f"({summary.get('output_selection_policy')})")
            final_counts = sorted({int(row.get("final_adsorbate_count", 0))
                                   for row in summary.get("candidates", [])})
            if final_counts:
                print("  final adsorbate atom count(s): " + ", ".join(map(str, final_counts)))
                compositions = {tuple(sorted((row.get("final_adsorbate_counts_by_element") or {}).items()))
                                for row in summary.get("candidates", [])}
                print("  final element composition(s): " + "; ".join(
                    ", ".join(f"{element}={count}" for element, count in composition)
                    for composition in sorted(compositions)))
            print(f"  top-layer atoms used for dedup: {summary.get('top_layer_atom_count', 0)}")
            print(f"  real top-layer dedup operations: {summary.get('top_layer_dedup_operation_count', 0)}")
            print(f"  fast deduplication time: {float(summary.get('dedup_elapsed_seconds', 0.0)):.3f} s")
            print(f"  estimated disk: {float(summary['estimated_disk_bytes']) / 1024 / 1024:.2f} MiB")
            if summary.get("configuration_count_report_markdown"):
                print(f"  count report: {summary['configuration_count_report_markdown']}")
            if not summary["candidate_count"]:
                reasons = Counter(str(row.get("reason", "unknown"))
                                  for key in ("orbit_variant_rejections", "self_conflict_rejections",
                                              "combination_rejections")
                                  for row in summary.get(key, []))
                if reasons:
                    print("\n  Main rejection reasons:")
                    for reason, count in reasons.most_common(5):
                        print(f"    {count:6d}  {reason}")
                print("  Suggestions: increase grid spacing, lower K/N, choose a lower-symmetry group,")
                print("               change the symmetry origin, or try manual height.")
            if not summary["candidate_count"] or not ask_yes_no(
                    "Write every valid complete VASP workdir (no submission)?", True):
                return False
            return (summary["candidate_count"] <= 100 or ask_yes_no(
                f"This will write {summary['candidate_count']} workdirs. Confirm large output?", False))
        result = generate_symmetry_adsorption_structures(
            preview_only=False, write_confirmation=confirm, **common)
        if result.get("occupancy_selection") == "catalog_only":
            print(f"[OK] Seed catalog retained at {result['output_dir']}")
            return
        if result.get("written_count"):
            print(f"[OK] Wrote {result['written_count']} complete workdirs to {result['output_dir']}")

    def generate_free_grid_fragment_adsorption() -> None:
        analysis = ensure_analysis()
        if analysis is None:
            return
        group, _ = select_group(analysis)
        origin, orientation = select_embedding(analysis, group)
        print("\nASU free-grid decorator type")
        print("  1  Atomic grid decoration")
        print("  2  Reference-POSCAR rigid fragment")
        print("  3  Mixed atomic / reference-fragment decoration")
        raw_mode = ask_text("Decorator type", "1").strip()
        mode = {"1": "atomic", "2": "reference_fragment", "3": "mixed"}.get(raw_mode, raw_mode)
        if mode not in {"atomic", "reference_fragment", "mixed"}:
            raise ValueError("Decorator type must be 1, 2, or 3.")
        atoms = ask_text("Atomic adsorbate palette (space separated)", "P").strip() or "P"
        fragment_specs: list[ReferenceFragmentSpec] = []
        if mode in {"reference_fragment", "mixed"}:
            while True:
                reference = resolve_project_source(project, ask_text(
                    "Element/compound reference POSCAR", str(context.cwd / "POSCAR")).strip())
                size = ask_int("Atoms in each connected reference fragment", 4, minimum=1)
                raw_composition = ask_text(
                    "Exact fragment composition (e.g. P=4 or P=3,Au=1; blank = any)", "").strip()
                composition = None
                if raw_composition:
                    composition = {}
                    for token in re.split(r"[\s,]+", raw_composition):
                        element, count = token.split("=", 1)
                        composition[element.strip()] = int(count)
                print("\nReference-fragment orientation")
                print("  1  Automatic principal plane parallel to surface [recommended]")
                print("  2  Preserve reference Cartesian orientation")
                orient_choice = ask_text("Orientation", "1").strip()
                orient_policy = "preserve_reference" if orient_choice == "2" else "auto_principal_plane"
                angle_text = ask_text("In-plane angles in degrees (space/comma separated)", "0")
                angles = tuple(float(value) for value in re.split(r"[\s,]+", angle_text.strip()) if value)
                fragment_specs.append(ReferenceFragmentSpec(
                    reference_poscar=reference, label=f"reference:{len(fragment_specs) + 1}",
                    atom_count=size, composition=composition,
                    max_fragments=ask_int("Maximum inequivalent fragments from this reference", 100, minimum=1),
                    orientation_policy=orient_policy, in_plane_angles_deg=angles or (0.0,),
                    allow_normal_flip=ask_yes_no("Also enumerate a surface-normal flip?", False)))
                if not ask_yes_no("Add another reference fragment source?", False):
                    break
        print("\nASU free-grid spacing")
        print("  1  Covalent-radius distance [recommended]")
        print("  2  Manual distance")
        print("  3  Nearest-neighbour distance from reference POSCAR")
        spacing_choice = ask_text("Spacing mode", "1").strip()
        spacing_mode = {"1": "covalent_radius", "2": "manual", "3": "reference"}.get(
            spacing_choice, spacing_choice)
        spacing_A = ask_float("Requested grid spacing (A)", 2.0, minimum=0.01) if spacing_mode == "manual" else None
        spacing_refs = ([str(resolve_project_source(project, ask_text(
            "Spacing reference POSCAR", str(context.cwd / "POSCAR")).strip()))]
                        if spacing_mode == "reference" else None)
        print("\nAdsorption count control")
        print("  1  ASU decorator-orbit K values/range")
        print("  2  ASU count for each atomic/reference decorator")
        print("  3  Final input-cell total atom N values/range")
        print("  4  Final input-cell count for each element")
        count_choice = ask_text("Count mode", "1").strip()
        k_request: object = "all" if count_choice in {"2", "3", "4"} else ask_text(
            "ASU K values (1,3,5; 1..5; 1..9:2; all)", "1")
        decorator_counts = None
        if count_choice == "2":
            decorator_counts = {}
            labels = ([f"atom:{value}" for value in re.split(r"[\s,]+", atoms.strip()) if value]
                      if mode in {"atomic", "mixed"} else [])
            labels.extend(str(spec.label) for spec in fragment_specs)
            for label in labels:
                decorator_counts[label] = ask_text(
                    f"Independent ASU count for {label} (single/list/range/all)", "all")
        n_request = ask_text("Final N values (3,6,9; 3..12:3; all)", "all") if count_choice == "3" else None
        final_by_element = None
        if count_choice == "4":
            final_by_element = {}
            element_names = [value for value in re.split(r"[\s,]+", atoms.strip()) if value]
            if fragment_specs:
                for spec in fragment_specs:
                    element_names.extend((spec.composition or {}).keys())
            for element in sorted(set(element_names)):
                final_by_element[element] = ask_text(
                    f"Final count for {element} (single/list/range/all)", "all")
        output_policy = "exhaustive" if ask_text(
            "Output selection: 1 ranked_limit [recommended], 2 exhaustive", "1").strip() == "2" else "ranked_limit"
        max_output = ask_int("Maximum output structures", 100, minimum=1)
        common = dict(project=project, source=str(analysis["source_poscar"]), wallpaper_group=group,
            symmetry_origin=origin, basis_orientation=orientation, decoration_mode=mode,
            adsorbate_elements=atoms, fragment_specs=fragment_specs,
            independent_orbit_counts=k_request, target_adsorbate_counts=n_request,
            independent_decorator_counts_by_label=decorator_counts,
            final_adsorbate_counts_by_element=final_by_element,
            lateral_spacing_mode=spacing_mode, lateral_spacing_A=spacing_A,
            spacing_reference_poscars=spacing_refs, output_selection_policy=output_policy,
            max_output_structures=max_output, allow_large_output=False,
            output_root=latest.get("output") or None, progress=progress_reporter())
        preview = generate_asu_grid_adsorption_structures(preview_only=True, prepare_potcar=False, **common)
        print("\nASU free-grid / reference-fragment preview")
        print(f"  grid source independent of substrate lateral atoms: yes")
        print(f"  decorator templates: {preview.get('template_count', 'atomic')}")
        print(f"  raw assignments: {int(preview.get('raw_assignment_count', 0)):,}")
        print(f"  unique valid structures: {int(preview.get('unique_candidate_count_before_output_limit', 0)):,}")
        print(f"  selected output structures: {int(preview.get('candidate_count', 0)):,}")
        print(f"  rejection summary: {preview.get('rejection_reason_counts', {})}")
        if not preview.get("candidate_count") or not ask_yes_no(
                "Write complete VASP workdirs (no LSF and no submission)?", True):
            return
        result = generate_asu_grid_adsorption_structures(preview_only=False, **common)
        print(f"[OK] Wrote {result.get('written_count', 0)} workdirs to {result['output_dir']}")

    def summarize_outputs() -> None:
        payload = summarize_symmetry_outputs(project, root=latest.get("output") or None)
        print_payload(payload)

    def list_records() -> None:
        print_payload(list_surface_symmetry_records(project, limit=50))

    run_loop(project, "06 Surface Symmetry / Wallpaper Group", [
        MenuItem("01", "Analyze slab POSCAR / detect wallpaper group candidates", analyze),
        MenuItem("02", "Generate asymmetric surface unit for selected wallpaper group", asymmetric_unit),
        MenuItem("03", "Generate ASU adsorption seeds / symmetry-constrained structures", generate_symmetry_adsorption),
        MenuItem("04", "Generate ASU free-grid / reference-fragment adsorption structures", generate_free_grid_fragment_adsorption),
        MenuItem("05", "Summarize / visualize symmetry workflow outputs", summarize_outputs),
        MenuItem("06", "List surface symmetry workflow records", list_records),
    ], context)
