from __future__ import annotations

import json
import os
import math
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

from ..config import DEFAULT_QUEUE_CORES, WorkflowConfig
from ..project import Project
from ..scheduler import make_scheduler, resolve_lsf_resources
from ..summary import write_workflow_json
from ..vasp import prepare_vasp_package, read_poscar_elements, vasp_package_preview, write_lsf_script


MANAGED_LSF_QUEUES = DEFAULT_QUEUE_CORES
VASP_SUBMIT_CATEGORY_ROOTS = (
    ("bulk", ("generated", "bulk")),
    ("surface", ("generated", "surface")),
    ("adsorption", ("generated", "adsorption")),
    ("cluster", ("generated", "cluster")),
    ("legacy_surface_slabs", ("generated_surface_slabs",)),
    ("legacy_clusters", ("generated_clusters",)),
    ("legacy_clusters_plural", ("generated", "clusters")),
)
VASP_REQUIRED_FILES = ("POSCAR", "POTCAR", "INCAR", "KPOINTS")
VASP_ERROR_KEYWORDS = (
    "error",
    "segmentation fault",
    "zbrent",
    "edddav",
    "brmix",
    "insufficient",
    "fatal",
    "killed",
    "walltime",
)


def inspect_vasp_lsf_resources(path: str | Path, config: WorkflowConfig | None = None) -> dict[str, Any]:
    """Parse effective queue and parallel resources from an LSF script."""
    script = Path(path)
    result: dict[str, Any] = {
        "path": str(script),
        "exists": script.is_file(),
        "queue": None,
        "total_cores": None,
        "ptile": None,
        "inferred_nodes": None,
        "node_inference": "unavailable",
        "reliable": False,
        "warnings": [],
    }
    warnings: list[str] = result["warnings"]
    if not script.is_file():
        warnings.append(f"LSF script not found: {script}")
        return result
    text = script.read_text(encoding="utf-8", errors="replace")

    def unique_matches(pattern: str) -> list[str]:
        return list(dict.fromkeys(re.findall(pattern, text, flags=re.MULTILINE | re.IGNORECASE)))

    queues = unique_matches(r"^\s*#BSUB\s+-q\s+([^\s#]+)")
    core_values = unique_matches(r"^\s*#BSUB\s+-n\s+(\d+)\b")
    ptile_values = unique_matches(r"^\s*#BSUB\s+-R\s+.*?span\s*\[\s*ptile\s*=\s*(\d+)\s*\]")
    if len(queues) == 1:
        result["queue"] = queues[0]
    elif not queues:
        warnings.append("#BSUB -q queue directive was not found.")
    else:
        warnings.append(f"Conflicting #BSUB -q directives were found: {', '.join(queues)}")
    if len(core_values) == 1:
        result["total_cores"] = int(core_values[0])
    elif not core_values:
        warnings.append("#BSUB -n total-core directive was not found.")
    else:
        warnings.append(f"Conflicting #BSUB -n directives were found: {', '.join(core_values)}")
    if len(ptile_values) == 1:
        result["ptile"] = int(ptile_values[0])
    elif len(ptile_values) > 1:
        warnings.append(f"Conflicting span[ptile=...] directives were found: {', '.join(ptile_values)}")

    total_cores = result["total_cores"]
    ptile = result["ptile"]
    if isinstance(total_cores, int) and isinstance(ptile, int) and ptile > 0:
        result["inferred_nodes"] = int(math.ceil(total_cores / ptile))
        result["node_inference"] = "span_ptile"
        if total_cores % ptile:
            warnings.append(
                f"Total cores ({total_cores}) are not divisible by ptile ({ptile}); inferred node count is rounded up."
            )
    elif isinstance(total_cores, int) and config is not None and isinstance(result["queue"], str):
        configured_cores = config.queue_cores.get(result["queue"])
        if configured_cores:
            result["inferred_nodes"] = int(math.ceil(total_cores / configured_cores))
            result["node_inference"] = "configured_queue_cores_estimate"
            warnings.append(
                "span[ptile=...] was not found; node count is only estimated from configured queue cores per node."
            )
    elif isinstance(total_cores, int):
        warnings.append("Node count cannot be inferred because span[ptile=...] is unavailable.")

    result["reliable"] = bool(
        result["queue"]
        and isinstance(total_cores, int)
        and total_cores > 0
        and isinstance(ptile, int)
        and ptile > 0
        and isinstance(result["inferred_nodes"], int)
        and not warnings
    )
    return result


def assess_vasp_lsf_resources(
    resources: dict[str, Any], requested_queue: str, requested_nodes: int | float,
    *, requested_cores: int | None = None,
) -> dict[str, Any]:
    """Compare requested resources with the resources an existing LSF script will use."""
    reasons = [str(item) for item in resources.get("warnings", [])]
    effective_queue = resources.get("queue")
    effective_nodes = resources.get("inferred_nodes")
    if effective_queue is None:
        reasons.append("The effective LSF queue could not be determined.")
    elif str(effective_queue) != str(requested_queue):
        reasons.append(f"Requested queue={requested_queue}, but the script uses queue={effective_queue}.")
    host_count = math.ceil(requested_nodes)
    if effective_nodes is None:
        reasons.append("The effective LSF node count could not be determined.")
    elif effective_nodes != host_count:
        reasons.append(f"Requested nodes={requested_nodes}, but the script uses nodes={effective_nodes}.")
    if requested_cores is not None and resources.get("total_cores") != requested_cores:
        reasons.append(f"Requested cores={requested_cores}, but the script uses cores={resources.get('total_cores')}.")
    if not resources.get("reliable") and not reasons:
        reasons.append("The existing LSF resources could not be verified reliably.")
    reasons = list(dict.fromkeys(reasons))
    return {
        "requested_queue": requested_queue,
        "requested_nodes": requested_nodes,
        "requested_cores": requested_cores,
        "effective_queue": effective_queue,
        "effective_nodes": effective_nodes,
        "matches": not reasons,
        "requires_confirmation": bool(reasons),
        "reasons": reasons,
    }


def list_recorded_jobs(project: Project, limit: int = 50) -> list[dict[str, object]]:
    db = project.db()
    rows = db.list_tasks(limit=limit)
    db.close()
    return rows


def write_jobs_snapshot(project: Project, limit: int = 50) -> Path:
    rows = list_recorded_jobs(project, limit=limit)
    out = project.path("analysis", "jobs_snapshot.json")
    write_workflow_json(out, {"task_type": "jobs.status", "count": len(rows), "tasks": rows})
    return out


def _run_lsf_command(command: list[str], timeout: float | None = 20.0, env: dict[str, str] | None = None) -> dict[str, Any]:
    try:
        result = subprocess.run(command, shell=False, capture_output=True, text=True, check=False, timeout=timeout, env=env)
    except FileNotFoundError:
        return {"command": command, "status": "not_found", "output": f"Command not found: {command[0]}", "returncode": None}
    except subprocess.TimeoutExpired:
        return {"command": command, "status": "timeout", "output": f"Command timed out: {' '.join(command)}", "returncode": None}
    output = (result.stdout or "") + (result.stderr or "")
    return {"command": command, "status": "ok" if result.returncode == 0 else "error", "output": output.strip(), "returncode": result.returncode}


def parse_available_vasp_modules(output: str) -> list[str]:
    clean = re.sub(r"\x1b\[[0-9;]*[A-Za-z]", "", output)
    names = set(re.findall(r"(?<![A-Za-z0-9_.+-])(vasp/[A-Za-z0-9_.+-]+)", clean, flags=re.IGNORECASE))

    def natural_key(value: str) -> list[tuple[int, object]]:
        return [(0, int(part)) if part.isdigit() else (1, part.lower()) for part in re.split(r"(\d+)", value)]

    return sorted(names, key=natural_key)


def query_available_vasp_modules() -> dict[str, Any]:
    env = dict(os.environ)
    env.update({"LMOD_PAGER": "none", "LMOD_COLORIZE": "no", "LMOD_TERSE_DECORATIONS": "no", "MODULES_COLOR": "never"})
    if env.get("LMOD_CMD"):
        command = [env["LMOD_CMD"], "bash", "--terse", "avail", "vasp"]
    elif env.get("MODULES_CMD"):
        command = [env["MODULES_CMD"], "bash", "--terse", "avail", "vasp"]
    else:
        command = ["bash", "-lc", "module --terse avail vasp"]
    result = _run_lsf_command(command, timeout=20.0, env=env)
    result["modules"] = parse_available_vasp_modules(str(result.get("output") or ""))
    return result


def parse_bqueues_output(output: str, queue_cores: dict[str, int] | None = None) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    managed_queues = queue_cores or MANAGED_LSF_QUEUES
    header: dict[str, int] | None = None
    for line in output.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "QUEUE_NAME":
            header = {name.upper(): index for index, name in enumerate(parts)}
            continue
        if header is None:
            continue
        name = parts[0]
        if name not in managed_queues:
            continue
        try:
            status = parts[header["STATUS"]]
            njobs = int(parts[header["NJOBS"]])
            pend = int(parts[header["PEND"]])
            run = int(parts[header["RUN"]])
            susp = int(parts[header["SUSP"]])
        except (KeyError, ValueError, IndexError):
            continue
        rows.append(
            {
                "queue": name,
                "status": status,
                "active": status.lower() == "open:active",
                "cores_per_node": int(managed_queues[name]),
                "njobs": njobs,
                "pend": pend,
                "run": run,
                "susp": susp,
                "pending_per_running": pend / max(run, 1),
            }
        )
    return rows


def parse_bhosts_output(output: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    header: dict[str, int] | None = None
    for line in output.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "HOST_NAME":
            header = {name.upper(): index for index, name in enumerate(parts)}
            continue
        if header is None:
            continue
        try:
            name = parts[header["HOST_NAME"]]
            status = parts[header["STATUS"]]
            max_text = parts[header["MAX"]]
            njobs = int(parts[header["NJOBS"]])
            maximum = None if max_text == "-" else int(max_text)
        except (KeyError, ValueError, IndexError):
            continue
        rows.append(
            {
                "host": name,
                "status": status,
                "max": maximum,
                "njobs": njobs,
                "free_slots": None if maximum is None else max(0, maximum - njobs),
            }
        )
    return rows


def parse_bqueues_long_hosts(output: str) -> list[str]:
    selectors: list[str] = []
    collecting = False
    for raw_line in output.splitlines():
        line = raw_line.strip()
        if not collecting:
            match = re.match(r"^HOSTS:\s*(.*)$", line, flags=re.IGNORECASE)
            if not match:
                continue
            collecting = True
            line = match.group(1).strip()
        elif not line:
            break
        elif re.match(r"^[A-Z][A-Z0-9 _/-]*:\s*", line):
            break
        for token in line.split():
            lowered = token.lower().strip(",")
            if lowered in {"all", "none"}:
                if lowered == "all":
                    return ["all"]
                continue
            cleaned = token.strip(",").lstrip("~").rstrip("/")
            cleaned = re.sub(r"[+!]\d*$", "", cleaned)
            if cleaned and re.fullmatch(r"[A-Za-z0-9_.@+-]+", cleaned) and cleaned not in selectors:
                selectors.append(cleaned)
    return selectors


def _capacity_sort_key(row: dict[str, Any]) -> tuple[object, ...]:
    if not bool(row.get("active")):
        capacity_rank = 3
    elif row.get("availability") == "available":
        capacity_rank = 0
    elif row.get("availability") == "unknown":
        capacity_rank = 1
    else:
        capacity_rank = 2
    return (
        capacity_rank,
        -int(row.get("ready_hosts") or 0),
        -int(row.get("free_slots") or 0),
        float(row["pending_per_running"]),
        int(row["pend"]),
        str(row["queue"]),
    )


def recommend_lsf_queues(output: str) -> list[dict[str, Any]]:
    rows = parse_bqueues_output(output)
    for row in rows:
        row.setdefault("availability", "unknown")
    return sorted(rows, key=_capacity_sort_key)


def _queue_capacity(row: dict[str, Any], config: WorkflowConfig, required_nodes: int | None) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    queue = str(row["queue"])
    details: list[dict[str, Any]] = []
    long_query = _run_lsf_command(["bqueues", "-l", queue])
    details.append(long_query)
    selectors = parse_bqueues_long_hosts(str(long_query.get("output") or "")) if long_query["status"] == "ok" else []
    selector_source = "bqueues"
    if not selectors:
        selectors = list(config.queue_host_selectors.get(queue, ()))
        selector_source = "config" if selectors else "unavailable"
    if not selectors:
        return {
            **row,
            "availability": "unknown",
            "can_run_now": None,
            "host_selector_source": selector_source,
            "host_selectors": [],
            "total_hosts": 0,
            "ok_hosts": 0,
            "ready_hosts": 0,
            "free_slots": 0,
        }, details

    host_command = ["bhosts", "-w"] if selectors == ["all"] else ["bhosts", "-w", *selectors]
    host_query = _run_lsf_command(host_command)
    details.append(host_query)
    hosts = parse_bhosts_output(str(host_query.get("output") or "")) if host_query["status"] == "ok" else []
    if not hosts and selector_source == "bqueues" and config.queue_host_selectors.get(queue):
        selectors = list(config.queue_host_selectors[queue])
        selector_source = "config"
        host_command = ["bhosts", "-w"] if selectors == ["all"] else ["bhosts", "-w", *selectors]
        host_query = _run_lsf_command(host_command)
        details.append(host_query)
        hosts = parse_bhosts_output(str(host_query.get("output") or "")) if host_query["status"] == "ok" else []
    if not hosts:
        return {
            **row,
            "availability": "unknown",
            "can_run_now": None,
            "host_selector_source": selector_source,
            "host_selectors": selectors,
            "total_hosts": 0,
            "ok_hosts": 0,
            "ready_hosts": 0,
            "free_slots": 0,
        }, details

    unique_hosts = {str(host["host"]): host for host in hosts}
    ok_hosts = [host for host in unique_hosts.values() if str(host["status"]).lower() == "ok"]
    known_ok = [host for host in ok_hosts if host["free_slots"] is not None]
    unknown_ok = [host for host in ok_hosts if host["free_slots"] is None]
    cores = int(config.queue_cores.get(queue, row["cores_per_node"]))
    ready_hosts = sum(1 for host in known_ok if int(host["free_slots"]) >= cores)
    free_slots = sum(int(host["free_slots"]) for host in known_ok)
    if required_nodes is None:
        availability = "available" if known_ok or unknown_ok else "insufficient"
        can_run_now = None
    elif ready_hosts >= required_nodes:
        availability = "available"
        can_run_now: bool | None = True
    elif unknown_ok:
        availability = "unknown"
        can_run_now = None
    else:
        availability = "insufficient"
        can_run_now = False
    return {
        **row,
        "cores_per_node": cores,
        "availability": availability,
        "can_run_now": can_run_now,
        "host_selector_source": selector_source,
        "host_selectors": selectors,
        "total_hosts": len(unique_hosts),
        "ok_hosts": len(ok_hosts),
        "unknown_capacity_hosts": len(unknown_ok),
        "ready_hosts": ready_hosts,
        "free_slots": free_slots,
    }, details


def query_lsf_queues_with_recommendation(config: WorkflowConfig | None = None, required_nodes: int | None = 1) -> dict[str, Any]:
    cfg = config or WorkflowConfig()
    required = None if required_nodes is None else max(1, int(required_nodes))
    result = _run_lsf_command(["bqueues"])
    rows = parse_bqueues_output(str(result.get("output") or ""), cfg.queue_cores) if result["status"] == "ok" else []
    recommendations: list[dict[str, Any]] = []
    details: list[dict[str, Any]] = []
    for row in rows:
        enriched, queries = _queue_capacity(row, cfg, required)
        recommendations.append(enriched)
        details.extend(queries)
    recommendations.sort(key=_capacity_sort_key)
    return {
        "query": result,
        "recommendations": recommendations,
        "required_nodes": required,
        "query_mode": "capacity_snapshot" if required is None else "job_fit",
        "capacity_queries": details,
    }


def query_running_vasp_jobs(username: str | None = None) -> dict[str, Any]:
    user = username or os.environ.get("USER") or os.environ.get("USERNAME") or "example_user"
    return {
        "user": user,
        "busers": _run_lsf_command(["busers", user]),
        "bjobs": _run_lsf_command(["bjobs", "-u", user]),
    }


def find_vasp_workdirs(project: Project, root: str | Path = ".", recursive: bool = True, limit: int = 500) -> list[dict[str, Any]]:
    base = Path(root)
    if not base.is_absolute():
        base = project.root / base
    base = base.resolve()
    if not base.exists():
        raise FileNotFoundError(f"Directory not found: {base}")
    iterator = base.rglob("POSCAR") if recursive else base.glob("POSCAR")
    rows: list[dict[str, Any]] = []
    for poscar in iterator:
        if (poscar.parent.name.startswith('.surface-case-') or
            ('.surfacekit-web', 'surface-trash') in zip(poscar.parts, poscar.parts[1:])):
            continue
        if len(rows) >= limit:
            break
        workdir = poscar.parent
        try:
            elements = read_poscar_elements(poscar)
        except Exception:
            elements = []
        rows.append(
            {
                "workdir": str(workdir),
                "poscar": str(poscar),
                "elements": elements,
                "has_incar": (workdir / "INCAR").is_file(),
                "has_kpoints": (workdir / "KPOINTS").is_file(),
                "has_potcar": (workdir / "POTCAR").is_file(),
                "has_lsf": (workdir / "vasp.lsf").is_file(),
            }
        )
    return rows


def missing_vasp_input_files(workdir: str | Path) -> list[str]:
    path = Path(workdir)
    return [name for name in VASP_REQUIRED_FILES if not (path / name).is_file()]


def has_complete_vasp_inputs(workdir: str | Path) -> bool:
    return not missing_vasp_input_files(workdir)


def classify_vasp_completion(workdir: str | Path) -> dict[str, Any]:
    path = Path(workdir)
    missing = missing_vasp_input_files(path)
    if missing:
        return {"workdir": str(path), "status": "missing_inputs", "missing": missing, "reason": f"missing {', '.join(missing)}"}
    outcar = path / "OUTCAR"
    if not outcar.is_file():
        return {"workdir": str(path), "status": "not_started", "reason": "OUTCAR not found"}
    text = outcar.read_text(encoding="utf-8", errors="ignore").lower()
    if "reached required accuracy" in text:
        return {"workdir": str(path), "status": "converged", "reason": "reached required accuracy"}
    return {"workdir": str(path), "status": "existing_unconverged_or_failed", "reason": "OUTCAR exists but convergence marker was not found"}


def partition_vasp_submit_candidates(project: Project, workdirs: list[str | Path]) -> dict[str, Any]:
    ready: list[dict[str, Any]] = []
    converged: list[dict[str, Any]] = []
    existing: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    for item in workdirs:
        workdir = Path(item)
        if not workdir.is_absolute():
            workdir = project.root / workdir
        row = classify_vasp_completion(workdir)
        status = row["status"]
        if status == "not_started":
            ready.append(row)
        elif status == "converged":
            converged.append(row)
        elif status == "existing_unconverged_or_failed":
            existing.append(row)
        else:
            missing.append(row)
    return {
        "ready_to_submit": ready,
        "already_converged": converged,
        "existing_unconverged_or_failed": existing,
        "incomplete_inputs": missing,
    }


def find_complete_vasp_workdirs(project: Project, root: str | Path, recursive: bool = True, limit: int = 5000) -> dict[str, Any]:
    rows = find_vasp_workdirs(project, root=root, recursive=recursive, limit=limit)
    complete: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for row in rows:
        workdir = Path(str(row["workdir"]))
        missing = missing_vasp_input_files(workdir)
        if missing:
            skipped.append({"workdir": str(workdir), "missing": missing})
        else:
            complete.append({"workdir": str(workdir), "has_lsf": (workdir / "vasp.lsf").is_file()})
    return {"root": str(root), "complete": complete, "skipped": skipped}


def _submit_partition_counts(partition: dict[str, Any]) -> dict[str, int]:
    return {
        "ready": len(partition.get("ready_to_submit", [])),
        "converged": len(partition.get("already_converged", [])),
        "existing": len(partition.get("existing_unconverged_or_failed", [])),
        "incomplete": len(partition.get("incomplete_inputs", [])),
    }


def summarize_submit_group(project: Project, system_root: str | Path) -> dict[str, Any]:
    root = Path(system_root)
    if not root.is_absolute():
        root = project.root / root
    root = root.resolve()
    rows = find_vasp_workdirs(project, root=root, recursive=True, limit=5000) if root.exists() else []
    workdirs = [Path(str(row["workdir"])) for row in rows]
    partition = partition_vasp_submit_candidates(project, workdirs)
    counts = _submit_partition_counts(partition)
    return {
        "name": root.name,
        "root": str(root),
        "workdir_count": len(workdirs),
        **counts,
    }


def _system_roots_for_category(category_root: Path) -> list[Path]:
    children = sorted(path for path in category_root.iterdir() if path.is_dir())
    if children:
        return children
    try:
        has_poscar = any(category_root.rglob("POSCAR"))
    except OSError:
        has_poscar = False
    return [category_root] if has_poscar else []


def discover_vasp_submit_groups(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    if root is not None:
        base = Path(root)
        if not base.is_absolute():
            base = project.root / base
        systems = [summarize_submit_group(project, item) for item in _system_roots_for_category(base)] if base.exists() else []
        counts = {
            "ready": sum(int(item["ready"]) for item in systems),
            "converged": sum(int(item["converged"]) for item in systems),
            "existing": sum(int(item["existing"]) for item in systems),
            "incomplete": sum(int(item["incomplete"]) for item in systems),
        }
        return {"categories": [{"category": "manual", "root": str(base), "system_count": len(systems), "systems": systems, **counts}]}

    categories: list[dict[str, Any]] = []
    for category, parts in VASP_SUBMIT_CATEGORY_ROOTS:
        category_root = project.path(*parts)
        if not category_root.exists():
            continue
        systems = [summarize_submit_group(project, item) for item in _system_roots_for_category(category_root)]
        if not systems:
            continue
        counts = {
            "ready": sum(int(item["ready"]) for item in systems),
            "converged": sum(int(item["converged"]) for item in systems),
            "existing": sum(int(item["existing"]) for item in systems),
            "incomplete": sum(int(item["incomplete"]) for item in systems),
        }
        categories.append(
            {
                "category": category,
                "root": str(category_root),
                "system_count": len(systems),
                "systems": systems,
                **counts,
            }
        )
    return {"categories": categories}


def write_or_refresh_vasp_lsf(
    project: Project,
    workdir: str | Path,
    queue: str | None = None,
    nodes: int | float | None = 1,
    overwrite: bool = True,
    vasp_module: str | None = None,
    vasp_executable: str | None = None,
    *,
    cores: int | None = None,
) -> Path:
    path = Path(workdir)
    if not path.is_absolute():
        path = project.root / path
    target = path / "vasp.lsf"
    if overwrite or not target.exists():
        return write_lsf_script(
            path,
            project.config,
            queue=queue,
            nodes=nodes,
            vasp_module=vasp_module,
            vasp_executable=vasp_executable,
            cores=cores,
        )
    return target


def preview_vasp_workdir(
    project: Project,
    workdir: str | Path,
    profile: str = "bulk_relax_isif2",
    queue: str | None = None,
    nodes: int | float | None = None,
    prepare_potcar: bool = True,
    *,
    cores: int | None = None,
) -> dict[str, Any]:
    workdir_path = Path(workdir)
    if not workdir_path.is_absolute():
        workdir_path = project.root / workdir_path
    poscar = workdir_path / "POSCAR"
    payload = vasp_package_preview(
        workdir_path, poscar, project.config, profile=profile, queue=queue, nodes=nodes, prepare_potcar=prepare_potcar, cores=cores,
    )
    payload["existing_files"] = {
        "INCAR": (workdir_path / "INCAR").is_file(),
        "KPOINTS": (workdir_path / "KPOINTS").is_file(),
        "POTCAR": (workdir_path / "POTCAR").is_file(),
        "vasp.lsf": (workdir_path / "vasp.lsf").is_file(),
    }
    return payload


def refresh_vasp_workdir(
    project: Project,
    workdir: str | Path,
    profile: str = "bulk_relax_isif2",
    queue: str | None = None,
    nodes: int | float | None = None,
    mode: str = "missing",
    prepare_potcar: bool = True,
    *,
    cores: int | None = None,
) -> dict[str, Any]:
    workdir_path = Path(workdir)
    if not workdir_path.is_absolute():
        workdir_path = project.root / workdir_path
    poscar = workdir_path / "POSCAR"
    normalized = mode.strip().lower()
    if normalized in {"lsf", "lsf_only", "script"}:
        path = write_lsf_script(workdir_path, project.config, queue=queue, nodes=nodes, cores=cores)
        written = {"vasp.lsf": str(path)}
    else:
        overwrite = normalized in {"all", "overwrite", "refresh"}
        written = prepare_vasp_package(
            workdir_path,
            poscar,
            project.config,
            profile=profile,
            queue=queue,
            nodes=nodes,
            cores=cores,
            overwrite=overwrite,
            prepare_potcar=prepare_potcar,
        )
    payload = {"workdir": str(workdir_path), "mode": normalized, "written": written}
    write_workflow_json(workdir_path / "vasp_input_refresh.json", payload)
    return payload


def submit_vasp_workdir(
    project: Project,
    workdir: str | Path,
    queue: str | None = None,
    nodes: int | float | None = None,
    refresh_lsf: bool = True,
    allow_resubmit_converged: bool = False,
    allow_submit_existing_unconverged: bool = False,
    allow_lsf_resource_mismatch: bool = False,
    *,
    cores: int | None = None,
    dry_run: bool | None = None,
) -> dict[str, Any]:
    workdir_path = Path(workdir)
    if not workdir_path.is_absolute():
        workdir_path = project.root / workdir_path
    request = resolve_lsf_resources(project.config, queue, nodes, cores=cores)
    request_audit = {"requested_queue": request.queue, "requested_nodes": request.nodes, "requested_cores": request.total_cores}
    receipt = workdir_path / "submit_info.json"
    if dry_run is False and receipt.is_file():
        previous = json.loads(receipt.read_text(encoding="utf-8"))
        if previous.get("status") == "submitted":
            return {"workdir": str(workdir_path), "status": "skipped_already_submitted",
                    "job_id": previous.get("job_id", ""), "reason": "已有 LSF 提交回执，保留原记录。", **request_audit}
    completion = classify_vasp_completion(workdir_path)
    status = completion["status"]
    if status == "missing_inputs":
        payload = {"workdir": str(workdir_path), "status": "skipped_missing_inputs", "reason": completion.get("reason", ""), "missing": completion.get("missing", []), **request_audit}
        write_workflow_json(workdir_path / "submit_info.json", payload)
        return payload
    if status == "converged" and not allow_resubmit_converged:
        payload = {"workdir": str(workdir_path), "status": "skipped_converged", "reason": completion.get("reason", ""), **request_audit}
        write_workflow_json(workdir_path / "submit_info.json", payload)
        return payload
    if status == "existing_unconverged_or_failed" and not allow_submit_existing_unconverged:
        payload = {"workdir": str(workdir_path), "status": "skipped_existing_unconverged", "reason": completion.get("reason", ""), **request_audit}
        write_workflow_json(workdir_path / "submit_info.json", payload)
        return payload
    if refresh_lsf:
        write_lsf_script(workdir_path, project.config, queue=request.queue, nodes=nodes, cores=cores)
    lsf_resources = inspect_vasp_lsf_resources(workdir_path / "vasp.lsf", project.config)
    resource_assessment = assess_vasp_lsf_resources(
        lsf_resources, request.queue, request.nodes, requested_cores=request.total_cores,
    )
    resource_audit = {
        **request_audit,
        "effective_queue": lsf_resources.get("queue"),
        "effective_nodes": lsf_resources.get("inferred_nodes"),
        "effective_total_cores": lsf_resources.get("total_cores"),
        "effective_ptile": lsf_resources.get("ptile"),
        "lsf_resource_warnings": lsf_resources.get("warnings", []),
        "lsf_resources": lsf_resources,
        "lsf_resource_assessment": resource_assessment,
    }
    missing_lsf = not bool(lsf_resources.get("exists"))
    unconfirmed_mismatch = bool(resource_assessment["requires_confirmation"]) and not allow_lsf_resource_mismatch
    if not refresh_lsf and (missing_lsf or unconfirmed_mismatch):
        payload = {
            "workdir": str(workdir_path),
            "status": "skipped_lsf_resource_mismatch",
            "reason": "; ".join(resource_assessment["reasons"]),
            "completion_before_submit": status,
            **resource_audit,
        }
        write_workflow_json(workdir_path / "submit_info.json", payload)
        return payload
    result = make_scheduler(project.config).submit(workdir_path, dry_run=dry_run)
    payload = {
        "workdir": str(workdir_path),
        "status": result.status,
        "job_id": result.job_id or "",
        "command": result.command,
        "output": result.output,
        "completion_before_submit": status,
        **resource_audit,
    }
    write_workflow_json(workdir_path / "submit_info.json", payload)
    return payload


def _check_surface_inputs(project, workdir, mode):
    from pymatgen.io.vasp import Incar
    from ..vasp import analyze_vacuum_axis, inspect_kpoints_gamma_only

    poscar = workdir / 'POSCAR'
    if not poscar.is_file():
        raise ValueError('表面 POSCAR 不存在。')
    if any((workdir / name).exists() for name in ('OUTCAR', 'CONTCAR', 'OSZICAR', 'vasprun.xml')):
        raise ValueError('算例已有 VASP 计算输出。')
    vacuum = analyze_vacuum_axis(poscar)
    if vacuum['vacuum_axis_name'] != 'c':
        raise ValueError('该结构的真空方向不是 c。')
    if mode == 'complete' and missing_vasp_input_files(workdir):
        prepare_vasp_package(workdir, poscar, project.config, profile='surface_relax', overwrite=False,
                             prepare_potcar=True, prepare_lsf=False, expected_vacuum_axis='c')
    missing = missing_vasp_input_files(workdir)
    if missing:
        raise ValueError('缺少 VASP 输入文件 '+', '.join(missing))
    kpoints = inspect_kpoints_gamma_only(workdir / 'KPOINTS')
    mesh = kpoints.get('mesh')
    if not (kpoints['is_gamma_only'] or (mesh and min(mesh) > 0 and mesh[2] == 1 and abs(kpoints['shift'][2]) <= 1e-12)):
        raise ValueError('表面 KPOINTS 应在真空 c 方向使用未偏移的单个 K 点。')
    isif = Incar.from_file(workdir / 'INCAR').get('ISIF', 2)
    if isif not in (0, 1, 2):
        raise ValueError(f'INCAR 的 ISIF={isif} 会改变晶胞。当前提交入口用于固定晶胞的表面计算。')


def submit_vasp_workdirs(
    project: Project,
    workdirs: list[str | Path],
    queue: str | None = None,
    nodes: int | float | None = 1,
    refresh_lsf: bool = True,
    summary_root: str | Path | None = None,
    allow_resubmit_converged: bool = False,
    allow_submit_existing_unconverged: bool = False,
    allow_lsf_resource_mismatch: bool = False,
    *,
    cores: int | None = None,
    dry_run: bool | None = None,
    surface_inputs: str | None = None,
) -> dict[str, Any]:
    if surface_inputs not in (None, 'verify', 'complete'):
        raise ValueError('Invalid surface input policy')
    request = resolve_lsf_resources(project.config, queue, nodes, cores=cores)
    request_audit = {"requested_queue": request.queue, "requested_nodes": request.nodes, "requested_cores": request.total_cores}
    submitted: list[dict[str, Any]] = []
    skipped_missing_inputs: list[dict[str, Any]] = []
    skipped_converged: list[dict[str, Any]] = []
    skipped_existing_unconverged: list[dict[str, Any]] = []
    skipped_lsf_resource_mismatch: list[dict[str, Any]] = []
    skipped_already_submitted: list[dict[str, Any]] = []
    skipped_surface_inputs: list[dict[str, Any]] = []
    for item in workdirs:
        workdir = Path(item)
        if not workdir.is_absolute():
            workdir = project.root / workdir
        if surface_inputs:
            from ..web.files import check_public_parts
            try:
                check_public_parts(workdir.resolve().parts)
                _check_surface_inputs(project, workdir, surface_inputs)
            except (ValueError, OSError, RuntimeError) as exc:
                skipped_surface_inputs.append({'workdir':str(workdir), 'status':'skipped_surface_inputs',
                                               'reason':str(exc), **request_audit})
                continue
        completion = classify_vasp_completion(workdir)
        status = completion["status"]
        if status == "missing_inputs":
            skipped_missing_inputs.append(
                {"workdir": str(workdir), "missing": completion.get("missing", []), **request_audit}
            )
            continue
        if status == "converged" and not allow_resubmit_converged:
            skipped_converged.append(
                {"workdir": str(workdir), "reason": completion.get("reason", ""), **request_audit}
            )
            continue
        if status == "existing_unconverged_or_failed" and not allow_submit_existing_unconverged:
            skipped_existing_unconverged.append(
                {"workdir": str(workdir), "reason": completion.get("reason", ""), **request_audit}
            )
            continue
        submit_row = submit_vasp_workdir(
            project,
            workdir,
            queue=queue,
            nodes=nodes,
            refresh_lsf=refresh_lsf,
            allow_resubmit_converged=allow_resubmit_converged,
            allow_submit_existing_unconverged=allow_submit_existing_unconverged,
            allow_lsf_resource_mismatch=allow_lsf_resource_mismatch,
            cores=cores,
            dry_run=dry_run,
        )
        if submit_row.get("status") == "skipped_lsf_resource_mismatch":
            skipped_lsf_resource_mismatch.append(submit_row)
        elif submit_row.get("status") == "skipped_already_submitted":
            skipped_already_submitted.append(submit_row)
        else:
            submitted.append(submit_row)
    skipped = [
        *skipped_missing_inputs,
        *skipped_converged,
        *skipped_existing_unconverged,
        *skipped_lsf_resource_mismatch,
        *skipped_already_submitted,
        *skipped_surface_inputs,
    ]
    payload = {
        "queue": request.queue,
        "nodes": request.nodes,
        "cores": request.total_cores,
        "dry_run": project.config.dry_run if dry_run is None else dry_run,
        "submitted": submitted,
        "skipped": skipped,
        "skipped_missing_inputs": skipped_missing_inputs,
        "skipped_converged": skipped_converged,
        "skipped_existing_unconverged": skipped_existing_unconverged,
        "skipped_lsf_resource_mismatch": skipped_lsf_resource_mismatch,
        "skipped_already_submitted": skipped_already_submitted,
    }
    if surface_inputs:
        payload['skipped_surface_inputs'] = skipped_surface_inputs
    if summary_root is not None:
        root = Path(summary_root)
        if not root.is_absolute():
            root = project.root / root
        root.mkdir(parents=True, exist_ok=True)
        summary = root / "submitted_jobs_summary.txt"
        with summary.open("w", encoding="utf-8") as handle:
            handle.write(
                "Directory\tStatus\tJobID\tCommand\tRequestedQueue\tRequestedNodes\t"
                "EffectiveQueue\tEffectiveNodes\tTotalCores\tLSFWarnings\n"
            )
            for row in submitted:
                warnings = " | ".join(str(item) for item in row.get("lsf_resource_warnings", []))
                handle.write(
                    f"{row.get('workdir')}\t{row.get('status')}\t{row.get('job_id', '')}\t{row.get('command', '')}\t"
                    f"{row.get('requested_queue', '')}\t{row.get('requested_nodes', '')}\t"
                    f"{row.get('effective_queue', '')}\t{row.get('effective_nodes', '')}\t"
                    f"{row.get('effective_total_cores', '')}\t{warnings}\n"
                )
            for row in skipped:
                reason = row.get("reason") or ",".join(row.get("missing", []))
                warnings = " | ".join(str(item) for item in row.get("lsf_resource_warnings", []))
                handle.write(
                    f"{row.get('workdir')}\tskipped_{reason}\t\t\t"
                    f"{row.get('requested_queue', '')}\t{row.get('requested_nodes', '')}\t"
                    f"{row.get('effective_queue', '')}\t{row.get('effective_nodes', '')}\t"
                    f"{row.get('effective_total_cores', '')}\t{warnings}\n"
                )
        payload["summary"] = str(summary)
    return payload


def parse_job_id_spec(spec: str) -> list[str]:
    ids: list[str] = []
    seen: set[str] = set()
    for token in spec.replace(",", " ").split():
        if "-" in token:
            left, right = token.split("-", 1)
            if not left.isdigit() or not right.isdigit():
                raise ValueError(f"Invalid job id range: {token}")
            start, end = int(left), int(right)
            if end < start:
                raise ValueError(f"Invalid descending job id range: {token}")
            values = [str(value) for value in range(start, end + 1)]
        else:
            if not token.isdigit():
                raise ValueError(f"Invalid job id: {token}")
            values = [token]
        for value in values:
            if value not in seen:
                seen.add(value)
                ids.append(value)
    return ids


def kill_lsf_jobs(job_ids: list[str], dry_run: bool = False) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for job_id in job_ids:
        if dry_run:
            rows.append({"job_id": job_id, "status": "dry_run", "output": ""})
            continue
        result = _run_lsf_command(["bkill", job_id])
        rows.append({"job_id": job_id, "status": "killed" if result["status"] == "ok" else result["status"], "output": result["output"]})
    return rows


def parse_bjobs_job_ids(output: str) -> list[str]:
    ids: list[str] = []
    for line in output.splitlines():
        parts = line.split()
        if parts and parts[0].isdigit():
            ids.append(parts[0])
    return ids


def kill_all_user_jobs(username: str, dry_run: bool = False) -> dict[str, Any]:
    query = _run_lsf_command(["bjobs", "-u", username])
    job_ids = parse_bjobs_job_ids(str(query.get("output") or "")) if query["status"] == "ok" else []
    return {"user": username, "query": query, "job_ids": job_ids, "results": kill_lsf_jobs(job_ids, dry_run=dry_run)}


def _read_incar_nsw(path: Path) -> int | None:
    if not path.is_file():
        return None
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        clean = line.split("#", 1)[0].split("!", 1)[0].strip()
        if "=" not in clean:
            continue
        key, value = clean.split("=", 1)
        if key.strip().upper() == "NSW":
            try:
                return int(float(value.strip()))
            except ValueError:
                return None
    return None


def _count_oszicar_ionic_steps(path: Path) -> int:
    if not path.is_file():
        return 0
    count = 0
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if "E0=" in line or re.match(r"^\s*\d+\s+F=", line):
            count += 1
    return count


def is_valid_vasp_structure(path: str | Path) -> bool:
    file_path = Path(path)
    if not file_path.is_file() or file_path.stat().st_size == 0:
        return False
    try:
        read_poscar_elements(file_path)
    except Exception:
        return False
    return True


def classify_vasp_failure(workdir: str | Path) -> dict[str, Any]:
    path = Path(workdir)
    missing = missing_vasp_input_files(path)
    if missing:
        return {"workdir": str(path), "status": "SKIPPED_INCOMPLETE_INPUTS", "reason": f"missing {', '.join(missing)}", "missing": missing}
    outcar = path / "OUTCAR"
    oszicar = path / "OSZICAR"
    incar = path / "INCAR"
    contcar = path / "CONTCAR"
    has_valid_contcar = is_valid_vasp_structure(contcar)
    if not outcar.is_file():
        return {"workdir": str(path), "status": "FAILED", "reason": "OUTCAR not found", "has_valid_contcar": has_valid_contcar}
    text = outcar.read_text(encoding="utf-8", errors="ignore")
    lowered = text.lower()
    if "reached required accuracy" in lowered:
        return {"workdir": str(path), "status": "CONVERGED", "reason": "reached required accuracy", "has_valid_contcar": has_valid_contcar}
    for keyword in VASP_ERROR_KEYWORDS:
        if keyword in lowered:
            return {"workdir": str(path), "status": "FAILED", "reason": f"OUTCAR contains error keyword: {keyword}", "has_valid_contcar": has_valid_contcar}
    nsw = _read_incar_nsw(incar)
    steps = _count_oszicar_ionic_steps(oszicar)
    if nsw is not None and nsw > 0 and steps >= nsw:
        return {"workdir": str(path), "status": "FAILED", "reason": f"NSW exhausted ({steps}/{nsw})", "has_valid_contcar": has_valid_contcar}
    return {"workdir": str(path), "status": "RUNNING_OR_UNKNOWN", "reason": "not converged and no clear failure marker", "has_valid_contcar": has_valid_contcar}


def find_failed_vasp_jobs(project: Project, root: str | Path = "generated") -> dict[str, Any]:
    scan = find_complete_vasp_workdirs(project, root=root, recursive=True)
    rows = [classify_vasp_failure(row["workdir"]) for row in scan["complete"]]
    failed = [row for row in rows if row["status"] == "FAILED"]
    payload = {"root": str(root), "failed": failed, "all": rows, "skipped": scan["skipped"]}
    out = project.path("analysis", "failed_vasp_jobs.json")
    write_workflow_json(out, payload)
    payload["summary"] = str(out)
    return payload


def resubmit_failed_jobs_from_contcar(
    project: Project,
    root: str | Path = "generated",
    queue: str | None = None,
    nodes: int | float | None = 1,
    refresh_lsf: bool = True,
    *,
    cores: int | None = None,
) -> dict[str, Any]:
    resources = resolve_lsf_resources(project.config, queue, nodes, cores=cores)
    failed_payload = find_failed_vasp_jobs(project, root=root)
    submitted: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for row in failed_payload["failed"]:
        workdir = Path(str(row["workdir"]))
        contcar = workdir / "CONTCAR"
        if not is_valid_vasp_structure(contcar):
            skipped.append({"workdir": str(workdir), "reason": "valid CONTCAR not found"})
            continue
        shutil.copy2(contcar, workdir / "POSCAR")
        submitted.append(submit_vasp_workdir(project, workdir, queue=resources.queue, nodes=nodes, refresh_lsf=refresh_lsf, cores=cores))
    return {"root": str(root), "queue": resources.queue, "nodes": resources.nodes, "cores": resources.total_cores,
            "submitted": submitted, "skipped": skipped}


def kill_jobs_from_file(path: str | Path, dry_run: bool = True) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for line in Path(path).read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = line.split()
        if not parts or parts[0].lower() == "directory":
            continue
        job_id = parts[-1]
        if dry_run:
            rows.append({"job_id": job_id, "status": "dry_run"})
        else:
            result = subprocess.run(["bkill", job_id], capture_output=True, text=True, check=False)
            rows.append({"job_id": job_id, "status": "killed" if result.returncode == 0 else "failed", "output": result.stdout + result.stderr})
    return rows
