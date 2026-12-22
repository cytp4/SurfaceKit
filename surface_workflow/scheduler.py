from __future__ import annotations

import math
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .config import DEFAULT_QUEUE_CORES, WorkflowConfig


def lsf_queue_layout(queue: str, capacity: int) -> str:
    if queue in ("fat128", "fat144"):
        return "cores"
    if queue in ("mem256", "mem384") and capacity % 2 == 0:
        return "whole_or_half"
    return "whole"


@dataclass(frozen=True)
class LSFResources:
    queue: str
    nodes: int | float
    cores_per_node: int
    total_cores: int
    ptile: int


def resolve_lsf_resources(
    config: WorkflowConfig, queue: str | None = None, nodes: int | float | None = None,
    *, cores: int | None = None,
) -> LSFResources:
    name = (queue or config.default_queue).strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+/-]*", name):
        raise ValueError(f"Invalid LSF queue: {name!r}")
    default_capacity = config.queue_cores.get(config.default_queue, 24)
    capacity = config.queue_cores.get(name, DEFAULT_QUEUE_CORES.get(name, default_capacity))
    if capacity <= 0:
        raise ValueError(f"{name} must have a positive configured cores-per-node value.")
    layout = lsf_queue_layout(name, capacity)
    if layout == "cores":
        if nodes is not None and nodes != 1:
            raise ValueError(f"{name} uses one host. Specify cores instead of multiple nodes.")
        requested = capacity if cores is None else cores
        if type(requested) is not int or not 1 <= requested <= capacity:
            raise ValueError(f"{name} requires an integer core count from 1 to {capacity}.")
        return LSFResources(name, 1, capacity, requested, requested)
    if cores is not None:
        raise ValueError(f"Specify node count for {name}. Direct core counts are supported on fat128/fat144.")
    count = float(config.default_nodes if nodes is None else nodes)
    if layout == "whole_or_half" and count == .5:
        return LSFResources(name, .5, capacity, capacity // 2, capacity // 2)
    if not math.isfinite(count) or not count.is_integer() or count < 1:
        suffix = " or 0.5" if layout == "whole_or_half" else ""
        raise ValueError(f"Node count for {name} must be a positive integer{suffix}.")
    count = int(count)
    return LSFResources(name, count, capacity, capacity * count, capacity)


@dataclass(frozen=True)
class SubmitResult:
    status: str
    job_id: str | None
    command: str
    output: str = ""


@dataclass(frozen=True)
class LSFQueryResult:
    command: list[str]
    status: str
    output: str


class Scheduler:
    def submit(self, workdir: str | Path, script_name: str = "vasp.lsf", dry_run: bool | None = None) -> SubmitResult:
        raise NotImplementedError


class LSFScheduler(Scheduler):
    def __init__(self, config: WorkflowConfig):
        self.config = config

    def submit(self, workdir: str | Path, script_name: str = "vasp.lsf", dry_run: bool | None = None) -> SubmitResult:
        use_dry_run = self.config.dry_run if dry_run is None else dry_run
        command = f"bsub < {script_name}"
        if use_dry_run:
            return SubmitResult(status="dry_run", job_id=None, command=command)
        result = subprocess.run(command, cwd=str(workdir), shell=True, capture_output=True, text=True, check=False)
        output = (result.stdout or "") + (result.stderr or "")
        if result.returncode != 0:
            raise RuntimeError(f"LSF submit failed in {workdir}:\n{output}")
        match = re.search(r"<(\d+)>", output)
        return SubmitResult(status="submitted", job_id=match.group(1) if match else None, command=command, output=output)


def make_scheduler(config: WorkflowConfig) -> Scheduler:
    if config.scheduler_type.lower() != "lsf":
        raise ValueError(f"Unsupported scheduler type: {config.scheduler_type}")
    return LSFScheduler(config)


def run_lsf_query(command: list[str]) -> LSFQueryResult:
    try:
        result = subprocess.run(command, shell=False, capture_output=True, text=True, check=False)
    except FileNotFoundError:
        return LSFQueryResult(command=command, status="not_found", output=f"Command not found: {command[0]}")
    output = (result.stdout or "") + (result.stderr or "")
    status = "ok" if result.returncode == 0 else "error"
    return LSFQueryResult(command=command, status=status, output=output.strip())


def query_lsf_queues(queue: str | None = None, long: bool = False) -> LSFQueryResult:
    command = ["bqueues"]
    if long:
        command.append("-l")
    if queue:
        command.append(queue)
    return run_lsf_query(command)


def query_lsf_hosts() -> LSFQueryResult:
    return run_lsf_query(["bhosts"])
