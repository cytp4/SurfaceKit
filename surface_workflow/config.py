from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
import re

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10 fallback
    tomllib = None


DEFAULT_QUEUE_CORES = {
    "mem64": 24,
    "mem128": 24,
    "mem256": 56,
    "mem384": 48,
    "fat128": 128,
    "fat144": 144,
}

DEFAULT_PBE_POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_PBE.64")
DEFAULT_LDA_POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_LDA.64")
DEFAULT_MATERIAL_LIBRARY = Path("~/surfacekit_data/materials")
DEFAULT_MP_LIBRARY = DEFAULT_MATERIAL_LIBRARY / "mp"

ConfigValue = str | int | float | bool | list[int] | list[str]


DEFAULT_VASP_PROFILES: dict[str, dict[str, ConfigValue]] = {
    "bulk_relax_isif2": {
        "encut": "auto",
        "kpoints_mode": "bulk",
        "kspacing": 0.25,
        "prec": "Normal",
        "ediff": "1E-6",
        "ediffg": -0.02,
        "ibrion": 2,
        "isif": 2,
        "nsw": 300,
        "ismear": 0,
        "sigma": 0.2,
        "lreal": "Auto",
        "lwave": False,
        "lcharg": False,
        "npar": 4,
        "algo": "Fast",
    },
    "bulk_static": {
        "encut": "auto",
        "kpoints_mode": "bulk",
        "kspacing": 0.25,
        "prec": "Normal",
        "ediff": "1E-6",
        "ibrion": -1,
        "isif": 2,
        "nsw": 0,
        "ismear": -5,
        "sigma": 0.2,
        "lreal": False,
        "lwave": False,
        "lcharg": True,
    },
    "surface_relax": {
        "encut": "auto",
        "kpoints_mode": "surface",
        "kspacing": 0.25,
        "vacuum_axis": "auto",
        "prec": "Normal",
        "ediff": "1E-6",
        "ediffg": -0.02,
        "ibrion": 2,
        "isif": 2,
        "nsw": 300,
        "ismear": 0,
        "sigma": 0.2,
        "lreal": "Auto",
        "lcharg": False,
        "lwave": False,
        "npar": 4,
        "algo": "Fast",
    },
    "adsorption_relax": {
        "encut": "auto",
        "kpoints_mode": "surface",
        "kspacing": 0.25,
        "vacuum_axis": "auto",
        "prec": "Normal",
        "ediff": "1E-6",
        "ediffg": -0.02,
        "ibrion": 2,
        "isif": 2,
        "nsw": 300,
        "ismear": 0,
        "sigma": 0.2,
        "lreal": "Auto",
        "lcharg": False,
        "lwave": False,
        "npar": 4,
        "algo": "Fast",
    },
    "cluster_relax": {
        "encut": "auto",
        "kpoints_mode": "gamma",
        "prec": "Normal",
        "ediff": "1E-6",
        "ibrion": 2,
        "isif": 2,
        "nsw": 300,
        "ismear": 0,
        "sigma": 0.2,
        "lcharg": False,
        "lwave": False,
        "ediffg": -0.02,
        "lreal": "Auto",
        "npar": 4,
        "algo": "Fast",
    },
}

DEFAULT_CONFIG_TEXT = """[project]
name = "surface-workflow"

[paths]
potcar_root = "/share/home/USER/soft/potpaw_PBE.64"
potcar_pbe_root = "/share/home/USER/soft/potpaw_PBE.64"
potcar_lda_root = "/share/home/USER/soft/potpaw_LDA.64"

[directories]
material_library = "~/surfacekit_data/materials"
mp_library = "~/surfacekit_data/materials/mp"
generated_root = "generated"
runs_root = "runs"
analysis_root = "analysis"
inputs_root = "inputs"

[vasp]
encut_mode = "auto_enmax"
encut_round_step = 50
encut_min = 0
kspacing = 0.25
kpoints_mode = "auto"
bulk_scan_kpoints_mode = "fixed_kmesh_for_scan"
kspacing_bulk = 0.25
kspacing_surface = 0.25
kspacing_adsorption = 0.25
kspacing_cluster = 0.0
potcar_family = "PBE"
potcar_pbe_policy = "vasp_recommended_64"
potcar_allow_fallback = false
potcar_priority_suffixes = ["", "_pv", "_sv", "_GW", "_h", "_s", "_d"]

[vasp.profiles.bulk_relax_isif2]
encut = "auto"
kpoints_mode = "bulk"
kspacing = 0.25
prec = "Normal"
ediff = "1E-6"
ediffg = -0.02
ibrion = 2
isif = 2
nsw = 300
ismear = 0
sigma = 0.2
lreal = "Auto"
lwave = false
lcharg = false
npar = 4
algo = "Fast"

[vasp.profiles.bulk_static]
encut = "auto"
kpoints_mode = "bulk"
kspacing = 0.25
prec = "Normal"
ediff = "1E-6"
ibrion = -1
isif = 2
nsw = 0
ismear = -5
sigma = 0.2
lreal = false
lwave = false
lcharg = true

[vasp.profiles.surface_relax]
encut = "auto"
kpoints_mode = "surface"
kspacing = 0.25
vacuum_axis = "auto"
prec = "Normal"
ediff = "1E-6"
ediffg = -0.02
ibrion = 2
isif = 2
nsw = 300
ismear = 0
sigma = 0.2
lreal = "Auto"
lcharg = false
lwave = false
npar = 4
algo = "Fast"

[vasp.profiles.adsorption_relax]
encut = "auto"
kpoints_mode = "surface"
kspacing = 0.25
vacuum_axis = "auto"
prec = "Normal"
ediff = "1E-6"
ediffg = -0.02
ibrion = 2
isif = 2
nsw = 300
ismear = 0
sigma = 0.2
lreal = "Auto"
lcharg = false
lwave = false
npar = 4
algo = "Fast"

[vasp.profiles.cluster_relax]
encut = "auto"
kpoints_mode = "gamma"
prec = "Normal"
ediff = "1E-6"
ibrion = 2
isif = 2
nsw = 300
ismear = 0
sigma = 0.2
lcharg = false
lwave = false
ediffg = -0.02
lreal = "Auto"
npar = 4
algo = "Fast"

[scheduler]
type = "lsf"
default_queue = "mem64"
default_nodes = 1
auto_queue_select = false
dry_run = true
vasp_module = "vasp/6.5.0"

[scheduler.queues]
mem64 = 24
mem128 = 24
mem256 = 56
mem384 = 48
fat128 = 128
fat144 = 144

[scheduler.queue_host_selectors]

[surface]
vacuum_thickness = 12.0
bottom_surface_z = 2.0
default_layers = [6]

[surface_slip.calculator]
# Trusted local ASE Calculator factory in module:function form.
factory = ""
kwargs_file = ""
pre_relax = false
registry_grid = 7
fmax = 0.05
max_steps = 1000
"""


@dataclass(frozen=True)
class WorkflowConfig:
    project_name: str = "surface-workflow"
    potcar_root: Path = DEFAULT_PBE_POTCAR_ROOT
    potcar_pbe_root: Path = DEFAULT_PBE_POTCAR_ROOT
    potcar_lda_root: Path = DEFAULT_LDA_POTCAR_ROOT
    material_library: Path = DEFAULT_MATERIAL_LIBRARY
    mp_library: Path = DEFAULT_MP_LIBRARY
    generated_root: Path = Path("generated")
    runs_root: Path = Path("runs")
    analysis_root: Path = Path("analysis")
    inputs_root: Path = Path("inputs")
    potcar_family: str = "PBE"
    potcar_pbe_policy: str = "vasp_recommended_64"
    potcar_allow_fallback: bool = False
    encut: int = 400
    encut_mode: str = "auto_enmax"
    encut_round_step: int = 50
    encut_min: int = 0
    kspacing: float = 0.25
    kpoints_mode: str = "auto"
    bulk_scan_kpoints_mode: str = "fixed_kmesh_for_scan"
    kspacing_bulk: float = 0.25
    kspacing_surface: float = 0.25
    kspacing_adsorption: float = 0.25
    kspacing_cluster: float = 0.0
    scheduler_type: str = "lsf"
    default_queue: str = "mem64"
    default_nodes: int = 1
    auto_queue_select: bool = False
    dry_run: bool = True
    vasp_module: str = "vasp/6.5.0"
    queue_cores: dict[str, int] = field(default_factory=lambda: dict(DEFAULT_QUEUE_CORES))
    queue_host_selectors: dict[str, tuple[str, ...]] = field(default_factory=dict)
    potcar_priority_suffixes: tuple[str, ...] = ("", "_pv", "_sv", "_GW", "_h", "_s", "_d")
    vasp_profiles: dict[str, dict[str, ConfigValue]] = field(default_factory=lambda: {key: dict(value) for key, value in DEFAULT_VASP_PROFILES.items()})
    vacuum_thickness: float = 12.0
    bottom_surface_z: float = 2.0
    default_layers: tuple[int, ...] = (6,)
    surface_slip_calculator_factory: str = ""
    surface_slip_calculator_kwargs_file: Path | None = None
    surface_slip_pre_relax: bool = False
    surface_slip_registry_grid: int = 7
    surface_slip_fmax: float = 0.05
    surface_slip_max_steps: int = 1000
    run_limit_minutes: int | None = None


def _deep_get(data: dict[str, Any], *keys: str, default: Any = None) -> Any:
    cur: Any = data
    for key in keys:
        if not isinstance(cur, dict) or key not in cur:
            return default
        cur = cur[key]
    return cur


def load_config(path: str | Path = "workflow.toml") -> WorkflowConfig:
    """Load workflow.toml, falling back to conservative defaults."""
    cfg_path = Path(path)
    data: dict[str, Any] = {}
    if cfg_path.exists():
        if tomllib is None:
            raise RuntimeError("tomllib is unavailable; use Python 3.11+ or install tomli.")
        with cfg_path.open("rb") as fh:
            data = tomllib.load(fh)

    run_limit = _deep_get(data, "scheduler", "run_limit_minutes")
    if run_limit is not None and (type(run_limit) is not int or run_limit < 1):
        raise ValueError("scheduler.run_limit_minutes 必须是正整数分钟。")
    queues = _deep_get(data, "scheduler", "queues", default=None)
    queue_cores = dict(DEFAULT_QUEUE_CORES)
    if isinstance(queues, dict):
        queue_cores.update({str(k): int(v) for k, v in queues.items()})

    configured_selectors = _deep_get(data, "scheduler", "queue_host_selectors", default=None)
    queue_host_selectors: dict[str, tuple[str, ...]] = {}
    if isinstance(configured_selectors, dict):
        for name, values in configured_selectors.items():
            if isinstance(values, str):
                selectors = (values.strip(),) if values.strip() else ()
            elif isinstance(values, list):
                selectors = tuple(str(item).strip() for item in values if str(item).strip())
            else:
                selectors = ()
            if selectors:
                queue_host_selectors[str(name)] = selectors

    suffixes = _deep_get(data, "vasp", "potcar_priority_suffixes", default=None)
    if suffixes is None:
        suffix_tuple = WorkflowConfig().potcar_priority_suffixes
    else:
        suffix_tuple = tuple(str(x) for x in suffixes)

    layers = _deep_get(data, "surface", "default_layers", default=None)
    if layers is None:
        layer_tuple = WorkflowConfig().default_layers
    else:
        layer_tuple = tuple(int(x) for x in layers)

    legacy_root = Path(str(_deep_get(data, "paths", "potcar_root", default=str(DEFAULT_PBE_POTCAR_ROOT))))
    pbe_root = Path(str(_deep_get(data, "paths", "potcar_pbe_root", default=str(legacy_root))))
    lda_root = Path(str(_deep_get(data, "paths", "potcar_lda_root", default=str(DEFAULT_LDA_POTCAR_ROOT))))
    material_library = Path(str(_deep_get(data, "directories", "material_library", default=str(DEFAULT_MATERIAL_LIBRARY))))
    mp_library = Path(str(_deep_get(data, "directories", "mp_library", default=str(material_library / "mp"))))
    generated_root = Path(str(_deep_get(data, "directories", "generated_root", default="generated")))
    runs_root = Path(str(_deep_get(data, "directories", "runs_root", default="runs")))
    analysis_root = Path(str(_deep_get(data, "directories", "analysis_root", default="analysis")))
    inputs_root = Path(str(_deep_get(data, "directories", "inputs_root", default="inputs")))
    calculator_factory = str(_deep_get(data, "surface_slip", "calculator", "factory", default="")).strip()
    calculator_kwargs_raw = str(_deep_get(data, "surface_slip", "calculator", "kwargs_file", default="")).strip()
    calculator_kwargs_file = Path(calculator_kwargs_raw).expanduser() if calculator_kwargs_raw else None
    if calculator_kwargs_file is not None and not calculator_kwargs_file.is_absolute():
        calculator_kwargs_file = (cfg_path.parent / calculator_kwargs_file).resolve()
    family = str(_deep_get(data, "vasp", "potcar_family", default="PBE")).upper()
    if family not in {"PBE", "LDA"}:
        family = "PBE"
    effective_root = lda_root if family == "LDA" else pbe_root
    profiles = {key: dict(value) for key, value in DEFAULT_VASP_PROFILES.items()}
    configured_profiles = _deep_get(data, "vasp", "profiles", default=None)
    if isinstance(configured_profiles, dict):
        for name, values in configured_profiles.items():
            if isinstance(values, dict):
                profiles[str(name)] = {
                    str(k): v
                    for k, v in values.items()
                    if isinstance(v, (str, int, float, bool)) or (isinstance(v, list) and all(isinstance(x, int) for x in v))
                }
    if "bulk_relax_isif2" not in profiles and "bulk_relax" in profiles:
        profiles["bulk_relax_isif2"] = dict(profiles["bulk_relax"])

    return WorkflowConfig(
        project_name=str(_deep_get(data, "project", "name", default="surface-workflow")),
        potcar_root=effective_root,
        potcar_pbe_root=pbe_root,
        potcar_lda_root=lda_root,
        material_library=material_library,
        mp_library=mp_library,
        generated_root=generated_root,
        runs_root=runs_root,
        analysis_root=analysis_root,
        inputs_root=inputs_root,
        potcar_family=family,
        potcar_pbe_policy=str(_deep_get(data, "vasp", "potcar_pbe_policy", default="vasp_recommended_64")),
        potcar_allow_fallback=bool(_deep_get(data, "vasp", "potcar_allow_fallback", default=False)),
        encut=int(_deep_get(data, "vasp", "encut", default=400)),
        encut_mode=str(_deep_get(data, "vasp", "encut_mode", default="auto_enmax")),
        encut_round_step=max(1, int(_deep_get(data, "vasp", "encut_round_step", default=50))),
        encut_min=max(0, int(_deep_get(data, "vasp", "encut_min", default=0))),
        kspacing=float(_deep_get(data, "vasp", "kspacing", default=0.25)),
        kpoints_mode=str(_deep_get(data, "vasp", "kpoints_mode", default="auto")),
        bulk_scan_kpoints_mode=str(_deep_get(data, "vasp", "bulk_scan_kpoints_mode", default="fixed_kmesh_for_scan")),
        kspacing_bulk=float(_deep_get(data, "vasp", "kspacing_bulk", default=0.25)),
        kspacing_surface=float(_deep_get(data, "vasp", "kspacing_surface", default=0.25)),
        kspacing_adsorption=float(_deep_get(data, "vasp", "kspacing_adsorption", default=0.25)),
        kspacing_cluster=float(_deep_get(data, "vasp", "kspacing_cluster", default=0.0)),
        scheduler_type=str(_deep_get(data, "scheduler", "type", default="lsf")),
        run_limit_minutes=run_limit,
        default_queue=str(_deep_get(data, "scheduler", "default_queue", default="mem64")),
        default_nodes=max(1, int(_deep_get(data, "scheduler", "default_nodes", default=1))),
        auto_queue_select=bool(_deep_get(data, "scheduler", "auto_queue_select", default=False)),
        dry_run=bool(_deep_get(data, "scheduler", "dry_run", default=True)),
        vasp_module=str(_deep_get(data, "scheduler", "vasp_module", default="vasp/6.5.0")),
        queue_cores=queue_cores,
        queue_host_selectors=queue_host_selectors,
        potcar_priority_suffixes=suffix_tuple,
        vasp_profiles=profiles,
        vacuum_thickness=float(_deep_get(data, "surface", "vacuum_thickness", default=12.0)),
        bottom_surface_z=float(_deep_get(data, "surface", "bottom_surface_z", default=2.0)),
        default_layers=layer_tuple,
        surface_slip_calculator_factory=calculator_factory,
        surface_slip_calculator_kwargs_file=calculator_kwargs_file,
        surface_slip_pre_relax=bool(_deep_get(data, "surface_slip", "calculator", "pre_relax", default=False)),
        surface_slip_registry_grid=max(5, int(_deep_get(data, "surface_slip", "calculator", "registry_grid", default=7))),
        surface_slip_fmax=float(_deep_get(data, "surface_slip", "calculator", "fmax", default=0.05)),
        surface_slip_max_steps=max(1, int(_deep_get(data, "surface_slip", "calculator", "max_steps", default=1000))),
    )


def write_default_config(path: str | Path = "workflow.toml", overwrite: bool = False) -> Path:
    """Write a default workflow.toml template if needed."""
    cfg_path = Path(path)
    if cfg_path.exists() and not overwrite:
        return cfg_path
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    cfg_path.write_text(DEFAULT_CONFIG_TEXT, encoding="utf-8")
    return cfg_path


def _format_toml_value(value: ConfigValue) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    if isinstance(value, list):
        formatted: list[str] = []
        for item in value:
            if isinstance(item, str):
                escaped_item = item.replace("\\", "\\\\").replace('"', '\\"')
                formatted.append(f'"{escaped_item}"')
            else:
                formatted.append(str(int(item)))
        return "[" + ", ".join(formatted) + "]"
    escaped = value.replace("\\", "\\\\").replace('"', '\\"')
    return f'"{escaped}"'


def parse_toml_scalar(value: str) -> str | bool | int | float | list[int]:
    text = value.strip()
    lowered = text.lower()
    if lowered in {"true", ".true.", "yes", "y"}:
        return True
    if lowered in {"false", ".false.", "no", "n"}:
        return False
    try:
        if text.startswith("[") and text.endswith("]"):
            items = [item.strip() for item in text[1:-1].replace(",", " ").split()]
            return [int(item) for item in items]
        if re.fullmatch(r"[+-]?\d+\s+[+-]?\d+\s+[+-]?\d+", text):
            return [int(item) for item in text.split()]
        if re.fullmatch(r"[+-]?\d+", text):
            return int(text)
        if re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text):
            return float(text)
    except ValueError:
        pass
    return text


def update_config_values(path: str | Path, updates: dict[tuple[str, str], ConfigValue]) -> Path:
    """Update selected workflow.toml keys without rewriting unrelated user settings."""
    cfg_path = write_default_config(path, overwrite=False)
    lines = cfg_path.read_text(encoding="utf-8").splitlines()

    def find_section(section: str) -> tuple[int | None, int]:
        start: int | None = None
        end = len(lines)
        pattern = re.compile(r"^\s*\[([^\]]+)\]\s*$")
        for index, line in enumerate(lines):
            match = pattern.match(line)
            if not match:
                continue
            if match.group(1) == section:
                start = index
                end = len(lines)
                continue
            if start is not None:
                end = index
                break
        return start, end

    for (section, key), value in updates.items():
        start, end = find_section(section)
        if start is None:
            if lines and lines[-1].strip():
                lines.append("")
            lines.extend([f"[{section}]", f"{key} = {_format_toml_value(value)}"])
            continue

        key_pattern = re.compile(rf"^(\s*){re.escape(key)}\s*=")
        replaced = False
        for index in range(start + 1, end):
            if key_pattern.match(lines[index]):
                indent = key_pattern.match(lines[index]).group(1)  # type: ignore[union-attr]
                lines[index] = f"{indent}{key} = {_format_toml_value(value)}"
                replaced = True
                break
        if not replaced:
            insert_at = end
            while insert_at > start + 1 and not lines[insert_at - 1].strip():
                insert_at -= 1
            lines.insert(insert_at, f"{key} = {_format_toml_value(value)}")

    cfg_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return cfg_path


def sync_workflow_defaults(path: str | Path = "workflow.toml") -> dict[str, Any]:
    """Update known stale defaults while preserving user-customized values."""
    cfg_path = write_default_config(path, overwrite=False)
    if tomllib is None:
        raise RuntimeError("tomllib is unavailable; use Python 3.11+ or install tomli.")
    with cfg_path.open("rb") as fh:
        data = tomllib.load(fh)

    updates: dict[tuple[str, str], ConfigValue] = {}
    changed: list[str] = []
    preserved: list[str] = []

    def is_old_spacing(value: Any) -> bool:
        try:
            numeric = float(value)
            return any(abs(numeric - old) < 1e-12 for old in (0.20, 0.30))
        except (TypeError, ValueError):
            return False

    vasp = data.get("vasp", {}) if isinstance(data.get("vasp", {}), dict) else {}
    for key in ("kspacing", "kspacing_bulk", "kspacing_surface", "kspacing_adsorption"):
        if key in vasp:
            if is_old_spacing(vasp.get(key)):
                old = float(vasp.get(key))
                updates[("vasp", key)] = 0.25
                changed.append(f"vasp.{key}: {old:.2f} -> 0.25")
            else:
                preserved.append(f"vasp.{key}={vasp.get(key)}")

    if "bulk_scan_kpoints_mode" not in vasp:
        updates[("vasp", "bulk_scan_kpoints_mode")] = "fixed_kmesh_for_scan"
        changed.append("vasp.bulk_scan_kpoints_mode added")

    profiles = vasp.get("profiles", {}) if isinstance(vasp.get("profiles", {}), dict) else {}
    for name, values in sorted(profiles.items()):
        if not isinstance(values, dict):
            continue
        if "kspacing" in values:
            if is_old_spacing(values.get("kspacing")):
                old = float(values.get("kspacing"))
                updates[(f"vasp.profiles.{name}", "kspacing")] = 0.25
                changed.append(f"vasp.profiles.{name}.kspacing: {old:.2f} -> 0.25")
            else:
                preserved.append(f"vasp.profiles.{name}.kspacing={values.get('kspacing')}")

    if updates:
        update_config_values(cfg_path, updates)

    return {
        "path": cfg_path,
        "changed": changed,
        "preserved": preserved,
        "changed_count": len(changed),
    }
