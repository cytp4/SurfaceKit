from __future__ import annotations

import json
import math
import re
import shutil
from importlib import resources
from pathlib import Path

from .config import DEFAULT_PBE_POTCAR_ROOT, WorkflowConfig
from .scheduler import resolve_lsf_resources

KPOINTS_PROFILE_KEYS = {"KPOINTS_MODE", "KSPACING", "VACUUM_AXIS", "KMESH"}
SEMICONDUCTOR_RELAX_LN_TARGET = 15.0
METAL_RELAX_LN_TARGET = 25.0
SEMICONDUCTOR_RELAX_KSPACING = 2.0 * math.pi / SEMICONDUCTOR_RELAX_LN_TARGET
METAL_RELAX_KSPACING = 2.0 * math.pi / METAL_RELAX_LN_TARGET
DEFAULT_RELAX_KSPACING = 0.25
KSPACING_CONVENTION = "reciprocal vectors include 2pi"
VACUUM_MIN_GAP_A = 5.0
VACUUM_DOMINANCE_A = 1.0


def effective_potcar_root(config: WorkflowConfig) -> Path:
    if config.potcar_family.upper() == "LDA":
        return config.potcar_lda_root
    if config.potcar_pbe_root == DEFAULT_PBE_POTCAR_ROOT and config.potcar_root != DEFAULT_PBE_POTCAR_ROOT:
        return config.potcar_root
    return config.potcar_pbe_root


def load_pbe_recommended_potcars() -> dict[str, str]:
    with resources.files("surface_workflow.data").joinpath("pbe_potcar_recommended_64.json").open(
        "r", encoding="utf-8"
    ) as handle:
        raw = json.load(handle)
    return {str(k): str(v) for k, v in raw.items() if not str(k).startswith("_")}


def choose_potcar_folder(element: str, config: WorkflowConfig, user_map: dict[str, str] | None = None) -> str:
    mapping = user_map or {}
    root = effective_potcar_root(config)
    if element in mapping:
        return mapping[element]

    if config.potcar_family.upper() == "PBE" and config.potcar_pbe_policy == "vasp_recommended_64":
        recommended = load_pbe_recommended_potcars().get(element)
        if recommended is None:
            if not config.potcar_allow_fallback:
                raise FileNotFoundError(f"No VASP recommended PBE POTCAR mapping is defined for element {element}")
        else:
            if (root / recommended / "POTCAR").is_file():
                return recommended
            if not config.potcar_allow_fallback:
                raise FileNotFoundError(
                    f"Recommended PBE POTCAR for {element} is {recommended}, but {root / recommended / 'POTCAR'} was not found"
                )

    for suffix in config.potcar_priority_suffixes:
        folder = f"{element}{suffix}"
        if (root / folder / "POTCAR").is_file():
            return folder
    raise FileNotFoundError(f"No POTCAR folder found for element {element} under {root}")


def read_poscar_elements(poscar_path: str | Path) -> list[str]:
    lines = Path(poscar_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 6:
        raise ValueError(f"POSCAR is too short: {poscar_path}")
    tokens = lines[5].split()
    if tokens and all(tok.isalpha() for tok in tokens):
        return tokens
    title_tokens = lines[0].replace("_", " ").split()
    guessed = [tok for tok in title_tokens if tok and tok[0].isalpha()]
    if guessed:
        return guessed
    raise ValueError(f"Cannot determine element order from POSCAR: {poscar_path}")


def build_potcar(workdir: str | Path, poscar_path: str | Path, config: WorkflowConfig) -> Path:
    out = Path(workdir) / "POTCAR"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("wb") as sink:
        for element in read_poscar_elements(poscar_path):
            folder = choose_potcar_folder(element, config)
            source = effective_potcar_root(config) / folder / "POTCAR"
            with source.open("rb") as src:
                shutil.copyfileobj(src, sink)
    return out


def read_potcar_enmax(path: str | Path) -> float:
    """Read ENMAX from a VASP POTCAR file."""
    potcar = Path(path)
    text = potcar.read_text(encoding="utf-8", errors="ignore")
    match = re.search(r"\bENMAX\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)", text)
    if not match:
        raise ValueError(f"ENMAX was not found in POTCAR: {potcar}")
    return float(match.group(1))


def round_encut(enmax: float, round_step: int = 50, encut_min: int = 0) -> int:
    step = max(1, int(round_step))
    rounded = int(math.ceil(float(enmax) / step) * step)
    return max(int(encut_min), rounded)


def potcar_enmax_rows(poscar_path: str | Path, config: WorkflowConfig) -> list[dict[str, object]]:
    root = effective_potcar_root(config)
    rows: list[dict[str, object]] = []
    for element in read_poscar_elements(poscar_path):
        folder = choose_potcar_folder(element, config)
        path = root / folder / "POTCAR"
        rows.append(
            {
                "element": element,
                "folder": folder,
                "potcar": str(path),
                "enmax": read_potcar_enmax(path),
            }
        )
    return rows


def compute_encut_from_potcars(poscar_path: str | Path, config: WorkflowConfig, round_step: int | None = None) -> int:
    rows = potcar_enmax_rows(poscar_path, config)
    if not rows:
        raise ValueError(f"No elements were found in POSCAR: {poscar_path}")
    enmax = max(float(row["enmax"]) for row in rows)
    return round_encut(enmax, round_step or config.encut_round_step, config.encut_min)


def format_incar_value(value: str | int | float | bool) -> str:
    if isinstance(value, bool):
        return ".TRUE." if value else ".FALSE."
    return str(value)


def incar_values_for_profile(
    config: WorkflowConfig,
    profile: str = "bulk_relax_isif2",
    extra: dict[str, str | int | float | bool] | None = None,
) -> dict[str, str | int | float | bool]:
    if profile not in config.vasp_profiles:
        available = ", ".join(sorted(config.vasp_profiles)) or "(none)"
        raise KeyError(f"VASP INCAR profile '{profile}' is not defined. Available profiles: {available}")
    values: dict[str, str | int | float | bool] = {"SYSTEM": "surface-workflow"}
    values.update(
        {
            key.upper(): value
            for key, value in config.vasp_profiles[profile].items()
            if key.upper() not in KPOINTS_PROFILE_KEYS and isinstance(value, (str, int, float, bool))
        }
    )
    values.update({key.upper(): value for key, value in (extra or {}).items()})
    return values


def _is_auto_encut(value: object) -> bool:
    return value is None or (isinstance(value, str) and value.strip().lower() in {"auto", "auto_enmax"})


def resolve_incar_values_for_poscar(
    config: WorkflowConfig,
    poscar_path: str | Path | None,
    profile: str = "bulk_relax_isif2",
    extra: dict[str, str | int | float | bool] | None = None,
) -> dict[str, str | int | float | bool]:
    values = incar_values_for_profile(config, profile=profile, extra=extra)
    encut_value = values.get("ENCUT")
    if _is_auto_encut(encut_value):
        if config.encut_mode.lower() == "auto_enmax":
            if poscar_path is None:
                raise ValueError("Automatic ENCUT requires a POSCAR path so POTCAR ENMAX values can be read.")
            values["ENCUT"] = compute_encut_from_potcars(poscar_path, config)
        else:
            values["ENCUT"] = config.encut
    elif isinstance(encut_value, str):
        try:
            values["ENCUT"] = int(float(encut_value))
        except ValueError:
            raise ValueError(f"Unsupported ENCUT value in profile {profile}: {encut_value}") from None
    return values


def write_incar(
    workdir: str | Path,
    config: WorkflowConfig,
    extra: dict[str, str | int | float | bool] | None = None,
    profile: str = "bulk_relax_isif2",
    overwrite: bool = True,
    poscar_path: str | Path | None = None,
) -> Path:
    out = Path(workdir) / "INCAR"
    if out.exists() and not overwrite:
        return out
    values = resolve_incar_values_for_poscar(config, poscar_path, profile=profile, extra=extra)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(f"{key} = {format_incar_value(value)}\n" for key, value in values.items()), encoding="utf-8")
    return out


def _profile_values(config: WorkflowConfig, profile: str) -> dict[str, object]:
    return {key.lower(): value for key, value in config.vasp_profiles.get(profile, {}).items()}


def infer_kpoints_mode(profile: str, config: WorkflowConfig | None = None) -> str:
    if config is not None:
        configured = str(_profile_values(config, profile).get("kpoints_mode", "")).strip().lower()
        if configured and configured != "auto":
            return configured
    name = profile.lower()
    if "cluster" in name:
        return "gamma"
    if "surface" in name or "adsorption" in name:
        return "surface"
    return "bulk"


def _read_poscar_structure(poscar_path: str | Path) -> object:
    try:
        from pymatgen.core import Structure
    except ModuleNotFoundError as exc:
        raise RuntimeError("pymatgen is required to generate automatic KPOINTS from POSCAR lattice.") from exc
    return Structure.from_file(str(poscar_path))


def estimate_kmesh_for_structure(structure: object, kspacing: float) -> tuple[int, int, int]:
    """Estimate a Gamma-centered mesh from physical reciprocal vectors containing 2*pi."""
    if float(kspacing) <= 0:
        return (1, 1, 1)
    rec_lengths = structure.lattice.reciprocal_lattice.abc
    return tuple(max(1, int(math.ceil(float(length) / float(kspacing)))) for length in rec_lengths)  # type: ignore[return-value]


def estimate_kmesh_from_reciprocal_lattice(poscar_path: str | Path, kspacing: float) -> tuple[int, int, int]:
    structure = _read_poscar_structure(poscar_path)
    return estimate_kmesh_for_structure(structure, kspacing)


def _parse_axis_index(value: object) -> int:
    text = str(value).strip().lower()
    aliases = {"a": 0, "x": 0, "0": 0, "1": 0, "b": 1, "y": 1, "2": 1, "c": 2, "z": 2, "3": 2}
    if text not in aliases:
        raise ValueError(f"Unknown vacuum_axis value: {value}")
    return aliases[text]


def analyze_vacuum_axis_for_structure(
    structure: object,
    min_gap_A: float = VACUUM_MIN_GAP_A,
    dominance_A: float = VACUUM_DOMINANCE_A,
) -> dict[str, object]:
    """Detect one vacuum axis from the largest periodic atomic-coordinate gap.

    Fractional-coordinate gaps are converted to Angstrom with the perpendicular
    repeat height, 1/|b_i|, where b_i is the crystallographic reciprocal vector
    (without 2*pi).  This geometric conversion is independent of the physical
    reciprocal-vector convention used to generate KPOINTS.
    """
    sites = list(structure)  # type: ignore[arg-type]
    if not sites:
        raise ValueError("Vacuum-axis detection requires a structure containing at least one atom.")
    reciprocal_crystallographic = structure.lattice.reciprocal_lattice_crystallographic.abc
    gaps: list[float] = []
    for axis in range(3):
        coords = sorted(float(site.frac_coords[axis]) % 1.0 for site in sites)
        fractional_gaps = [coords[index + 1] - coords[index] for index in range(len(coords) - 1)]
        fractional_gaps.append(coords[0] + 1.0 - coords[-1])
        perpendicular_height = 1.0 / max(float(reciprocal_crystallographic[axis]), 1e-12)
        gaps.append(max(fractional_gaps) * perpendicular_height)

    ranked = sorted(range(3), key=lambda index: gaps[index], reverse=True)
    axis = ranked[0]
    second = ranked[1]
    gap_text = ", ".join(f"{'abc'[index]}={gaps[index]:.3f} A" for index in range(3))
    if gaps[axis] < float(min_gap_A):
        raise ValueError(
            f"No vacuum direction has a periodic atomic gap >= {float(min_gap_A):.3f} A "
            f"(detected gaps: {gap_text})."
        )
    if gaps[axis] - gaps[second] < float(dominance_A):
        raise ValueError(
            f"Vacuum direction is not unique: the largest gap must exceed the second-largest by "
            f">= {float(dominance_A):.3f} A (detected gaps: {gap_text})."
        )
    return {
        "vacuum_axis": axis,
        "vacuum_axis_name": "abc"[axis],
        "vacuum_gap_A": gaps[axis],
        "vacuum_gap_by_axis_A": {"abc"[index]: gaps[index] for index in range(3)},
    }


def validate_vacuum_axis_for_structure(structure: object, expected_vacuum_axis: object) -> dict[str, object]:
    expected = _parse_axis_index(expected_vacuum_axis)
    result = analyze_vacuum_axis_for_structure(structure)
    actual = int(result["vacuum_axis"])
    if actual != expected:
        gaps = result["vacuum_gap_by_axis_A"]
        gap_text = ", ".join(f"{axis}={float(gaps[axis]):.3f} A" for axis in "abc")  # type: ignore[index]
        raise ValueError(
            f"Expected vacuum along {'abc'[expected]}, but POSCAR geometry identifies {'abc'[actual]} "
            f"(detected gaps: {gap_text})."
        )
    return result


def analyze_vacuum_axis(poscar_path: str | Path) -> dict[str, object]:
    return analyze_vacuum_axis_for_structure(_read_poscar_structure(poscar_path))


def detect_vacuum_axis(poscar_path: str | Path) -> int:
    """Return the uniquely detected vacuum axis (backward-compatible integer API)."""
    return int(analyze_vacuum_axis(poscar_path)["vacuum_axis"])


def _resolve_vacuum_axis(
    poscar_path: str | Path,
    configured_axis: object = "auto",
    expected_vacuum_axis: object | None = None,
) -> dict[str, object]:
    structure = _read_poscar_structure(poscar_path)
    geometry = analyze_vacuum_axis_for_structure(structure)
    actual = int(geometry["vacuum_axis"])
    configured_text = str(configured_axis).strip().lower()
    if configured_text not in {"", "auto"}:
        configured = _parse_axis_index(configured_axis)
        if configured != actual:
            raise ValueError(
                f"Configured vacuum_axis={'abc'[configured]} does not match the POSCAR geometry "
                f"(detected {'abc'[actual]})."
            )
    if expected_vacuum_axis is not None:
        expected = _parse_axis_index(expected_vacuum_axis)
        if expected != actual:
            validate_vacuum_axis_for_structure(structure, expected_vacuum_axis)
        if configured_text not in {"", "auto"} and _parse_axis_index(configured_axis) != expected:
            raise ValueError(
                f"Configured vacuum_axis={configured_axis} conflicts with expected vacuum_axis={'abc'[expected]}."
            )
        source = "expected"
    elif configured_text not in {"", "auto"}:
        source = "profile"
    else:
        source = "geometry_auto"
    geometry["vacuum_axis_source"] = source
    return geometry


def _profile_kspacing(config: WorkflowConfig, profile: str, mode: str, override: float | None) -> float:
    if override is not None:
        return float(override)
    values = _profile_values(config, profile)
    if "kspacing" in values:
        return float(values["kspacing"])
    if mode == "surface":
        return config.kspacing_adsorption if "adsorption" in profile.lower() else config.kspacing_surface
    if mode == "gamma":
        return config.kspacing_cluster
    return config.kspacing_bulk


def resolve_kmesh_for_poscar(
    poscar_path: str | Path,
    config: WorkflowConfig,
    profile: str = "bulk_relax_isif2",
    kspacing_override: float | None = None,
    expected_vacuum_axis: object | None = None,
) -> dict[str, object]:
    values = _profile_values(config, profile)
    mode = infer_kpoints_mode(profile, config)
    if mode == "manual":
        raw = values.get("kmesh")
        if not isinstance(raw, list) or len(raw) != 3:
            raise ValueError(f"profile {profile} uses kpoints_mode='manual' but does not define kmesh = [kx, ky, kz]")
        requested_kmesh = tuple(int(item) for item in raw)
        kmesh = tuple(max(1, value) for value in requested_kmesh)
        surface_context = expected_vacuum_axis is not None or "surface" in profile.lower() or "adsorption" in profile.lower()
        if surface_context:
            vacuum = _resolve_vacuum_axis(poscar_path, values.get("vacuum_axis", "auto"), expected_vacuum_axis)
            vacuum_axis = int(vacuum["vacuum_axis"])
            if requested_kmesh[vacuum_axis] != 1:
                raise ValueError(
                    f"Manual KPOINTS mesh {requested_kmesh} must use k=1 along the detected vacuum axis "
                    f"{'abc'[vacuum_axis]}."
                )
            return {"mode": mode, "kspacing": None, "kmesh": kmesh, **vacuum}
        return {
            "mode": mode,
            "kspacing": None,
            "vacuum_axis": None,
            "vacuum_gap_A": None,
            "vacuum_gap_by_axis_A": {},
            "vacuum_axis_source": None,
            "kmesh": kmesh,
        }
    if mode == "gamma":
        return {
            "mode": mode,
            "kspacing": 0.0,
            "vacuum_axis": None,
            "vacuum_gap_A": None,
            "vacuum_gap_by_axis_A": {},
            "vacuum_axis_source": None,
            "kmesh": (1, 1, 1),
        }
    spacing = _profile_kspacing(config, profile, mode, kspacing_override)
    kmesh = list(estimate_kmesh_from_reciprocal_lattice(poscar_path, spacing))
    vacuum: dict[str, object] = {
        "vacuum_axis": None,
        "vacuum_gap_A": None,
        "vacuum_gap_by_axis_A": {},
        "vacuum_axis_source": None,
    }
    if mode == "surface":
        vacuum = _resolve_vacuum_axis(poscar_path, values.get("vacuum_axis", "auto"), expected_vacuum_axis)
        vacuum_axis = int(vacuum["vacuum_axis"])
        kmesh[vacuum_axis] = 1
    elif mode != "bulk":
        raise ValueError(f"Unknown kpoints_mode for profile {profile}: {mode}")
    return {"mode": mode, "kspacing": spacing, "kmesh": tuple(kmesh), **vacuum}


def format_kpoints_text(kmesh: tuple[int, int, int], mode: str, kspacing: float | None = None, vacuum_axis: int | None = None) -> str:
    title = f"SiMatKit {mode} KPOINTS"
    if kspacing is not None:
        title += f", kspacing={kspacing:.3f} A^-1 ({KSPACING_CONVENTION})"
    if vacuum_axis is not None:
        title += f", vacuum_axis={'abc'[vacuum_axis]}"
    return "\n".join([title, "0", "Gamma", f"{kmesh[0]} {kmesh[1]} {kmesh[2]}", "0 0 0", ""])


def normalize_kmesh(kmesh: tuple[int, int, int] | list[int]) -> tuple[int, int, int]:
    if len(kmesh) != 3:
        raise ValueError("KPOINTS kmesh must contain exactly 3 positive integers.")
    values = tuple(max(1, int(item)) for item in kmesh)
    if any(value < 1 for value in values):
        raise ValueError("KPOINTS kmesh values must be positive integers.")
    return values


def write_fixed_kpoints(
    workdir: str | Path,
    kmesh: tuple[int, int, int] | list[int],
    title: str = "SiMatKit fixed bulk-scan KPOINTS",
    overwrite: bool = True,
) -> Path:
    out = Path(workdir) / "KPOINTS"
    if out.exists() and not overwrite:
        return out
    mesh = normalize_kmesh(kmesh)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join([title, "0", "Gamma", f"{mesh[0]} {mesh[1]} {mesh[2]}", "0 0 0", ""]), encoding="utf-8")
    return out


def write_kpoints(
    workdir: str | Path,
    config: WorkflowConfig,
    poscar_path: str | Path,
    profile: str = "bulk_relax_isif2",
    kspacing: float | None = None,
    fixed_kmesh: tuple[int, int, int] | list[int] | None = None,
    overwrite: bool = True,
    expected_vacuum_axis: object | None = None,
) -> Path:
    out = Path(workdir) / "KPOINTS"
    if out.exists() and not overwrite:
        return out
    if fixed_kmesh is not None:
        requested_mesh = tuple(int(item) for item in fixed_kmesh)
        mesh = normalize_kmesh(fixed_kmesh)
        if expected_vacuum_axis is not None:
            vacuum = _resolve_vacuum_axis(poscar_path, "auto", expected_vacuum_axis)
            axis = int(vacuum["vacuum_axis"])
            if requested_mesh[axis] != 1:
                raise ValueError(
                    f"Fixed KPOINTS mesh {requested_mesh} must use k=1 along vacuum axis {'abc'[axis]}."
                )
        title = "SiMatKit fixed bulk-scan KPOINTS"
        if kspacing is not None:
            title += f", source kspacing={float(kspacing):.3f} A^-1 ({KSPACING_CONVENTION})"
        return write_fixed_kpoints(workdir, mesh, title=title, overwrite=overwrite)
    resolved = resolve_kmesh_for_poscar(
        poscar_path,
        config,
        profile=profile,
        kspacing_override=kspacing,
        expected_vacuum_axis=expected_vacuum_axis,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        format_kpoints_text(
            resolved["kmesh"],  # type: ignore[arg-type]
            str(resolved["mode"]),
            resolved["kspacing"] if isinstance(resolved["kspacing"], float) else None,
            resolved["vacuum_axis"] if isinstance(resolved["vacuum_axis"], int) else None,
        ),
        encoding="utf-8",
    )
    return out


def inspect_kpoints_gamma_only(path: str | Path) -> dict[str, object]:
    """Classify whether a VASP KPOINTS file represents only the Gamma point."""
    kpoints = Path(path)
    if not kpoints.is_file():
        return {"is_gamma_only": None, "reason": f"KPOINTS not found: {kpoints}"}
    try:
        lines = [line.strip() for line in kpoints.read_text(encoding="utf-8", errors="replace").splitlines() if line.strip()]
        if len(lines) < 4:
            raise ValueError("KPOINTS must contain at least four non-empty lines")
        count = int(lines[1].split()[0])
        mode = lines[2].strip().lower()
        if mode.startswith("l"):
            return {"is_gamma_only": None, "reason": "Line-mode KPOINTS cannot be classified as a single Gamma point."}
        if count <= 0:
            mesh_tokens = lines[3].split()
            if len(mesh_tokens) < 3:
                raise ValueError("automatic KPOINTS mesh is incomplete")
            mesh = tuple(int(mesh_tokens[index]) for index in range(3))
            shift = (0.0, 0.0, 0.0)
            if len(lines) >= 5:
                shift_tokens = lines[4].split()
                if len(shift_tokens) < 3:
                    raise ValueError("automatic KPOINTS shift is incomplete")
                shift = tuple(float(shift_tokens[index]) for index in range(3))
            is_gamma = mesh == (1, 1, 1) and all(abs(value) <= 1e-12 for value in shift)
            reason = f"automatic mesh={mesh[0]}x{mesh[1]}x{mesh[2]}, shift={shift}"
            return {"is_gamma_only": is_gamma, "reason": reason, "mesh": mesh, "shift": shift}

        if count != 1:
            return {"is_gamma_only": False, "reason": f"explicit KPOINTS contains {count} points"}
        point_tokens = lines[3].split()
        if len(point_tokens) < 3:
            raise ValueError("explicit KPOINTS point is incomplete")
        point = tuple(float(point_tokens[index]) for index in range(3))
        is_gamma = all(abs(value) <= 1e-12 for value in point)
        return {"is_gamma_only": is_gamma, "reason": f"single explicit point={point}", "point": point}
    except (OSError, ValueError, IndexError) as exc:
        return {"is_gamma_only": None, "reason": f"Could not parse KPOINTS: {exc}"}


def default_vasp_executable(workdir: str | Path) -> tuple[str, dict[str, object]]:
    inspection = inspect_kpoints_gamma_only(Path(workdir) / "KPOINTS")
    executable = "vasp_gam" if inspection.get("is_gamma_only") is True else "vasp_std"
    return executable, inspection


def _validate_lsf_token(value: str, label: str) -> str:
    token = value.strip()
    if not token or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+/-]*", token) is None:
        raise ValueError(f"Invalid {label}: {value!r}")
    return token


def write_lsf_script(
    workdir: str | Path,
    config: WorkflowConfig,
    queue: str | None = None,
    nodes: int | float | None = None,
    vasp_command: str | None = None,
    vasp_module: str | None = None,
    vasp_executable: str | None = None,
    *,
    cores: int | None = None,
) -> Path:
    resources = resolve_lsf_resources(config, queue, nodes, cores=cores)
    workdir_path = Path(workdir)
    module_name = _validate_lsf_token(vasp_module or config.vasp_module, "VASP module")
    limit = config.run_limit_minutes
    if limit is not None and (type(limit) is not int or limit < 1):
        raise ValueError("LSF 运行时限必须为正整数分钟。")
    if vasp_command is None:
        executable = vasp_executable or default_vasp_executable(workdir_path)[0]
        executable = _validate_lsf_token(executable, "VASP executable")
        command = f"mpirun -np $NP {executable} > cal.out"
    else:
        command = vasp_command
    out = workdir_path / "vasp.lsf"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        "\n".join(
            [
                "#!/bin/sh",
                f"#BSUB -q {resources.queue}",
                f"#BSUB -n {resources.total_cores}",
                *([f"#BSUB -W {limit}"] if limit is not None else []),
                "#BSUB -e %J.err",
                "#BSUB -o %J.out",
                f'#BSUB -R "span[ptile={resources.ptile}]"',
                "hostfile=`echo $LSB_DJOB_HOSTFILE`",
                "NP=`cat $hostfile | wc -l`",
                "cd $LS_SUBCWD",
                "",
                f"module load {module_name}",
                command,
                "",
            ]
        ),
        encoding="utf-8",
    )
    return out


def vasp_package_preview(
    workdir: str | Path,
    poscar_path: str | Path,
    config: WorkflowConfig,
    profile: str = "bulk_relax_isif2",
    queue: str | None = None,
    nodes: int | float | None = None,
    prepare_potcar: bool = True,
    vasp_command: str = "mpirun vasp_std",
    expected_vacuum_axis: object | None = None,
    kspacing: float | None = None,
    *,
    cores: int | None = None,
) -> dict[str, object]:
    workdir_path = Path(workdir)
    poscar = Path(poscar_path)
    elements = read_poscar_elements(poscar)
    resources = resolve_lsf_resources(config, queue, nodes, cores=cores)
    potcar_folders: list[str] = []
    potcar_enmax: list[dict[str, object]] = []
    potcar_errors: list[str] = []
    if prepare_potcar:
        for element in elements:
            try:
                folder = choose_potcar_folder(element, config)
                potcar_folders.append(folder)
                potcar_path = effective_potcar_root(config) / folder / "POTCAR"
                potcar_enmax.append(
                    {
                        "element": element,
                        "folder": folder,
                        "potcar": str(potcar_path),
                        "enmax": read_potcar_enmax(potcar_path),
                    }
                )
            except Exception as exc:
                potcar_errors.append(f"{element}: {exc}")
    try:
        incar = resolve_incar_values_for_poscar(config, poscar, profile=profile)
    except Exception as exc:
        incar = incar_values_for_profile(config, profile=profile)
        potcar_errors.append(f"ENCUT: {exc}")
    kpoints_errors: list[str] = []
    try:
        kpoints = resolve_kmesh_for_poscar(
            poscar,
            config,
            profile=profile,
            kspacing_override=kspacing,
            expected_vacuum_axis=expected_vacuum_axis,
        )
        kpoints_text = format_kpoints_text(
            kpoints["kmesh"],  # type: ignore[arg-type]
            str(kpoints["mode"]),
            kpoints["kspacing"] if isinstance(kpoints["kspacing"], float) else None,
            kpoints["vacuum_axis"] if isinstance(kpoints["vacuum_axis"], int) else None,
        )
    except Exception as exc:
        kpoints = {
            "mode": infer_kpoints_mode(profile, config),
            "kspacing": None,
            "vacuum_axis": None,
            "vacuum_gap_A": None,
            "vacuum_gap_by_axis_A": {},
            "vacuum_axis_source": None,
            "kmesh": (),
        }
        kpoints_text = ""
        kpoints_errors.append(str(exc))
    return {
        "workdir": str(workdir_path),
        "poscar": str(poscar),
        "profile": profile,
        "incar": incar,
        "kpoints_mode": kpoints["mode"],
        "kspacing": kpoints["kspacing"],
        "vacuum_axis": kpoints["vacuum_axis"],
        "vacuum_gap_A": kpoints["vacuum_gap_A"],
        "vacuum_gap_by_axis_A": kpoints["vacuum_gap_by_axis_A"],
        "vacuum_axis_source": kpoints["vacuum_axis_source"],
        "kmesh": kpoints["kmesh"],
        "kpoints_file_preview": kpoints_text,
        "kpoints_errors": kpoints_errors,
        "queue": resources.queue,
        "nodes": resources.nodes,
        "cores_per_node": resources.cores_per_node,
        "total_cores": resources.total_cores,
        "ptile": resources.ptile,
        "prepare_potcar": prepare_potcar,
        "vasp_command": vasp_command,
        "elements": elements,
        "potcar_folders": potcar_folders,
        "potcar_enmax": potcar_enmax,
        "encut_mode": config.encut_mode,
        "encut_round_step": config.encut_round_step,
        "encut_min": config.encut_min,
        "potcar_errors": potcar_errors,
    }


def prepare_vasp_package(
    workdir: str | Path,
    poscar_path: str | Path,
    config: WorkflowConfig,
    profile: str = "bulk_relax_isif2",
    queue: str | None = None,
    nodes: int | float | None = None,
    overwrite: bool = False,
    prepare_potcar: bool = True,
    kspacing: float | None = None,
    fixed_kmesh: tuple[int, int, int] | list[int] | None = None,
    incar_extra: dict[str, str | int | float | bool] | None = None,
    prepare_lsf: bool = True,
    refresh_lsf: bool = True,
    vasp_command: str | None = None,
    expected_vacuum_axis: object | None = None,
    *,
    cores: int | None = None,
) -> dict[str, str]:
    workdir_path = Path(workdir)
    poscar = Path(poscar_path)
    workdir_path.mkdir(parents=True, exist_ok=True)
    written: dict[str, str] = {}
    for name, writer in (
        ("INCAR", lambda: write_incar(workdir_path, config, extra=incar_extra, profile=profile, overwrite=overwrite, poscar_path=poscar)),
        (
            "KPOINTS",
            lambda: write_kpoints(
                workdir_path,
                config,
                poscar,
                profile=profile,
                kspacing=kspacing,
                fixed_kmesh=fixed_kmesh,
                overwrite=overwrite,
                expected_vacuum_axis=expected_vacuum_axis,
            ),
        ),
    ):
        target = workdir_path / name
        if overwrite or not target.exists():
            written[name] = str(writer())
        else:
            written[name] = str(target)
    if prepare_potcar:
        target = workdir_path / "POTCAR"
        if overwrite or not target.exists():
            written["POTCAR"] = str(build_potcar(workdir_path, poscar, config))
        else:
            written["POTCAR"] = str(target)
    if prepare_lsf:
        target = workdir_path / "vasp.lsf"
        if refresh_lsf or overwrite or not target.exists():
            written["vasp.lsf"] = str(write_lsf_script(
                workdir_path, config, queue=queue, nodes=nodes, vasp_command=vasp_command, cores=cores,
            ))
        else:
            written["vasp.lsf"] = str(target)
    return written


def copy_poscar(source: str | Path, workdir: str | Path) -> Path:
    out = Path(workdir) / "POSCAR"
    out.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, out)
    return out


def estimate_kmesh_from_lengths(lengths: tuple[float, float, float], spacing: float) -> tuple[int, int, int]:
    """Estimate an orthogonal-cell mesh using reciprocal lengths 2*pi/L."""
    if float(spacing) <= 0:
        return (1, 1, 1)
    return tuple(max(1, int(math.ceil((2.0 * math.pi / max(float(length), 1e-12)) / float(spacing)))) for length in lengths)  # type: ignore[return-value]
