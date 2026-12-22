from __future__ import annotations

import hashlib
import heapq
import importlib
import inspect
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np


@dataclass(frozen=True)
class ExternalCalculatorSpec:
    factory: str
    kwargs_file: Path | None
    kwargs: dict[str, Any]
    identity: dict[str, Any]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _redact(value: Any, key: str = "") -> Any:
    if any(token in key.lower() for token in ("token", "secret", "password", "api_key")):
        return "<redacted>"
    if isinstance(value, dict):
        return {str(k): _redact(v, str(k)) for k, v in value.items()}
    if isinstance(value, list):
        return [_redact(item) for item in value]
    return value


def load_external_calculator_spec(factory: str, kwargs_file: str | Path | None = None) -> ExternalCalculatorSpec:
    """Load a trusted ``module:function`` ASE-calculator factory specification."""

    text = str(factory).strip()
    if ":" not in text:
        raise ValueError("calculator factory must use module:function syntax.")
    module_name, function_name = text.rsplit(":", 1)
    if not module_name or not function_name:
        raise ValueError("calculator factory must use module:function syntax.")
    module = importlib.import_module(module_name)
    callable_factory = getattr(module, function_name, None)
    if not callable(callable_factory):
        raise ValueError(f"Calculator factory is not callable: {text}")
    config_path = Path(kwargs_file).expanduser().resolve() if kwargs_file else None
    kwargs: dict[str, Any] = {}
    if config_path is not None:
        if not config_path.is_file():
            raise FileNotFoundError(f"Calculator kwargs JSON not found: {config_path}")
        loaded = json.loads(config_path.read_text(encoding="utf-8"))
        if not isinstance(loaded, dict):
            raise ValueError("Calculator kwargs JSON must contain one JSON object.")
        kwargs = loaded
    source_file_raw = inspect.getsourcefile(callable_factory)
    source_file = Path(source_file_raw).resolve() if source_file_raw and Path(source_file_raw).is_file() else None
    identity = {
        "factory": text,
        "factory_source": str(source_file) if source_file else None,
        "factory_source_sha256": _sha256(source_file) if source_file else None,
        "kwargs_file": str(config_path) if config_path else None,
        "kwargs_file_sha256": _sha256(config_path) if config_path else None,
        "kwargs_redacted": _redact(kwargs),
    }
    canonical = json.dumps(identity, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    identity["identity_sha256"] = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    return ExternalCalculatorSpec(text, config_path, kwargs, identity)


def create_external_calculator(spec: ExternalCalculatorSpec) -> Any:
    module_name, function_name = spec.factory.rsplit(":", 1)
    factory = getattr(importlib.import_module(module_name), function_name)
    calculator = factory(**spec.kwargs)
    if not hasattr(calculator, "get_potential_energy") or not hasattr(calculator, "get_forces"):
        raise TypeError("Calculator factory did not return an ASE-compatible Calculator.")
    return calculator


def _structure_digest(structure: Any) -> str:
    payload = {
        "lattice": np.asarray(structure.lattice.matrix, dtype=float).round(10).tolist(),
        "species": [site.species_string for site in structure],
        "frac_coords": np.asarray(structure.frac_coords, dtype=float).round(10).tolist(),
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def validate_external_calculator(structure: Any, spec: ExternalCalculatorSpec) -> dict[str, Any]:
    from pymatgen.io.ase import AseAtomsAdaptor

    atoms = AseAtomsAdaptor.get_atoms(structure)
    atoms.pbc = (True, True, False)
    calculator = create_external_calculator(spec)
    atoms.calc = calculator
    energy = float(atoms.get_potential_energy())
    forces = np.asarray(atoms.get_forces(), dtype=float)
    if not math.isfinite(energy) or forces.shape != (len(atoms), 3) or not np.all(np.isfinite(forces)):
        raise ValueError("Calculator returned a non-finite energy or force array.")
    probe = atoms.copy()
    probe.positions[0, 0] += 1.0e-3
    probe.calc = calculator
    probe_energy = float(probe.get_potential_energy())
    probe_forces = np.asarray(probe.get_forces(), dtype=float)
    if not math.isfinite(probe_energy) or not np.all(np.isfinite(probe_forces)):
        raise ValueError("Calculator failed the finite-displacement energy/force probe.")
    return {
        **spec.identity,
        "calculator_class": f"{atoms.calc.__class__.__module__}.{atoms.calc.__class__.__name__}",
        "source_energy_eV": energy,
        "source_max_force_eV_per_A": float(np.max(np.linalg.norm(forces, axis=1))) if len(forces) else 0.0,
        "finite_displacement_energy_eV": probe_energy,
    }


def _energy_for_registry_shift(
    structure: Any,
    top_indices: Sequence[int],
    displacement: np.ndarray,
    calculator: Any,
    relax_normal: bool,
) -> tuple[float, float, int]:
    from pymatgen.io.ase import AseAtomsAdaptor

    atoms = AseAtomsAdaptor.get_atoms(structure)
    atoms.pbc = (True, True, False)
    base = np.asarray(atoms.positions, dtype=float).copy()
    normal = np.cross(np.asarray(atoms.cell[0]), np.asarray(atoms.cell[1]))
    normal /= np.linalg.norm(normal)
    shifted = base.copy()
    shifted[list(top_indices)] += np.asarray(displacement, dtype=float)
    calls = 0

    def energy_at(offset: float) -> float:
        nonlocal calls
        atoms.positions[:] = shifted
        atoms.positions[list(top_indices)] += float(offset) * normal
        atoms.calc = calculator
        value = float(atoms.get_potential_energy())
        calls += 1
        if not math.isfinite(value):
            raise ValueError("Calculator returned a non-finite registry energy.")
        return value

    if relax_normal:
        from scipy.optimize import minimize_scalar

        result = minimize_scalar(
            energy_at,
            method="bounded",
            bounds=(-0.35, 0.35),
            options={"maxiter": 20, "xatol": 0.005},
        )
        energy = float(result.fun)
        offset = float(result.x)
    else:
        offset = 0.0
        energy = energy_at(offset)
    return energy / max(1, len(top_indices)), offset, calls


def sample_registry_energy_surface(
    structure: Any,
    analysis: dict[str, Any],
    spec: ExternalCalculatorSpec,
    *,
    grid: int = 7,
    relax_normal: bool = True,
    cache_path: str | Path | None = None,
) -> dict[str, Any]:
    """Sample the material-specific top-layer/substrate registry energy."""

    if grid < 5 or grid % 2 == 0:
        raise ValueError("registry_grid must be an odd integer >= 5.")
    structure_sha = _structure_digest(structure)
    cache = Path(cache_path) if cache_path else None
    cache_key = {
        "structure_sha256": structure_sha,
        "calculator_identity_sha256": spec.identity["identity_sha256"],
        "grid": int(grid),
        "relax_normal": bool(relax_normal),
    }
    if cache and cache.is_file():
        loaded = json.loads(cache.read_text(encoding="utf-8"))
        if loaded.get("cache_key") == cache_key:
            loaded["cache_reused"] = True
            return loaded
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    top_indices = [int(value) - 1 for value in analysis["top_indices_1based"]]
    coordinates = np.linspace(-0.5, 0.5, grid).tolist()
    energies: list[list[float]] = []
    offsets: list[list[float]] = []
    calls = 0
    calculator = create_external_calculator(spec)
    for alpha in coordinates:
        energy_row: list[float] = []
        offset_row: list[float] = []
        for beta in coordinates:
            energy, offset, count = _energy_for_registry_shift(
                structure,
                top_indices,
                float(alpha) * u + float(beta) * v,
                calculator,
                relax_normal,
            )
            calls += count
            energy_row.append(float(energy))
            offset_row.append(float(offset))
        energies.append(energy_row)
        offsets.append(offset_row)
    minimum = float(np.min(energies))
    payload = {
        "cache_key": cache_key,
        "cache_reused": False,
        "calculator": spec.identity,
        "grid": int(grid),
        "coordinates_uv": coordinates,
        "energy_eV_per_top_atom": energies,
        "energy_relative_eV_per_top_atom": (np.asarray(energies) - minimum).tolist(),
        "optimized_common_normal_offset_A": offsets,
        "energy_call_count": int(calls),
        "relax_normal": bool(relax_normal),
    }
    if cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def registry_paths_for_slips(surface: dict[str, Any], analysis: dict[str, Any]) -> dict[int, list[list[float]]]:
    """Find low-energy 8-neighbour paths on a sampled registry landscape."""

    coordinates = np.asarray(surface["coordinates_uv"], dtype=float)
    energy = np.asarray(surface["energy_relative_eV_per_top_atom"], dtype=float)
    grid = len(coordinates)
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    basis = np.column_stack([u, v])
    start = (int(np.argmin(abs(coordinates))), int(np.argmin(abs(coordinates))))
    paths: dict[int, list[list[float]]] = {}
    for direction, raw_shift in enumerate(analysis["slip_vectors_cart_A"], start=1):
        shift = np.asarray(raw_shift, dtype=float)
        coeff, *_ = np.linalg.lstsq(basis, shift, rcond=None)
        target = (
            int(np.argmin(abs(coordinates - float(coeff[0])))),
            int(np.argmin(abs(coordinates - float(coeff[1])))),
        )
        queue: list[tuple[float, tuple[int, int]]] = [(0.0, start)]
        distance = {start: 0.0}
        previous: dict[tuple[int, int], tuple[int, int]] = {}
        while queue:
            current_cost, node = heapq.heappop(queue)
            if current_cost != distance.get(node) or node == target:
                if node == target:
                    break
                continue
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if not (di or dj):
                        continue
                    neighbor = (node[0] + di, node[1] + dj)
                    if not (0 <= neighbor[0] < grid and 0 <= neighbor[1] < grid):
                        continue
                    landscape = 0.5 * (energy[node] + energy[neighbor])
                    step = math.hypot(float(di), float(dj)) / max(1, grid - 1)
                    new_cost = current_cost + float(landscape) + 1.0e-4 * step
                    if new_cost < distance.get(neighbor, math.inf):
                        distance[neighbor] = new_cost
                        previous[neighbor] = node
                        heapq.heappush(queue, (new_cost, neighbor))
        nodes = [target]
        while nodes[-1] != start:
            if nodes[-1] not in previous:
                nodes = [start, target]
                break
            nodes.append(previous[nodes[-1]])
        nodes.reverse()
        cart = [coordinates[i] * u + coordinates[j] * v for i, j in nodes]
        if not cart or np.linalg.norm(cart[0]) > 1e-8:
            cart.insert(0, np.zeros(3))
        if np.linalg.norm(cart[-1] - shift) > 1e-8:
            cart.append(shift)
        paths[direction] = [np.asarray(value, dtype=float).tolist() for value in cart]
    return paths


def _pymatgen_from_atoms(template: Any, atoms: Any) -> Any:
    from pymatgen.core import Structure

    fractional = np.asarray(atoms.get_scaled_positions(wrap=True), dtype=float)
    return Structure(
        np.asarray(atoms.cell, dtype=float),
        [site.species for site in template],
        fractional,
        coords_are_cartesian=False,
        site_properties={name: list(values) for name, values in template.site_properties.items()},
    )


def _layer_mobile_and_fixed(structure: Any, tolerance_A: float = 0.35) -> tuple[list[int], list[int]]:
    a = np.asarray(structure.lattice.matrix[0], dtype=float)
    b = np.asarray(structure.lattice.matrix[1], dtype=float)
    normal = np.cross(a, b)
    normal /= np.linalg.norm(normal)
    heights = [(float(np.dot(site.coords, normal)), index) for index, site in enumerate(structure)]
    layers: list[list[int]] = []
    means: list[float] = []
    for height, index in sorted(heights):
        if not layers or abs(height - means[-1]) > tolerance_A:
            layers.append([index])
            means.append(height)
        else:
            layers[-1].append(index)
            means[-1] = float(np.mean([np.dot(structure[item].coords, normal) for item in layers[-1]]))
    mobile = sorted(index for layer in layers[-3:] for index in layer)
    fixed = sorted(set(range(len(structure))) - set(mobile))
    return mobile, fixed


def _boundary_local_relaxation_sets(
    structure: Any,
    provenance: Sequence[str],
    analysis: dict[str, Any],
) -> tuple[list[int], list[int], list[int], list[int]]:
    """Return active-wall, core, locally mobile subsurface, and fixed atoms."""

    from ase.geometry import find_mic

    mobile_top3, _ = _layer_mobile_and_fixed(structure)
    shifted = [index for index, label in enumerate(provenance) if label == "shifted_interior"]
    unshifted = [index for index, label in enumerate(provenance) if label == "unshifted_interior"]
    boundary = [
        index for index, label in enumerate(provenance)
        if "boundary" in str(label) and index < len(structure)
    ]
    if not shifted or not unshifted or not boundary:
        raise ValueError("Boundary-local relaxation requires shifted, unshifted, and active-wall atoms.")
    cell = np.asarray(structure.lattice.matrix, dtype=float)
    normal = np.cross(cell[0], cell[1])
    normal /= np.linalg.norm(normal)
    d_nn = float(analysis["d_nn_A"])
    local_subsurface: list[int] = []
    for index in mobile_top3:
        if index in boundary or index in shifted or index in unshifted:
            continue
        nearest = math.inf
        for boundary_index in boundary:
            raw = np.asarray(structure[index].coords) - np.asarray(structure[boundary_index].coords)
            vector, _ = find_mic(raw, cell=cell, pbc=(True, True, False))
            vector = np.asarray(vector, dtype=float)
            vector -= float(np.dot(vector, normal)) * normal
            nearest = min(nearest, float(np.linalg.norm(vector)))
        if nearest <= 2.0 * d_nn + 1e-10:
            local_subsurface.append(index)
    free = set(boundary) | set(local_subsurface)
    cores = set(shifted) | set(unshifted)
    fixed = sorted(set(range(len(structure))) - free - cores)
    return sorted(boundary), sorted(cores), sorted(local_subsurface), fixed


def pre_relax_boundary_candidate(
    structure: Any,
    provenance: Sequence[str],
    analysis: dict[str, Any],
    direction: int,
    spec: ExternalCalculatorSpec,
    workdir: str | Path,
    *,
    fmax: float = 0.05,
    max_steps: int = 1000,
    selective_dynamics: Sequence[Sequence[bool]] | None = None,
    run_full_release: bool = True,
) -> dict[str, Any]:
    """Run constrained fixed-cell ASE relaxation and optional release check."""

    from ase.constraints import FixAtoms, FixCartesian, FixedLine
    from ase.optimize import FIRE
    from pymatgen.io.ase import AseAtomsAdaptor

    target = Path(workdir)
    target.mkdir(parents=True, exist_ok=True)
    atoms = AseAtomsAdaptor.get_atoms(structure)
    atoms.pbc = (True, True, False)
    boundary, cores, local_subsurface, fixed = _boundary_local_relaxation_sets(structure, provenance, analysis)
    fully_fixed = set(fixed)
    partial_constraints: list[Any] = []
    if selective_dynamics is not None:
        if len(selective_dynamics) != len(structure):
            raise ValueError("Selective Dynamics length does not match the pre-relaxation structure.")
        for index, flags in enumerate(selective_dynamics):
            values = tuple(bool(value) for value in flags)
            if not any(values):
                fully_fixed.add(index)
            elif not all(values):
                partial_constraints.append(FixCartesian(index, mask=tuple(not value for value in values)))
    fixed = sorted(fully_fixed)
    shifted = [index for index, label in enumerate(provenance) if label == "shifted_interior"]
    unshifted = [index for index, label in enumerate(provenance) if label == "unshifted_interior"]
    if not shifted or not unshifted:
        raise ValueError("Pre-relaxation requires both shifted and unshifted interior atoms.")
    normal = np.cross(np.asarray(atoms.cell[0]), np.asarray(atoms.cell[1]))
    normal /= np.linalg.norm(normal)

    constrained = atoms.copy()
    constraints: list[Any] = []
    if fixed:
        constraints.append(FixAtoms(indices=fixed))
    constraints.extend(partial_constraints)
    constraints.append(FixedLine(shifted + unshifted, normal))
    constrained.set_constraint(constraints)
    calculator = create_external_calculator(spec)
    constrained.calc = calculator
    optimizer_a = FIRE(
        constrained,
        trajectory=str(target / "constrained.traj"),
        logfile=str(target / "constrained.log"),
    )
    converged_a = bool(optimizer_a.run(fmax=float(fmax), steps=int(max_steps)))
    energy_a = float(constrained.get_potential_energy())
    forces_a = np.asarray(constrained.get_forces(), dtype=float)

    released = constrained.copy()
    _, released_fixed = _layer_mobile_and_fixed(structure)
    released_fixed = sorted(set(released_fixed) | {
        index for index in fixed
        if selective_dynamics is not None and not any(bool(value) for value in selective_dynamics[index])
    })
    converged_b: bool | None = None
    energy_b: float | None = None
    forces_b: np.ndarray | None = None
    if run_full_release:
        # Full-release validation restores the former top-three-layer
        # mobility while preserving original bottom/selective constraints.
        released_constraints: list[Any] = [FixAtoms(indices=released_fixed)] if released_fixed else []
        released_constraints.extend(partial_constraints)
        released.set_constraint(released_constraints)
        released.calc = calculator
        optimizer_b = FIRE(
            released,
            trajectory=str(target / "released.traj"),
            logfile=str(target / "released.log"),
        )
        converged_b = bool(optimizer_b.run(fmax=float(fmax), steps=int(max_steps)))
        energy_b = float(released.get_potential_energy())
        forces_b = np.asarray(released.get_forces(), dtype=float)

    seed_positions = np.asarray(atoms.positions, dtype=float)
    released_positions = np.asarray(released.positions, dtype=float)
    cell = np.asarray(atoms.cell, dtype=float)
    try:
        from ase.geometry import find_mic

        movements, _ = find_mic(released_positions - seed_positions, cell=cell, pbc=(True, True, False))
    except Exception:
        movements = released_positions - seed_positions
    shifted_move = np.mean(movements[shifted], axis=0)
    unshifted_move = np.mean(movements[unshifted], axis=0)
    slip = np.asarray(analysis["slip_vectors_cart_A"][int(direction) - 1], dtype=float)
    remaining = slip + shifted_move - unshifted_move
    remaining_ratio = float(np.dot(remaining, slip) / max(np.dot(slip, slip), 1e-12))
    normal_movements = np.outer(np.dot(movements, normal), normal)
    lateral_movements = movements - normal_movements
    released_core_errors = np.linalg.norm(lateral_movements[shifted + unshifted], axis=1)
    core_limit = 0.05 * float(analysis["d_nn_A"])
    core_max = float(np.max(released_core_errors)) if len(released_core_errors) else 0.0
    core_rms = float(math.sqrt(np.mean(np.square(released_core_errors)))) if len(released_core_errors) else 0.0
    core_distorted = bool(core_max > core_limit + 1e-10) if run_full_release else None
    registry_preserved = bool(0.80 <= remaining_ratio <= 1.20 and not core_distorted) if run_full_release else None
    domain_collapsed = bool(remaining_ratio < 0.80) if run_full_release else None
    return {
        "constrained_structure": _pymatgen_from_atoms(structure, constrained),
        "released_structure": _pymatgen_from_atoms(structure, released),
        "constrained_converged": converged_a,
        "released_converged": converged_b,
        "constrained_energy_eV": energy_a,
        "released_energy_eV": energy_b,
        "constrained_max_force_eV_per_A": float(np.max(np.linalg.norm(forces_a, axis=1))),
        "released_max_force_eV_per_A": (
            float(np.max(np.linalg.norm(forces_b, axis=1))) if forces_b is not None else None
        ),
        "domain_remaining_disregistry_ratio": remaining_ratio if run_full_release else None,
        "domain_collapsed": domain_collapsed,
        "registry_preserved": registry_preserved,
        "core_distorted": core_distorted,
        "released_core_max_lateral_displacement_A": core_max,
        "released_core_rms_lateral_displacement_A": core_rms,
        "released_core_distortion_limit_A": core_limit,
        "fixed_indices_1based": [index + 1 for index in fixed],
        "released_fixed_indices_1based": [index + 1 for index in released_fixed],
        "active_boundary_indices_1based": [index + 1 for index in boundary],
        "locally_mobile_subsurface_indices_1based": [index + 1 for index in local_subsurface],
        "core_indices_1based": [index + 1 for index in cores],
        "stage_a_core_constraint": "shifted/unshifted cores may move only along the surface normal",
        "stage_b_core_constraint": "full-release validation; only bottom/original fixed atoms remain fixed",
        "calculator": spec.identity,
        "fmax_eV_per_A": float(fmax),
        "max_steps": int(max_steps),
        "full_release_performed": bool(run_full_release),
        "trajectory_files": {
            "constrained": str(target / "constrained.traj"),
            "released": str(target / "released.traj") if run_full_release else None,
        },
    }
