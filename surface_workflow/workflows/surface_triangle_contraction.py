"""Surface 06 paired triangles and historical contraction/slip seed modes.

This is deliberately independent of the local-slip and strain-slip searches.
Every returned accepted structure is only a geometry-screened relaxation seed.
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np

from ..project import Project
from ..summary import write_workflow_json
from ..vasp import prepare_vasp_package
from .surface import resolve_project_path
from .surface_slip import (
    _c3_mapping,
    _c3_orbits,
    _c3_rotation,
    _distance_matrix_2d_pbc,
    _mic_vector,
    _mapped_source_selective_dynamics,
    _periodic_boundary_topology_metrics,
    _select_exact_c3_triangle_sites,
    _source_sha256,
    _top_neighbor_edges,
    _validate_c3_compatible_centers,
    analyze_close_packed_surface,
)


DEFAULT_COMPRESSIONS = (0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25, 0.30)


def _source_geometry_fingerprint(structure: Any) -> str:
    digest = hashlib.sha256()
    digest.update(np.asarray(structure.lattice.matrix, dtype="<f8").round(12).tobytes())
    digest.update(np.asarray(structure.frac_coords, dtype="<f8").round(12).tobytes())
    for site in structure:
        digest.update(site.species_string.encode("utf-8"))
        digest.update(repr(sorted((key, str(value)) for key, value in site.properties.items())).encode("utf-8"))
    return digest.hexdigest()


@dataclass
class SurfaceTriangleContractionCandidate:
    candidate_id: str
    structure: Any
    accepted: bool
    compression_fraction: float
    translation_branch: int
    translation_cart_A: list[float]
    outer_edge_atom_count: int | None
    delta_n: int
    labels: list[str]
    original_to_output_index_1based: dict[str, int | None]
    deleted_orbits_1based: list[list[int]]
    added_orbits_output_1based: list[list[int]]
    metrics: dict[str, Any]

    def as_dict(self) -> dict[str, Any]:
        return {name: value for name, value in vars(self).items() if name != "structure"}


@dataclass
class SurfaceTriangleContractionEnsemble:
    analysis: dict[str, Any]
    parameters: dict[str, Any]
    accepted: list[SurfaceTriangleContractionCandidate] = field(default_factory=list)
    provisional: list[SurfaceTriangleContractionCandidate] = field(default_factory=list)
    attempts: list[dict[str, Any]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "analysis": self.analysis, "parameters": self.parameters,
            "accepted": [item.as_dict() for item in self.accepted],
            "provisional": [item.as_dict() for item in self.provisional],
            "attempts": self.attempts, "warnings": self.warnings,
        }


def _compatible_translations(structure: Any) -> list[np.ndarray]:
    """The two nonzero elements of ker(R-I) on a hexagonal 2D torus."""
    matrix = np.asarray(structure.lattice.matrix, dtype=float)
    basis = matrix[:2].T
    rotation = _c3_rotation(structure)
    rotated = np.column_stack((rotation @ matrix[0], rotation @ matrix[1]))
    integer_rotation = np.linalg.lstsq(basis, rotated, rcond=None)[0]
    if float(np.max(np.abs(integer_rotation - np.rint(integer_rotation)))) > 1.0e-6:
        raise ValueError("The lateral supercell is not invariant under exact 120-degree rotation.")
    operator = np.rint(integer_rotation).astype(int) - np.eye(2, dtype=int)
    if abs(round(float(np.linalg.det(operator)))) != 3:
        raise ValueError("The lateral C3 lattice does not have the expected three fixed-point classes.")
    classes: dict[tuple[float, float], np.ndarray] = {}
    for first, second in itertools.product(range(-2, 3), repeat=2):
        fraction = np.linalg.solve(operator, np.array((first, second), dtype=float))
        key = tuple(float(value) for value in np.round(fraction % 1.0, 8))
        if key == (0.0, 0.0):
            continue
        centered = (fraction + 0.5) % 1.0 - 0.5
        vector = basis @ centered
        previous = classes.get(key)
        if previous is None or np.linalg.norm(vector) < np.linalg.norm(previous) - 1.0e-8:
            classes[key] = vector
    ordered = sorted(classes.values(), key=lambda value: (round(float(np.linalg.norm(value)), 8), tuple(np.round(value, 8))))
    if len(ordered) != 2:
        raise ValueError(f"Expected two nonzero C3-compatible translations, found {len(ordered)}.")
    for vector in ordered:
        residual = np.linalg.lstsq(basis, rotation @ vector - vector, rcond=None)[0]
        if np.max(np.abs(residual - np.rint(residual))) > 1.0e-7:
            raise ValueError("A proposed translation is not C3 compatible under periodic boundaries.")
    return ordered


def _triangle_vertices(structure: Any, coordinates: np.ndarray, local_indices: set[int], center: np.ndarray) -> tuple[int, ...]:
    radial = [(float(np.linalg.norm(_mic_vector(structure, center, coordinates[index]))), index) for index in local_indices]
    farthest = max(value for value, _ in radial)
    vertices = tuple(sorted(index for value, index in radial if abs(value - farthest) < 1.0e-5))
    if len(vertices) != 3:
        raise ValueError(f"The triangular shell has {len(vertices)} vertices instead of three.")
    return vertices


def _make_structure(source: Any, coordinates: np.ndarray, deleted: set[int], additions: list[tuple[Any, np.ndarray]]) -> tuple[Any, dict[str, int | None]]:
    from pymatgen.core import Structure

    lattice = source.lattice
    species = []
    fractional = []
    properties = {name: [] for name in source.site_properties}
    mapping: dict[str, int | None] = {}
    for index, site in enumerate(source):
        if index in deleted:
            mapping[str(index + 1)] = None
            continue
        mapping[str(index + 1)] = len(species) + 1
        species.append(site.species)
        fractional.append(site.frac_coords.copy() if np.array_equal(coordinates[index], site.coords)
                          else lattice.get_fractional_coords(coordinates[index]))
        for name, values in source.site_properties.items():
            properties[name].append(values[index])
    for element, cart in additions:
        species.append(element)
        fractional.append(lattice.get_fractional_coords(cart) % 1.0)
        for name in properties:
            properties[name].append([True, True, True] if name == "selective_dynamics" else None)
    return Structure(lattice, species, fractional, coords_are_cartesian=False, site_properties=properties), mapping


def _contract_top(
    source: Any, top: list[int], center: np.ndarray, mapping: list[int],
    orbits: list[tuple[int, ...]], compression: float,
) -> np.ndarray:
    original = np.asarray(source.cart_coords, dtype=float)
    output = original.copy()
    rotation = _c3_rotation(source)
    scale = 1.0 - compression
    for orbit in orbits:
        first = orbit[0]
        radial = _mic_vector(source, center, original[top[first]])
        if len(orbit) == 1 and np.linalg.norm(radial) > 1.0e-5 and compression > 1.0e-12:
            raise ValueError(
                f"Uniform contraction moves a secondary C3-fixed site (atom {top[first] + 1}) "
                "off its symmetry center; choose another valid center or zero contraction."
            )
        point = center + scale * radial
        current = first
        for _ in orbit:
            output[top[current]] = point
            current = mapping[current]
            point = center + rotation @ (point - center)
    return output


def _radius(element: Any) -> float:
    value = getattr(element, "covalent_radius", None)
    return float(value) if value is not None and np.isfinite(float(value)) else 1.2


def _audit(
    source: Any, candidate: Any, top_source: list[int], second_source: list[int],
    core_source: set[int], outer_source: set[int], original_to_output: dict[str, int | None],
    center: np.ndarray, d_nn: float, source_edges: list[tuple[int, int]],
    original_second_min: float, expected_scale: float,
    expected_core: dict[int, np.ndarray] | None = None,
    corner_source: set[int] | None = None, c3_tolerance: float = 1e-6,
) -> dict[str, Any]:
    top = [int(original_to_output[str(index + 1)]) - 1 for index in top_source if original_to_output[str(index + 1)] is not None]
    top.extend(range(sum(value is not None for value in original_to_output.values()), len(candidate)))
    second = [int(original_to_output[str(index + 1)]) - 1 for index in second_source]
    core = {int(original_to_output[str(index + 1)]) - 1 for index in core_source}
    outer = {int(original_to_output[str(index + 1)]) - 1 for index in outer_source if original_to_output[str(index + 1)] is not None}
    distances = _distance_matrix_2d_pbc(candidate, [candidate[index].coords for index in top])
    np.fill_diagonal(distances, np.inf)
    min_contact = float(np.min(distances))
    short_pairs = []
    for left, right in zip(*np.where(np.triu(distances < 0.75 * d_nn - 1.0e-8, k=1))):
        short_pairs.append((top[int(left)], top[int(right)], float(distances[left, right])))
    between = _distance_matrix_2d_pbc(
        candidate, [candidate[index].coords for index in top], [candidate[index].coords for index in second]
    )
    minimum_second = float(np.min(between))
    radii_top = np.asarray([_radius(candidate[index].specie) for index in top])
    radii_second = np.asarray([_radius(candidate[index].specie) for index in second])
    second_floor = np.maximum(0.75 * original_second_min, 0.80 * (radii_top[:, None] + radii_second[None, :]))
    second_conflicts = np.argwhere(between < second_floor - 1.0e-8)
    internal_ratios: dict[str, list[float]] = {"inner": [], "outer": []}
    for left, right in source_edges:
        left_new = original_to_output[str(left + 1)]
        right_new = original_to_output[str(right + 1)]
        if left_new is None or right_new is None:
            continue
        family = "inner" if left in core_source and right in core_source else "outer" if left in outer_source and right in outer_source else None
        if family is not None:
            original_length = source.get_distance(left, right)
            internal_ratios[family].append(candidate.get_distance(left_new - 1, right_new - 1) / original_length)
    core_perimeter_source = {
        index for left, right in source_edges
        for index, partner in ((left, right), (right, left))
        if index in core_source and partner not in core_source
    }
    if expected_core is not None:
        ids = list(expected_core)
        points = np.asarray([expected_core[i] for i in ids])
        # Atom assignment changes source adjacency. Perimeter must be measured
        # on the actual complete target triangle, not on source atom identities.
        lengths = np.linalg.norm(points[:,None,:]-points[None,:,:], axis=2)
        counts = np.sum((lengths > 1e-7) & (lengths <= expected_scale*d_nn*1.01), axis=1)
        core_perimeter_source = {i for i, count in zip(ids, counts) if count < 6}
    core_boundary_gap = []
    for source_index in sorted(core_perimeter_source):
        index = int(original_to_output[str(source_index + 1)]) - 1
        neighbors = [candidate[j].coords for j in top if j not in core]
        nearest = float(np.min(_distance_matrix_2d_pbc(candidate, [candidate[index].coords], neighbors)))
        core_boundary_gap.append(nearest)
    errors = []
    try:
        c3_map, c3_residual = _c3_mapping(
            candidate, [site.coords for site in candidate], center,
            tolerance_A=c3_tolerance, keys=[site.species_string + repr(sorted((k, str(v)) for k, v in site.properties.items())) for site in candidate],
        )
        if c3_tolerance > 1e-6:
            mutable = {int(original_to_output[str(i+1)])-1 for i in (corner_source or set()) if original_to_output[str(i+1)] is not None}
            rotation = _c3_rotation(candidate)
            for i, j in enumerate(c3_map):
                residual = np.linalg.norm(_mic_vector(candidate, center + rotation @ (candidate[i].coords-center), candidate[j].coords))
                if residual > 1e-6 and (i not in mutable or j not in mutable):
                    errors.append('C3_relaxation_outside_corner_zone')
                    break
    except ValueError as exc:
        c3_residual = math.inf
        errors.append(f"final_C3_mapping: {exc}")
    if short_pairs:
        left, right, value = short_pairs[0]
        errors.append(f"top_short_contact: atoms {left + 1}/{right + 1}, {value:.4f} < {0.75 * d_nn:.4f} A")
    if len(second_conflicts):
        row, column = second_conflicts[0]
        errors.append(
            f"top_second_short_contact: atoms {top[row] + 1}/{second[column] + 1}, "
            f"{between[row, column]:.4f} < {second_floor[row, column]:.4f} A"
        )
    for family, values in internal_ratios.items() if expected_core is None else []:
        if not values:
            errors.append(f"{family}_triangle_has_no_retained_nearest_neighbor_edges")
        elif max(abs(value - expected_scale) for value in values) > 1.0e-5:
            errors.append(f"{family}_triangle_internal_scaling_is_not_uniform")
        if values and max(values) > 1.30 + 1.0e-8:
            errors.append(f"{family}_triangle_long_original_neighbor: {max(values):.4f} > 1.3000 dNN")
    if core_boundary_gap and max(core_boundary_gap) > 1.30 * d_nn + 1.0e-8:
        errors.append(f"inner_triangle_not_connected_to_outer_surface: {max(core_boundary_gap):.4f} > {1.30 * d_nn:.4f} A")
    target_residual = None
    if expected_core is not None:
        target_residual = max(float(np.linalg.norm(_mic_vector(candidate, point, candidate[int(original_to_output[str(i+1)])-1].coords))) for i, point in expected_core.items())
        if target_residual > 1e-6:
            errors.append('inner_target_triangle_deformed_or_registry_lost')
    topology: dict[str, Any] = {}
    try:
        topology = _periodic_boundary_topology_metrics(
            candidate, top, set(top), second, d_nn, 0.75, 1.30,
        )
        if topology["boundary_max_void_radius_ratio"] > 0.85 + 1.0e-8:
            errors.append(
                f"periodic_seam_void: {topology['boundary_max_void_radius_ratio']:.4f} > 0.8500 dNN"
            )
        if topology["boundary_delaunay_max_edge_ratio"] > 1.30 + 1.0e-8:
            errors.append(
                f"periodic_seam_long_connection: {topology['boundary_delaunay_max_edge_ratio']:.4f} > 1.3000 dNN"
            )
        if topology["undercoordinated_boundary_count"]:
            errors.append(
                f"undercoordinated_seam: {topology['undercoordinated_boundary_count']} atoms have fewer than 4 top neighbors"
            )
    except Exception as exc:
        errors.append(f"periodic_seam_topology_failed: {exc}")
    return {
        "valid": not errors, "validation_errors": errors,
        "final_C3_residual_A": float(c3_residual) if math.isfinite(c3_residual) else None,
        "minimum_top_top_A": min_contact, "minimum_top_second_A": minimum_second,
        "top_top_hard_floor_A": 0.75 * d_nn,
        "top_second_hard_floor_min_A": float(np.min(second_floor)),
        "short_pairs_output_indices_1based": [[a + 1, b + 1, value] for a, b, value in short_pairs[:24]],
        "top_second_conflict_count": int(len(second_conflicts)),
        "internal_bond_ratios": {key: {"minimum": min(values, default=None), "maximum": max(values, default=None), "count": len(values)} for key, values in internal_ratios.items()},
        "maximum_inner_to_other_nearest_A": max(core_boundary_gap, default=None),
        "periodic_seam_topology": topology,
        "inner_target_maximum_residual_A": target_residual,
        "symmetry_class": "strict_C3" if c3_residual < 1e-6 else "approximate_corner_C3",
    }


def _diagnostic_rank(item: SurfaceTriangleContractionCandidate) -> tuple[float, ...]:
    metrics = item.metrics
    return (
        len(metrics["validation_errors"]),
        max(0.0, metrics["top_top_hard_floor_A"] - metrics["minimum_top_top_A"]),
        max(0.0, metrics["top_second_hard_floor_min_A"] - metrics["minimum_top_second_A"]),
        abs(item.delta_n), item.compression_fraction, item.translation_branch,
    )


def _legacy_triangle_contraction_candidates(
    structure: Any, *, center_atom: int, edge_atom_count: int,
    orientation: str = "up", compression_fractions: Sequence[float] = DEFAULT_COMPRESSIONS,
    translation_branch: str | int = "auto", max_vertex_edit_atoms: int = 9,
    max_composition_trials: int = 128, layer_tolerance_A: float = 0.35,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
) -> SurfaceTriangleContractionEnsemble:
    """Search exact-C3 nested-triangle contractions; never relaxes atoms or runs VASP."""
    started = time.monotonic()
    if orientation not in {"up", "down"}:
        raise ValueError("orientation must be up or down")
    if int(edge_atom_count) < 3:
        raise ValueError("edge_atom_count must be at least 3")
    if int(max_vertex_edit_atoms) < 0 or int(max_vertex_edit_atoms) > 30:
        raise ValueError("max_vertex_edit_atoms must be in 0..30")
    if int(max_composition_trials) < 1:
        raise ValueError("max_composition_trials must be positive")
    compressions = tuple(dict.fromkeys(float(value) for value in compression_fractions))
    if not compressions or any(not np.isfinite(value) or not 0.0 <= value <= 0.30 for value in compressions):
        raise ValueError("compression_fractions must contain finite values in 0..0.30")
    analysis = analyze_close_packed_surface(structure, layer_tolerance_A)
    top = [index - 1 for index in analysis["top_indices_1based"]]
    second = [index - 1 for index in analysis["second_indices_1based"]]
    if int(center_atom) - 1 not in top:
        raise ValueError("center_atom must identify an atom in the detected top layer")
    coordinates = np.asarray([structure[index].coords for index in top])
    u = np.asarray(analysis["basis_u_cart_A"])
    v = np.asarray(analysis["basis_v_cart_A"])
    center_options, failures = _validate_c3_compatible_centers(structure, analysis, center_atom - 1, "auto")
    selected = None
    selection_failures = []
    for option in center_options:
        center = np.asarray(option["center_cart_A"], dtype=float)
        try:
            _c3_mapping(structure, [site.coords for site in structure], center,
                        tolerance_A=1.0e-6, keys=[site.species_string for site in structure])
            core_local, _, core_perimeter, rows, _, _ = _select_exact_c3_triangle_sites(
                structure, coordinates, center, u, v, orientation, edge_atom_count, 1.0e-6,
            )
            if any(value > 1.0e-12 for value in compressions):
                local_mapping, _ = _c3_mapping(
                    structure, coordinates, center, tolerance_A=1.0e-6,
                    keys=[structure[index].species_string for index in top],
                )
                for orbit in _c3_orbits(local_mapping):
                    if len(orbit) == 1 and np.linalg.norm(_mic_vector(
                        structure, center, coordinates[orbit[0]],
                    )) > 1.0e-5:
                        raise ValueError("off-center one-site C3 orbit forbids nonzero uniform contraction")
            core_set = set(core_local)
            outer_candidate = None
            largest_size = int((math.sqrt(8 * len(top) + 1) - 1) // 2)
            for size in range(largest_size, edge_atom_count + 1, -1):
                try:
                    sites, _, perimeter, outer_rows, _, _ = _select_exact_c3_triangle_sites(
                        structure, coordinates, center, u, v, orientation, size, 1.0e-6,
                    )
                    if not core_set.issubset(sites) or set(perimeter) & core_set:
                        continue
                    outer_candidate = (size, set(sites), set(perimeter), outer_rows)
                    break
                except ValueError:
                    continue
            if outer_candidate is None:
                raise ValueError("no larger complete same-orientation enclosing triangle leaves an active seam")
            selected = (option, center, core_set, set(core_perimeter), rows, outer_candidate)
            break
        except ValueError as exc:
            selection_failures.append(f"{option['center_type']}: {exc}")
    if selected is None:
        raise ValueError("No exact full-slab C3 center forms the requested nested triangles. " + " | ".join([*failures, *selection_failures]))
    option, center, core_local, core_perimeter, rows, outer = selected
    outer_size, outer_local, outer_perimeter, outer_rows = outer
    core_source = {top[index] for index in core_local}
    edges = _top_neighbor_edges(structure, top, float(analysis["d_nn_A"]))
    seam_source = {
        neighbor for left, right in edges
        for neighbor, partner in ((left, right), (right, left))
        if partner in core_source and neighbor not in core_source
    }
    seam_local = {position for position, index in enumerate(top) if index in seam_source}
    source_mapping, source_residual = _c3_mapping(
        structure, coordinates, center, tolerance_A=1.0e-6,
        keys=[structure[index].species_string for index in top],
    )
    orbits = _c3_orbits(source_mapping)
    outer_source = {top[index] for index in outer_local if index not in core_local}
    core_vertices = _triangle_vertices(structure, coordinates, core_local, center)
    outer_vertices = _triangle_vertices(structure, coordinates, outer_local, center)
    vertex_positions = [coordinates[index] for index in (*core_vertices, *outer_vertices)]
    d_nn = float(analysis["d_nn_A"])
    eligible = []
    for orbit in orbits:
        if len(orbit) != 3 or any(index in core_local for index in orbit):
            continue
        distances = _distance_matrix_2d_pbc(structure, coordinates[list(orbit)], vertex_positions)
        if (all(index in seam_local or index in outer_local for index in orbit)
                and float(np.min(distances)) <= 1.55 * d_nn):
            eligible.append(orbit)
    translations = _compatible_translations(structure)
    if translation_branch != "auto":
        branch = int(translation_branch)
        if branch not in {1, 2}:
            raise ValueError("translation_branch must be auto, 1, or 2")
        branches = [(branch, translations[branch - 1])]
    else:
        branches = list(enumerate(translations, start=1))
    original_second_min = float(np.min(_distance_matrix_2d_pbc(
        structure, [structure[index].coords for index in top],
        [structure[index].coords for index in second],
    )))
    parameters = {
        "source_geometry_sha256": _source_geometry_fingerprint(structure),
        "center_atom_1based": center_atom, "center_type": option["center_type"],
        "center_cart_A": center.tolist(), "edge_atom_count": edge_atom_count,
        "inner_row_counts": rows, "outer_edge_atom_count": outer_size,
        "outer_row_counts": outer_rows, "orientation": orientation,
        "compression_fractions": list(compressions), "translation_branch": translation_branch,
        "translation_vectors_cart_A": [vector.tolist() for vector in translations],
        "max_vertex_edit_atoms": max_vertex_edit_atoms,
        "max_composition_trials": max_composition_trials,
        "source_C3_residual_A": source_residual,
        "inner_indices_1based": sorted(index + 1 for index in core_source),
        "inner_perimeter_indices_1based": sorted(top[index] + 1 for index in core_perimeter),
        "inner_vertex_indices_1based": sorted(top[index] + 1 for index in core_vertices),
        "outer_frame_indices_1based": sorted(index + 1 for index in outer_source),
        "outer_perimeter_indices_1based": sorted(top[index] + 1 for index in outer_perimeter),
        "outer_vertex_indices_1based": sorted(top[index] + 1 for index in outer_vertices),
        "active_seam_indices_1based": sorted(index + 1 for index in seam_source),
        "eligible_vertex_delete_orbits_1based": [[top[index] + 1 for index in orbit] for orbit in eligible],
        "fixed_cell_periodic_compensation": "explicit_seam_audit_no_smoothing",
    }
    ensemble = SurfaceTriangleContractionEnsemble(analysis, parameters)
    if any(value > 0.25 + 1.0e-10 for value in compressions):
        ensemble.warnings.append(
            "Compression above 25% makes retained inner nearest-neighbor bonds shorter "
            "than the unchanged 0.75 dNN hard floor; these trials remain diagnostic."
        )
    total_base = len(compressions) * len(branches)
    attempted = 0

    def progress(stage: str, **extra: Any) -> None:
        if progress_callback is not None:
            elapsed = time.monotonic() - started
            upper = attempted if stage == "complete" else total_base + max_composition_trials
            progress_callback({
                "stage": stage, "completed": attempted,
                "total_upper_bound": upper,
                "accepted": len(ensemble.accepted), "provisional": len(ensemble.provisional),
                "rejected": sum(1 for entry in ensemble.attempts if entry.get("accepted") is False),
                "elapsed_seconds": elapsed,
                "eta_seconds": None if attempted == 0 or stage == "complete"
                else elapsed / attempted * max(0, upper - attempted),
                **extra,
            })

    progress("preflight", inner=edge_atom_count, outer=outer_size)
    next_id = 0
    max_extra = max_composition_trials
    for compression in compressions:
        contracted = _contract_top(structure, top, center, source_mapping, orbits, compression)
        for branch, vector in branches:
            translated = contracted.copy()
            translated[list(core_source)] += vector
            progress("translate", compression_fraction=compression, translation_branch=branch)
            base, mapping = _make_structure(structure, translated, set(), [])
            base_metrics = _audit(
                structure, base, top, second, core_source, outer_source,
                mapping, center, d_nn, edges, original_second_min, 1.0 - compression,
            )

            def record(deleted_orbits: list[tuple[int, ...]], additions: list[tuple[Any, np.ndarray]],
                       metrics: dict[str, Any] | None = None) -> SurfaceTriangleContractionCandidate:
                nonlocal next_id, attempted
                deleted = {top[index] for orbit in deleted_orbits for index in orbit}
                output, old_to_new = _make_structure(structure, translated, deleted, additions)
                if metrics is None:
                    metrics = _audit(
                        structure, output, top, second, core_source, outer_source,
                        old_to_new, center, d_nn, edges, original_second_min, 1.0 - compression,
                    )
                labels = []
                for index in range(len(structure)):
                    if index in deleted:
                        continue
                    labels.append("shifted_inner" if index in core_source else
                                  "vertex_seam" if index in seam_source else
                                  "unshifted_outer_frame" if index in outer_source else
                                  "periodic_compensation" if index in top else "fixed_subsurface")
                labels.extend(["added_vertex_seam"] * len(additions))
                next_id += 1
                attempted += 1
                added_indices = list(range(len(output) - len(additions) + 1, len(output) + 1))
                item = SurfaceTriangleContractionCandidate(
                    f"candidate_{next_id:04d}", output, bool(metrics["valid"]), compression,
                    branch, vector.tolist(), outer_size, len(output) - len(structure),
                    labels, old_to_new,
                    [[top[index] + 1 for index in orbit] for orbit in deleted_orbits],
                    [added_indices[offset:offset + 3] for offset in range(0, len(added_indices), 3)],
                    metrics,
                )
                if item.accepted:
                    ensemble.accepted.append(item)
                else:
                    ensemble.provisional.append(item)
                ensemble.attempts.append({
                    "candidate_id": item.candidate_id, "accepted": item.accepted,
                    "compression_fraction": compression, "translation_branch": branch,
                    "delta_n": item.delta_n, "validation_errors": metrics["validation_errors"],
                })
                progress("audit", compression_fraction=compression, translation_branch=branch)
                return item

            record([], [], base_metrics)
            if max_extra <= 0 or not eligible or max_vertex_edit_atoms < 3:
                continue
            short_pairs = base_metrics["short_pairs_output_indices_1based"]
            removable = {top[index] + 1 for orbit in eligible for index in orbit}
            protected_collision = any(
                left not in removable and right not in removable
                for left, right, _ in short_pairs
            )
            if protected_collision:
                ensemble.attempts.append({
                    "compression_fraction": compression, "translation_branch": branch,
                    "stage": "vertex_edit_prescreen", "accepted": False,
                    "reason": "short contact between protected atoms; vertex-only edits cannot repair it",
                })
                continue
            # Deterministic complete-orbit deletion: each colliding pair must lose
            # at least one mutable endpoint. This avoids exponential blind prefixes.
            orbit_lookup = {top[index] + 1: number for number, orbit in enumerate(eligible) for index in orbit}
            collision_sets = [
                {orbit_lookup[index] for index in (left, right) if index in orbit_lookup}
                for left, right, _ in short_pairs
            ]
            max_groups = min(max_vertex_edit_atoms // 3, len(eligible))
            for count in range(1, max_groups + 1):
                for combination in itertools.combinations(range(len(eligible)), count):
                    if max_extra <= 0:
                        break
                    chosen = set(combination)
                    if collision_sets and not all(chosen & options for options in collision_sets):
                        continue
                    record([eligible[index] for index in combination], [])
                    max_extra -= 1
                if max_extra <= 0:
                    break
            # Addition seeds are generated only in an actual long vertex gap;
            # adding to an already colliding geometry cannot remove short contacts.
            if max_extra > 0 and not short_pairs:
                from pymatgen.core import Element

                element_names = {structure[index].species_string for index in top}
                if len(element_names) == 1:
                    element = Element(next(iter(element_names)))
                    transformed_core_vertices = [translated[top[index]] for index in core_vertices]
                    transformed_outer_vertices = [translated[top[index]] for index in outer_vertices]
                    candidate_gap = _distance_matrix_2d_pbc(base, transformed_core_vertices, transformed_outer_vertices)
                    addition_found = False
                    for row in range(3):
                        if max_extra <= 0:
                            break
                        column = int(np.argmin(candidate_gap[row]))
                        if not 1.5 * d_nn <= candidate_gap[row, column] <= 2.6 * d_nn:
                            continue
                        start = transformed_core_vertices[row]
                        middle = start + 0.5 * _mic_vector(base, start, transformed_outer_vertices[column])
                        rotation = _c3_rotation(structure)
                        points = [middle, center + rotation @ (middle - center),
                                  center + rotation @ rotation @ (middle - center)]
                        if min(np.linalg.norm(_mic_vector(base, points[0], point)) for point in points[1:]) < 0.75 * d_nn:
                            continue
                        record([], [(element, point) for point in points])
                        addition_found = True
                        max_extra -= 1
                    if not addition_found:
                        ensemble.attempts.append({
                            "compression_fraction": compression, "translation_branch": branch,
                            "stage": "vertex_addition_prescreen", "accepted": False,
                            "reason": "no C3 vertex gap in the supportable 1.5..2.6 dNN range",
                        })
    ensemble.accepted.sort(key=lambda item: (abs(item.delta_n), item.compression_fraction, item.translation_branch, item.candidate_id))
    ensemble.provisional.sort(key=_diagnostic_rank)
    ensemble.provisional = ensemble.provisional[:5]
    ensemble.parameters["trial_counts"] = {
        "completed": attempted, "base": total_base,
        "composition": attempted - total_base, "composition_limit": max_composition_trials,
        "accepted": len(ensemble.accepted), "diagnostic_retained": len(ensemble.provisional),
    }
    if not ensemble.accepted:
        ensemble.warnings.append(
            "No structure passed every hard gate. Diagnostic candidates are not VASP-ready; "
            "strict C3 rigid translation may require a larger cell or a different model."
        )
    progress("complete")
    return ensemble


def _boundary_frame_metrics(source, candidate, template, mapping, dnn, compression):
    """Fit three parallel boundary bands, excluding the flexible vertex ends."""
    center = template['center']
    vertices = center + (1-compression)*(template['vertices']-center)
    normal = np.cross(source.lattice.matrix[0], source.lattice.matrix[1])
    normal /= np.linalg.norm(normal)
    outside = [i for i in template['top'] if i not in {template['top'][k] for k in template['core']}
               and mapping.get(str(i+1)) is not None]
    coords = np.asarray([center + _mic_vector(candidate, center, candidate[mapping[str(i+1)]-1].coords) for i in outside])
    records = []
    for a, b in ((0, 1), (1, 2), (2, 0)):
        tangent = vertices[b]-vertices[a]; length = np.linalg.norm(tangent); tangent /= length
        outward = np.cross(tangent, normal)
        if np.dot(outward, center-vertices[a]) > 0: outward = -outward
        along = (coords-vertices[a]) @ tangent
        distance = (coords-vertices[a]) @ outward
        chosen = np.where((along >= .5*dnn) & (along <= length-.5*dnn)
                          & (distance > 0) & (distance <= 1.4*dnn))[0]
        offset = float(np.median(distance[chosen])) if len(chosen) else None
        records.append(dict(side=len(records)+1, atom_indices_1based=[mapping[str(outside[k]+1)] for k in chosen],
                            count=len(chosen), mean_offset_A=offset,
                            rms_straightness_A=float(np.sqrt(np.mean((distance[chosen]-offset)**2))) if len(chosen) else None,
                            endpoints_cart_A=[vertices[a].tolist(), vertices[b].tolist()]))
    return dict(sides=records, complete_outer_lattice_triangle=False,
                description='Three fitted outside boundary bands; corners are flexible, no exact outer n is claimed.')


def surface_c3_triangle_contraction_candidates(
    structure: Any, *, center_atom: int, edge_atom_count: int,
    orientation: str = 'up', compression_fractions: Sequence[float] = DEFAULT_COMPRESSIONS,
    translation_branch: str | int = 'auto', max_vertex_edit_atoms: int = 9,
    max_composition_trials: int = 128, layer_tolerance_A: float = .35,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    construction_mode: str = 'paired_triangle_channels', boundary_width_rows: str | int = 'auto',
    symmetry_policy: str = 'strict_then_corner_relaxed', corner_c3_tolerance_ratio: float = .10,
    outer_edge_atom_count: str | int = 'max', channel_width_ratio_bounds: Sequence[float] = (.9, 1.1),
    edge_row_lengths: str | int | Sequence[int] = 'auto', max_corner_atoms: int = 9,
    max_net_added_atoms: int = 9, max_decoration_trials: int = 2000,
    max_output_structures: int = 50,
) -> SurfaceTriangleContractionEnsemble:
    """Construct same-scale solid triangle pairs with empty channels by default.

    ``boundary_redistributed`` and ``legacy_rigid`` retain the historical 06
    algorithms. Boundary-row and corner-repair settings apply only to those
    modes; paired triangles always require strict full-slab C3.
    """
    if construction_mode == 'flexible_triangle_channels':
        from .surface_triangle_flexible import flexible_triangle_candidates
        return flexible_triangle_candidates(structure, center_atom=center_atom, edge_atom_count=edge_atom_count,
            orientation=orientation, compression_fractions=compression_fractions, translation_branch=translation_branch,
            outer_edge_atom_count=outer_edge_atom_count, channel_width_ratio_bounds=channel_width_ratio_bounds,
            layer_tolerance_A=layer_tolerance_A, progress_callback=progress_callback,
            edge_row_lengths=edge_row_lengths, max_corner_atoms=max_corner_atoms,
            max_net_added_atoms=max_net_added_atoms, max_decoration_trials=max_decoration_trials,
            max_output_structures=max_output_structures)
    if construction_mode == 'paired_triangle_channels':
        from .surface_triangle_channels import paired_triangle_candidates
        return paired_triangle_candidates(structure, center_atom=center_atom, edge_atom_count=edge_atom_count,
            orientation=orientation, compression_fractions=compression_fractions,
            translation_branch=translation_branch, outer_edge_atom_count=outer_edge_atom_count,
            channel_width_ratio_bounds=channel_width_ratio_bounds, layer_tolerance_A=layer_tolerance_A,
            progress_callback=progress_callback)
    if construction_mode == 'legacy_rigid':
        return _legacy_triangle_contraction_candidates(
            structure, center_atom=center_atom, edge_atom_count=edge_atom_count, orientation=orientation,
            compression_fractions=compression_fractions, translation_branch=translation_branch,
            max_vertex_edit_atoms=max_vertex_edit_atoms, max_composition_trials=max_composition_trials,
            layer_tolerance_A=layer_tolerance_A, progress_callback=progress_callback)
    if construction_mode != 'boundary_redistributed':
        raise ValueError('construction_mode must be flexible_triangle_channels, paired_triangle_channels, boundary_redistributed or legacy_rigid')
    if orientation not in ('up', 'down') or edge_atom_count < 3:
        raise ValueError('orientation must be up/down and edge_atom_count >= 3')
    if not 0 <= max_vertex_edit_atoms <= 30 or max_composition_trials < 1:
        raise ValueError('Invalid vertex-edit or composition limits')
    if symmetry_policy not in ('strict', 'strict_then_corner_relaxed'):
        raise ValueError('symmetry_policy must be strict or strict_then_corner_relaxed')
    if not 0 < corner_c3_tolerance_ratio <= .10:
        raise ValueError('corner_c3_tolerance_ratio must be in (0, 0.10]')
    compressions = tuple(dict.fromkeys(float(x) for x in compression_fractions))
    if not compressions or any(not np.isfinite(x) or not 0 <= x <= .30 for x in compressions):
        raise ValueError('compression_fractions must contain finite values in 0..0.30')
    widths = (1, 2, 3) if boundary_width_rows == 'auto' else (int(boundary_width_rows),)
    if any(w not in (1, 2, 3) for w in widths):
        raise ValueError('boundary_width_rows must be auto or 1..3')
    branches = (1, 2) if translation_branch == 'auto' else (int(translation_branch),)
    if any(b not in (1, 2) for b in branches): raise ValueError('translation_branch must be auto, 1 or 2')
    from .surface_triangle_redistribution import target_template, redistribute
    started = time.monotonic()
    completed = 0
    total = len(compressions)*len(branches)*len(widths)
    attempts = []
    accepted = []
    diagnostics = []

    def progress(stage, **extra):
        if progress_callback:
            elapsed = time.monotonic()-started
            progress_callback(dict(stage=stage, completed=completed, total_upper_bound=total,
                                   accepted=len(accepted), provisional=len(diagnostics),
                                   rejected=sum(not a.get('accepted', False) and a.get('status') != 'skipped' for a in attempts),
                                   skipped=sum(a.get('status') == 'skipped' for a in attempts),
                                   elapsed_seconds=elapsed,
                                   eta_seconds=elapsed/completed*(total-completed) if completed and stage != 'complete' else None,
                                   **extra))
    progress('preflight')
    analysis = analyze_close_packed_surface(structure, layer_tolerance_A)
    top = [i-1 for i in analysis['top_indices_1based']]
    second = [i-1 for i in analysis['second_indices_1based']]
    if center_atom-1 not in top: raise ValueError('center_atom must be a top-layer atom')
    dnn = float(analysis['d_nn_A'])
    edges = _top_neighbor_edges(structure, top, dnn)
    original_second = float(np.min(_distance_matrix_2d_pbc(structure, structure.cart_coords[top], structure.cart_coords[second])))
    templates = {}
    for branch in branches:
        try:
            templates[branch] = target_template(structure, analysis, center_atom, edge_atom_count, orientation, branch)
        except ValueError as exc:
            attempts.append(dict(stage='target_template', branch=branch, status='skipped', reason=str(exc)))
    if not templates: raise ValueError('No complete target triangle: '+str(attempts))
    primary = next(iter(templates.values()))
    params = dict(source_geometry_sha256=_source_geometry_fingerprint(structure),
                  construction_mode=construction_mode, boundary_width_rows=boundary_width_rows,
                  symmetry_policy=symmetry_policy, corner_c3_tolerance_ratio=corner_c3_tolerance_ratio,
                  center_atom_1based=center_atom, center_type=primary['center_type'],
                  center_cart_A=primary['center'].tolist(), edge_atom_count=edge_atom_count,
                  inner_row_counts=primary['rows'], outer_edge_atom_count=None,
                  inner_indices_1based=sorted(primary['top'][i]+1 for i in primary['core']),
                  outer_frame_indices_1based=[], orientation=orientation,
                  compression_fractions=list(compressions), translation_branch=translation_branch,
                  translation_vectors_cart_A=[templates[b]['slip'].tolist() for b in templates],
                  max_vertex_edit_atoms=max_vertex_edit_atoms, max_composition_trials=max_composition_trials,
                  compression_definition='exact inner target scale; outside strain is optimized and audited',
                  fixed_cell_periodic_compensation='continuous exterior displacement; full-cell void audit')
    ensemble = SurfaceTriangleContractionEnsemble(analysis, params, accepted, diagnostics, attempts)
    failures = []

    def trial(template, compression, branch, width, corner_relaxed=False, deleted=(), additions=()):
        nonlocal completed
        progress('optimize', compression_fraction=compression, branch=branch, boundary_width_rows=width)
        working = structure
        current = template
        if deleted or additions:
            # Re-index the orbit-bound optimization template without redefining
            # source geometry or source bond references for final auditing.
            working = structure.copy()
            for point in additions:
                working.append(structure[top[0]].species, point, coords_are_cartesian=True,
                               properties={k: v[top[0]] for k, v in structure.site_properties.items()})
            retained = [i for i in template['top'] if i not in deleted] + list(range(len(structure), len(working)))
            current = dict(template, top=retained, xyz=np.asarray(working.cart_coords)[retained],
                           core={retained.index(template['top'][k]): p for k,p in template['core'].items()})
            current['source_mapping'], _ = _c3_mapping(working, current['xyz'], current['center'], tolerance_A=1e-6)
        if compression <= .25:
            xyz, optimization = redistribute(working, current, compression, dnn, width,
                heartbeat=lambda **event: progress('optimize', **event),
                corner_relaxed=corner_relaxed, corner_tolerance=corner_c3_tolerance_ratio)
        else:
            xyz = np.asarray(working.cart_coords).copy()
            for i, p in current['core'].items(): xyz[current['top'][i]] = current['center']+(1-compression)*(p-current['center'])
            optimization = [dict(success=False, message='inner compression below 0.75 dNN; no optimizer run')]
        add = [(structure[top[0]].species, xyz[i]) for i in range(len(structure), len(working))]
        output, mapping = _make_structure(structure, xyz[:len(structure)], set(deleted), add)
        core = {template['top'][i]: template['center']+(1-compression)*(p-template['center']) for i,p in template['core'].items()}
        corners = {i for i in top if i not in core and min(np.linalg.norm(_mic_vector(structure, structure[i].coords, p)) for p in template['vertices']) <= 2*dnn}
        metrics = _audit(structure, output, top, second, set(core), set(top)-set(core), mapping,
                         template['center'], dnn, edges, original_second, 1-compression,
                         expected_core=core, corner_source=corners,
                         c3_tolerance=corner_c3_tolerance_ratio*dnn if corner_relaxed else 1e-6)
        metrics['optimization'] = optimization
        if not optimization[-1]['success']:
            metrics['validation_errors'].append('optimization_not_converged')
        frame = _boundary_frame_metrics(structure, output, template, mapping, dnn, compression)
        if any(s['count'] < max(1, edge_atom_count-3) for s in frame['sides']):
            metrics['validation_errors'].append('incomplete_three_boundary_bands')
        metrics.update(boundary_frame=frame, boundary_width_rows=width,
                       corner_relaxed=corner_relaxed, inner_source_indices_1based=sorted(i+1 for i in core),
                       inner_target_cart_A={str(i+1): p.tolist() for i,p in core.items()},
                       corner_source_indices_1based=sorted(i+1 for i in corners),
                       total_edited_atoms=len(deleted)+len(add),
                       target_center_cart_A=template['center'].tolist())
        metrics['valid'] = not metrics['validation_errors']
        labels = ['shifted_inner' if i in core else 'corner_seam' if i in corners else 'redistributed_outer'
                  if i in top else 'fixed_subsurface' for i in range(len(structure)) if i not in deleted]
        labels.extend(['added_corner']*len(add))
        deleted_orbits = [[template['top'][i]+1 for i in orbit] for orbit in _c3_orbits(template['source_mapping'])
                          if {template['top'][i] for i in orbit}.issubset(set(deleted))]
        item = SurfaceTriangleContractionCandidate(f'candidate_{completed+1:04d}', output, metrics['valid'],
                    compression, branch, template['slip'].tolist(), None, len(add)-len(deleted), labels, mapping,
                    deleted_orbits, [list(range(len(output)-len(add)+i+1, len(output)-len(add)+i+4)) for i in range(0,len(add),3)], metrics)
        (accepted if item.accepted else diagnostics).append(item)
        completed += 1
        attempts.append(dict(candidate_id=item.candidate_id, accepted=item.accepted, status='audited',
                             compression_fraction=compression, branch=branch, width=width,
                             delta_n=item.delta_n, total_edited_atoms=len(deleted)+len(add),
                             deleted_orbits_1based=deleted_orbits,
                             added_orbits_output_1based=item.added_orbits_output_1based,
                             validation_errors=metrics['validation_errors']))
        progress('audit')
        return item

    for branch, template in templates.items():
        for compression in compressions:
            for k, width in enumerate(widths):
                item = trial(template, compression, branch, width)
                if item.accepted or compression > .25:
                    skipped = len(widths)-k-1
                    total -= skipped
                    if skipped: attempts.append(dict(status='skipped', reason='remaining widths unnecessary', count=skipped))
                    break
            if not item.accepted and compression <= .25: failures.append((template, compression, branch))
    # Composition rescue is bounded globally and only follows the full conserved
    # search. Each deleted orbit is wholly in a vertex zone; no edge row is mutable.
    extra = 0
    if not accepted and max_vertex_edit_atoms >= 3:
        for template, compression, branch in failures:
            core_ids = {template['top'][i] for i in template['core']}
            eligible = []
            for orbit in _c3_orbits(template['source_mapping']):
                ids = {template['top'][i] for i in orbit}
                if len(orbit)==3 and not ids & core_ids and all(min(np.linalg.norm(_mic_vector(structure, structure[i].coords, p)) for p in template['vertices']) <= 2*dnn for i in ids):
                    eligible.append(tuple(sorted(ids)))
            choices = []
            for count in range(1, min(len(eligible),max_vertex_edit_atoms//3)+1):
                choices.extend((tuple(i for orbit in combo for i in orbit), ()) for combo in itertools.combinations(eligible,count))
                if len(choices) >= max_composition_trials: break
            # Potential inserted corner orbits are centered in actual Delaunay
            # holes, not on arbitrary occupied lattice sites.
            if diagnostics:
                best = min((c for c in diagnostics if c.translation_branch==branch and c.compression_fraction==compression), key=_diagnostic_rank)
                for triangle in best.metrics['periodic_seam_topology'].get('boundary_delaunay_triangles', []):
                    ids = [i-1 for i in triangle['indices_1based']]
                    p = best.structure[ids[0]].coords
                    middle = p + sum((_mic_vector(best.structure,p,best.structure[j].coords) for j in ids[1:]), np.zeros(3))/3
                    if min(np.linalg.norm(_mic_vector(structure,middle,v)) for v in template['vertices']) > 2*dnn: continue
                    r = _c3_rotation(structure); center=template['center']
                    points = (middle, center+r@(middle-center), center+r@r@(middle-center))
                    if min(np.linalg.norm(_mic_vector(structure,points[i],points[j])) for i,j in ((0,1),(0,2),(1,2))) < .75*dnn: continue
                    choices.insert(0, ((), points))
                    if len(choices) >= max_composition_trials: break
            for deleted, additions in choices[:max_composition_trials-extra]:
                total += 1; extra += 1; progress('repair')
                item = trial(template, compression, branch, widths[-1], deleted=deleted, additions=additions)
                if item.accepted: break
            if accepted or extra >= max_composition_trials: break
    if not accepted and symmetry_policy == 'strict_then_corner_relaxed':
        for template, compression, branch in failures:
            total += 1
            trial(template, compression, branch, widths[-1], corner_relaxed=True)
    accepted.sort(key=lambda c: (c.metrics['symmetry_class']!='strict_C3', c.metrics['total_edited_atoms'],
                                c.metrics['periodic_seam_topology']['boundary_max_void_radius_ratio'], c.compression_fraction, c.candidate_id))
    diagnostics.sort(key=_diagnostic_rank)
    ensemble.provisional = diagnostics[:5]
    total = completed
    params['trial_counts'] = dict(completed=completed, composition=extra, accepted=len(accepted),
                                 diagnostic_retained=len(ensemble.provisional), skipped=sum(a.get('count',1) for a in attempts if a.get('status')=='skipped'))
    analysis['search_elapsed_seconds'] = time.monotonic()-started
    if not accepted: ensemble.warnings.append('No candidate passed all geometry gates; inspect complete void/contact diagnostics.')
    progress('complete')
    return ensemble


def _preview(ensemble: SurfaceTriangleContractionEnsemble) -> str:
    data = ensemble.parameters
    if data.get('construction_mode') == 'flexible_triangle_channels':
        from .surface_triangle_flexible import preview_flexible
        return preview_flexible(ensemble)
    if data.get('construction_mode') == 'paired_triangle_channels':
        g0 = data['channel_width_reference_A']; low, high = data['channel_width_ratio_bounds']
        lines = ['Two regular triangles / three empty periodic channels',
                 f"Inner n={data['edge_atom_count']}; outer={data['outer_edge_atom_count']} (source-count upper bound {data['outer_size_upper_bound']})",
                 f'Common scale in both domains. Channel reference g0={g0:.6f} A; accepted width={low*g0:.6f}..{high*g0:.6f} A.',
                 f"Trials={data['trial_counts']['completed']}; accepted={len(ensemble.accepted)}; diagnostics={len(ensemble.provisional)}"]
        for item in (ensemble.accepted or ensemble.provisional)[:5]:
            m = item.metrics
            lines.append(f"  {item.candidate_id}: {'accepted' if item.accepted else 'DIAGNOSTIC'} "
                         f"n={data['edge_atom_count']} + {item.outer_edge_atom_count}, atoms={[d['atom_count'] for d in m['domains']]}, "
                         f"compression={item.compression_fraction:.1%}, deleted={-item.delta_n}, "
                         f"top min={m['minimum_top_top_A']:.6f} A, second min={m['minimum_top_second_A']:.6f} A, "
                         f"C3 residual={m['final_C3_residual_A']} A")
            for ch in m['channels']:
                lines.append(f"    channel {ch['side']}: width={ch['width_A']:.6f} A, occupancy={ch['occupancy']}, "
                             f"pair RMS={ch['tangential_rms_A']:.6f} A, rectangle cosine error={ch['rectangle_cosine_max']:.6f}")
            lines.extend('    '+error for error in m['validation_errors'])
        if not ensemble.accepted:
            reasons = list(dict.fromkeys(error for a in ensemble.attempts for error in a.get('validation_errors', [])))
            lines.extend('  '+error for error in reasons[:8])
        lines.extend(ensemble.warnings)
        lines.append('Exact regular domains; pairing is ranked, not falsely claimed perfect. Relaxation seeds only; no stable-phase claim.')
        return '\n'.join(lines)
    redistributed = data.get('construction_mode') == 'boundary_redistributed'
    lines = [
        "Complete target triangle / redistributed boundary preview" if redistributed else "Strict-C3 whole-top contraction / nested-triangle preview",
        f"Inner n={data['edge_atom_count']} ({len(data['inner_indices_1based'])} atoms); "
        + ("outer frame=three fitted bands (flexible corners); " if redistributed else f"largest outer n={data['outer_edge_atom_count']}; ")
        + f"center={data['center_type']}",
        f"Translation branches: " + ", ".join(
            f"{index}: {np.linalg.norm(vector):.3f} A {np.round(vector, 3).tolist()}"
            for index, vector in enumerate(data["translation_vectors_cart_A"], start=1)
        ),
        f"Trials={data['trial_counts']['completed']}; accepted={len(ensemble.accepted)}; "
        f"diagnostics retained={len(ensemble.provisional)}",
    ]
    for item in (ensemble.accepted or ensemble.provisional)[:5]:
        lines.append(
            f"  {item.candidate_id}: {'accepted' if item.accepted else 'DIAGNOSTIC'} "
            f"compression={item.compression_fraction:.1%}, branch={item.translation_branch}, "
            f"DeltaN={item.delta_n}, top minimum={item.metrics['minimum_top_top_A']:.3f} A, "
            f"second-layer minimum={item.metrics['minimum_top_second_A']:.3f} A; "
            + ("; ".join(item.metrics["validation_errors"]) or "all geometry gates passed")
        )
        if redistributed:
            topo = item.metrics['periodic_seam_topology']
            lines.append(f"    {item.metrics['symmetry_class']}: residual={item.metrics['final_C3_residual_A']} A; "
                         f"width={item.metrics['boundary_width_rows']} rows, edited={item.metrics['total_edited_atoms']}; "
                         f"void={topo.get('boundary_max_void_radius_A', math.nan):.3f} A; "
                         f"max mesh edge={topo.get('boundary_delaunay_max_edge_ratio', math.nan):.3f} dNN; "
                         f"side counts={[s['count'] for s in item.metrics['boundary_frame']['sides']]}")
    lines.extend(ensemble.warnings)
    lines.append("Geometry-screened relaxation seeds only; not a stable phase or 23-on-22 model.")
    return "\n".join(lines)


def generate_surface_c3_triangle_contraction(
    project: Project, poscar: str | Path, *, preview_only: bool = False,
    prepared_ensemble: SurfaceTriangleContractionEnsemble | None = None,
    write_provisional: bool = False, output_root: str | Path | None = None,
    prepare_potcar: bool = True, kspacing: float | None = None,
    **kwargs: Any,
) -> dict[str, Any]:
    """Write accepted constrained inputs and optional non-runnable diagnostics."""
    from pymatgen.core import Structure
    from pymatgen.io.cif import CifWriter
    from pymatgen.io.vasp import Poscar
    from pymatgen.io.xyz import XYZ

    source = resolve_project_path(project, poscar)
    source_poscar = Poscar.from_file(str(source), check_for_potcar=False, read_velocities=True)
    original = source_poscar.structure
    if prepared_ensemble is not None and prepared_ensemble.parameters.get("source_geometry_sha256") != _source_geometry_fingerprint(original):
        raise ValueError("prepared_ensemble does not match the selected source POSCAR geometry and site properties")
    if prepared_ensemble is not None:
        for key, value in kwargs.items():
            if key == 'progress_callback': continue
            saved = prepared_ensemble.parameters.get(key, value)
            if key == 'center_atom': saved = prepared_ensemble.parameters['center_atom_1based']
            if json.dumps(saved, sort_keys=True) != json.dumps(value, sort_keys=True):
                raise ValueError(f'prepared_ensemble parameter conflict: {key}')
    ensemble = prepared_ensemble or surface_c3_triangle_contraction_candidates(original, **kwargs)
    payload = {
        "task_type": "surface.c3_triangle_contraction", "source_poscar": str(source),
        "source_sha256": _source_sha256(source), "preview_only": bool(preview_only),
        "preview": _preview(ensemble), "accepted_count": len(ensemble.accepted),
        "provisional_count": len(ensemble.provisional), "ensemble": ensemble.as_dict(),
        "job_submitted": False, "lsf_created": False,
    }
    if preview_only:
        payload["_ensemble_object"] = ensemble
        return payload
    selected = [*ensemble.accepted, *(ensemble.provisional if write_provisional else [])]
    report_only = not selected and write_provisional and ensemble.parameters.get('construction_mode') in ('paired_triangle_channels','flexible_triangle_channels')
    if not selected and not report_only:
        payload.update({"output_dir": None, "summary_csv": None, "constrained_vasp_count": 0})
        return payload
    root = resolve_project_path(project, output_root, "generated/surface_triangle_contraction")
    digest = hashlib.sha256(json.dumps({
        "source_sha256": payload["source_sha256"], "parameters": ensemble.parameters,
    }, sort_keys=True).encode()).hexdigest()[:10]
    workdir = root / f"triangle_contraction_{source.stem}_{digest}"
    if workdir.exists():
        raise FileExistsError(f"Output directory already exists: {workdir}")
    workdir.mkdir(parents=True)
    if report_only:
        write_workflow_json(workdir / 'surface_triangle_contraction_summary.json', ensemble.as_dict())
        with (workdir / 'surface_triangle_contraction_summary.csv').open('w', newline='', encoding='utf-8') as handle:
            writer = csv.writer(handle)
            writer.writerow(('outer_n', 'compression_fraction', 'branch', 'outer_position_class', 'accepted', 'validation_errors'))
            report_trials=list(ensemble.attempts)
            if ensemble.parameters.get('construction_mode') == 'flexible_triangle_channels':
                report_trials.extend(ensemble.parameters.get('prescreen_failures',[]))
                report_trials.extend(dict(outer_n=n,validation_errors=['core total minus source top count is not divisible by 3; peripheral triples cannot repair it'])
                                     for n in ensemble.parameters.get('count_incompatible_outer_sizes',[]))
            for trial in report_trials:
                writer.writerow((trial.get('outer_n',''),trial.get('compression_fraction',''),trial.get('branch',''),trial.get('outer_position_class',''),False,
                                 ' | '.join(trial['validation_errors'])))
        payload.update(output_dir=str(workdir), summary_csv=str(workdir / 'surface_triangle_contraction_summary.csv'),
                       constrained_vasp_count=0, written_count=0)
        return payload
    rows = []
    write_started = time.monotonic()
    complete_count = 0
    for item in selected:
        if ensemble.parameters.get('construction_mode') == 'paired_triangle_channels' and kwargs.get('progress_callback'):
            counts=ensemble.parameters['trial_counts']
            kwargs['progress_callback'](dict(stage='write',completed=counts['completed']+len(rows),
                total_upper_bound=counts['completed']+len(selected),accepted=len(ensemble.accepted),
                provisional=len(ensemble.provisional),rejected=counts['completed']-len(ensemble.accepted)-len(ensemble.provisional),
                skipped=counts['skipped'],elapsed_seconds=ensemble.analysis['search_elapsed_seconds']+time.monotonic()-write_started,
                eta_seconds=None,candidate_id=item.candidate_id))
        candidate_dir = workdir / item.candidate_id
        candidate_dir.mkdir()
        clean = Structure(item.structure.lattice, [site.species for site in item.structure],
                          np.asarray(item.structure.frac_coords), coords_are_cartesian=False)
        flags = _mapped_source_selective_dynamics(
            source_poscar, clean, item.original_to_output_index_1based
        )
        inverse = {value: int(key) for key, value in item.original_to_output_index_1based.items() if value is not None}
        poscar_path = candidate_dir / "POSCAR"
        Poscar(clean, comment=item.candidate_id, selective_dynamics=flags, sort_structure=False).write_file(str(poscar_path))
        CifWriter(clean).write_file(str(candidate_dir / "structure.cif"))
        XYZ(clean).write_file(str(candidate_dir / "structure.xyz"))
        if ensemble.parameters.get('construction_mode') == 'paired_triangle_channels':
            from .surface_triangle_channels import write_channel_artifacts
            write_channel_artifacts(item, candidate_dir)
        elif ensemble.parameters.get('construction_mode') == 'flexible_triangle_channels':
            from .surface_triangle_flexible import write_flexible_artifacts
            write_flexible_artifacts(item, candidate_dir)
        with (candidate_dir / "displacement_and_regions.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(("output_index_1based", "source_index_1based", "region", "dx_A", "dy_A", "dz_A"))
            for index, (site, label) in enumerate(zip(item.structure, item.labels), start=1):
                source_index = inverse.get(index)
                displacement = ([math.nan] * 3 if source_index is None else
                                _mic_vector(original, original[source_index - 1].coords, site.coords))
                writer.writerow((index, source_index or "", label, *displacement))
        write_workflow_json(candidate_dir / "surface_triangle_contraction_info.json", {
            "task_type": "surface.c3_triangle_contraction.candidate",
            "selective_dynamics_policy": "preserve_source_release_modified",
            "status": "accepted_geometry_seed" if item.accepted else "DIAGNOSTIC_FAILED_NOT_VASP_READY",
            "candidate": item.as_dict(), "parameters": ensemble.parameters,
            "analysis": ensemble.analysis, "source_poscar": str(source),
            "source_sha256": payload["source_sha256"],
        })
        if item.accepted:
            prepare_vasp_package(candidate_dir, poscar_path, project.config, profile="surface_relax",
                                 overwrite=True, prepare_potcar=prepare_potcar, prepare_lsf=False,
                                 kspacing=kspacing, expected_vacuum_axis="c")
            complete_count += 1
        else:
            (candidate_dir / "DIAGNOSTIC_FAILED.txt").write_text(
                "NOT A VALIDATED VASP STARTING STRUCTURE.\n"
                "Inspect surface_triangle_contraction_info.json for hard-gate failures.\n"
                "No INCAR, KPOINTS, POTCAR, or job script is supplied.\n", encoding="utf-8",
            )
        rows.append({
            "candidate_id": item.candidate_id, "accepted": item.accepted,
            "compression_fraction": item.compression_fraction,
            "translation_branch": item.translation_branch,
            "translation_A": float(np.linalg.norm(item.translation_cart_A)),
            "outer_edge_atom_count": item.outer_edge_atom_count, "delta_n": item.delta_n,
            "inner_indices_1based": json.dumps(item.metrics.get('inner_source_indices_1based', ensemble.parameters["inner_indices_1based"])),
            "outer_frame_indices_1based": json.dumps(item.metrics.get('outer_source_indices_1based', ensemble.parameters["outer_frame_indices_1based"])),
            "source_to_output_index_1based": json.dumps(item.original_to_output_index_1based, sort_keys=True),
            "deleted_orbits_1based": json.dumps(item.deleted_orbits_1based),
            "added_orbits_output_1based": json.dumps(item.added_orbits_output_1based),
            "minimum_top_top_A": item.metrics["minimum_top_top_A"],
            "minimum_top_second_A": item.metrics["minimum_top_second_A"],
            "final_C3_residual_A": item.metrics["final_C3_residual_A"],
            "symmetry_class": item.metrics.get('symmetry_class'),
            "boundary_width_rows": item.metrics.get('boundary_width_rows'),
            "maximum_void_radius_A": item.metrics.get('periodic_seam_topology', {}).get('boundary_max_void_radius_A'),
            "maximum_mesh_edge_ratio": item.metrics.get('periodic_seam_topology', {}).get('boundary_delaunay_max_edge_ratio'),
            "total_edited_atoms": item.metrics.get('total_edited_atoms', sum(map(len,item.deleted_orbits_1based))+sum(map(len,item.added_orbits_output_1based))),
            "common_scale": item.metrics.get('common_scale'),
            "channel_widths_A": json.dumps([c['width_A'] for c in item.metrics.get('channels',[])]),
            "channel_occupancies": json.dumps([c['occupancy'] for c in item.metrics.get('channels',[])]),
            "channel_pairing_rms_A": json.dumps([c['tangential_rms_A'] for c in item.metrics.get('channels',[])]),
            "decoration": json.dumps(item.metrics.get('decoration', {})),
            "reused_top_atoms": item.metrics.get('reused_top_atoms'),
            "added_atoms": item.metrics.get('added_atoms'),
            "removed_atoms": item.metrics.get('removed_atoms'),
            "validation_errors": " | ".join(item.metrics["validation_errors"]),
        })
    summary_path = workdir / "surface_triangle_contraction_summary.json"
    write_workflow_json(summary_path, {**ensemble.as_dict(), "source_poscar": str(source),
                                       "source_sha256": payload["source_sha256"], "rows": rows})
    csv_path = workdir / "surface_triangle_contraction_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload.update({"output_dir": str(workdir), "summary_csv": str(csv_path),
                    "constrained_vasp_count": complete_count, "written_count": len(rows)})
    if ensemble.parameters.get('construction_mode') == 'paired_triangle_channels' and kwargs.get('progress_callback'):
        counts=ensemble.parameters['trial_counts']
        kwargs['progress_callback'](dict(stage='write_complete',completed=counts['completed']+len(rows),
            total_upper_bound=counts['completed']+len(rows),accepted=len(ensemble.accepted),
            provisional=len(ensemble.provisional),rejected=counts['completed']-len(ensemble.accepted)-len(ensemble.provisional),
            skipped=counts['skipped'],elapsed_seconds=ensemble.analysis['search_elapsed_seconds']+time.monotonic()-write_started,eta_seconds=0))
    return payload
