from __future__ import annotations

import hashlib
import itertools
import json
import math
import tempfile
import csv
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

from ..project import Project
from ..summary import write_workflow_json
from ..vasp import prepare_vasp_package, validate_vacuum_axis_for_structure, vasp_package_preview
from .surface import resolve_project_path
from .surface_prerelax import (
    load_external_calculator_spec,
    pre_relax_boundary_candidate,
    registry_paths_for_slips,
    sample_registry_energy_surface,
    validate_external_calculator,
)


DEFAULT_LAYER_TOLERANCE_A = 0.35
DEFAULT_CONFLICT_ALPHA = 0.75
DEFAULT_GAP_ALPHA = 1.30
DEFAULT_DENSITY_DELTAS = (-1, 0, 1)
DEFAULT_DELTA_N_PER_WALL = (-1, 0, 1)
DEFAULT_C3_DELTA_RANGE = (-6, 18)
DEFAULT_C3_CANDIDATES_PER_DELTA = 6
TRIANGULAR_LENGTH_TOLERANCE = 0.10
TRIANGULAR_ANGLE_TOLERANCE_DEG = 8.0
REGISTRY_TOLERANCE_RATIO = 0.15


@dataclass
class SurfaceSlipResult:
    structure: Any
    analysis: dict[str, Any]
    candidates: list[dict[str, Any]]
    selected_direction: int
    selected_indices_1based: list[int]
    deleted_indices_1based: list[int]
    original_to_output_index_1based: dict[int, int | None]
    warnings: list[str]

    def as_dict(self, include_structure: bool = False) -> dict[str, Any]:
        payload = {
            "analysis": self.analysis,
            "candidates": self.candidates,
            "selected_direction": self.selected_direction,
            "selected_indices_1based": self.selected_indices_1based,
            "deleted_indices_1based": self.deleted_indices_1based,
            "original_to_output_index_1based": self.original_to_output_index_1based,
            "warnings": self.warnings,
        }
        if include_structure:
            payload["structure"] = self.structure
        return payload


@dataclass
class SurfaceBoundaryCandidate:
    """One geometry-screened continuous registry-boundary candidate."""

    structure: Any
    candidate_id: str
    direction: int
    transition_width_rows: int
    delta_n: int
    boundary_element: str
    provenance: list[str]
    original_to_output_index_1based: dict[int, int | None]
    added_indices_1based: list[int]
    deleted_indices_1based: list[int]
    geometry_metrics: dict[str, Any]
    warnings: list[str]

    def as_dict(self, include_structure: bool = False) -> dict[str, Any]:
        payload = {
            "candidate_id": self.candidate_id,
            "direction": self.direction,
            "transition_width_rows": self.transition_width_rows,
            "delta_n": self.delta_n,
            "boundary_element": self.boundary_element,
            "provenance": self.provenance,
            "original_to_output_index_1based": self.original_to_output_index_1based,
            "added_indices_1based": self.added_indices_1based,
            "deleted_indices_1based": self.deleted_indices_1based,
            "geometry_metrics": self.geometry_metrics,
            "warnings": self.warnings,
        }
        if include_structure:
            payload["structure"] = self.structure
        return payload


@dataclass
class SurfaceBoundaryEnsemble:
    analysis: dict[str, Any]
    requested_patch_indices_1based: list[int]
    direction_evaluations: list[dict[str, Any]]
    selected_direction: int
    selected_transition_width_rows: int
    candidates: list[SurfaceBoundaryCandidate]
    rejected_density_candidates: list[dict[str, Any]]
    warnings: list[str]

    def as_dict(self, include_structures: bool = False) -> dict[str, Any]:
        return {
            "analysis": self.analysis,
            "requested_patch_indices_1based": self.requested_patch_indices_1based,
            "direction_evaluations": self.direction_evaluations,
            "selected_direction": self.selected_direction,
            "selected_transition_width_rows": self.selected_transition_width_rows,
            "candidates": [candidate.as_dict(include_structure=include_structures) for candidate in self.candidates],
            "rejected_density_candidates": self.rejected_density_candidates,
            "warnings": self.warnings,
        }


def _require_geometry_dependencies() -> tuple[Any, Any, Any, Any, Any, Any, Any]:
    try:
        import networkx as nx
        from ase.geometry import find_mic
        from ase.io import write as ase_write
        from pymatgen.io.ase import AseAtomsAdaptor
        from pymatgen.io.cif import CifWriter
        from pymatgen.io.vasp import Poscar
        from pymatgen.io.xyz import XYZ
    except ModuleNotFoundError as exc:
        raise RuntimeError(
            "Surface registry slip requires ASE, pymatgen, NumPy, and NetworkX. "
            "Install the project dependencies before using this workflow."
        ) from exc
    return nx, find_mic, ase_write, AseAtomsAdaptor, CifWriter, Poscar, XYZ


def _surface_normal(structure: Any) -> np.ndarray:
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(structure.lattice.matrix[1], dtype=float)
    normal = np.cross(a_vec, b_vec)
    norm = float(np.linalg.norm(normal))
    if norm <= 1e-12:
        raise ValueError("The POSCAR a/b vectors do not define a valid surface plane.")
    return normal / norm


def _mic_vector(structure: Any, start: Sequence[float], end: Sequence[float]) -> np.ndarray:
    _, find_mic, *_ = _require_geometry_dependencies()
    raw = np.asarray(end, dtype=float) - np.asarray(start, dtype=float)
    vector, _ = find_mic(raw, cell=np.asarray(structure.lattice.matrix, dtype=float), pbc=(True, True, False))
    return np.asarray(vector, dtype=float)


def _mic_vectors(structure: Any, starts: Any, ends: Any) -> np.ndarray:
    """Vectorized slab minimum-image vectors for corresponding point pairs."""

    _, find_mic, *_ = _require_geometry_dependencies()
    start_array = np.asarray(starts, dtype=float).reshape((-1, 3))
    end_array = np.asarray(ends, dtype=float).reshape((-1, 3))
    if len(start_array) != len(end_array):
        raise ValueError("starts and ends must contain the same number of coordinates.")
    vectors, _ = find_mic(
        end_array - start_array,
        cell=np.asarray(structure.lattice.matrix, dtype=float),
        pbc=(True, True, False),
    )
    return np.asarray(vectors, dtype=float).reshape((-1, 3))


def _lateral_distance(structure: Any, start: Sequence[float], end: Sequence[float], normal: np.ndarray) -> float:
    vector = _mic_vector(structure, start, end)
    vector = vector - float(np.dot(vector, normal)) * normal
    return float(np.linalg.norm(vector))


def _full_distance(structure: Any, start: Sequence[float], end: Sequence[float]) -> float:
    return float(np.linalg.norm(_mic_vector(structure, start, end)))


def _distance_matrix_2d_pbc(
    structure: Any,
    first: Sequence[Sequence[float]],
    second: Sequence[Sequence[float]] | None = None,
) -> np.ndarray:
    """Return batched Cartesian distances under slab PBC.

    ASE performs the minimum-image reduction once for the complete coordinate
    arrays.  This is both more reliable for skew cells and orders of magnitude
    faster than calling ``find_mic`` for every atom pair.
    """

    from ase.geometry import get_distances

    left = np.asarray(first, dtype=float).reshape((-1, 3))
    if second is None:
        _, lengths = get_distances(
            left,
            cell=np.asarray(structure.lattice.matrix, dtype=float),
            pbc=(True, True, False),
        )
    else:
        right = np.asarray(second, dtype=float).reshape((-1, 3))
        _, lengths = get_distances(
            left,
            right,
            cell=np.asarray(structure.lattice.matrix, dtype=float),
            pbc=(True, True, False),
        )
    return np.asarray(lengths, dtype=float)


def _cluster_surface_layers(structure: Any, tolerance_A: float) -> tuple[list[list[int]], dict[int, float]]:
    if tolerance_A <= 0:
        raise ValueError("layer_tolerance_A must be positive.")
    normal = _surface_normal(structure)
    heights = {index: float(np.dot(np.asarray(site.coords, dtype=float), normal)) for index, site in enumerate(structure)}
    ordered = sorted(heights, key=lambda index: (heights[index], index))
    layers: list[list[int]] = []
    means: list[float] = []
    for index in ordered:
        if not layers or abs(heights[index] - means[-1]) > tolerance_A:
            layers.append([index])
            means.append(heights[index])
        else:
            layers[-1].append(index)
            means[-1] = float(np.mean([heights[item] for item in layers[-1]]))
    return layers, heights


def _angle_degrees(left: np.ndarray, right: np.ndarray) -> float:
    denom = float(np.linalg.norm(left) * np.linalg.norm(right))
    if denom <= 1e-12:
        return 0.0
    cosine = float(np.dot(left, right) / denom)
    return float(math.degrees(math.acos(max(-1.0, min(1.0, cosine)))))


def _fit_triangular_lattice(structure: Any, top_indices: Sequence[int], normal: np.ndarray) -> dict[str, Any]:
    if len(top_indices) < 4:
        raise ValueError(
            "The top layer contains fewer than four atoms. A larger lateral supercell is required "
            "to identify and create a local registry-slip patch."
        )
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(structure.lattice.matrix[1], dtype=float)
    area = float(np.linalg.norm(np.cross(a_vec, b_vec)))
    density_estimate = math.sqrt(2.0 * area / (math.sqrt(3.0) * len(top_indices)))
    # One vectorized MIC evaluation replaces O(N^2) Python calls to ASE
    # find_mic.  This is the dominant cost for the 111-site/layer C3 cells used
    # by the fast boundary workflow.
    from ase.geometry import get_distances

    top_coordinates = np.asarray(
        [structure[index].coords for index in top_indices], dtype=float
    )
    displacement, _ = get_distances(
        top_coordinates,
        cell=np.asarray(structure.lattice.matrix, dtype=float),
        pbc=(True, True, False),
    )
    displacement = np.asarray(displacement, dtype=float)
    lateral_vectors = displacement - np.einsum(
        "ijk,k->ij", displacement, normal
    )[:, :, None] * normal[None, None, :]
    lateral_distances = np.linalg.norm(lateral_vectors, axis=2)
    shell_mask = (
        (lateral_distances >= 0.65 * density_estimate)
        & (lateral_distances <= 1.35 * density_estimate)
    )
    upper_mask = np.triu(shell_mask, k=1)
    pair_distances = [float(value) for value in lateral_distances[upper_mask]]
    pair_vectors = [np.asarray(value, dtype=float) for value in lateral_vectors[shell_mask]]
    if not pair_distances:
        raise ValueError("No top-layer nearest-neighbor shell could be identified under two-dimensional PBC.")
    d_nn = float(np.median(pair_distances))
    first_shell = [
        vector
        for vector in pair_vectors
        if abs(float(np.linalg.norm(vector)) - d_nn) <= TRIANGULAR_LENGTH_TOLERANCE * d_nn
    ]
    if len(first_shell) < 4:
        raise ValueError("The top layer does not provide enough consistent nearest-neighbor vectors for a triangular lattice.")

    a_inplane = a_vec - float(np.dot(a_vec, normal)) * normal
    a_unit = a_inplane / max(float(np.linalg.norm(a_inplane)), 1e-12)
    u = max(first_shell, key=lambda vector: (float(np.dot(vector / np.linalg.norm(vector), a_unit)), -abs(float(np.dot(vector, b_vec)))))
    u = np.asarray(u, dtype=float)
    positive = [
        vector
        for vector in first_shell
        if float(np.dot(np.cross(u, vector), normal)) > 1e-10
    ]
    if not positive:
        raise ValueError("The top-layer high-symmetry directions are ambiguous.")
    v = min(positive, key=lambda vector: abs(_angle_degrees(u, vector) - 60.0))
    angle = _angle_degrees(u, v)
    if abs(angle - 60.0) > TRIANGULAR_ANGLE_TOLERANCE_DEG:
        raise ValueError(
            f"The fitted top-layer basis angle is {angle:.3f} degree; expected 60 +/- "
            f"{TRIANGULAR_ANGLE_TOLERANCE_DEG:.1f} degree for a close-packed triangular surface."
        )
    lengths = (float(np.linalg.norm(u)), float(np.linalg.norm(v)))
    if abs(lengths[0] - lengths[1]) > TRIANGULAR_LENGTH_TOLERANCE * d_nn:
        raise ValueError("The fitted top-layer high-symmetry vectors do not have compatible lengths.")

    coordination_mask = (
        np.abs(lateral_distances - d_nn)
        <= TRIANGULAR_LENGTH_TOLERANCE * d_nn
    )
    np.fill_diagonal(coordination_mask, False)
    counts = np.count_nonzero(coordination_mask, axis=1)
    expected_neighbors = len(top_indices) * min(6, len(top_indices) - 1)
    coordinated = int(np.sum(np.minimum(counts, 6)))
    coordination_fraction = coordinated / max(expected_neighbors, 1)
    if coordination_fraction < 0.75:
        raise ValueError(
            f"Only {coordination_fraction:.1%} of the expected first-neighbor connectivity was found; "
            "the top layer is defective or not a regular triangular lattice."
        )
    return {
        "d_nn_A": d_nn,
        "basis_u_cart_A": u,
        "basis_v_cart_A": np.asarray(v, dtype=float),
        "basis_angle_degree": angle,
        "coordination_fraction": coordination_fraction,
        "density_d_nn_estimate_A": density_estimate,
    }


def _basis_coefficients(vector: np.ndarray, u: np.ndarray, v: np.ndarray) -> np.ndarray:
    basis = np.column_stack((u, v))
    coefficients, *_ = np.linalg.lstsq(basis, np.asarray(vector, dtype=float), rcond=None)
    return np.asarray(coefficients, dtype=float)


def _periodic_mean(values: Iterable[float]) -> float:
    entries = np.asarray(list(values), dtype=float)
    phase = np.exp(2j * math.pi * entries)
    mean = complex(np.mean(phase))
    if abs(mean) <= 1e-12:
        raise ValueError("Registry offsets are not uniquely clustered on the triangular lattice.")
    return float((math.atan2(mean.imag, mean.real) / (2.0 * math.pi)) % 1.0)


def _layer_offset(
    structure: Any,
    reference_index: int,
    layer_indices: Sequence[int],
    u: np.ndarray,
    v: np.ndarray,
) -> np.ndarray:
    coefficients: list[np.ndarray] = []
    reference = structure[reference_index].coords
    for index in layer_indices:
        vector = _mic_vector(structure, reference, structure[index].coords)
        coefficients.append(_basis_coefficients(vector, u, v) % 1.0)
    return np.asarray([_periodic_mean(item[0] for item in coefficients), _periodic_mean(item[1] for item in coefficients)])


def _shortest_basis_vector(frac: Sequence[float], u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    best_coeff: np.ndarray | None = None
    best_vector: np.ndarray | None = None
    for first in range(-2, 3):
        for second in range(-2, 3):
            coeff = np.asarray(frac, dtype=float) + np.asarray([first, second], dtype=float)
            vector = coeff[0] * u + coeff[1] * v
            if best_vector is None or float(np.linalg.norm(vector)) < float(np.linalg.norm(best_vector)):
                best_coeff = coeff
                best_vector = vector
    assert best_coeff is not None and best_vector is not None
    return best_coeff, best_vector


def _registry_and_slip_vectors(
    structure: Any,
    top_indices: Sequence[int],
    second_indices: Sequence[int],
    third_indices: Sequence[int],
    u: np.ndarray,
    v: np.ndarray,
    d_nn: float,
) -> dict[str, Any]:
    reference = int(top_indices[0])
    second_offset = _layer_offset(structure, reference, second_indices, u, v)
    third_offset = _layer_offset(structure, reference, third_indices, u, v)
    _, second_vector = _shortest_basis_vector(second_offset, u, v)
    expected_hollow = d_nn / math.sqrt(3.0)
    if abs(float(np.linalg.norm(second_vector)) - expected_hollow) > REGISTRY_TOLERANCE_RATIO * d_nn:
        raise ValueError(
            "The second layer is not located on a close-packed hollow registry relative to the top layer."
        )
    target_offset = (2.0 * second_offset) % 1.0
    _, third_to_hcp = _shortest_basis_vector(third_offset, u, v)
    _, third_to_fcc = _shortest_basis_vector(third_offset - target_offset, u, v)
    hcp_score = float(np.linalg.norm(third_to_hcp))
    fcc_score = float(np.linalg.norm(third_to_fcc))
    tolerance = REGISTRY_TOLERANCE_RATIO * d_nn
    if hcp_score <= tolerance and fcc_score > tolerance:
        registry = "hcp-like"
        target_registry = "fcc-like"
    elif fcc_score <= tolerance and hcp_score > tolerance:
        registry = "fcc-like"
        target_registry = "hcp-like"
    else:
        raise ValueError(
            "The third-layer registry is ambiguous: "
            f"hcp score={hcp_score:.4f} A, fcc score={fcc_score:.4f} A, tolerance={tolerance:.4f} A."
        )

    vectors: list[np.ndarray] = []
    for first in range(-2, 3):
        for second in range(-2, 3):
            coeff = target_offset + np.asarray([first, second], dtype=float)
            vector = coeff[0] * u + coeff[1] * v
            length = float(np.linalg.norm(vector))
            if length <= 1e-10:
                continue
            if all(float(np.linalg.norm(vector - existing)) > 1e-7 for existing in vectors):
                vectors.append(vector)
    vectors.sort(key=lambda vector: float(np.linalg.norm(vector)))
    shortest = vectors[:3]
    if len(shortest) != 3 or any(abs(float(np.linalg.norm(vector)) - expected_hollow) > REGISTRY_TOLERANCE_RATIO * d_nn for vector in shortest):
        lengths = [float(np.linalg.norm(vector)) for vector in shortest]
        raise ValueError(f"Could not derive three valid hollow-to-hollow slip vectors; candidate lengths={lengths}.")

    def polar_angle(vector: np.ndarray) -> float:
        x = float(np.dot(vector, u / np.linalg.norm(u)))
        y = float(np.dot(np.cross(u / np.linalg.norm(u), vector), _surface_normal(structure)))
        return math.atan2(y, x) % (2.0 * math.pi)

    shortest.sort(key=polar_angle)
    return {
        "registry": registry,
        "target_registry": target_registry,
        "second_layer_offset": second_offset.tolist(),
        "third_layer_offset": third_offset.tolist(),
        "registry_hcp_score_A": hcp_score,
        "registry_fcc_score_A": fcc_score,
        "slip_vectors_cart_A": [vector.tolist() for vector in shortest],
    }


def analyze_close_packed_surface(structure: Any, layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A) -> dict[str, Any]:
    vacuum = validate_vacuum_axis_for_structure(structure, "c")
    layers, heights = _cluster_surface_layers(structure, layer_tolerance_A)
    if len(layers) < 3:
        raise ValueError(f"At least three substrate layers are required; detected {len(layers)} layer(s).")
    top_indices, second_indices, third_indices = layers[-1], layers[-2], layers[-3]
    normal = _surface_normal(structure)
    lattice = _fit_triangular_lattice(structure, top_indices, normal)
    registry = _registry_and_slip_vectors(
        structure,
        top_indices,
        second_indices,
        third_indices,
        np.asarray(lattice["basis_u_cart_A"], dtype=float),
        np.asarray(lattice["basis_v_cart_A"], dtype=float),
        float(lattice["d_nn_A"]),
    )
    return {
        "vacuum_axis": "c",
        "vacuum_gap_A": float(vacuum["vacuum_gap_A"]),
        "vacuum_gap_by_axis_A": vacuum["vacuum_gap_by_axis_A"],
        "layer_tolerance_A": float(layer_tolerance_A),
        "layer_count": len(layers),
        "top_indices_1based": [index + 1 for index in top_indices],
        "second_indices_1based": [index + 1 for index in second_indices],
        "third_indices_1based": [index + 1 for index in third_indices],
        "layer_mean_height_A": [float(np.mean([heights[index] for index in layer])) for layer in layers],
        "surface_normal": normal.tolist(),
        "d_nn_A": float(lattice["d_nn_A"]),
        "basis_u_cart_A": np.asarray(lattice["basis_u_cart_A"], dtype=float).tolist(),
        "basis_v_cart_A": np.asarray(lattice["basis_v_cart_A"], dtype=float).tolist(),
        "basis_angle_degree": float(lattice["basis_angle_degree"]),
        "coordination_fraction": float(lattice["coordination_fraction"]),
        **registry,
    }


def _rotate_axial(point: tuple[int, int], steps: int) -> tuple[int, int]:
    q, r = point
    for _ in range(steps % 6):
        q, r = -r, q + r
    return q, r


def _center_integer_points(points: list[tuple[int, int]], u: np.ndarray, v: np.ndarray) -> list[tuple[int, int]]:
    centroid = np.mean(np.asarray(points, dtype=float), axis=0)
    anchor = min(
        points,
        key=lambda point: (
            float(np.linalg.norm((point[0] - centroid[0]) * u + (point[1] - centroid[1]) * v)),
            point[0],
            point[1],
        ),
    )
    return [(q - anchor[0], r - anchor[1]) for q, r in points]


def regular_slip_region_points(
    shape: str,
    size: int | Sequence[int],
    orientation: int,
    u: np.ndarray,
    v: np.ndarray,
) -> list[tuple[int, int]]:
    normalized = str(shape).strip().lower()
    if normalized == "triangle":
        n = int(size) if not isinstance(size, (tuple, list)) else int(size[0])
        if n <= 0 or orientation not in range(1, 7):
            raise ValueError("triangle requires size > 0 and orientation in 1..6.")
        points = [(q, r) for q in range(n) for r in range(n - q)]
        points = _center_integer_points(points, u, v)
        points = [_rotate_axial(point, orientation - 1) for point in points]
    elif normalized == "parallelogram":
        if not isinstance(size, (tuple, list)) or len(size) != 2:
            raise ValueError("parallelogram size must contain two positive integers.")
        n1, n2 = int(size[0]), int(size[1])
        if n1 <= 0 or n2 <= 0 or orientation not in range(1, 4):
            raise ValueError("parallelogram requires positive size=(n1,n2) and orientation in 1..3.")
        points = _center_integer_points([(q, r) for q in range(n1) for r in range(n2)], u, v)
        points = [_rotate_axial(point, orientation - 1) for point in points]
    elif normalized == "hexagon":
        n = int(size) if not isinstance(size, (tuple, list)) else int(size[0])
        if n <= 0 or orientation != 1:
            raise ValueError("hexagon requires size > 0 and orientation=1.")
        radius = n - 1
        points = [
            (q, r)
            for q in range(-radius, radius + 1)
            for r in range(-radius, radius + 1)
            if max(abs(q), abs(r), abs(q + r)) <= radius
        ]
    else:
        raise ValueError("shape must be triangle, parallelogram, or hexagon.")
    return sorted(set(points))


def _match_region_atoms(
    structure: Any,
    top_indices: Sequence[int],
    center_index: int,
    points: Sequence[tuple[int, int]],
    u: np.ndarray,
    v: np.ndarray,
    d_nn: float,
) -> list[int]:
    tolerance = max(0.15, REGISTRY_TOLERANCE_RATIO * d_nn)
    selected: list[int] = []
    center = np.asarray(structure[center_index].coords, dtype=float)
    for q, r in points:
        target = center + q * u + r * v
        choices = sorted(
            (
                (_full_distance(structure, target, structure[index].coords), index)
                for index in top_indices
            ),
            key=lambda item: (item[0], item[1]),
        )
        if not choices or choices[0][0] > tolerance:
            raise ValueError(
                f"The requested region site ({q},{r}) has no top-layer atom within {tolerance:.3f} A. "
                "Use a larger or more regular lateral supercell."
            )
        index = int(choices[0][1])
        if index in selected:
            raise ValueError(
                "The requested region maps multiple lattice sites onto the same periodic atom. "
                "Increase the slab lateral supercell or reduce the region size."
            )
        selected.append(index)
    return selected


def _periodic_stripe_indices(
    structure: Any,
    top_indices: Sequence[int],
    center_index: int,
    band_width_rows: int,
    orientation: int,
) -> list[int]:
    """Select a periodic high-symmetry stripe containing ``band_width_rows``.

    The three orientations use periodic row phases ``b*``, ``a*`` and
    ``a*+b*`` respectively.  This produces a shifted band bounded by two
    parallel walls without exposing internal triangular-lattice coordinates.
    """

    if band_width_rows <= 0:
        raise ValueError("periodic_stripe_pair requires a positive full-shift band width.")
    if orientation not in {1, 2, 3}:
        raise ValueError("periodic_stripe_pair orientation must be 1, 2, or 3.")
    center_frac = np.asarray(structure[center_index].frac_coords, dtype=float)

    def phase(frac: np.ndarray) -> float:
        if orientation == 1:
            return float(frac[1] % 1.0)
        if orientation == 2:
            return float(frac[0] % 1.0)
        return float((frac[0] + frac[1]) % 1.0)

    center_phase = phase(center_frac)
    records: list[tuple[float, int]] = []
    for index in top_indices:
        value = phase(np.asarray(structure[int(index)].frac_coords, dtype=float))
        signed = (value - center_phase + 0.5) % 1.0 - 0.5
        records.append((signed, int(index)))
    # Cluster numerical row phases; mildly relaxed atoms on one row may not
    # have bit-identical fractional values.
    tolerance = 2.0e-3
    rows: list[dict[str, Any]] = []
    for signed, index in sorted(records):
        target = next((row for row in rows if abs(float(row["mean"]) - signed) <= tolerance), None)
        if target is None:
            rows.append({"mean": signed, "values": [signed], "indices": [index]})
        else:
            target["values"].append(signed)
            target["indices"].append(index)
            target["mean"] = float(np.mean(target["values"]))
    if band_width_rows >= len(rows):
        raise ValueError(
            f"periodic_stripe_pair requested {band_width_rows} shifted row(s), but the top layer has only "
            f"{len(rows)} periodic row(s) in orientation {orientation}; leave unshifted rows outside the band."
        )
    chosen_rows = sorted(rows, key=lambda row: (abs(float(row["mean"])), float(row["mean"])))[:band_width_rows]
    selected = sorted(index for row in chosen_rows for index in row["indices"])
    if not selected or len(selected) == len(top_indices):
        raise ValueError("periodic_stripe_pair must retain both shifted and unshifted top-layer atoms.")
    return selected


def analyze_transition_width_capacity(
    structure: Any,
    analysis: dict[str, Any],
    *,
    center_atom: int,
    shape: str,
    size: int | Sequence[int],
    orientation: int,
    domain_topology: str = "patch",
) -> dict[str, Any]:
    """Preflight the atomic-row capacity before any slip direction is tried."""

    center_index = int(center_atom) - 1
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    if center_index not in top_indices:
        raise ValueError(f"center_atom={center_atom} is not in the detected top layer.")
    topology = str(domain_topology).strip().lower()
    if topology == "periodic_stripe_pair":
        band_width = int(size[0]) if isinstance(size, (tuple, list)) else int(size)
        selected = set(_periodic_stripe_indices(structure, top_indices, center_index, band_width, orientation))
        capacity_shape = topology
    elif topology == "patch":
        u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
        v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
        points = regular_slip_region_points(shape, size, orientation, u, v)
        selected = set(
            _match_region_atoms(
                structure,
                top_indices,
                center_index,
                points,
                u,
                v,
                float(analysis["d_nn_A"]),
            )
        )
        capacity_shape = shape
    else:
        raise ValueError("domain_topology must be patch or periodic_stripe_pair.")
    edges = _top_neighbor_edges(structure, top_indices, float(analysis["d_nn_A"]))
    capacity = _transition_capacity(top_indices, edges, selected, shape=capacity_shape, size=size)
    capacity["selected_indices_1based"] = sorted(index + 1 for index in selected)
    capacity["domain_topology"] = topology
    return capacity


def _shifted_fractional_coordinates(structure: Any, selected: set[int], shift: np.ndarray) -> np.ndarray:
    fractional = np.asarray(structure.frac_coords, dtype=float).copy()
    delta = np.asarray(structure.lattice.get_fractional_coords(shift), dtype=float)
    for index in selected:
        fractional[index, 0] = (fractional[index, 0] + delta[0]) % 1.0
        fractional[index, 1] = (fractional[index, 1] + delta[1]) % 1.0
    return fractional


def _conflict_edges(
    structure: Any,
    shifted_fractional: np.ndarray,
    selected: set[int],
    top_indices: Sequence[int],
    threshold: float,
) -> list[tuple[int, int, float]]:
    edges: list[tuple[int, int, float]] = []
    unshifted = sorted(set(top_indices) - selected)
    for left in sorted(selected):
        shifted_cart = structure.lattice.get_cartesian_coords(shifted_fractional[left])
        for right in unshifted:
            distance = _full_distance(structure, shifted_cart, structure[right].coords)
            if distance < threshold - 1e-10:
                edges.append((left, right, distance))
    return edges


def _minimum_delete_cover(edges: Sequence[tuple[int, int, float]], selected: set[int], atom_count: int) -> set[int]:
    if not edges:
        return set()
    nx, *_ = _require_geometry_dependencies()
    graph = nx.DiGraph()
    source = ("source", -1)
    sink = ("sink", -1)
    scale = atom_count + 1
    finite_total = 0
    left_nodes = sorted({left for left, _, _ in edges})
    right_nodes = sorted({right for _, right, _ in edges})
    for index in left_nodes:
        weight = scale + 1
        graph.add_edge(source, ("shifted", index), capacity=weight)
        finite_total += weight
    for index in right_nodes:
        weight = scale
        graph.add_edge(("unshifted", index), sink, capacity=weight)
        finite_total += weight
    infinite = finite_total + 1
    for left, right, _ in sorted(edges):
        graph.add_edge(("shifted", left), ("unshifted", right), capacity=infinite)
    _, partition = nx.minimum_cut(graph, source, sink, capacity="capacity")
    reachable, non_reachable = partition
    cover = {index for index in left_nodes if ("shifted", index) in non_reachable}
    cover.update(index for index in right_nodes if ("unshifted", index) in reachable)
    return cover


def _build_structure(structure: Any, fractional: np.ndarray, deleted: set[int]) -> tuple[Any, dict[int, int | None]]:
    from pymatgen.core import Structure

    keep = [index for index in range(len(structure)) if index not in deleted]
    properties = {
        name: [values[index] for index in keep]
        for name, values in structure.site_properties.items()
    }
    output = Structure(
        structure.lattice,
        [structure[index].species for index in keep],
        [fractional[index] for index in keep],
        coords_are_cartesian=False,
        site_properties=properties,
    )
    mapping: dict[int, int | None] = {}
    output_index = 1
    for original in range(len(structure)):
        if original in deleted:
            mapping[original + 1] = None
        else:
            mapping[original + 1] = output_index
            output_index += 1
    return output, mapping


def _minimum_interatomic_distance(structure: Any, search_cutoff_A: float | None = None) -> float | None:
    if len(structure) < 2:
        return None
    try:
        from ase.neighborlist import neighbor_list
        from pymatgen.io.ase import AseAtomsAdaptor

        atoms = AseAtomsAdaptor.get_atoms(structure)
        atoms.pbc = (True, True, False)
        cutoff = float(search_cutoff_A or 5.0)
        for _ in range(4):
            distances = np.asarray(neighbor_list("d", atoms, cutoff, self_interaction=False), dtype=float)
            distances = distances[distances > 1e-10]
            if distances.size:
                return float(np.min(distances))
            cutoff *= 2.0
    except Exception:
        pass
    minimum = math.inf
    for left in range(len(structure)):
        for right in range(left + 1, len(structure)):
            minimum = min(minimum, _full_distance(structure, structure[left].coords, structure[right].coords))
    return float(minimum) if math.isfinite(minimum) else None


def _evaluate_candidate(
    structure: Any,
    analysis: dict[str, Any],
    selected: set[int],
    direction: int,
    boundary_mode: str,
    conflict_alpha: float,
) -> tuple[dict[str, Any], Any, dict[int, int | None]]:
    shift = np.asarray(analysis["slip_vectors_cart_A"][direction - 1], dtype=float)
    fractional = _shifted_fractional_coordinates(structure, selected, shift)
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    threshold = float(conflict_alpha) * float(analysis["d_nn_A"])
    edges = _conflict_edges(structure, fractional, selected, top_indices, threshold)
    if boundary_mode == "preserve_shifted":
        deleted = {right for _, right, _ in edges}
    elif boundary_mode == "minimum_delete":
        deleted = _minimum_delete_cover(edges, selected, len(structure))
    else:
        raise ValueError("boundary_mode must be preserve_shifted or minimum_delete.")
    output, mapping = _build_structure(structure, fractional, deleted)
    remaining_edges = [edge for edge in edges if edge[0] not in deleted and edge[1] not in deleted]
    distance_search = 1.5 * float(analysis["d_nn_A"])
    original_min = _minimum_interatomic_distance(structure, distance_search)
    final_min = _minimum_interatomic_distance(output, distance_search)
    overlap_cutoff = min(0.55 * float(analysis["d_nn_A"]), 0.90 * original_min) if original_min is not None else 0.55 * float(analysis["d_nn_A"])
    errors: list[str] = []
    if remaining_edges:
        errors.append(f"{len(remaining_edges)} boundary conflict(s) remain after repair.")
    if final_min is not None and final_min < overlap_cutoff - 1e-10:
        errors.append(
            f"Final minimum distance {final_min:.6f} A is below the overlap cutoff {overlap_cutoff:.6f} A."
        )
    vacuum = validate_vacuum_axis_for_structure(output, "c")
    deleted_shifted = sorted(deleted & selected)
    deleted_unshifted = sorted(deleted - selected)
    candidate = {
        "direction": direction,
        "shift_vector_cart_A": shift.tolist(),
        "shift_length_A": float(np.linalg.norm(shift)),
        "target_registry": analysis["target_registry"],
        "conflict_threshold_A": threshold,
        "conflict_edge_count": len(edges),
        "minimum_conflict_distance_A": min((edge[2] for edge in edges), default=None),
        "deleted_total": len(deleted),
        "deleted_shifted": len(deleted_shifted),
        "deleted_unshifted": len(deleted_unshifted),
        "deleted_indices_1based": [index + 1 for index in sorted(deleted)],
        "deleted_shifted_indices_1based": [index + 1 for index in deleted_shifted],
        "deleted_unshifted_indices_1based": [index + 1 for index in deleted_unshifted],
        "conflict_edges_1based": [
            {"shifted": left + 1, "unshifted": right + 1, "distance_A": distance}
            for left, right, distance in edges
        ],
        "minimum_distance_before_A": original_min,
        "minimum_distance_after_A": final_min,
        "overlap_cutoff_A": overlap_cutoff,
        "vacuum_gap_A": float(vacuum["vacuum_gap_A"]),
        "valid": not errors,
        "validation_errors": errors,
    }
    return candidate, output, mapping


def surface_slip(
    structure: Any,
    shape: str = "triangle",
    center_atom: int = 1,
    size: int | Sequence[int] = 1,
    orientation: int = 1,
    slip_direction: str | int = "auto",
    boundary_mode: str = "preserve_shifted",
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
) -> SurfaceSlipResult:
    if conflict_alpha <= 0 or conflict_alpha >= 1:
        raise ValueError("conflict_alpha must be between 0 and 1.")
    analysis = analyze_close_packed_surface(structure, layer_tolerance_A=layer_tolerance_A)
    center_index = int(center_atom) - 1
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    if center_index not in top_indices:
        raise ValueError(f"center_atom={center_atom} is not in the detected top layer.")
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    points = regular_slip_region_points(shape, size, orientation, u, v)
    selected = set(
        _match_region_atoms(
            structure,
            top_indices,
            center_index,
            points,
            u,
            v,
            float(analysis["d_nn_A"]),
        )
    )
    candidates: list[dict[str, Any]] = []
    candidate_structures: dict[int, Any] = {}
    candidate_mappings: dict[int, dict[int, int | None]] = {}
    for direction in (1, 2, 3):
        try:
            candidate, output, mapping = _evaluate_candidate(
                structure,
                analysis,
                selected,
                direction,
                boundary_mode,
                conflict_alpha,
            )
            candidates.append(candidate)
            candidate_structures[direction] = output
            candidate_mappings[direction] = mapping
        except Exception as exc:
            candidates.append(
                {
                    "direction": direction,
                    "shift_vector_cart_A": analysis["slip_vectors_cart_A"][direction - 1],
                    "target_registry": analysis["target_registry"],
                    "valid": False,
                    "validation_errors": [str(exc)],
                }
            )
    valid = [candidate for candidate in candidates if candidate.get("valid")]
    if not valid:
        details = "; ".join(
            f"direction {candidate['direction']}: {', '.join(candidate.get('validation_errors', []))}"
            for candidate in candidates
        )
        raise ValueError(f"No slip direction passed validation. {details}")
    if str(slip_direction).strip().lower() == "auto":
        chosen = min(
            valid,
            key=lambda candidate: (
                int(candidate.get("deleted_total", 10**9)),
                int(candidate.get("deleted_shifted", 10**9)),
                int(candidate.get("conflict_edge_count", 10**9)),
                int(candidate["direction"]),
            ),
        )
    else:
        direction = int(slip_direction)
        chosen = next((candidate for candidate in valid if int(candidate["direction"]) == direction), None)
        if chosen is None:
            failed = next((candidate for candidate in candidates if int(candidate["direction"]) == direction), None)
            raise ValueError(f"slip_direction={direction} is invalid: {failed.get('validation_errors') if failed else 'expected 1, 2, or 3'}")
    chosen_direction = int(chosen["direction"])
    analysis.update(
        {
            "shape": str(shape).lower(),
            "size": list(size) if isinstance(size, (tuple, list)) else int(size),
            "orientation": int(orientation),
            "center_atom_1based": int(center_atom),
            "region_lattice_points": [[q, r] for q, r in points],
            "region_atom_count": len(selected),
            "boundary_mode": boundary_mode,
            "conflict_alpha": float(conflict_alpha),
        }
    )
    return SurfaceSlipResult(
        structure=candidate_structures[chosen_direction],
        analysis=analysis,
        candidates=candidates,
        selected_direction=chosen_direction,
        selected_indices_1based=[index + 1 for index in sorted(selected)],
        deleted_indices_1based=list(chosen.get("deleted_indices_1based", [])),
        original_to_output_index_1based=candidate_mappings[chosen_direction],
        warnings=[],
    )


def _top_neighbor_edges(structure: Any, top_indices: Sequence[int], d_nn: float) -> list[tuple[int, int]]:
    edges: list[tuple[int, int]] = []
    tolerance = TRIANGULAR_LENGTH_TOLERANCE * d_nn
    normal = _surface_normal(structure)
    for offset, left in enumerate(top_indices):
        for right in top_indices[offset + 1 :]:
            distance = _lateral_distance(structure, structure[left].coords, structure[right].coords, normal)
            if abs(distance - d_nn) <= tolerance:
                edges.append((int(left), int(right)))
    if not edges:
        raise ValueError("No top-layer nearest-neighbor graph could be constructed.")
    return edges


def _adjacency_from_edges(nodes: Sequence[int], edges: Sequence[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency = {int(node): set() for node in nodes}
    for left, right in edges:
        adjacency[int(left)].add(int(right))
        adjacency[int(right)].add(int(left))
    return adjacency


def _distances_within_group(
    adjacency: dict[int, set[int]],
    group: set[int],
    boundary: set[int],
) -> dict[int, int]:
    distances = {node: 10**9 for node in group}
    queue = sorted(boundary)
    for node in queue:
        distances[node] = 0
    cursor = 0
    while cursor < len(queue):
        node = queue[cursor]
        cursor += 1
        for neighbor in sorted(adjacency[node]):
            if neighbor not in group or distances[neighbor] <= distances[node] + 1:
                continue
            distances[neighbor] = distances[node] + 1
            queue.append(neighbor)
    return distances


def _transition_capacity(
    top_indices: Sequence[int],
    edges: Sequence[tuple[int, int]],
    selected: set[int],
    *,
    shape: str | None = None,
    size: int | Sequence[int] | None = None,
) -> dict[str, Any]:
    """Return graph-depth limits for keeping both registry-domain cores.

    A transition width ``w`` consumes ``w`` nearest-neighbour rows on each
    side of the requested boundary.  A physically meaningful domain seed must
    retain at least one atom at full shift and one atom at zero shift.
    """

    top = set(int(index) for index in top_indices)
    outside = top - selected
    if not selected or not outside:
        raise ValueError("The requested domain must leave both shifted and unshifted top-layer atoms.")
    adjacency = _adjacency_from_edges(top_indices, edges)
    selected_boundary = {node for node in selected if any(neighbor in outside for neighbor in adjacency[node])}
    outside_boundary = {node for node in outside if any(neighbor in selected for neighbor in adjacency[node])}
    if not selected_boundary or not outside_boundary:
        raise ValueError("No periodic boundary between the requested domain and its surroundings was found.")
    inside_depth = _distances_within_group(adjacency, selected, selected_boundary)
    outside_depth = _distances_within_group(adjacency, outside, outside_boundary)
    selected_max = max((value for value in inside_depth.values() if value < 10**9), default=-1)
    outside_max = max((value for value in outside_depth.values() if value < 10**9), default=-1)
    maximum = min(6, selected_max, outside_max)
    feasible = list(range(1, maximum + 1)) if maximum >= 1 else []
    normalized_shape = str(shape or "patch").lower()
    if normalized_shape == "triangle":
        suggestion = "For width w, a triangular patch normally needs edge size about 3*w+1 (w=2 -> about 7)."
    elif normalized_shape == "parallelogram":
        suggestion = "For width w, both parallelogram dimensions normally need at least 2*w+1 (w=2 -> about 5)."
    elif normalized_shape == "hexagon":
        suggestion = "For width w, a hexagon normally needs edge size at least w+1 (w=2 -> about 3)."
    else:
        suggestion = "Increase both the shifted-band width and the surrounding unshifted rows."
    return {
        "selected_atom_count": len(selected),
        "top_layer_atom_count": len(top),
        "unshifted_atom_count": len(outside),
        "selected_boundary_atom_count": len(selected_boundary),
        "unshifted_boundary_atom_count": len(outside_boundary),
        "selected_max_depth_rows": int(selected_max),
        "unshifted_max_depth_rows": int(outside_max),
        "maximum_feasible_width_rows": int(maximum),
        "feasible_widths": feasible,
        "requested_shape": normalized_shape,
        "requested_size": list(size) if isinstance(size, (tuple, list)) else size,
        "size_guidance": suggestion,
        "selected_boundary_indices_1based": sorted(index + 1 for index in selected_boundary),
        "unshifted_boundary_indices_1based": sorted(index + 1 for index in outside_boundary),
    }


def _transition_capacity_error(width: int, capacity: dict[str, Any]) -> str:
    feasible = capacity.get("feasible_widths", [])
    return (
        f"transition width {width} cannot retain both full-shift and unshifted cores: "
        f"selected depth={capacity.get('selected_max_depth_rows')} row(s), "
        f"unshifted depth={capacity.get('unshifted_max_depth_rows')} row(s), "
        f"feasible widths={feasible or 'none'}, selected/top atoms="
        f"{capacity.get('selected_atom_count')}/{capacity.get('top_layer_atom_count')}. "
        f"{capacity.get('size_guidance')} Increase the patch/band and lateral supercell, "
        "or choose auto/a smaller width."
    )


def _continuous_disregistry_weights(
    top_indices: Sequence[int],
    edges: Sequence[tuple[int, int]],
    selected: set[int],
    width: int,
) -> tuple[dict[int, float], dict[int, str], dict[str, Any]]:
    if width < 1 or width > 6:
        raise ValueError("transition_width_rows must be between 1 and 6.")
    top = set(int(index) for index in top_indices)
    outside = top - selected
    if not selected or not outside:
        raise ValueError("The requested patch must leave both shifted and unshifted top-layer atoms.")
    adjacency = _adjacency_from_edges(top_indices, edges)
    selected_boundary = {
        node for node in selected if any(neighbor in outside for neighbor in adjacency[node])
    }
    outside_boundary = {
        node for node in outside if any(neighbor in selected for neighbor in adjacency[node])
    }
    if not selected_boundary or not outside_boundary:
        raise ValueError("No periodic boundary between the requested patch and its surroundings was found.")
    inside_depth = _distances_within_group(adjacency, selected, selected_boundary)
    outside_depth = _distances_within_group(adjacency, outside, outside_boundary)
    weights: dict[int, float] = {}
    provenance: dict[int, str] = {}
    for node in sorted(selected):
        fraction = min((inside_depth[node] + 1) / (width + 1), 1.0)
        weight = 0.5 + 0.5 * fraction
        weights[node] = weight
        provenance[node] = "shifted_interior" if weight >= 1.0 - 1e-12 else "boundary_shifted_side"
    for node in sorted(outside):
        fraction = min((outside_depth[node] + 1) / (width + 1), 1.0)
        weight = 0.5 - 0.5 * fraction
        weights[node] = weight
        provenance[node] = "unshifted_interior" if weight <= 1e-12 else "boundary_unshifted_side"
    shifted_core = sorted(node for node, weight in weights.items() if weight >= 1.0 - 1e-12)
    unshifted_core = sorted(node for node, weight in weights.items() if weight <= 1e-12)
    transition = sorted(node for node, label in provenance.items() if label.startswith("boundary_"))
    if not shifted_core or not unshifted_core:
        missing = []
        if not shifted_core:
            missing.append("full-shift")
        if not unshifted_core:
            missing.append("unshifted")
        raise ValueError(
            f"transition width {width} leaves no {' or '.join(missing)} core. "
            "Increase the patch/band and lateral supercell or use a smaller width."
        )
    return weights, provenance, {
        "requested_patch_atom_count": len(selected),
        "shifted_interior_indices_1based": [index + 1 for index in shifted_core],
        "unshifted_interior_indices_1based": [index + 1 for index in unshifted_core],
        "boundary_indices_1based": [index + 1 for index in transition],
        "disregistry_weight_by_index_1based": {str(index + 1): float(weights[index]) for index in sorted(weights)},
    }


def _profiled_disregistry_weights(weights: dict[int, float], profile: str) -> dict[int, float]:
    """Map a 0--1 disregistry field without moving either ideal core."""

    normalized = str(profile).strip().lower()
    if normalized not in {"linear", "cosine", "tanh", "bridge"}:
        raise ValueError("boundary profile must be linear, cosine, tanh, or bridge.")
    result: dict[int, float] = {}
    scale = 3.0
    denominator = 2.0 * math.tanh(0.5 * scale)
    for index, raw in weights.items():
        value = min(max(float(raw), 0.0), 1.0)
        if value <= 1e-12 or value >= 1.0 - 1e-12:
            mapped = 0.0 if value <= 1e-12 else 1.0
        elif normalized == "linear":
            mapped = value
        elif normalized == "cosine":
            mapped = 0.5 - 0.5 * math.cos(math.pi * value)
        elif normalized == "tanh":
            mapped = (math.tanh(scale * (value - 0.5)) + math.tanh(0.5 * scale)) / denominator
        else:
            mapped = 0.25 if value < 0.5 else (0.75 if value > 0.5 else 0.5)
        result[int(index)] = float(mapped)
    return result


def _boundary_wall_components(
    structure: Any,
    boundary_indices: set[int],
    d_nn: float,
) -> tuple[list[list[int]], dict[int, int]]:
    """Split a periodic stripe boundary into stable wall components."""

    if not boundary_indices:
        return [], {}
    normal = _surface_normal(structure)
    adjacency = {int(index): set() for index in boundary_indices}
    ordered = sorted(boundary_indices)
    for offset, left in enumerate(ordered):
        for right in ordered[offset + 1 :]:
            if _lateral_distance(structure, structure[left].coords, structure[right].coords, normal) <= 1.35 * d_nn:
                adjacency[left].add(right)
                adjacency[right].add(left)
    components: list[list[int]] = []
    unseen = set(ordered)
    while unseen:
        start = min(unseen)
        stack = [start]
        component: list[int] = []
        unseen.remove(start)
        while stack:
            node = stack.pop()
            component.append(node)
            for neighbor in sorted(adjacency[node]):
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    stack.append(neighbor)
        components.append(sorted(component))
    components.sort(key=lambda values: (min(values), len(values)))
    mapping = {index: wall for wall, values in enumerate(components, start=1) for index in values}
    return components, mapping


def _core_fidelity_metrics(
    original: Any,
    transformed: Any,
    provenance: dict[int, str] | Sequence[str],
    shift: Sequence[float],
) -> dict[str, Any]:
    """Measure lateral deviation from the exact unshifted/shifted registry cores."""

    normal = _surface_normal(original)
    expected_shift = np.asarray(shift, dtype=float)
    expected_shift -= float(np.dot(expected_shift, normal)) * normal
    errors: dict[str, list[float]] = {"unshifted": [], "shifted": []}
    items = provenance.items() if isinstance(provenance, dict) else enumerate(provenance)
    for index, label in items:
        if label not in {"unshifted_interior", "shifted_interior"} or int(index) >= len(transformed):
            continue
        actual = _mic_vector(original, original[int(index)].coords, transformed[int(index)].coords)
        actual -= float(np.dot(actual, normal)) * normal
        target = np.zeros(3) if label == "unshifted_interior" else expected_shift
        errors["unshifted" if label == "unshifted_interior" else "shifted"].append(float(np.linalg.norm(actual - target)))
    all_errors = errors["unshifted"] + errors["shifted"]
    return {
        "unshifted_core_count": len(errors["unshifted"]),
        "shifted_core_count": len(errors["shifted"]),
        "unshifted_core_max_lateral_error_A": max(errors["unshifted"], default=0.0),
        "shifted_core_max_lateral_error_A": max(errors["shifted"], default=0.0),
        "core_max_lateral_error_A": max(all_errors, default=0.0),
        "core_rms_lateral_error_A": float(math.sqrt(np.mean(np.square(all_errors)))) if all_errors else 0.0,
        "core_seed_tolerance_A": 1.0e-8,
        "core_seed_valid": bool(all_errors and max(all_errors) <= 1.0e-8),
    }


def _weighted_shift_structure(
    structure: Any,
    top_indices: Sequence[int],
    weights: dict[int, float],
    shift: np.ndarray,
    disregistry_path_cart_A: Sequence[Sequence[float]] | None = None,
) -> Any:
    from pymatgen.core import Structure

    fractional = np.asarray(structure.frac_coords, dtype=float).copy()
    path = [np.asarray(value, dtype=float) for value in (disregistry_path_cart_A or [])]
    if path:
        if np.linalg.norm(path[0]) > 1e-8:
            path.insert(0, np.zeros(3, dtype=float))
        if np.linalg.norm(path[-1] - shift) > 1e-8:
            path.append(np.asarray(shift, dtype=float))
        segments = [float(np.linalg.norm(path[index + 1] - path[index])) for index in range(len(path) - 1)]
        cumulative = np.asarray([0.0, *np.cumsum(segments)], dtype=float)
        if cumulative[-1] <= 1e-12:
            path = []
        else:
            cumulative /= cumulative[-1]

    def displacement(weight: float) -> np.ndarray:
        if not path:
            return weight * np.asarray(shift, dtype=float)
        position = min(max(float(weight), 0.0), 1.0)
        right = int(np.searchsorted(cumulative, position, side="right"))
        right = min(max(right, 1), len(path) - 1)
        left = right - 1
        span = float(cumulative[right] - cumulative[left])
        local = 0.0 if span <= 1e-12 else (position - float(cumulative[left])) / span
        return (1.0 - local) * path[left] + local * path[right]

    for index in top_indices:
        weight = float(weights[int(index)])
        delta = np.asarray(structure.lattice.get_fractional_coords(displacement(weight)), dtype=float)
        fractional[index, 0] = (fractional[index, 0] + delta[0]) % 1.0
        fractional[index, 1] = (fractional[index, 1] + delta[1]) % 1.0
    return Structure(
        structure.lattice,
        [site.species for site in structure],
        fractional,
        coords_are_cartesian=False,
        site_properties={name: list(values) for name, values in structure.site_properties.items()},
    )


def _periodic_boundary_topology_metrics(
    structure: Any,
    top_indices: Sequence[int],
    boundary_indices: set[int],
    second_indices: Sequence[int],
    d_nn: float,
    conflict_alpha: float,
    gap_alpha: float,
) -> dict[str, Any]:
    """Measure the transformed boundary topology under two-dimensional PBC."""

    try:
        from scipy.spatial import Delaunay
    except ModuleNotFoundError as exc:
        raise RuntimeError("Strict registry-boundary validation requires SciPy.") from exc

    normal = _surface_normal(structure)
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(structure.lattice.matrix[1], dtype=float)
    e1 = a_vec - np.dot(a_vec, normal) * normal
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    replicated: list[dict[str, Any]] = []
    for index in top_indices:
        base = np.asarray(structure[int(index)].coords, dtype=float)
        for ia in (-1, 0, 1):
            for ib in (-1, 0, 1):
                cart = base + ia * a_vec + ib * b_vec
                replicated.append(
                    {
                        "xy": np.asarray([np.dot(cart, e1), np.dot(cart, e2)], dtype=float),
                        "index": int(index),
                        "central": ia == 0 and ib == 0,
                    }
                )
    points = np.asarray([record["xy"] for record in replicated], dtype=float)
    triangulation = Delaunay(points)
    triangle_records: list[dict[str, Any]] = []
    seen_triangles: set[tuple[Any, ...]] = set()
    for simplex in triangulation.simplices:
        records = [replicated[int(raw)] for raw in simplex]
        indices = [int(record["index"]) for record in records]
        if len(set(indices)) < 3 or not any(bool(record["central"]) for record in records):
            continue
        if not any(index in boundary_indices for index in indices):
            continue
        vertices = np.asarray([record["xy"] for record in records], dtype=float)
        lengths = [
            float(np.linalg.norm(vertices[0] - vertices[1])),
            float(np.linalg.norm(vertices[1] - vertices[2])),
            float(np.linalg.norm(vertices[2] - vertices[0])),
        ]
        first = vertices[1] - vertices[0]
        second = vertices[2] - vertices[0]
        area2 = abs(float(first[0] * second[1] - first[1] * second[0]))
        if area2 <= 1e-10:
            continue
        circumradius = float(np.prod(lengths) / (2.0 * area2))
        key = tuple(sorted(indices)) + tuple(round(value, 7) for value in sorted(lengths))
        if key in seen_triangles:
            continue
        seen_triangles.add(key)
        triangle_records.append(
            {
                "indices_1based": [index + 1 for index in indices],
                "edge_lengths_A": lengths,
                "maximum_edge_A": max(lengths),
                "circumradius_A": circumradius,
            }
        )

    max_delaunay_edge = max((record["maximum_edge_A"] for record in triangle_records), default=math.inf)
    max_void_radius = max((record["circumradius_A"] for record in triangle_records), default=math.inf)
    top_coordinates = [structure[int(index)].coords for index in top_indices]
    top_distances = _distance_matrix_2d_pbc(structure, top_coordinates)
    coordination: dict[str, int] = {}
    for row, left in enumerate(top_indices):
        values = top_distances[row]
        count = int(
            np.count_nonzero(
                (values >= conflict_alpha * d_nn - 1e-10)
                & (values <= gap_alpha * d_nn + 1e-10)
                & (values > 1e-10)
            )
        )
        coordination[str(int(left) + 1)] = count
    undercoordinated = sorted(index + 1 for index in boundary_indices if coordination.get(str(index + 1), 0) < 4)

    support_by_index: dict[str, dict[str, Any]] = {}
    insufficient_support: list[int] = []
    ordered_boundary = sorted(boundary_indices)
    support_distances = _distance_matrix_2d_pbc(
        structure,
        [structure[index].coords for index in ordered_boundary],
        [structure[int(second)].coords for second in second_indices],
    ) if ordered_boundary and second_indices else np.empty((len(ordered_boundary), 0), dtype=float)
    for row, index in enumerate(ordered_boundary):
        distances = sorted(float(value) for value in support_distances[row])
        bonding = [distance for distance in distances if 0.70 * d_nn <= distance <= 1.35 * d_nn]
        support_by_index[str(index + 1)] = {
            "support_count": len(bonding),
            "nearest_distances_A": distances[:6],
        }
        if len(bonding) < 2:
            insufficient_support.append(index + 1)

    return {
        "transformed_coordination_by_index_1based": coordination,
        "undercoordinated_boundary_indices_1based": undercoordinated,
        "undercoordinated_boundary_count": len(undercoordinated),
        "second_layer_support_by_index_1based": support_by_index,
        "insufficient_second_layer_support_indices_1based": insufficient_support,
        "insufficient_second_layer_support_count": len(insufficient_support),
        "boundary_delaunay_triangle_count": len(triangle_records),
        "boundary_delaunay_max_edge_A": max_delaunay_edge,
        "boundary_delaunay_max_edge_ratio": max_delaunay_edge / d_nn,
        "boundary_max_void_radius_A": max_void_radius,
        "boundary_max_void_radius_ratio": max_void_radius / d_nn,
        "boundary_delaunay_triangles": triangle_records,
    }


def _continuous_boundary_metrics(
    original: Any,
    transformed: Any,
    top_indices: Sequence[int],
    edges: Sequence[tuple[int, int]],
    provenance: dict[int, str],
    d_nn: float,
    conflict_alpha: float,
    gap_alpha: float,
    second_indices: Sequence[int],
) -> dict[str, Any]:
    lengths: list[float] = []
    boundary_lengths: list[float] = []
    short_edges: list[dict[str, Any]] = []
    long_edges: list[dict[str, Any]] = []
    strains: list[float] = []
    for left, right in edges:
        distance = _full_distance(transformed, transformed[left].coords, transformed[right].coords)
        lengths.append(distance)
        strain = distance / d_nn - 1.0
        strains.append(strain)
        is_boundary = str(provenance.get(left, "")).startswith("boundary_") or str(provenance.get(right, "")).startswith("boundary_") or provenance.get(left) != provenance.get(right)
        if is_boundary:
            boundary_lengths.append(distance)
        record = {"left_1based": left + 1, "right_1based": right + 1, "distance_A": distance}
        if distance < conflict_alpha * d_nn - 1e-10:
            short_edges.append(record)
        if distance > gap_alpha * d_nn + 1e-10:
            long_edges.append(record)
    coordination: dict[str, int] = {}
    for left in top_indices:
        count = 0
        for right in top_indices:
            if right == left:
                continue
            distance = _full_distance(transformed, transformed[left].coords, transformed[right].coords)
            if conflict_alpha * d_nn <= distance <= gap_alpha * d_nn:
                count += 1
        coordination[str(left + 1)] = count
    original_min = _minimum_interatomic_distance(original, 1.5 * d_nn)
    final_min = _minimum_interatomic_distance(transformed, 1.5 * d_nn)
    overlap_cutoff = min(0.55 * d_nn, 0.90 * original_min) if original_min is not None else 0.55 * d_nn
    boundary_indices = {
        int(index) for index, label in provenance.items() if str(label).startswith("boundary_")
    }
    topology = _periodic_boundary_topology_metrics(
        transformed,
        top_indices,
        boundary_indices,
        second_indices,
        d_nn,
        conflict_alpha,
        gap_alpha,
    )
    has_delaunay = int(topology["boundary_delaunay_triangle_count"]) > 0
    delaunay_edge_valid = bool(
        has_delaunay
        and float(topology["boundary_delaunay_max_edge_A"]) <= gap_alpha * d_nn + 1e-10
    )
    delaunay_void_valid = bool(
        has_delaunay
        and float(topology["boundary_max_void_radius_A"]) <= 0.85 * d_nn + 1e-10
    )
    delaunay_valid = delaunay_edge_valid and delaunay_void_valid
    valid = (
        not short_edges
        and not long_edges
        and (final_min is None or final_min >= overlap_cutoff - 1e-10)
        and int(topology["undercoordinated_boundary_count"]) == 0
        and int(topology["insufficient_second_layer_support_count"]) == 0
        and delaunay_valid
    )
    validation_errors: list[str] = []
    if short_edges:
        validation_errors.append(f"{len(short_edges)} original NN edge(s) are too short")
    if long_edges:
        validation_errors.append(f"{len(long_edges)} original NN edge(s) are too long")
    if final_min is not None and final_min < overlap_cutoff - 1e-10:
        validation_errors.append(f"minimum distance {final_min:.6f} A is below {overlap_cutoff:.6f} A")
    if topology["undercoordinated_boundary_count"]:
        validation_errors.append(f"{topology['undercoordinated_boundary_count']} boundary atom(s) have coordination below 4")
    if topology["insufficient_second_layer_support_count"]:
        validation_errors.append(
            f"{topology['insufficient_second_layer_support_count']} boundary atom(s) have fewer than two second-layer supports"
        )
    if not has_delaunay:
        validation_errors.append("periodic boundary Delaunay topology contains no auditable boundary triangle")
    else:
        if not delaunay_edge_valid:
            validation_errors.append(
                "periodic boundary Delaunay edge exceeds the long-edge limit "
                f"({float(topology['boundary_delaunay_max_edge_ratio']):.3f} dNN > {float(gap_alpha):.3f} dNN)"
            )
        if not delaunay_void_valid:
            validation_errors.append(
                "periodic boundary void radius exceeds the limit "
                f"({float(topology['boundary_max_void_radius_ratio']):.3f} dNN > 0.850 dNN)"
            )
    return {
        "valid": valid,
        "validation_errors": validation_errors,
        "d_nn_A": d_nn,
        "short_edge_threshold_A": conflict_alpha * d_nn,
        "long_edge_threshold_A": gap_alpha * d_nn,
        "short_edge_count": len(short_edges),
        "long_edge_count": len(long_edges),
        "short_edges": short_edges,
        "long_edges": long_edges,
        "top_nn_min_A": min(lengths) if lengths else None,
        "top_nn_max_A": max(lengths) if lengths else None,
        "boundary_nn_min_A": min(boundary_lengths) if boundary_lengths else None,
        "boundary_nn_max_A": max(boundary_lengths) if boundary_lengths else None,
        "maximum_absolute_bond_strain": max((abs(value) for value in strains), default=0.0),
        "rms_bond_strain": float(math.sqrt(np.mean(np.square(strains)))) if strains else 0.0,
        "coordination_by_index_1based": coordination,
        "undercoordinated_indices_1based": topology["undercoordinated_boundary_indices_1based"],
        "minimum_distance_before_A": original_min,
        "minimum_distance_after_A": final_min,
        "overlap_cutoff_A": overlap_cutoff,
        "boundary_void_radius_limit_A": 0.85 * d_nn,
        "boundary_delaunay_edge_valid": delaunay_edge_valid,
        "boundary_delaunay_void_valid": delaunay_void_valid,
        **topology,
    }


def _evaluate_continuous_direction(
    structure: Any,
    analysis: dict[str, Any],
    selected: set[int],
    direction: int,
    transition_width_rows: str | int,
    conflict_alpha: float,
    gap_alpha: float,
    transition_capacity: dict[str, Any] | None = None,
    disregistry_path_cart_A: Sequence[Sequence[float]] | None = None,
    boundary_profile: str = "linear",
) -> tuple[dict[str, Any], Any | None, dict[int, str] | None]:
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    second_indices = [int(index) - 1 for index in analysis["second_indices_1based"]]
    d_nn = float(analysis["d_nn_A"])
    edges = _top_neighbor_edges(structure, top_indices, d_nn)
    shift = np.asarray(analysis["slip_vectors_cart_A"][direction - 1], dtype=float)
    capacity = transition_capacity or _transition_capacity(top_indices, edges, selected)
    feasible_widths = [int(value) for value in capacity.get("feasible_widths", [])]
    if str(transition_width_rows).lower() == "auto":
        widths: Sequence[int] = feasible_widths
    else:
        requested_width = int(transition_width_rows)
        if requested_width not in feasible_widths:
            return {
                "direction": direction,
                "shift_vector_cart_A": shift.tolist(),
                "shift_length_A": float(np.linalg.norm(shift)),
                "valid": False,
                "attempts": [],
                "transition_capacity": capacity,
                "validation_errors": [_transition_capacity_error(requested_width, capacity)],
            }, None, None
        widths = [requested_width]
    if not widths:
        return {
            "direction": direction,
            "shift_vector_cart_A": shift.tolist(),
            "shift_length_A": float(np.linalg.norm(shift)),
            "valid": False,
            "attempts": [],
            "transition_capacity": capacity,
            "validation_errors": [_transition_capacity_error(1, capacity)],
        }, None, None
    attempts: list[dict[str, Any]] = []
    valid_choices: list[tuple[dict[str, Any], Any, dict[int, str]]] = []
    for width in widths:
        try:
            weights, provenance, regions = _continuous_disregistry_weights(top_indices, edges, selected, int(width))
            weights = _profiled_disregistry_weights(weights, boundary_profile)
            transformed = _weighted_shift_structure(
                structure,
                top_indices,
                weights,
                shift,
                disregistry_path_cart_A=disregistry_path_cart_A,
            )
            core_fidelity = _core_fidelity_metrics(structure, transformed, provenance, shift)
            if not core_fidelity["core_seed_valid"]:
                raise ValueError(
                    "ideal registry core changed during seed construction: max lateral error="
                    f"{float(core_fidelity['core_max_lateral_error_A']):.6e} A"
                )
            metrics = _continuous_boundary_metrics(
                structure,
                transformed,
                top_indices,
                edges,
                provenance,
                d_nn,
                conflict_alpha,
                gap_alpha,
                second_indices,
            )
            attempt = {"width": int(width), "boundary_profile": boundary_profile, **regions, **core_fidelity, **metrics}
            attempts.append(attempt)
            if metrics["valid"]:
                valid_choices.append((attempt, transformed, provenance))
        except Exception as exc:
            attempts.append({"width": int(width), "valid": False, "error": str(exc)})
    if not valid_choices:
        parts: list[str] = []
        for item in attempts:
            detail = item.get("error")
            if not detail:
                errors = item.get("validation_errors", [])
                detail = ", ".join(str(value) for value in errors) if errors else (
                    f"short={item.get('short_edge_count')}, long={item.get('long_edge_count')}"
                )
            parts.append(f"w={item['width']}: {detail}")
        summary = "; ".join(parts)
        return {
            "direction": direction,
            "shift_vector_cart_A": shift.tolist(),
            "shift_length_A": float(np.linalg.norm(shift)),
            "valid": False,
            "attempts": attempts,
            "transition_capacity": capacity,
            "validation_errors": ["No transition width passed geometry validation. " + summary],
        }, None, None
    chosen = min(
        valid_choices,
        key=lambda item: (
            float(item[0].get("boundary_delaunay_max_edge_ratio", math.inf)),
            float(item[0].get("boundary_max_void_radius_ratio", math.inf)),
            float(item[0].get("maximum_absolute_bond_strain", math.inf)),
            float(item[0].get("rms_bond_strain", math.inf)),
            int(item[0]["width"]),
        ),
    )
    metrics, transformed, provenance = chosen
    evaluation = {
        "direction": direction,
        "shift_vector_cart_A": shift.tolist(),
        "shift_length_A": float(np.linalg.norm(shift)),
        "target_registry": analysis["target_registry"],
        "boundary_profile": boundary_profile,
        "disregistry_path_cart_A": [list(map(float, value)) for value in (disregistry_path_cart_A or [])],
        "transition_width_rows": int(metrics["width"]),
        "valid": True,
        "attempts": attempts,
        "evaluated_widths": [int(item["width"]) for item in attempts],
        "valid_width_count": len(valid_choices),
        "transition_capacity": capacity,
        **{key: value for key, value in metrics.items() if key != "width"},
    }
    return evaluation, transformed, provenance


def _projected_xy_basis(structure: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    normal = _surface_normal(structure)
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    e1 = a_vec - np.dot(a_vec, normal) * normal
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    return e1, e2, normal


def _addition_seeds(
    structure: Any,
    top_indices: Sequence[int],
    boundary_indices: set[int],
    d_nn: float,
    conflict_alpha: float,
) -> list[dict[str, Any]]:
    try:
        from scipy.spatial import Delaunay
    except ModuleNotFoundError as exc:
        raise RuntimeError("Boundary density candidates require SciPy.") from exc
    e1, e2, normal = _projected_xy_basis(structure)
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(structure.lattice.matrix[1], dtype=float)
    replicated: list[tuple[np.ndarray, int]] = []
    for index in top_indices:
        base = np.asarray(structure[index].coords, dtype=float)
        for ia in (-1, 0, 1):
            for ib in (-1, 0, 1):
                cart = base + ia * a_vec + ib * b_vec
                replicated.append((np.asarray([np.dot(cart, e1), np.dot(cart, e2)]), int(index)))
    points = np.asarray([item[0] for item in replicated], dtype=float)
    triangulation = Delaunay(points)
    seeds: list[dict[str, Any]] = []
    seen: set[tuple[int, int]] = set()
    for simplex in triangulation.simplices:
        vertices = points[simplex]
        matrix = 2.0 * (vertices[1:] - vertices[0])
        rhs = np.sum(vertices[1:] ** 2, axis=1) - np.sum(vertices[0] ** 2)
        try:
            center2 = np.linalg.solve(matrix, rhs)
        except np.linalg.LinAlgError:
            continue
        support = [replicated[int(item)][1] for item in simplex]
        if not any(index in boundary_indices for index in support):
            continue
        height = float(np.mean([np.dot(np.asarray(structure[index].coords, dtype=float), normal) for index in support]))
        cart = center2[0] * e1 + center2[1] * e2 + height * normal
        frac = np.asarray(structure.lattice.get_fractional_coords(cart), dtype=float)
        frac[0] %= 1.0
        frac[1] %= 1.0
        cart = np.asarray(structure.lattice.get_cartesian_coords(frac), dtype=float)
        key = (round(float(frac[0]), 5), round(float(frac[1]), 5))
        if key in seen:
            continue
        distances = sorted(
            _full_distance(structure, cart, structure[index].coords) for index in top_indices
        )
        if not distances or distances[0] < conflict_alpha * d_nn - 1e-10:
            continue
        bonding = [distance for distance in distances if 0.80 * d_nn <= distance <= 1.25 * d_nn]
        if len(bonding) < 2:
            continue
        seen.add(key)
        score = float(len(bonding) - np.mean([abs(distance / d_nn - 1.0) for distance in bonding]))
        seeds.append(
            {
                "cart_coord": cart.tolist(),
                "frac_coord": frac.tolist(),
                "support_indices_1based": sorted({index + 1 for index in support}),
                "nearest_distance_A": distances[0],
                "bonding_neighbor_count": len(bonding),
                "geometry_score": score,
            }
        )
    return sorted(seeds, key=lambda item: (-float(item["geometry_score"]), item["frac_coord"]))


def _bridge_boundary_seeds(
    structure: Any,
    top_indices: Sequence[int],
    provenance: dict[int, str],
    d_nn: float,
    wall_by_index: dict[int, int],
) -> list[dict[str, Any]]:
    """Generate deterministic same-layer bridge seeds inside active walls.

    These are substrate reconstruction sites, not adsorbate sites.  Conflicts
    with their supporting atoms are intentionally retained for the MILP
    occupancy solver, which may delete the conflicting original sites.
    """

    normal = _surface_normal(structure)
    seeds: list[dict[str, Any]] = []
    seen: set[tuple[int, int]] = set()
    for offset, left in enumerate(top_indices):
        if int(left) not in wall_by_index:
            continue
        for right in top_indices[offset + 1 :]:
            if wall_by_index.get(int(right)) != wall_by_index[int(left)]:
                continue
            left_label = str(provenance.get(int(left), ""))
            right_label = str(provenance.get(int(right), ""))
            if left_label == right_label:
                continue
            vector = _mic_vector(structure, structure[left].coords, structure[right].coords)
            lateral = vector - float(np.dot(vector, normal)) * normal
            distance = float(np.linalg.norm(lateral))
            if not 0.70 * d_nn <= distance <= 1.35 * d_nn:
                continue
            cart = np.asarray(structure[left].coords, dtype=float) + 0.5 * vector
            frac = np.asarray(structure.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            cart = np.asarray(structure.lattice.get_cartesian_coords(frac), dtype=float)
            key = (round(float(frac[0]), 6), round(float(frac[1]), 6))
            if key in seen:
                continue
            seen.add(key)
            seeds.append(
                {
                    "seed_type": "local_bridge_reconstruction",
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                    "support_indices_1based": [int(left) + 1, int(right) + 1],
                    "nearest_distance_A": 0.5 * distance,
                    "bonding_neighbor_count": 2,
                    "geometry_score": 1.0,
                    "wall_id": int(wall_by_index[int(left)]),
                }
            )
    return sorted(seeds, key=lambda item: (int(item["wall_id"]), item["frac_coord"]))


def _assign_seed_walls(
    structure: Any,
    seeds: Sequence[dict[str, Any]],
    wall_by_index: dict[int, int],
    boundary_indices: set[int],
) -> list[dict[str, Any]]:
    assigned: list[dict[str, Any]] = []
    normal = _surface_normal(structure)
    for raw in seeds:
        seed = dict(raw)
        if seed.get("wall_id") is not None:
            assigned.append(seed)
            continue
        supports = [int(value) - 1 for value in seed.get("support_indices_1based", [])]
        votes = [wall_by_index[index] for index in supports if index in wall_by_index]
        if votes:
            seed["wall_id"] = min(set(votes), key=lambda value: (-votes.count(value), value))
        else:
            cart = np.asarray(seed["cart_coord"], dtype=float)
            nearest = min(
                boundary_indices,
                key=lambda index: _lateral_distance(structure, cart, structure[index].coords, normal),
            )
            seed["wall_id"] = int(wall_by_index[nearest])
        assigned.append(seed)
    return assigned


def _milp_wall_occupancies(
    structure: Any,
    wall_indices: Sequence[int],
    fixed_top_indices: Sequence[int],
    addition_seeds: Sequence[dict[str, Any]],
    target_count: int,
    minimum_distance_A: float,
    *,
    max_solutions: int = 4,
    coverage_centers: Sequence[Sequence[float]] | None = None,
    coverage_distance_A: float | None = None,
) -> list[dict[str, Any]]:
    """Enumerate exact-count, non-overlapping boundary occupancies with MILP."""

    from scipy.optimize import Bounds, LinearConstraint, milp

    current = sorted(int(value) for value in wall_indices)
    if target_count < 0:
        return []
    fixed = sorted(int(value) for value in fixed_top_indices)
    current_fixed = _distance_matrix_2d_pbc(
        structure,
        [structure[index].coords for index in current],
        [structure[index].coords for index in fixed],
    ) if current and fixed else np.empty((len(current), 0), dtype=float)
    mandatory_deleted = [
        index
        for row, index in enumerate(current)
        if current_fixed.shape[1] and bool(np.any(current_fixed[row] < minimum_distance_A - 1e-10))
    ]
    available_current = [index for index in current if index not in set(mandatory_deleted)]
    pool: list[dict[str, Any]] = [
        {
            "kind": "existing",
            "index": index,
            "cart_coord": np.asarray(structure[index].coords, dtype=float).tolist(),
            "cost": 0.0,
        }
        for index in available_current
    ]
    seed_coordinates = [np.asarray(raw["cart_coord"], dtype=float) for raw in addition_seeds]
    seed_fixed = _distance_matrix_2d_pbc(
        structure,
        seed_coordinates,
        [structure[index].coords for index in fixed],
    ) if seed_coordinates and fixed else np.empty((len(seed_coordinates), 0), dtype=float)
    for seed_number, raw in enumerate(addition_seeds):
        cart = seed_coordinates[seed_number]
        if seed_fixed.shape[1] and bool(np.any(seed_fixed[seed_number] < minimum_distance_A - 1e-10)):
            continue
        pool.append(
            {
                "kind": "addition",
                "seed_number": seed_number,
                "cart_coord": cart.tolist(),
                "lateral_seed_group": raw.get("lateral_seed_group"),
                "cost": 0.20 - 0.01 * float(raw.get("geometry_score", 0.0)),
            }
        )
    if target_count > len(pool):
        return []
    count = len(pool)
    rows: list[np.ndarray] = []
    lower: list[float] = []
    upper: list[float] = []
    exact = np.ones(count, dtype=float)
    rows.append(exact)
    lower.append(float(target_count))
    upper.append(float(target_count))
    pool_distances = _distance_matrix_2d_pbc(
        structure,
        [item["cart_coord"] for item in pool],
    )
    for left in range(count):
        for right in range(left + 1, count):
            if float(pool_distances[left, right]) < minimum_distance_A - 1e-10:
                row = np.zeros(count, dtype=float)
                row[left] = 1.0
                row[right] = 1.0
                rows.append(row)
                lower.append(-np.inf)
                upper.append(1.0)
    height_groups: dict[str, list[int]] = {}
    for index, item in enumerate(pool):
        group = item.get("lateral_seed_group")
        if item["kind"] == "addition" and group:
            height_groups.setdefault(str(group), []).append(index)
    for members in height_groups.values():
        if len(members) < 2:
            continue
        row = np.zeros(count, dtype=float)
        row[members] = 1.0
        rows.append(row)
        lower.append(-np.inf)
        upper.append(1.0)
    if coverage_centers:
        if coverage_distance_A is None or coverage_distance_A <= 0:
            raise ValueError("coverage_distance_A must be positive when coverage centers are supplied.")
        coverage_matrix = _distance_matrix_2d_pbc(
            structure,
            coverage_centers,
            [item["cart_coord"] for item in pool],
        )
        for center_number, _center in enumerate(coverage_centers):
            eligible = [
                index for index, distance in enumerate(coverage_matrix[center_number])
                if float(distance) <= coverage_distance_A + 1e-10
            ]
            if not eligible:
                return []
            row = np.zeros(count, dtype=float)
            row[eligible] = 1.0
            rows.append(row)
            lower.append(1.0)
            upper.append(np.inf)
    costs = np.asarray([float(item["cost"]) + 1.0e-7 * index for index, item in enumerate(pool)], dtype=float)
    solutions: list[dict[str, Any]] = []
    for _ in range(max(1, int(max_solutions))):
        constraints = LinearConstraint(np.vstack(rows), np.asarray(lower), np.asarray(upper))
        result = milp(
            costs,
            integrality=np.ones(count, dtype=int),
            bounds=Bounds(np.zeros(count), np.ones(count)),
            constraints=constraints,
            options={"time_limit": 15.0},
        )
        if not bool(result.success) or result.x is None:
            break
        selected = {index for index, value in enumerate(result.x) if float(value) >= 0.5}
        deleted = list(mandatory_deleted) + [
            item["index"]
            for index, item in enumerate(pool)
            if item["kind"] == "existing" and index not in selected
        ]
        additions = [
            dict(addition_seeds[int(item["seed_number"])])
            for index, item in enumerate(pool)
            if item["kind"] == "addition" and index in selected
        ]
        solutions.append(
            {
                "deleted_indices_0based": sorted(deleted),
                "additions": additions,
                "objective": float(result.fun),
                "selected_pool_indices": sorted(selected),
            }
        )
        # Exact binary no-good cut: sum(selected) - sum(unselected) <= |selected|-1.
        no_good = np.asarray([1.0 if index in selected else -1.0 for index in range(count)], dtype=float)
        rows.append(no_good)
        lower.append(-np.inf)
        upper.append(float(len(selected) - 1))
    return solutions


def _compact_patch_shell(
    top_indices: Sequence[int],
    edges: Sequence[tuple[int, int]],
    selected: set[int],
    shell_rows: int,
) -> tuple[set[int], set[int], set[int]]:
    """Return the minimal mutable shell outside an exact shifted patch.

    The requested patch itself is never consumed by the shell.  All selected
    atoms remain exact full-shift registry sites; only unshifted atoms within
    ``shell_rows`` graph rows of the patch edge may be removed or replaced.
    """

    if shell_rows < 1 or shell_rows > 3:
        raise ValueError("compact patch boundary shell must contain 1..3 atomic rows.")
    top = set(int(index) for index in top_indices)
    outside = top - selected
    if not selected or not outside:
        raise ValueError("A compact patch must leave both shifted and unshifted top-layer atoms.")
    adjacency = _adjacency_from_edges(top_indices, edges)
    outside_edge = {node for node in outside if any(neighbor in selected for neighbor in adjacency[node])}
    patch_edge = {node for node in selected if any(neighbor in outside for neighbor in adjacency[node])}
    if not outside_edge or not patch_edge:
        raise ValueError("No two-dimensional periodic edge was found around the requested patch.")
    depth = _distances_within_group(adjacency, outside, outside_edge)
    shell = {node for node, value in depth.items() if value < shell_rows}
    unshifted_core = outside - shell
    if not unshifted_core:
        raise ValueError(
            f"A {shell_rows}-row compact boundary shell consumes every unshifted top-layer atom. "
            "Increase the lateral supercell or reduce the shell width."
        )
    return shell, unshifted_core, patch_edge


def _compact_patch_addition_seeds(
    original: Any,
    base: Any,
    top_indices: Sequence[int],
    selected: set[int],
    shell: set[int],
    patch_edge: set[int],
    shift: np.ndarray,
    d_nn: float,
    conflict_alpha: float,
) -> list[dict[str, Any]]:
    """Build a diverse same-element position pool only around a compact edge."""

    normal = _surface_normal(base)
    seeds = _addition_seeds(base, top_indices, shell | patch_edge, d_nn, conflict_alpha)
    for seed in seeds:
        seed.setdefault("seed_type", "periodic_delaunay_void")
    # Directly target the characteristic rigid-registry seam: a cross-domain
    # edge can be about 1.53*dNN (for example 4.49 A on Au(111)).  Its periodic
    # midpoint is a deterministic candidate that closes the actual crack,
    # rather than relying on generic lattice interpolation to find it.
    boundary_context = set(shell) | set(patch_edge)
    for offset, left in enumerate(top_indices):
        for right in top_indices[offset + 1 :]:
            if not ({int(left), int(right)} & boundary_context):
                continue
            if not (
                (int(left) in selected and int(right) in shell)
                or (int(right) in selected and int(left) in shell)
            ):
                continue
            vector = _mic_vector(base, base[int(left)].coords, base[int(right)].coords)
            lateral = vector - float(np.dot(vector, normal)) * normal
            distance = float(np.linalg.norm(lateral))
            if not 1.30 * d_nn < distance < 1.65 * d_nn:
                continue
            cart = np.asarray(base[int(left)].coords, dtype=float) + 0.5 * vector
            frac = np.asarray(base.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            cart = np.asarray(base.lattice.get_cartesian_coords(frac), dtype=float)
            seeds.append(
                {
                    "seed_type": "long_gap_midpoint",
                    "provenance": "added_cross_boundary",
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                    "support_indices_1based": [int(left) + 1, int(right) + 1],
                    "target_gap_length_A": distance,
                    "nearest_distance_A": 0.5 * distance,
                    "bonding_neighbor_count": 2,
                    "geometry_score": 10.0 - abs(distance / d_nn - 1.5),
                }
            )
    # A shell atom may keep its ideal unshifted site or be replaced by a site
    # sampled along the local registry-joining path.  These are occupancy
    # choices, not a displacement field: both ideal cores remain untouched.
    for index in sorted(shell):
        origin = np.asarray(original[index].coords, dtype=float)
        for fraction, label in ((0.25, "quarter_shift"), (0.50, "local_bridge"), (0.75, "three_quarter_shift"), (1.0, "shifted_extension")):
            cart = origin + fraction * np.asarray(shift, dtype=float)
            frac = np.asarray(base.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            cart = np.asarray(base.lattice.get_cartesian_coords(frac), dtype=float)
            distances = sorted(
                (
                    _lateral_distance(base, cart, base[other].coords, normal),
                    int(other),
                )
                for other in top_indices
                if int(other) != int(index)
            )
            support = [other + 1 for distance, other in distances[:4] if distance <= 1.35 * d_nn]
            seeds.append(
                {
                    "seed_type": f"edge_{label}",
                    "provenance": "added_cross_boundary",
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                    "source_shell_index_1based": int(index) + 1,
                    "support_indices_1based": support,
                    "nearest_distance_A": distances[0][0] if distances else None,
                    "bonding_neighbor_count": sum(0.80 * d_nn <= distance <= 1.25 * d_nn for distance, _ in distances),
                    "geometry_score": float(1.0 - abs(fraction - 0.5)),
                }
            )
    unique: dict[tuple[int, int], dict[str, Any]] = {}
    for seed in seeds:
        frac = np.asarray(seed["frac_coord"], dtype=float)
        key = (round(float(frac[0] % 1.0), 6), round(float(frac[1] % 1.0), 6))
        previous = unique.get(key)
        if previous is None or float(seed.get("geometry_score", 0.0)) > float(previous.get("geometry_score", 0.0)):
            unique[key] = seed
    return sorted(
        unique.values(),
        key=lambda item: (
            str(item.get("seed_type", "")),
            tuple(round(float(value), 8) for value in item["frac_coord"][:2]),
        ),
    )


def _expand_boundary_seed_heights(
    structure: Any,
    seeds: Sequence[dict[str, Any]],
    d_nn: float,
    *,
    height_policy: str,
    buckling_max_ratio: float,
    bridge_adatom_max_ratio: float,
) -> list[dict[str, Any]]:
    """Add mutually exclusive planar/outward-height variants to lateral seeds."""

    policy = str(height_policy).strip().lower()
    if policy not in {"planar", "planar_and_outward"}:
        raise ValueError("height_policy must be planar or planar_and_outward.")
    if not 0.0 < buckling_max_ratio <= bridge_adatom_max_ratio:
        raise ValueError("Require 0 < buckling_max_ratio <= bridge_adatom_max_ratio.")
    if bridge_adatom_max_ratio > 1.0:
        raise ValueError("bridge_adatom_max_ratio must not exceed 1.0*dNN.")

    from ase.geometry import get_distances

    normal = _surface_normal(structure)
    cell = np.asarray(structure.lattice.matrix, dtype=float)
    expanded: list[dict[str, Any]] = []
    for seed_number, raw in enumerate(seeds):
        seed = dict(raw)
        base_cart = np.asarray(seed["cart_coord"], dtype=float)
        support = [
            int(index) - 1
            for index in seed.get("support_indices_1based", [])
            if 1 <= int(index) <= len(structure)
        ]
        group = str(seed.get("lateral_seed_group") or f"lateral_{seed_number:05d}")

        def make_variant(family: str, offset_A: float, fitted_offset_A: float | None) -> dict[str, Any]:
            item = dict(seed)
            cart = base_cart + float(offset_A) * normal
            frac = np.asarray(structure.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            cart = np.asarray(structure.lattice.get_cartesian_coords(frac), dtype=float)
            initial_bonds = (
                _distance_matrix_2d_pbc(
                    structure,
                    [cart],
                    [structure[index].coords for index in support],
                )[0].tolist()
                if support else []
            )
            item.update(
                {
                    "cart_coord": cart.tolist(),
                    "frac_coord": frac.tolist(),
                    "lateral_seed_group": group,
                    "height_family": family,
                    "normal_offset_A": float(offset_A),
                    "normal_offset_ratio_dNN": float(offset_A / d_nn),
                    "fitted_normal_offset_A": fitted_offset_A,
                    "initial_support_bond_lengths_A": initial_bonds,
                    "target_support_bond_length_A": float(d_nn),
                }
            )
            # Prefer a chemically connected planar/buckled site over an
            # unnecessarily tall site when all other MILP costs are equal.
            item["geometry_score"] = float(item.get("geometry_score", 0.0)) - 0.05 * float(offset_A / d_nn)
            return item

        expanded.append(make_variant("planar", 0.0, None))
        if policy == "planar" or not support:
            continue

        support_cart = np.asarray([structure[index].coords for index in support], dtype=float)
        vectors, _ = get_distances(
            np.asarray([base_cart], dtype=float),
            support_cart,
            cell=cell,
            pbc=(True, True, False),
        )
        vectors = np.asarray(vectors[0], dtype=float)
        maximum = float(bridge_adatom_max_ratio * d_nn)
        grid = np.linspace(0.0, maximum, 301)
        shifted = vectors[None, :, :] - grid[:, None, None] * normal[None, None, :]
        lengths = np.linalg.norm(shifted, axis=2)
        objective = np.mean(np.square(lengths / d_nn - 1.0), axis=1) + 1.0e-4 * np.square(grid / d_nn)
        fitted_index = int(np.argmin(objective))
        fitted = float(grid[fitted_index])
        fit_improvement = max(0.0, float(objective[0] - objective[fitted_index]))
        if fitted <= 0.02 * d_nn:
            continue
        low = min(fitted, float(buckling_max_ratio * d_nn))
        low_variant = make_variant("buckled_outward", low, fitted)
        low_variant["height_fit_improvement"] = fit_improvement
        low_variant["geometry_score"] = float(low_variant["geometry_score"]) + 10.0 * fit_improvement
        expanded.append(low_variant)
        if fitted > buckling_max_ratio * d_nn + 1e-10:
            high_variant = make_variant("bridge_adatom", fitted, fitted)
            high_variant["height_fit_improvement"] = fit_improvement
            high_variant["geometry_score"] = float(high_variant["geometry_score"]) + 12.0 * fit_improvement
            expanded.append(high_variant)
    return expanded


def _mapped_core_fidelity_metrics(
    original: Any,
    transformed: Any,
    selected: set[int],
    unshifted_core: set[int],
    mapping: dict[int, int | None],
    shift: np.ndarray,
) -> dict[str, Any]:
    normal = _surface_normal(original)
    target_shift = np.asarray(shift, dtype=float)
    target_shift -= float(np.dot(target_shift, normal)) * normal
    shifted_errors: list[float] = []
    unshifted_errors: list[float] = []
    for index, target, records in (
        *[(index, target_shift, shifted_errors) for index in sorted(selected)],
        *[(index, np.zeros(3), unshifted_errors) for index in sorted(unshifted_core)],
    ):
        mapped = mapping.get(index + 1)
        if mapped is None:
            records.append(math.inf)
            continue
        actual = _mic_vector(original, original[index].coords, transformed[int(mapped) - 1].coords)
        actual -= float(np.dot(actual, normal)) * normal
        records.append(float(np.linalg.norm(actual - target)))
    values = shifted_errors + unshifted_errors
    maximum = max(values, default=math.inf)
    return {
        "shifted_core_count": len(shifted_errors),
        "unshifted_core_count": len(unshifted_errors),
        "shifted_core_max_lateral_error_A": max(shifted_errors, default=math.inf),
        "unshifted_core_max_lateral_error_A": max(unshifted_errors, default=math.inf),
        "core_max_lateral_error_A": maximum,
        "core_rms_lateral_error_A": float(math.sqrt(np.mean(np.square(values)))) if values else math.inf,
        "core_seed_tolerance_A": 1.0e-8,
        "core_seed_valid": bool(values and maximum <= 1.0e-8),
    }


def _rotation_about_axis(axis: np.ndarray, angle_degrees: float) -> np.ndarray:
    unit = np.asarray(axis, dtype=float)
    unit /= np.linalg.norm(unit)
    x, y, z = unit
    angle = math.radians(float(angle_degrees))
    cosine = math.cos(angle)
    sine = math.sin(angle)
    cross = np.asarray([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return cosine * np.eye(3) + (1.0 - cosine) * np.outer(unit, unit) + sine * cross


def _reflection_along_axis(axis: np.ndarray, normal: np.ndarray) -> np.ndarray:
    along = np.asarray(axis, dtype=float)
    along -= float(np.dot(along, normal)) * normal
    along /= np.linalg.norm(along)
    norm = np.asarray(normal, dtype=float)
    norm /= np.linalg.norm(norm)
    return 2.0 * np.outer(along, along) + 2.0 * np.outer(norm, norm) - np.eye(3)


def _operation_preserves_labeled_structure(
    structure: Any,
    labels: Sequence[str],
    center_cart: Sequence[float],
    matrix: np.ndarray,
    tolerance_A: float,
) -> bool:
    """Check a finite surface operation with periodic one-to-one matching."""

    from scipy.optimize import linear_sum_assignment

    coordinates = np.asarray([site.coords for site in structure], dtype=float)
    center = np.asarray(center_cart, dtype=float)
    transformed = center + (coordinates - center) @ np.asarray(matrix, dtype=float).T
    keys = [(site.species_string, str(labels[index])) for index, site in enumerate(structure)]
    for key in sorted(set(keys)):
        source = [index for index, value in enumerate(keys) if value == key]
        target = source
        distances = _distance_matrix_2d_pbc(
            structure,
            transformed[source],
            coordinates[target],
        )
        rows, columns = linear_sum_assignment(distances)
        if len(rows) != len(source) or float(np.max(distances[rows, columns], initial=0.0)) > tolerance_A:
            return False
    return True


def _candidate_surface_symmetry_audit(
    original: Any,
    candidate: SurfaceBoundaryCandidate,
    analysis: dict[str, Any],
    selected: set[int],
    center_atom: int,
) -> dict[str, Any]:
    """Report actual candidate stabilizers without assuming a C3 defect."""

    normal = _surface_normal(candidate.structure)
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    d_nn = float(analysis["d_nn_A"])
    tolerance = 0.08 * d_nn
    mapped_center = candidate.original_to_output_index_1based.get(int(center_atom))
    if mapped_center is None:
        return {"candidate_point_group": "unknown", "warnings": ["center atom was deleted"]}
    center = np.asarray(candidate.structure[int(mapped_center) - 1].coords, dtype=float)
    labels = [
        "shifted_core" if label == "shifted_interior"
        else "unshifted_core" if label == "unshifted_interior"
        else "boundary" if "boundary" in label
        else "deeper"
        for label in candidate.provenance
    ]
    rotations: list[int] = []
    mirrors: list[int] = []
    for angle in (60, 120, 180, 240, 300):
        if _operation_preserves_labeled_structure(
            candidate.structure, labels, center, _rotation_about_axis(normal, angle), tolerance
        ):
            rotations.append(angle)
    for angle in (0, 30, 60, 90, 120, 150):
        axis = _rotation_about_axis(normal, angle) @ u
        if _operation_preserves_labeled_structure(
            candidate.structure, labels, center, _reflection_along_axis(axis, normal), tolerance
        ):
            mirrors.append(angle)
    if 60 in rotations:
        point_group = "C6" + ("v" if mirrors else "")
    elif 120 in rotations or 240 in rotations:
        point_group = "C3" + ("v" if mirrors else "")
    elif 180 in rotations:
        point_group = "C2" + ("v" if mirrors else "")
    elif mirrors:
        point_group = "Cs"
    else:
        point_group = "C1"

    shift_vectors = [np.asarray(value, dtype=float) for value in analysis["slip_vectors_cart_A"]]
    chosen = shift_vectors[int(candidate.direction) - 1]
    direction_star: list[int] = []
    for angle in (0, 120, 240):
        rotated = _rotation_about_axis(normal, angle) @ chosen
        match = min(range(3), key=lambda index: float(np.linalg.norm(rotated - shift_vectors[index])))
        if float(np.linalg.norm(rotated - shift_vectors[match])) <= tolerance:
            direction_star.append(match + 1)
    direction_star = list(dict.fromkeys(direction_star))
    return {
        "candidate_point_group": point_group,
        "candidate_rotation_angles_deg": rotations,
        "candidate_mirror_axes_from_u_deg": mirrors,
        "matching_tolerance_A": tolerance,
        "direction_star": direction_star,
        "c3_relates_directions": len(direction_star) == 3,
        "single_candidate_has_c3": point_group.startswith("C3") or point_group.startswith("C6"),
        "note": (
            "C3 relates separate slip-direction variants; it is not a symmetry of this single candidate."
            if len(direction_star) == 3 and not (point_group.startswith("C3") or point_group.startswith("C6"))
            else "Candidate symmetry was tested directly against species and registry-region labels."
        ),
    }


def _compact_patch_boundary_ensemble(
    structure: Any,
    analysis: dict[str, Any],
    selected: set[int],
    *,
    shape: str,
    size: int | Sequence[int],
    orientation: int,
    center_atom: int,
    slip_direction: str | int,
    shell_rows: str | int,
    conflict_alpha: float,
    gap_alpha: float,
    delta_values: Sequence[int],
    max_candidates: int,
    boundary_element: str,
    search_preset: str,
    height_policy: str,
    buckling_max_ratio: float,
    bridge_adatom_max_ratio: float,
    symmetry_mode: str,
    expand_direction_star: bool,
) -> SurfaceBoundaryEnsemble:
    """Search a minimal reconstructed shell around an otherwise ideal patch."""

    timing_started = time.perf_counter()
    seed_pool_seconds = 0.0
    milp_seconds = 0.0
    topology_seconds = 0.0
    symmetry_seconds = 0.0
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    second_indices = [int(index) - 1 for index in analysis["second_indices_1based"]]
    d_nn = float(analysis["d_nn_A"])
    edges = _top_neighbor_edges(structure, top_indices, d_nn)
    requested_shells = [1, 2, 3] if str(shell_rows).strip().lower() == "auto" else [int(shell_rows)]
    requested_directions = (1, 2, 3) if str(slip_direction).strip().lower() == "auto" else (int(slip_direction),)
    solutions_per_delta = {"conservative": 8, "balanced": 32, "broad": 64}[search_preset]
    direction_evaluations: list[dict[str, Any]] = []
    candidates_by_direction: dict[int, list[SurfaceBoundaryCandidate]] = {}
    rejected: list[dict[str, Any]] = []

    for direction in requested_directions:
        shift = np.asarray(analysis["slip_vectors_cart_A"][direction - 1], dtype=float)
        direction_candidates: list[SurfaceBoundaryCandidate] = []
        attempts: list[dict[str, Any]] = []
        for width in requested_shells:
            try:
                shell, unshifted_core, patch_edge = _compact_patch_shell(top_indices, edges, selected, int(width))
            except Exception as exc:
                attempts.append({"shell_rows": int(width), "valid": False, "reason": str(exc)})
                continue
            weights = {index: (1.0 if index in selected else 0.0) for index in top_indices}
            base = _weighted_shift_structure(structure, top_indices, weights, shift)
            base_provenance = ["deeper_layer"] * len(base)
            for index in selected:
                base_provenance[index] = "shifted_interior"
            for index in unshifted_core:
                base_provenance[index] = "unshifted_interior"
            for index in shell:
                base_provenance[index] = "boundary_unshifted_side"
            seed_started = time.perf_counter()
            seed_pool = _compact_patch_addition_seeds(
                structure, base, top_indices, selected, shell, patch_edge, shift, d_nn, conflict_alpha
            )
            seed_pool = _expand_boundary_seed_heights(
                base,
                seed_pool,
                d_nn,
                height_policy=height_policy,
                buckling_max_ratio=buckling_max_ratio,
                bridge_adatom_max_ratio=bridge_adatom_max_ratio,
            )
            seed_pool_seconds += time.perf_counter() - seed_started
            before_count = len(direction_candidates)
            for delta in ([0] if 0 in delta_values else []) + [value for value in delta_values if value != 0]:
                target_count = len(shell) + int(delta)
                fixed_top = sorted(selected | unshifted_core)
                height_families = sorted({str(seed.get("height_family", "planar")) for seed in seed_pool})
                family_pools = [
                    (family, [seed for seed in seed_pool if str(seed.get("height_family", "planar")) == family])
                    for family in height_families
                ]
                per_family_limit = max(
                    1,
                    int(math.ceil(min(solutions_per_delta, max_candidates) / max(len(family_pools), 1))),
                )
                solutions = []
                seen_solution_keys: set[tuple[Any, ...]] = set()
                for requested_height_family, family_pool in family_pools:
                    milp_started = time.perf_counter()
                    family_solutions = _milp_wall_occupancies(
                        base,
                        sorted(shell),
                        fixed_top,
                        family_pool,
                        target_count,
                        conflict_alpha * d_nn,
                        max_solutions=per_family_limit,
                        coverage_centers=[base[index].coords for index in sorted(patch_edge)],
                        coverage_distance_A=gap_alpha * d_nn,
                    )
                    milp_seconds += time.perf_counter() - milp_started
                    for solution in family_solutions:
                        key = (
                            tuple(solution["deleted_indices_0based"]),
                            tuple(
                                sorted(
                                    (
                                        str(seed.get("lateral_seed_group", "")),
                                        str(seed.get("height_family", "planar")),
                                    )
                                    for seed in solution["additions"]
                                )
                            ),
                        )
                        if key in seen_solution_keys:
                            continue
                        seen_solution_keys.add(key)
                        solution["requested_height_family"] = requested_height_family
                        solutions.append(solution)
                if not solutions:
                    rejected.append(
                        {
                            "direction": direction,
                            "boundary_shell_rows": int(width),
                            "delta_n_boundary": int(delta),
                            "reason": "MILP found no exact-count compact-boundary occupancy",
                        }
                    )
                for solution in solutions:
                    candidate_structure, provenance, mapping, added = _density_candidate_structure(
                        base,
                        base_provenance,
                        boundary_element,
                        solution["additions"],
                        solution["deleted_indices_0based"],
                    )
                    fidelity = _mapped_core_fidelity_metrics(
                        structure, candidate_structure, selected, unshifted_core, mapping, shift
                    )
                    if not fidelity["core_seed_valid"]:
                        rejected.append(
                            {
                                "direction": direction,
                                "boundary_shell_rows": int(width),
                                "reason": "an ideal registry core changed during compact-boundary construction",
                                **fidelity,
                            }
                        )
                        continue
                    final_min = _minimum_interatomic_distance(candidate_structure, 1.5 * d_nn)
                    if final_min is None or final_min < conflict_alpha * d_nn - 1e-10:
                        rejected.append(
                            {
                                "direction": direction,
                                "boundary_shell_rows": int(width),
                                "reason": "minimum distance is below the compact-boundary safety threshold",
                                "minimum_distance_A": final_min,
                            }
                        )
                        continue
                    candidate_top = [index for index, label in enumerate(provenance) if label != "deeper_layer"]
                    candidate_boundary = {index for index, label in enumerate(provenance) if "boundary" in label}
                    candidate_second = [
                        int(mapped) - 1
                        for original in analysis["second_indices_1based"]
                        for mapped in [mapping.get(int(original))]
                        if mapped is not None
                    ]
                    topology_started = time.perf_counter()
                    topology = _periodic_boundary_topology_metrics(
                        candidate_structure,
                        candidate_top,
                        candidate_boundary,
                        candidate_second,
                        d_nn,
                        conflict_alpha,
                        gap_alpha,
                    )
                    topology_seconds += time.perf_counter() - topology_started
                    mapped_patch_edge = [
                        int(mapping[index + 1]) - 1
                        for index in sorted(patch_edge)
                        if mapping.get(index + 1) is not None
                    ]
                    ordered_candidate_boundary = sorted(candidate_boundary)
                    seam_matrix = _distance_matrix_2d_pbc(
                        candidate_structure,
                        [candidate_structure[index].coords for index in mapped_patch_edge],
                        [candidate_structure[index].coords for index in ordered_candidate_boundary],
                    ) if mapped_patch_edge and ordered_candidate_boundary else np.empty((len(mapped_patch_edge), 0))
                    seam_connector_distances = {}
                    for row, index in enumerate(mapped_patch_edge):
                        eligible = [
                            float(distance)
                            for column, distance in enumerate(seam_matrix[row])
                            if ordered_candidate_boundary[column] != index
                        ]
                        if eligible:
                            seam_connector_distances[str(index + 1)] = min(eligible)
                    seam_max = max(seam_connector_distances.values(), default=math.inf)
                    hard_errors: list[str] = []
                    if seam_max > gap_alpha * d_nn + 1e-10:
                        hard_errors.append(
                            f"a shifted patch-edge atom is {seam_max / d_nn:.3f} dNN from its nearest boundary connector"
                        )
                    if float(topology["boundary_max_void_radius_ratio"]) > 1.10 + 1e-10:
                        hard_errors.append(
                            f"boundary void radius {float(topology['boundary_max_void_radius_ratio']):.3f} dNN exceeds 1.100 dNN"
                        )
                    if hard_errors:
                        rejected.append(
                            {
                                "direction": direction,
                                "boundary_shell_rows": int(width),
                                "delta_n_boundary": int(delta),
                                "reason": "; ".join(hard_errors),
                                "topology": topology,
                            }
                        )
                        continue
                    addition_types = sorted({str(item.get("seed_type", "periodic_delaunay_void")) for item in solution["additions"]})
                    height_families = sorted({str(item.get("height_family", "planar")) for item in solution["additions"]}) or ["planar"]
                    if not solution["deleted_indices_0based"] and not addition_types:
                        family = "compact_ideal_join"
                    elif addition_types:
                        family = "compact_" + "+".join(addition_types)
                    else:
                        family = "compact_vacancy"
                    delta_actual = len(candidate_structure) - len(base)
                    geometry = {
                        **fidelity,
                        "construction_mode": "boundary_ensemble",
                        "domain_topology": "patch",
                        "boundary_model": "compact_patch_shell",
                        "soliton_wall_used": False,
                        "shifted_band_used": False,
                        "candidate_family": family,
                        "search_preset": search_preset,
                        "core_policy": "exact_patch_staged",
                        "boundary_shell_rows": int(width),
                        "transition_width_rows": 0,
                        "requested_patch_atom_count": len(selected),
                        "mutable_patch_atom_count": 0,
                        "active_boundary_atom_count_before": len(shell),
                        "active_boundary_indices_1based": sorted(index + 1 for index in shell),
                        "patch_edge_indices_1based": sorted(index + 1 for index in patch_edge),
                        "delta_n_boundary": delta_actual,
                        "delta_n_by_wall": [],
                        "addition_seed_records": list(solution["additions"]),
                        "height_families": height_families,
                        "maximum_added_normal_offset_A": max(
                            (float(item.get("normal_offset_A", 0.0)) for item in solution["additions"]),
                            default=0.0,
                        ),
                        "height_policy": height_policy,
                        "milp_objective": float(solution["objective"]),
                        "minimum_distance_after_density_change_A": final_min,
                        "patch_edge_connector_distance_by_index_1based_A": seam_connector_distances,
                        "patch_edge_max_connector_distance_A": seam_max,
                        "patch_edge_max_connector_distance_ratio": seam_max / d_nn,
                        "strict_transformed_topology": topology,
                        "undercoordinated_boundary_count": int(topology["undercoordinated_boundary_count"]),
                        "insufficient_second_layer_support_count": int(topology["insufficient_second_layer_support_count"]),
                        "geometry_screening_only": True,
                        "energy_rank_available": False,
                    }
                    direction_candidates.append(
                        SurfaceBoundaryCandidate(
                            structure=candidate_structure,
                            candidate_id="pending",
                            direction=direction,
                            transition_width_rows=0,
                            delta_n=delta_actual,
                            boundary_element=boundary_element,
                            provenance=provenance,
                            original_to_output_index_1based=mapping,
                            added_indices_1based=added,
                            deleted_indices_1based=[int(index) + 1 for index in solution["deleted_indices_0based"]],
                            geometry_metrics=geometry,
                            warnings=[
                                "Compact-boundary geometry screening is not an energetic stability prediction."
                            ],
                        )
                    )
            attempts.append(
                {
                    "shell_rows": int(width),
                    "valid": len(direction_candidates) > before_count,
                    "candidate_count": len(direction_candidates) - before_count,
                    "active_boundary_atom_count": len(shell),
                    "addition_seed_count": len(seed_pool),
                }
            )
            # auto deliberately chooses the smallest shell that produces any
            # strict candidate; wider shells are not searched gratuitously.
            if str(shell_rows).strip().lower() == "auto" and len(direction_candidates) > before_count:
                break
        fingerprints: set[str] = set()
        unique: list[SurfaceBoundaryCandidate] = []
        for candidate in sorted(
            direction_candidates,
            key=lambda item: (
                float(item.geometry_metrics["strict_transformed_topology"]["boundary_delaunay_max_edge_ratio"]),
                float(item.geometry_metrics["strict_transformed_topology"]["boundary_max_void_radius_ratio"]),
                int(item.geometry_metrics["undercoordinated_boundary_count"]),
                int(item.geometry_metrics["insufficient_second_layer_support_count"]),
                abs(int(item.delta_n)),
                str(item.geometry_metrics["candidate_family"]),
            ),
        ):
            fingerprint = _candidate_structure_fingerprint(candidate.structure)
            if fingerprint in fingerprints:
                continue
            fingerprints.add(fingerprint)
            unique.append(candidate)
        candidates_by_direction[direction] = unique[:max_candidates]
        best_geometry = unique[0].geometry_metrics if unique else {}
        best = best_geometry.get("strict_transformed_topology", {})
        direction_evaluations.append(
            {
                "direction": direction,
                "shift_vector_cart_A": shift.tolist(),
                "shift_length_A": float(np.linalg.norm(shift)),
                "target_registry": analysis["target_registry"],
                "valid": bool(unique),
                "candidate_count": len(unique),
                "attempts": attempts,
                "boundary_shell_rows": best_geometry.get("boundary_shell_rows"),
                "patch_edge_max_connector_distance_ratio": best_geometry.get("patch_edge_max_connector_distance_ratio"),
                "boundary_delaunay_max_edge_ratio": best.get("boundary_delaunay_max_edge_ratio"),
                "boundary_max_void_radius_ratio": best.get("boundary_max_void_radius_ratio"),
            }
        )

    valid_directions = [item for item in direction_evaluations if item["valid"]]
    if not valid_directions:
        reasons = "; ".join(str(item.get("reason")) for item in rejected[:12])
        raise ValueError(
            "No compact ideal-patch boundary candidate passed the short-contact and gap checks. "
            + reasons
            + " Increase the lateral supercell or use a larger patch; the ideal cores were not distorted."
        )
    if str(slip_direction).strip().lower() == "auto":
        selected_eval = min(
            valid_directions,
            key=lambda item: (
                float(item.get("boundary_delaunay_max_edge_ratio") or math.inf),
                float(item.get("boundary_max_void_radius_ratio") or math.inf),
                -int(item.get("candidate_count", 0)),
                int(item["direction"]),
            ),
        )
    else:
        selected_eval = valid_directions[0]
    chosen_direction = int(selected_eval["direction"])
    if expand_direction_star and str(slip_direction).strip().lower() == "auto":
        expanded_candidates: list[SurfaceBoundaryCandidate] = []
        seen_expanded: set[str] = set()
        for direction in sorted(candidates_by_direction):
            for candidate in candidates_by_direction[direction]:
                fingerprint = _candidate_structure_fingerprint(candidate.structure)
                if fingerprint in seen_expanded:
                    continue
                seen_expanded.add(fingerprint)
                expanded_candidates.append(candidate)
        chosen_candidates = expanded_candidates[:max_candidates]
    else:
        chosen_candidates = candidates_by_direction[chosen_direction][:max_candidates]
    symmetry_started = time.perf_counter()
    for candidate in chosen_candidates:
        symmetry = _candidate_surface_symmetry_audit(
            structure, candidate, analysis, selected, center_atom
        )
        candidate.geometry_metrics["symmetry"] = symmetry
        candidate.geometry_metrics["symmetry_class"] = (
            "symmetry_preserved" if symmetry.get("candidate_point_group") not in {"C1", "unknown"}
            else "symmetry_broken"
        )
        candidate.geometry_metrics["symmetry_mode"] = symmetry_mode
    symmetry_seconds += time.perf_counter() - symmetry_started
    if symmetry_mode == "preserve":
        preserved = [
            candidate for candidate in chosen_candidates
            if candidate.geometry_metrics.get("symmetry_class") == "symmetry_preserved"
        ]
        if not preserved:
            raise ValueError(
                "No non-trivial symmetry-preserving compact-boundary candidate was found. "
                "The chosen patch/slip field has only C1 symmetry; use symmetry_mode=both or annotate."
            )
        chosen_candidates = preserved[:max_candidates]
    elif symmetry_mode == "both":
        preserved = [candidate for candidate in chosen_candidates if candidate.geometry_metrics.get("symmetry_class") == "symmetry_preserved"]
        broken = [candidate for candidate in chosen_candidates if candidate.geometry_metrics.get("symmetry_class") != "symmetry_preserved"]
        interleaved: list[SurfaceBoundaryCandidate] = []
        for index in range(max(len(preserved), len(broken))):
            if index < len(preserved):
                interleaved.append(preserved[index])
            if index < len(broken):
                interleaved.append(broken[index])
        chosen_candidates = interleaved[:max_candidates]
    for number, candidate in enumerate(chosen_candidates, start=1):
        candidate.candidate_id = (
            f"candidate_{number:03d}_{candidate.geometry_metrics['candidate_family']}_dn{candidate.delta_n:+d}"
        )
    chosen_shell = int(chosen_candidates[0].geometry_metrics["boundary_shell_rows"])
    analysis.update(
        {
            "construction_mode": "boundary_ensemble",
            "domain_topology": "patch",
            "boundary_model": "compact_patch_shell",
            "soliton_wall_used": False,
            "shifted_band_used": False,
            "search_preset": search_preset,
            "core_policy": "exact_patch_staged",
            "shape": str(shape).lower(),
            "size": list(size) if isinstance(size, (tuple, list)) else int(size),
            "orientation": int(orientation),
            "center_atom_1based": int(center_atom),
            "requested_domain_indices_1based": sorted(index + 1 for index in selected),
            "boundary_shell_rows": chosen_shell,
            "delta_n_boundary_values": list(delta_values),
            "conflict_alpha": float(conflict_alpha),
            "gap_alpha": float(gap_alpha),
            "boundary_element": boundary_element,
            "height_policy": height_policy,
            "buckling_max_ratio": float(buckling_max_ratio),
            "bridge_adatom_max_ratio": float(bridge_adatom_max_ratio),
            "symmetry_mode": symmetry_mode,
            "expand_direction_star": bool(expand_direction_star),
            "timings": {
                "candidate_pool_seconds": seed_pool_seconds,
                "milp_seconds": milp_seconds,
                "strict_topology_seconds": topology_seconds,
                "symmetry_audit_seconds": symmetry_seconds,
                "total_compact_search_seconds": time.perf_counter() - timing_started,
            },
        }
    )
    return SurfaceBoundaryEnsemble(
        analysis=analysis,
        requested_patch_indices_1based=sorted(index + 1 for index in selected),
        direction_evaluations=direction_evaluations,
        selected_direction=chosen_direction,
        selected_transition_width_rows=0,
        candidates=chosen_candidates,
        rejected_density_candidates=rejected,
        warnings=[
            "The requested patch and far-field surface remain exact ideal registries; only the minimal outer shell is reconstructed.",
            "Compact-boundary candidates are relaxation starting points, not predicted stable structures.",
        ],
    )


def _candidate_structure_fingerprint(structure: Any) -> str:
    records = sorted(
        (site.species_string, *(round(float(value) % 1.0, 6) for value in site.frac_coords))
        for site in structure
    )
    payload = {"lattice": np.asarray(structure.lattice.matrix, dtype=float).round(8).tolist(), "sites": records}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _row_densification_seeds(
    original: Any,
    base: Any,
    top_indices: Sequence[int],
    boundary_indices: set[int],
    d_nn: float,
    direction_vector: np.ndarray,
) -> list[dict[str, Any]]:
    """Create 23-on-22-like row-compression seeds for an added top atom."""

    edges = _top_neighbor_edges(original, top_indices, d_nn)
    adjacency = _adjacency_from_edges(top_indices, edges)
    unit = np.asarray(direction_vector, dtype=float)
    unit /= np.linalg.norm(unit)
    next_node: dict[int, int] = {}
    for node in top_indices:
        choices: list[tuple[float, int]] = []
        for neighbor in adjacency[int(node)]:
            vector = _mic_vector(original, original[node].coords, original[neighbor].coords)
            cosine = float(np.dot(vector / max(np.linalg.norm(vector), 1e-12), unit))
            choices.append((cosine, int(neighbor)))
        if choices and max(choices)[0] > 0.80:
            next_node[int(node)] = max(choices)[1]
    visited: set[int] = set()
    cycles: list[list[int]] = []
    for start in sorted(next_node):
        if start in visited:
            continue
        path: list[int] = []
        positions: dict[int, int] = {}
        node = start
        while node in next_node and node not in positions and node not in visited:
            positions[node] = len(path)
            path.append(node)
            node = next_node[node]
        visited.update(path)
        if node in positions:
            cycle = path[positions[node] :]
            if len(cycle) >= 3 and any(index in boundary_indices for index in cycle):
                cycles.append(cycle)
    seeds: list[dict[str, Any]] = []
    for cycle in cycles:
        unwrapped = [np.asarray(base[cycle[0]].coords, dtype=float)]
        for previous, current in zip(cycle, cycle[1:]):
            unwrapped.append(unwrapped[-1] + _mic_vector(base, base[previous].coords, base[current].coords))
        closing = unwrapped[-1] + _mic_vector(base, base[cycle[-1]].coords, base[cycle[0]].coords)
        points = unwrapped + [closing]
        cumulative = [0.0]
        for left, right in zip(points, points[1:]):
            cumulative.append(cumulative[-1] + float(np.linalg.norm(right - left)))
        total = cumulative[-1]
        if total <= 1e-10:
            continue

        def interpolate(distance: float) -> np.ndarray:
            for segment in range(len(points) - 1):
                if distance <= cumulative[segment + 1] + 1e-12:
                    span = cumulative[segment + 1] - cumulative[segment]
                    fraction = (distance - cumulative[segment]) / max(span, 1e-12)
                    return points[segment] + fraction * (points[segment + 1] - points[segment])
            return points[-1]

        new_points = [interpolate(total * index / (len(cycle) + 1)) for index in range(len(cycle) + 1)]
        modified: dict[str, list[float]] = {}
        for atom_index, cart in zip(cycle, new_points[:-1]):
            frac = np.asarray(base.lattice.get_fractional_coords(cart), dtype=float)
            frac[0] %= 1.0
            frac[1] %= 1.0
            modified[str(atom_index)] = frac.tolist()
        new_frac = np.asarray(base.lattice.get_fractional_coords(new_points[-1]), dtype=float)
        new_frac[0] %= 1.0
        new_frac[1] %= 1.0
        compression = len(cycle) / (len(cycle) + 1)
        seeds.append(
            {
                "seed_type": "periodic_row_densification",
                "cart_coord": np.asarray(base.lattice.get_cartesian_coords(new_frac), dtype=float).tolist(),
                "frac_coord": new_frac.tolist(),
                "modified_frac_by_index_0based": modified,
                "modified_indices_1based": [index + 1 for index in cycle],
                "row_atom_count_before": len(cycle),
                "row_atom_count_after": len(cycle) + 1,
                "row_compression_ratio": compression,
                "geometry_score": float(compression),
            }
        )
    return sorted(seeds, key=lambda item: (-int(item["row_atom_count_before"]), item["modified_indices_1based"]))


def _density_candidate_structure(
    base: Any,
    provenance: list[str],
    boundary_element: str,
    additions: Sequence[dict[str, Any]],
    deletions: Sequence[int],
) -> tuple[Any, list[str], dict[int, int | None], list[int]]:
    structure = base.copy()
    modified: dict[int, list[float]] = {}
    for seed in additions:
        for raw_index, frac in seed.get("modified_frac_by_index_0based", {}).items():
            index = int(raw_index)
            if index in modified and not np.allclose(modified[index], frac, atol=1e-8):
                raise ValueError("Selected row-densification seeds modify the same atom inconsistently.")
            modified[index] = list(frac)
    for index, frac in modified.items():
        structure.replace(index, structure[index].species, frac, coords_are_cartesian=False, properties=structure[index].properties)
    original_count = len(base)
    deleted_set = set(int(index) for index in deletions)
    for index in sorted(deleted_set, reverse=True):
        structure.remove_sites([index])
    kept_provenance = [label for index, label in enumerate(provenance) if index not in deleted_set]
    mapping: dict[int, int | None] = {}
    output_index = 1
    for index in range(original_count):
        if index in deleted_set:
            mapping[index + 1] = None
        else:
            mapping[index + 1] = output_index
            output_index += 1
    added_indices: list[int] = []
    for seed in additions:
        structure.append(boundary_element, seed["frac_coord"], coords_are_cartesian=False, validate_proximity=False)
        kept_provenance.append(str(seed.get("provenance", "added_boundary")))
        added_indices.append(len(structure))
    return structure, kept_provenance, mapping, added_indices


def _wrap_cartesian_xy(structure: Any, cart: Sequence[float]) -> np.ndarray:
    frac = np.asarray(structure.lattice.get_fractional_coords(cart), dtype=float)
    frac[0] %= 1.0
    frac[1] %= 1.0
    return np.asarray(structure.lattice.get_cartesian_coords(frac), dtype=float)


def _c3_rotation(structure: Any) -> np.ndarray:
    return _rotation_about_axis(_surface_normal(structure), 120.0)


def _c3_mapping(
    structure: Any,
    coordinates: Sequence[Sequence[float]],
    center_cart: Sequence[float],
    *,
    tolerance_A: float,
    keys: Sequence[str] | None = None,
) -> tuple[list[int], float]:
    """Return the one-to-one 120-degree mapping without a cubic assignment solve."""

    coords = np.asarray(coordinates, dtype=float).reshape((-1, 3))
    if not len(coords):
        return [], 0.0
    center = np.asarray(center_cart, dtype=float)
    transformed = center + (coords - center) @ _c3_rotation(structure).T
    labels = list(keys) if keys is not None else ["site"] * len(coords)
    mapping = [-1] * len(coords)
    maximum = 0.0
    for label in sorted(set(labels)):
        source = [index for index, value in enumerate(labels) if value == label]
        distances = _distance_matrix_2d_pbc(structure, transformed[source], coords[source])
        nearest = np.argmin(distances, axis=1)
        chosen = [source[int(index)] for index in nearest]
        residuals = distances[np.arange(len(source)), nearest]
        maximum = max(maximum, float(np.max(residuals, initial=0.0)))
        if len(set(chosen)) != len(chosen) or maximum > tolerance_A:
            raise ValueError(
                f"120-degree atomic mapping residual is {maximum:.6f} A "
                f"(allowed {tolerance_A:.6f} A) for group {label}."
            )
        for original, target in zip(source, chosen):
            mapping[original] = int(target)
    if any(index < 0 for index in mapping):
        raise ValueError("The 120-degree mapping did not cover every atom.")
    return mapping, maximum


def _c3_orbits(mapping: Sequence[int]) -> list[tuple[int, ...]]:
    remaining = set(range(len(mapping)))
    orbits: list[tuple[int, ...]] = []
    while remaining:
        start = min(remaining)
        orbit: list[int] = []
        current = start
        for _ in range(3):
            if current not in orbit:
                orbit.append(current)
            current = int(mapping[current])
        if current != start:
            raise ValueError("The detected 120-degree mapping does not close after three operations.")
        group = tuple(sorted(orbit))
        remaining.difference_update(group)
        orbits.append(group)
    return sorted(orbits)


def _triangle_c3_score(
    structure: Any,
    cart: Sequence[float],
    center_cart: Sequence[float],
    u: np.ndarray,
    v: np.ndarray,
    orientation: str,
) -> tuple[float, float]:
    vector = _mic_vector(structure, center_cart, cart)
    q, r = _basis_coefficients(vector, u, v)
    components = np.asarray([q, r, -q - r], dtype=float)
    if orientation == "down":
        components = -components
    return float(np.max(components)), float(np.linalg.norm(vector))


def _c3_center_candidates(
    structure: Any,
    analysis: dict[str, Any],
    center_index: int,
) -> dict[str, np.ndarray]:
    anchor = np.asarray(structure[center_index].coords, dtype=float)
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    second = np.asarray(analysis["second_layer_offset"], dtype=float)
    target = (2.0 * second) % 1.0
    return {
        "atom": _wrap_cartesian_xy(structure, anchor),
        "hcp_hollow": _wrap_cartesian_xy(structure, anchor + second[0] * u + second[1] * v),
        "fcc_hollow": _wrap_cartesian_xy(structure, anchor + target[0] * u + target[1] * v),
    }


def _validate_c3_compatible_centers(
    structure: Any,
    analysis: dict[str, Any],
    center_index: int,
    requested_center: str,
) -> tuple[list[dict[str, Any]], list[str]]:
    """Return every requested periodic C3 center that maps the complete slab exactly."""

    normalized = str(requested_center).strip().lower()
    if normalized not in {"auto", "atom", "fcc_hollow", "hcp_hollow"}:
        raise ValueError("c3_center must be auto, atom, fcc_hollow, or hcp_hollow.")
    centers = _c3_center_candidates(structure, analysis, center_index)
    order = ["atom", "fcc_hollow", "hcp_hollow"] if normalized == "auto" else [normalized]
    d_nn = float(analysis["d_nn_A"])
    tolerance = max(1.0e-5, 0.03 * d_nn)
    coordinates = [site.coords for site in structure]
    keys = [site.species_string for site in structure]
    failures: list[str] = []
    a_vec = np.asarray(structure.lattice.matrix[0], dtype=float)
    b_vec = np.asarray(structure.lattice.matrix[1], dtype=float)
    basis = np.column_stack((a_vec, b_vec))
    rotation = _c3_rotation(structure)
    rotated_basis = np.asarray([rotation @ a_vec, rotation @ b_vec], dtype=float)
    lattice_coefficients = np.column_stack(
        [np.linalg.lstsq(basis, vector, rcond=None)[0] for vector in rotated_basis]
    )
    lattice_residual = float(np.max(np.abs(lattice_coefficients - np.rint(lattice_coefficients))))
    if lattice_residual > 1.0e-6:
        lengths = structure.lattice.abc
        angles = structure.lattice.angles
        raise ValueError(
            "The lateral supercell is not invariant under 120-degree rotation: "
            f"a={lengths[0]:.6f} A, b={lengths[1]:.6f} A, gamma={angles[2]:.3f} deg, "
            f"integer-lattice residual={lattice_residual:.3e}. Generate a hexagonal N x N slab in 04 -> 02; "
            "SurfaceKit will not rebuild the selected POSCAR silently."
        )
    validated: list[dict[str, Any]] = []
    for label in order:
        try:
            mapping, residual = _c3_mapping(
                structure, coordinates, centers[label], tolerance_A=tolerance, keys=keys
            )
            validated.append(
                {
                    "center_type": label,
                    "center_cart_A": centers[label].tolist(),
                    "mapping": mapping,
                    "maximum_atomic_mapping_residual_A": residual,
                    "mapping_tolerance_A": tolerance,
                    "lattice_integer_matrix": np.rint(lattice_coefficients).astype(int).tolist(),
                    "lattice_integer_residual": lattice_residual,
                }
            )
        except ValueError as exc:
            failures.append(f"{label}: {exc}")
    if not validated:
        lengths = structure.lattice.abc
        angles = structure.lattice.angles
        raise ValueError(
            "The selected slab does not possess an exact usable C3 center. "
            f"a={lengths[0]:.6f} A, b={lengths[1]:.6f} A, gamma={angles[2]:.3f} deg. "
            + " | ".join(failures)
            + " Use a hexagonal N x N slab whose atoms retain 120-degree symmetry; no approximate C3 fallback was used."
        )
    return validated, failures


def _validate_c3_compatible_slab(
    structure: Any,
    analysis: dict[str, Any],
    center_index: int,
    requested_center: str,
) -> dict[str, Any]:
    """Compatibility wrapper returning the first exact periodic C3 center."""

    validated, _ = _validate_c3_compatible_centers(
        structure, analysis, center_index, requested_center
    )
    return validated[0]


def _select_exact_c3_triangle_sites(
    structure: Any,
    coordinates: Sequence[Sequence[float]],
    center_cart: Sequence[float],
    u: np.ndarray,
    v: np.ndarray,
    orientation: str,
    size: int,
    tolerance_A: float,
) -> tuple[list[int], list[tuple[int, ...]], set[int], list[int], float, float]:
    """Select one complete C3 triangle shell; partial degenerate shells are forbidden."""

    desired_count = int(size) * (int(size) + 1) // 2
    mapping, residual = _c3_mapping(
        structure, coordinates, center_cart, tolerance_A=tolerance_A
    )
    orbits = _c3_orbits(mapping)
    score_tolerance = max(1.0e-7, float(tolerance_A) / max(np.linalg.norm(u), np.linalg.norm(v)))
    scores = np.asarray(
        [
            _triangle_c3_score(
                structure, coordinates[index], center_cart, u, v, orientation
            )[0]
            for index in range(len(coordinates))
        ],
        dtype=float,
    )
    order = sorted(range(len(coordinates)), key=lambda index: (scores[index], index))
    shells: list[list[int]] = []
    for index in order:
        if not shells or abs(float(scores[index]) - float(scores[shells[-1][0]])) > score_tolerance:
            shells.append([index])
        else:
            shells[-1].append(index)
    cumulative = 0
    selected: list[int] | None = None
    perimeter: set[int] = set()
    cutoff = math.nan
    expected_perimeter = 3 * (int(size) - 1)
    for shell in shells:
        cumulative += len(shell)
        if cumulative == desired_count:
            if len(shell) != expected_perimeter:
                break
            selected = sorted(index for group in shells[: shells.index(shell) + 1] for index in group)
            perimeter = set(shell)
            cutoff = float(np.mean(scores[shell]))
            break
        if cumulative > desired_count:
            break
    if selected is None:
        cumulative_sizes: list[int] = []
        running = 0
        for shell in shells:
            running += len(shell)
            cumulative_sizes.append(running)
        raise ValueError(
            f"center cannot form the complete size-{size} triangle ({desired_count} sites); "
            f"complete shell counts near the center are {cumulative_sizes[:8]}."
        )
    selected_set = set(selected)
    selected_orbits = [orbit for orbit in orbits if set(orbit).issubset(selected_set)]
    if set(index for orbit in selected_orbits for index in orbit) != selected_set:
        raise ValueError("The complete triangle is not closed under the detected C3 operation.")

    row_tolerance = max(1.0e-7, score_tolerance)
    row_counts_all: list[list[int]] = []
    for component_index in range(3):
        values: list[float] = []
        for index in selected:
            vector = _mic_vector(structure, center_cart, coordinates[index])
            q, r = _basis_coefficients(vector, u, v)
            components = np.asarray([q, r, -q - r], dtype=float)
            if orientation == "down":
                components = -components
            values.append(float(components[component_index]))
        groups: list[list[float]] = []
        for value in sorted(values):
            if not groups or abs(value - groups[-1][0]) > row_tolerance:
                groups.append([value])
            else:
                groups[-1].append(value)
        counts = [len(group) for group in groups]
        if sorted(counts) != list(range(1, int(size) + 1)):
            raise ValueError(
                f"center produced incomplete triangle rows along axis {component_index + 1}: {counts}."
            )
        row_counts_all.append(counts)
    canonical_rows = sorted(row_counts_all[0], reverse=True)
    return selected, selected_orbits, perimeter, canonical_rows, residual, cutoff


def _select_c3_domain_orbits(
    structure: Any,
    coordinates: Sequence[Sequence[float]],
    center_cart: Sequence[float],
    u: np.ndarray,
    v: np.ndarray,
    orientation: str,
    desired_count: int,
    tolerance_A: float,
) -> tuple[list[int], list[tuple[int, ...]], float]:
    """Legacy count-based selector retained for non-fast callers."""

    triangular_size = int(round((math.sqrt(8 * int(desired_count) + 1) - 1) / 2))
    if triangular_size * (triangular_size + 1) // 2 != int(desired_count):
        raise ValueError(f"desired_count={desired_count} is not a triangular number.")
    selected, orbits, _, _, residual, _ = _select_exact_c3_triangle_sites(
        structure,
        coordinates,
        center_cart,
        u,
        v,
        orientation,
        triangular_size,
        tolerance_A,
    )
    return selected, orbits, residual


def _build_c3_candidate_structure(
    original: Any,
    top_indices: Sequence[int],
    removed_top_indices: Sequence[int],
    target_coordinates: Sequence[Sequence[float]],
    target_selected: Sequence[int],
    target_boundary: set[int],
    boundary_element: str,
    *,
    omitted_target: set[int] | None = None,
    connector_coordinates: Sequence[Sequence[float]] = (),
) -> tuple[Any, list[str], dict[int, int | None], list[int], list[int]]:
    removed = set(int(index) for index in removed_top_indices)
    omitted = set(int(index) for index in (omitted_target or set()))
    structure = original.copy()
    for index in sorted(removed, reverse=True):
        structure.remove_sites([index])
    mapping: dict[int, int | None] = {}
    output = 1
    for index in range(len(original)):
        if index in removed:
            mapping[index + 1] = None
        else:
            mapping[index + 1] = output
            output += 1
    provenance: list[str] = []
    top_set = set(int(index) for index in top_indices)
    for index in range(len(original)):
        if index in removed:
            continue
        provenance.append("unshifted_interior" if index in top_set else "deeper_layer")
    added_indices: list[int] = []
    for target_index in target_selected:
        if int(target_index) in omitted:
            continue
        structure.append(
            boundary_element,
            _wrap_cartesian_xy(original, target_coordinates[int(target_index)]),
            coords_are_cartesian=True,
            validate_proximity=False,
        )
        provenance.append(
            "boundary_shifted_side" if int(target_index) in target_boundary else "shifted_interior"
        )
        added_indices.append(len(structure))
    for cart in connector_coordinates:
        structure.append(
            boundary_element,
            _wrap_cartesian_xy(original, cart),
            coords_are_cartesian=True,
            validate_proximity=False,
        )
        provenance.append("added_cross_boundary")
        added_indices.append(len(structure))
    deleted_1based = sorted(index + 1 for index in removed)
    return structure, provenance, mapping, added_indices, deleted_1based


def _c3_connector_orbit(
    structure: Any,
    center_cart: Sequence[float],
    target_boundary_coords: Sequence[Sequence[float]],
    outside_coords: Sequence[Sequence[float]],
    d_nn: float,
    normal_offset_A: float,
) -> tuple[list[np.ndarray], dict[str, Any]]:
    distances = _distance_matrix_2d_pbc(structure, target_boundary_coords, outside_coords)
    nearest = np.argmin(distances, axis=1)
    gap_row = int(np.argmax(distances[np.arange(len(target_boundary_coords)), nearest]))
    left = np.asarray(target_boundary_coords[gap_row], dtype=float)
    right = np.asarray(outside_coords[int(nearest[gap_row])], dtype=float)
    vector = _mic_vector(structure, left, right)
    midpoint = left + 0.5 * vector + float(normal_offset_A) * _surface_normal(structure)
    rotation = _c3_rotation(structure)
    center = np.asarray(center_cart, dtype=float)
    orbit = [_wrap_cartesian_xy(structure, midpoint)]
    orbit.append(_wrap_cartesian_xy(structure, center + rotation @ (orbit[0] - center)))
    orbit.append(_wrap_cartesian_xy(structure, center + rotation @ (orbit[1] - center)))
    return orbit, {
        "support_gap_A": float(distances[gap_row, nearest[gap_row]]),
        "normal_offset_A": float(normal_offset_A),
    }


def _normalize_c3_height_mode(value: str) -> str:
    """Normalize fast-C3 height-family spelling while retaining old scripts."""

    normalized = str(value).strip().lower()
    aliases = {
        "planar_and_outward": "both",
        "planar+outward": "both",
    }
    normalized = aliases.get(normalized, normalized)
    if normalized not in {"planar", "outward", "both"}:
        raise ValueError("height_mode must be planar, outward, or both.")
    return normalized


def _point_to_periodic_segments_distance(
    structure: Any,
    point: Sequence[float],
    segments: Sequence[tuple[Sequence[float], Sequence[float]]],
) -> float:
    """Return the minimum 2D-periodic distance to finite interface segments."""

    if not segments:
        return math.inf
    query = np.asarray(point, dtype=float)
    normal = _surface_normal(structure)
    left = np.asarray([item[0] for item in segments], dtype=float)
    right = np.asarray([item[1] for item in segments], dtype=float)
    segment_vectors = _mic_vectors(structure, left, right)
    offsets = _mic_vectors(structure, left, np.repeat(query.reshape((1, 3)), len(left), axis=0))
    segment_vectors -= np.outer(segment_vectors @ normal, normal)
    offsets -= np.outer(offsets @ normal, normal)
    denominator = np.einsum("ij,ij->i", segment_vectors, segment_vectors)
    numerator = np.einsum("ij,ij->i", offsets, segment_vectors)
    fractions = np.divide(
        numerator,
        denominator,
        out=np.zeros_like(numerator),
        where=denominator > 1.0e-16,
    )
    fractions = np.clip(fractions, 0.0, 1.0)
    residuals = offsets - fractions[:, None] * segment_vectors
    return float(np.min(np.linalg.norm(residuals, axis=1)))


def _cross_domain_seam_addition_variants(
    structure: Any,
    center: Sequence[float],
    target_coordinates: Sequence[Sequence[float]],
    target_source_indices_1based: Sequence[int],
    outside_coordinates: Sequence[Sequence[float]],
    outside_source_indices_1based: Sequence[int],
    second_layer_coordinates: Sequence[Sequence[float]],
    d_nn: float,
    gap_alpha: float,
    height_mode: str,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Build exact-C3 additions only from the mixed shifted/unshifted seam.

    The pool contains no arbitrary radial displacement.  Every accepted lateral
    site lies near an actual cross-domain support segment and its three nearest
    ideal top-layer supports contain atoms from both registry domains.
    """

    normalized_height = _normalize_c3_height_mode(height_mode)
    target = [np.asarray(cart, dtype=float) for cart in target_coordinates]
    outside = [np.asarray(cart, dtype=float) for cart in outside_coordinates]
    if not target or not outside:
        return [], {"cross_domain_bond_count": 0, "rejected_lateral_sites": []}
    distances = _distance_matrix_2d_pbc(structure, target, outside)
    nearest_outside = np.min(distances, axis=1)
    pair_cutoff = min(2.0, max(1.55, float(gap_alpha) + 0.50)) * float(d_nn)
    pair_slack = 0.18 * float(d_nn)
    pairs: list[tuple[int, int]] = []
    for left in range(len(target)):
        if float(nearest_outside[left]) > pair_cutoff + 1.0e-8:
            continue
        for right in np.where(
            distances[left] <= min(pair_cutoff, float(nearest_outside[left]) + pair_slack) + 1.0e-8
        )[0]:
            pairs.append((left, int(right)))
    pairs = sorted(set(pairs))
    segments = [(target[left], outside[right]) for left, right in pairs]
    row_spacing = math.sqrt(3.0) * 0.5 * float(d_nn)
    # Keep the pool inside the single geometric join.  A full row spacing
    # admitted sites behind the first retained unshifted row and made a
    # nominal one-row boundary look like two or three rows.
    seam_half_width = 0.58 * row_spacing
    support_cutoff = 1.05 * float(d_nn)
    rotation = _c3_rotation(structure)
    center_cart = np.asarray(center, dtype=float)
    normal = _surface_normal(structure)
    lateral_candidates: list[dict[str, Any]] = []

    def add_lateral(seed: np.ndarray, site_type: str) -> None:
        wrapped = _wrap_cartesian_xy(structure, seed)
        orbit = [wrapped]
        orbit.append(_wrap_cartesian_xy(structure, center_cart + rotation @ (orbit[0] - center_cart)))
        orbit.append(_wrap_cartesian_xy(structure, center_cart + rotation @ (orbit[1] - center_cart)))
        member_support: list[dict[str, Any]] = []
        maximum_zone_distance = 0.0
        for member in orbit:
            target_row = _distance_matrix_2d_pbc(structure, [member], target)[0]
            outside_row = _distance_matrix_2d_pbc(structure, [member], outside)[0]
            combined = sorted(
                [(float(value), "shifted", index) for index, value in enumerate(target_row)]
                + [(float(value), "unshifted", index) for index, value in enumerate(outside_row)]
            )
            nearest_three = combined[:3]
            domains = {item[1] for item in nearest_three}
            nearest_target = int(np.argmin(target_row))
            nearest_unshifted = int(np.argmin(outside_row))
            zone_distance = _point_to_periodic_segments_distance(structure, member, segments)
            maximum_zone_distance = max(maximum_zone_distance, zone_distance)
            if (
                domains != {"shifted", "unshifted"}
                or float(target_row[nearest_target]) > support_cutoff + 1.0e-8
                or float(outside_row[nearest_unshifted]) > support_cutoff + 1.0e-8
                or zone_distance > seam_half_width + 1.0e-8
            ):
                return
            member_support.append(
                {
                    "shifted_source_atom_1based": int(target_source_indices_1based[nearest_target]),
                    "unshifted_source_atom_1based": int(outside_source_indices_1based[nearest_unshifted]),
                    "shifted_lateral_distance_A": float(target_row[nearest_target]),
                    "unshifted_lateral_distance_A": float(outside_row[nearest_unshifted]),
                    "connection_zone_distance_A": float(zone_distance),
                }
            )
        lateral_candidates.append(
            {
                "site_type": str(site_type),
                "planar_orbit": orbit,
                "member_support": member_support,
                "connection_zone_distance_A": float(maximum_zone_distance),
                "seam_half_width_A": float(seam_half_width),
            }
        )

    for left_index, right_index in pairs:
        left = target[left_index]
        across = _mic_vector(structure, left, outside[right_index])
        across -= float(np.dot(across, normal)) * normal
        gap = float(np.linalg.norm(across))
        if gap <= 1.0e-10:
            continue
        midpoint = left + 0.5 * across
        add_lateral(midpoint, "local_bridge")
        tangent = np.cross(normal, across / gap)
        tangent_norm = float(np.linalg.norm(tangent))
        if tangent_norm > 1.0e-12 and gap < 2.0 * d_nn:
            tangent /= tangent_norm
            lateral_height = math.sqrt(max(d_nn * d_nn - 0.25 * gap * gap, 0.0))
            for sign in (-1.0, 1.0):
                add_lateral(midpoint + sign * lateral_height * tangent, "local_threefold")

    unique_lateral: list[dict[str, Any]] = []
    seen_lateral: set[str] = set()
    for item in lateral_candidates:
        key = _c3_orbit_coordinate_fingerprint(structure, item["planar_orbit"])
        if key in seen_lateral:
            continue
        seen_lateral.add(key)
        unique_lateral.append(item)
    unique_lateral.sort(
        key=lambda item: (
            float(item["connection_zone_distance_A"]),
            str(item["site_type"]),
            _c3_orbit_coordinate_fingerprint(structure, item["planar_orbit"]),
        )
    )
    variants: list[dict[str, Any]] = []
    enabled_families = (
        ["planar"]
        if normalized_height == "planar"
        else (["buckled_outward", "bridge_adatom"] if normalized_height == "outward" else ["planar", "buckled_outward", "bridge_adatom"])
    )
    for group_id, item in enumerate(unique_lateral):
        planar_orbit = [np.asarray(cart, dtype=float) for cart in item["planar_orbit"]]
        support_lateral = [
            min(
                float(record["shifted_lateral_distance_A"]),
                float(record["unshifted_lateral_distance_A"]),
            )
            for record in item["member_support"]
        ]
        fitted = float(
            np.mean([math.sqrt(max(d_nn * d_nn - value * value, 0.0)) for value in support_lateral])
        )
        heights = {
            "planar": 0.0,
            "buckled_outward": min(0.30 * d_nn, max(0.05 * d_nn, 0.50 * fitted)),
            "bridge_adatom": min(0.75 * d_nn, max(0.30 * d_nn, fitted)),
        }
        for family in enabled_families:
            height = float(heights[family])
            orbit = [
                _wrap_cartesian_xy(structure, cart + height * normal)
                for cart in planar_orbit
            ]
            initial_bonds: list[float] = []
            for member, support in zip(orbit, item["member_support"]):
                target_index = target_source_indices_1based.index(int(support["shifted_source_atom_1based"]))
                outside_index = outside_source_indices_1based.index(int(support["unshifted_source_atom_1based"]))
                initial_bonds.extend(
                    [
                        float(np.linalg.norm(_mic_vector(structure, member, target[target_index]))),
                        float(np.linalg.norm(_mic_vector(structure, member, outside[outside_index]))),
                    ]
                )
            if family != "planar" and (
                min(initial_bonds, default=0.0) < 0.75 * d_nn - 1.0e-8
                or max(initial_bonds, default=math.inf) > 1.30 * d_nn + 1.0e-8
            ):
                continue
            variants.append(
                {
                    "group_id": int(group_id),
                    "family": family,
                    "orbit": orbit,
                    "support": {
                        "seed_type": "cross_domain_seam_orbit",
                        "site_type": item["site_type"],
                        "normal_offset_A": height,
                        "radial_offset_A": 0.0,
                        "connection_zone_distance_A": float(item["connection_zone_distance_A"]),
                        "seam_half_width_A": float(seam_half_width),
                        "member_support": item["member_support"],
                        "initial_support_bond_lengths_A": initial_bonds,
                        "cross_domain_support_valid": True,
                    },
                }
            )
    return variants, {
        "connection_zone_policy": "cross_domain_seam",
        "cross_domain_bond_count": len(pairs),
        "connection_zone_half_width_A": float(seam_half_width),
        "lateral_site_count": len(unique_lateral),
        "height_mode": normalized_height,
        "addition_variant_count": len(variants),
        "shifted_edge_source_indices_1based": sorted(
            {int(target_source_indices_1based[left]) for left, _ in pairs}
        ),
        "unshifted_edge_source_indices_1based": sorted(
            {int(outside_source_indices_1based[right]) for _, right in pairs}
        ),
    }


def _best_c3_transition_orbit(
    structure: Any,
    center_cart: Sequence[float],
    representative_cart: Sequence[float],
    slip_vectors: Sequence[Sequence[float]],
    desired_fraction: float,
    fixed_coordinates: Sequence[Sequence[float]],
    d_nn: float,
) -> tuple[list[np.ndarray], dict[str, Any]]:
    """Choose one deterministic C3 boundary orbit by maximin spacing."""

    rotation = _c3_rotation(structure)
    center = np.asarray(center_cart, dtype=float)
    fractions = sorted(
        {max(0.10, min(0.90, float(desired_fraction) + offset)) for offset in (-0.20, -0.10, 0.0, 0.10, 0.20)}
    )
    best: tuple[tuple[float, float, int], list[np.ndarray], dict[str, Any]] | None = None
    for direction, vector_raw in enumerate(slip_vectors, start=1):
        vector = np.asarray(vector_raw, dtype=float)
        for fraction in fractions:
            seed = _wrap_cartesian_xy(
                structure, np.asarray(representative_cart, dtype=float) + fraction * vector
            )
            orbit = [seed]
            orbit.append(_wrap_cartesian_xy(structure, center + rotation @ (orbit[0] - center)))
            orbit.append(_wrap_cartesian_xy(structure, center + rotation @ (orbit[1] - center)))
            internal = _distance_matrix_2d_pbc(structure, orbit)
            np.fill_diagonal(internal, math.inf)
            minimum_internal = float(np.min(internal))
            minimum_fixed = math.inf
            if fixed_coordinates:
                minimum_fixed = float(
                    np.min(_distance_matrix_2d_pbc(structure, orbit, fixed_coordinates))
                )
            minimum = min(minimum_internal, minimum_fixed)
            score = (minimum, -abs(fraction - float(desired_fraction)) * d_nn, -direction)
            metadata = {
                "direction_branch": direction,
                "disregistry_fraction": fraction,
                "minimum_trial_distance_A": minimum,
            }
            if best is None or score > best[0]:
                best = (score, orbit, metadata)
    if best is None:
        raise ValueError("Could not construct a C3 transition orbit.")
    orbit = best[1]
    metadata = best[2]
    minimum = float(metadata["minimum_trial_distance_A"])
    target = 0.755 * float(d_nn)
    normal_offset = 0.0
    if minimum < target:
        normal_offset = min(0.30 * d_nn, math.sqrt(max(target * target - minimum * minimum, 0.0)) + 1.0e-4)
        normal = _surface_normal(structure)
        orbit = [_wrap_cartesian_xy(structure, cart + normal_offset * normal) for cart in orbit]
    metadata["normal_offset_A"] = float(normal_offset)
    return orbit, metadata


def _fast_c3_candidate_metrics(
    structure: Any,
    provenance: Sequence[str],
    center_cart: Sequence[float],
    d_nn: float,
    conflict_alpha: float,
    gap_alpha: float,
    second_layer_coordinates: Sequence[Sequence[float]] = (),
    *,
    c3_prevalidated: bool = False,
) -> tuple[bool, dict[str, Any], list[str]]:
    coordinates = [site.coords for site in structure]
    keys = [f"{site.species_string}:{provenance[index]}" for index, site in enumerate(structure)]
    errors: list[str] = []
    if c3_prevalidated:
        symmetry_residual = 0.0
    else:
        try:
            _, symmetry_residual = _c3_mapping(
                structure,
                coordinates,
                center_cart,
                tolerance_A=max(1.0e-5, 1.0e-5 * d_nn),
                keys=keys,
            )
        except ValueError as exc:
            symmetry_residual = math.inf
            errors.append(f"C3 orbit mismatch: {exc}")
    minimum = _minimum_interatomic_distance(structure, search_cutoff_A=1.5 * d_nn)
    if minimum is None or minimum < conflict_alpha * d_nn - 1.0e-8:
        errors.append(
            f"minimum distance {minimum if minimum is not None else float('nan'):.6f} A is below "
            f"{conflict_alpha * d_nn:.6f} A"
        )
    shifted = [index for index, label in enumerate(provenance) if label in {"shifted_interior", "boundary_shifted_side"}]
    unshifted = [index for index, label in enumerate(provenance) if label in {"unshifted_interior", "boundary_unshifted_side"}]
    connectors = [index for index, label in enumerate(provenance) if "cross_boundary" in label]
    shifted_boundary = [index for index, label in enumerate(provenance) if label == "boundary_shifted_side"]
    opposite = unshifted + connectors
    maximum_connector = math.inf
    if shifted_boundary and opposite:
        matrix = _distance_matrix_2d_pbc(
            structure,
            [structure[index].coords for index in shifted_boundary],
            [structure[index].coords for index in opposite],
        )
        maximum_connector = float(np.max(np.min(matrix, axis=1)))
        if maximum_connector > gap_alpha * d_nn + 1.0e-8:
            errors.append(
                f"maximum shifted-edge connector distance {maximum_connector / d_nn:.3f} dNN exceeds {gap_alpha:.3f} dNN"
            )
    boundary = sorted(set(shifted_boundary + connectors))
    coordination: list[int] = []
    top_like = shifted + unshifted + connectors
    if boundary and top_like:
        matrix = _distance_matrix_2d_pbc(
            structure,
            [structure[index].coords for index in boundary],
            [structure[index].coords for index in top_like],
        )
        for row, index in enumerate(boundary):
            count = sum(
                0.75 * d_nn <= float(distance) <= 1.30 * d_nn
                for column, distance in enumerate(matrix[row])
                if top_like[column] != index
            )
            coordination.append(int(count))
        if coordination and min(coordination) < 2:
            errors.append(f"boundary minimum top-layer coordination is {min(coordination)} (<2)")
    second_support: list[int] = []
    if boundary and second_layer_coordinates:
        support_matrix = _distance_matrix_2d_pbc(
            structure,
            [structure[index].coords for index in boundary],
            second_layer_coordinates,
        )
        second_support = [
            int(np.count_nonzero(row <= 1.35 * d_nn + 1.0e-10)) for row in support_matrix
        ]
        unsupported = [
            index
            for index, value in enumerate(second_support)
            if value < 1 and (coordination[index] if index < len(coordination) else 0) < 2
        ]
        if unsupported:
            errors.append(
                "at least one C3 boundary atom has neither second-layer support within 1.35 dNN nor two top-layer bonds"
            )
    metrics = {
        "c3_mapping_residual_A": float(symmetry_residual),
        "minimum_distance_after_density_change_A": minimum,
        "patch_edge_max_connector_distance_A": maximum_connector,
        "patch_edge_max_connector_distance_ratio": maximum_connector / d_nn,
        "boundary_minimum_coordination": min(coordination) if coordination else 0,
        "boundary_maximum_coordination": max(coordination) if coordination else 0,
        "boundary_minimum_second_layer_support": min(second_support) if second_support else 0,
        "insufficient_second_layer_support_count": sum(value < 1 for value in second_support),
        "unsupported_boundary_atom_count": len(unsupported) if boundary and second_layer_coordinates else 0,
        "shifted_core_count": sum(label == "shifted_interior" for label in provenance),
        "unshifted_core_count": sum(label == "unshifted_interior" for label in provenance),
        "active_boundary_atom_count_before": len(boundary),
        "core_max_lateral_error_A": 0.0,
        "symmetry": {
            "candidate_point_group": "C3",
            "candidate_rotation_angles_deg": [120, 240],
            "direction_star": [1, 2, 3],
            "c3_relates_directions": True,
            "single_candidate_has_c3": True,
        },
        "symmetry_class": "symmetry_preserved",
        "strict_c3_valid": not errors,
        "validation_errors": list(errors),
    }
    return not errors, metrics, errors


def _normalize_c3_delta_request(
    delta_n: Sequence[int] | None,
    delta_n_range: Sequence[int] | None,
) -> tuple[list[int] | None, tuple[int, int] | None]:
    """Validate a C3 composition request before its orientation residue is known."""

    if delta_n is not None and delta_n_range is not None:
        raise ValueError("Provide either delta_n or delta_n_range, not both.")
    if delta_n is not None:
        values = sorted(set(int(value) for value in delta_n))
        requested_range = None
    else:
        bounds = DEFAULT_C3_DELTA_RANGE if delta_n_range is None else tuple(int(value) for value in delta_n_range)
        if len(bounds) != 2:
            raise ValueError("delta_n_range must contain exactly two integers: minimum and maximum.")
        lower, upper = int(bounds[0]), int(bounds[1])
        if lower > upper:
            raise ValueError(f"delta_n_range minimum {lower} exceeds maximum {upper}.")
        values = None
        requested_range = (lower, upper)
    if values is not None and not values:
        raise ValueError("At least one strict-C3 delta-N value is required.")
    return values, requested_range


def _resolve_c3_delta_values(
    explicit_values: Sequence[int] | None,
    requested_range: tuple[int, int] | None,
    composition_residue_mod3: int,
) -> list[int]:
    """Resolve actual total delta-N values for an orientation-specific C3 residue."""

    residue = int(composition_residue_mod3) % 3
    if explicit_values is not None:
        values = sorted(set(int(value) for value in explicit_values))
        invalid = [value for value in values if value % 3 != residue]
        if invalid:
            nearby = [value for value in range(min(values) - 3, max(values) + 4) if value % 3 == residue]
            raise ValueError(
                "Explicit strict-C3 delta-N values are incompatible with this triangle orientation's "
                f"fixed-center occupancy (required delta N modulo 3 = {residue}; invalid={invalid}; "
                f"nearby allowed values={nearby}). Use --c3-delta-range to select the allowed values "
                "automatically or provide an explicit compatible list."
            )
        return values
    if requested_range is None:
        raise ValueError("An exact-C3 delta-N range is required when no explicit list is provided.")
    lower, upper = requested_range
    first = int(lower) + ((residue - int(lower)) % 3)
    values = list(range(first, int(upper) + 1, 3))
    if not values:
        raise ValueError(
            f"The requested delta-N bounds [{lower}, {upper}] contain no value with the required "
            f"orientation-specific residue delta N modulo 3 = {residue}."
        )
    return values


def _c3_orbit_coordinate_fingerprint(structure: Any, orbit: Sequence[Sequence[float]]) -> str:
    fractional = np.asarray(
        [structure.lattice.get_fractional_coords(np.asarray(cart, dtype=float)) for cart in orbit],
        dtype=float,
    )
    fractional[:, :2] %= 1.0
    rows = sorted(tuple(float(value) for value in np.round(row, 7)) for row in fractional)
    return json.dumps(rows, separators=(",", ":"))


def _bounded_c3_addition_states(
    structure: Any,
    variants: Sequence[dict[str, Any]],
    count: int,
    d_nn: float,
    *,
    fixed_coordinates: Sequence[Sequence[float]] = (),
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    variant_pair_minimums: np.ndarray | None = None,
    beam_width: int = 48,
    allowed_families: set[str] | None = None,
) -> tuple[list[tuple[int, ...]], int]:
    """Select distinct lateral C3 addition groups with a small deterministic beam."""

    if count == 0:
        return [tuple()], 1
    group_ids = sorted({int(item["group_id"]) for item in variants})
    if count > len(group_ids):
        return [], 0
    states: list[tuple[int, ...]] = [tuple()]
    evaluated = 0
    for _ in range(count):
        expanded: list[tuple[tuple[float, float, float, tuple[int, ...]], tuple[int, ...]]] = []
        for state in states:
            used = {int(variants[index]["group_id"]) for index in state}
            state_family = str(variants[state[0]]["family"]) if state else None
            minimum_group = max(used) + 1 if used else -10**9
            for index, variant in enumerate(variants):
                if allowed_families is not None and str(variant.get("family")) not in allowed_families:
                    continue
                if state_family is not None and str(variant.get("family")) != state_family:
                    continue
                group = int(variant["group_id"])
                if group in used or group < minimum_group:
                    continue
                minimum = float(variant.get("minimum_internal_A", math.inf))
                if state and variant_pair_minimums is not None:
                    minimum = min(
                        minimum,
                        min(float(variant_pair_minimums[previous, index]) for previous in state),
                    )
                elif state:
                    minimum = min(
                        minimum,
                        min(
                            float(
                                np.min(
                                    _distance_matrix_2d_pbc(
                                        structure,
                                        variants[previous]["orbit"],
                                        variant["orbit"],
                                    )
                                )
                            )
                            for previous in state
                        ),
                    )
                minimum_fixed = float(variant.get("minimum_fixed_A", math.inf))
                if fixed_coordinates and not math.isfinite(minimum_fixed):
                    minimum_fixed = float(
                        np.min(
                            _distance_matrix_2d_pbc(
                                structure,
                                variant["orbit"],
                                fixed_coordinates,
                            )
                        )
                    )
                if min(minimum, minimum_fixed) < conflict_alpha * d_nn - 1.0e-8:
                    continue
                trial = tuple((*state, index))
                support_gap = float(variant.get("support", {}).get("support_gap_A", d_nn))
                height = float(variant.get("support", {}).get("normal_offset_A", 0.0))
                score = (
                    min(minimum, minimum_fixed, 2.0 * d_nn),
                    -abs(support_gap - d_nn),
                    -height,
                    tuple(-value for value in trial),
                )
                expanded.append((score, trial))
                evaluated += 1
        expanded.sort(key=lambda item: item[0], reverse=True)
        unique: list[tuple[int, ...]] = []
        seen: set[tuple[int, ...]] = set()
        by_family: dict[str, list[tuple[int, ...]]] = {}
        for _, candidate_state in expanded:
            if candidate_state in seen:
                continue
            seen.add(candidate_state)
            family = str(variants[candidate_state[0]]["family"])
            by_family.setdefault(family, []).append(candidate_state)
        family_order = [
            family
            for family in ("planar", "buckled_outward", "bridge_adatom")
            if family in by_family
        ] + sorted(set(by_family) - {"planar", "buckled_outward", "bridge_adatom"})
        depth = 0
        while len(unique) < int(beam_width):
            added = False
            for family in family_order:
                values = by_family[family]
                if depth < len(values) and len(unique) < int(beam_width):
                    unique.append(values[depth])
                    added = True
            if not added:
                break
            depth += 1
        states = unique
        if not states:
            break
    return states, evaluated


def _fast_c3_coordinate_screen(
    structure: Any,
    target_coordinates: Sequence[Sequence[float]],
    outside_coordinates: Sequence[Sequence[float]],
    connector_coordinates: Sequence[Sequence[float]],
    boundary_target_coordinates: Sequence[Sequence[float]],
    d_nn: float,
    conflict_alpha: float,
    gap_alpha: float,
    boundary_outside_coordinates: Sequence[Sequence[float]] = (),
    fixed_top_minimum_A: float | None = None,
) -> tuple[bool, dict[str, float]]:
    """Cheap coordinate-only rejection before constructing a pymatgen Structure."""

    fixed_top = [
        np.asarray(cart, dtype=float)
        for cart in (*target_coordinates, *outside_coordinates)
    ]
    connectors = [np.asarray(cart, dtype=float) for cart in connector_coordinates]
    minimum = float(fixed_top_minimum_A) if fixed_top_minimum_A is not None else math.inf
    if fixed_top_minimum_A is None and len(fixed_top) > 1:
        matrix = _distance_matrix_2d_pbc(structure, fixed_top)
        np.fill_diagonal(matrix, math.inf)
        minimum = float(np.min(matrix))
    if connectors:
        if fixed_top:
            minimum = min(
                minimum,
                float(np.min(_distance_matrix_2d_pbc(structure, connectors, fixed_top))),
            )
        if len(connectors) > 1:
            matrix = _distance_matrix_2d_pbc(structure, connectors)
            np.fill_diagonal(matrix, math.inf)
            minimum = min(minimum, float(np.min(matrix)))
    opposite = [np.asarray(cart, dtype=float) for cart in (*outside_coordinates, *connector_coordinates)]
    maximum_connector = math.inf
    if boundary_target_coordinates and opposite:
        matrix = _distance_matrix_2d_pbc(
            structure, boundary_target_coordinates, opposite
        )
        maximum_connector = float(np.max(np.min(matrix, axis=1)))
    maximum_unshifted_connector = 0.0
    shifted_opposite = [
        np.asarray(cart, dtype=float)
        for cart in (*boundary_target_coordinates, *connector_coordinates)
    ]
    if boundary_outside_coordinates and shifted_opposite:
        matrix = _distance_matrix_2d_pbc(
            structure, boundary_outside_coordinates, shifted_opposite
        )
        maximum_unshifted_connector = float(np.max(np.min(matrix, axis=1)))
    valid = (
        minimum >= conflict_alpha * d_nn - 1.0e-8
        and maximum_connector <= gap_alpha * d_nn + 1.0e-8
        and maximum_unshifted_connector <= gap_alpha * d_nn + 1.0e-8
    )
    return valid, {
        "coordinate_screen_minimum_A": minimum,
        "coordinate_screen_max_connector_A": maximum_connector,
        "coordinate_screen_max_unshifted_connector_A": maximum_unshifted_connector,
    }


def _fast_c3_coordinate_metrics(
    structure: Any,
    target_coordinates: Sequence[Sequence[float]],
    outside_coordinates: Sequence[Sequence[float]],
    connector_coordinates: Sequence[Sequence[float]],
    boundary_target_coordinates: Sequence[Sequence[float]],
    second_layer_coordinates: Sequence[Sequence[float]],
    deeper_coordinates: Sequence[Sequence[float]],
    original_minimum_A: float,
    d_nn: float,
    conflict_alpha: float,
    gap_alpha: float,
    boundary_outside_coordinates: Sequence[Sequence[float]] = (),
    fixed_top_minimum_A: float | None = None,
    shifted_target_deeper_minimum_A: float | None = None,
) -> tuple[bool, dict[str, Any], list[str]]:
    """Final vectorized validation for a prevalidated C3 occupancy."""

    errors: list[str] = []
    fixed_top = [np.asarray(cart, dtype=float) for cart in (*target_coordinates, *outside_coordinates)]
    connectors = [np.asarray(cart, dtype=float) for cart in connector_coordinates]
    top = [*fixed_top, *connectors]
    boundary = [np.asarray(cart, dtype=float) for cart in (*boundary_target_coordinates, *connector_coordinates)]
    top_minimum = float(fixed_top_minimum_A) if fixed_top_minimum_A is not None else math.inf
    if fixed_top_minimum_A is None and len(fixed_top) > 1:
        matrix = _distance_matrix_2d_pbc(structure, fixed_top)
        np.fill_diagonal(matrix, math.inf)
        top_minimum = float(np.min(matrix))
    if connectors:
        if fixed_top:
            top_minimum = min(
                top_minimum,
                float(np.min(_distance_matrix_2d_pbc(structure, connectors, fixed_top))),
            )
        if len(connectors) > 1:
            matrix = _distance_matrix_2d_pbc(structure, connectors)
            np.fill_diagonal(matrix, math.inf)
            top_minimum = min(top_minimum, float(np.min(matrix)))
    active_deeper_minimum = (
        float(shifted_target_deeper_minimum_A)
        if shifted_target_deeper_minimum_A is not None
        else math.inf
    )
    if shifted_target_deeper_minimum_A is None and target_coordinates and deeper_coordinates:
        active_deeper_minimum = float(
            np.min(_distance_matrix_2d_pbc(structure, target_coordinates, deeper_coordinates))
        )
    if connectors and deeper_coordinates:
        active_deeper_minimum = min(
            active_deeper_minimum,
            float(np.min(_distance_matrix_2d_pbc(structure, connectors, deeper_coordinates))),
        )
    minimum = min(float(original_minimum_A), top_minimum, active_deeper_minimum)
    if minimum < conflict_alpha * d_nn - 1.0e-8:
        errors.append(
            f"minimum distance {minimum:.6f} A is below {conflict_alpha * d_nn:.6f} A"
        )
    opposite = [np.asarray(cart, dtype=float) for cart in (*outside_coordinates, *connector_coordinates)]
    maximum_connector = math.inf
    if boundary_target_coordinates and opposite:
        matrix = _distance_matrix_2d_pbc(structure, boundary_target_coordinates, opposite)
        maximum_connector = float(np.max(np.min(matrix, axis=1)))
        if maximum_connector > gap_alpha * d_nn + 1.0e-8:
            errors.append(
                f"maximum shifted-edge connector distance {maximum_connector / d_nn:.3f} dNN exceeds {gap_alpha:.3f} dNN"
            )
    maximum_unshifted_connector = 0.0
    shifted_opposite = [
        np.asarray(cart, dtype=float)
        for cart in (*boundary_target_coordinates, *connector_coordinates)
    ]
    if boundary_outside_coordinates and shifted_opposite:
        matrix = _distance_matrix_2d_pbc(
            structure, boundary_outside_coordinates, shifted_opposite
        )
        maximum_unshifted_connector = float(np.max(np.min(matrix, axis=1)))
        if maximum_unshifted_connector > gap_alpha * d_nn + 1.0e-8:
            errors.append(
                f"maximum unshifted-edge connector distance {maximum_unshifted_connector / d_nn:.3f} dNN exceeds {gap_alpha:.3f} dNN"
            )
    coordination: list[int] = []
    if boundary and top:
        matrix = _distance_matrix_2d_pbc(structure, boundary, top)
        coordination = [
            int(np.count_nonzero((row >= 0.75 * d_nn) & (row <= 1.30 * d_nn)))
            for row in matrix
        ]
        if coordination and min(coordination) < 2:
            errors.append(f"boundary minimum top-layer coordination is {min(coordination)} (<2)")
    second_support: list[int] = []
    if boundary and second_layer_coordinates:
        matrix = _distance_matrix_2d_pbc(structure, boundary, second_layer_coordinates)
        second_support = [
            int(np.count_nonzero(row <= 1.35 * d_nn + 1.0e-10)) for row in matrix
        ]
    unsupported = [
        index
        for index, support in enumerate(second_support)
        if support < 1 and (coordination[index] if index < len(coordination) else 0) < 2
    ]
    if unsupported:
        errors.append(
            "at least one C3 boundary atom has neither second-layer support within 1.35 dNN nor two top-layer bonds"
        )
    metrics = {
        "c3_mapping_residual_A": 0.0,
        "minimum_distance_after_density_change_A": minimum,
        "patch_edge_max_connector_distance_A": maximum_connector,
        "patch_edge_max_connector_distance_ratio": maximum_connector / d_nn,
        "unshifted_edge_max_connector_distance_A": maximum_unshifted_connector,
        "unshifted_edge_max_connector_distance_ratio": maximum_unshifted_connector / d_nn,
        "boundary_minimum_coordination": min(coordination) if coordination else 0,
        "boundary_maximum_coordination": max(coordination) if coordination else 0,
        "boundary_minimum_second_layer_support": min(second_support) if second_support else 0,
        "insufficient_second_layer_support_count": sum(value < 1 for value in second_support),
        "unsupported_boundary_atom_count": len(unsupported),
        "shifted_core_count": len(target_coordinates) - len(boundary_target_coordinates),
        "unshifted_core_count": len(outside_coordinates),
        "active_boundary_atom_count_before": len(boundary),
        "core_max_lateral_error_A": 0.0,
        "symmetry": {
            "candidate_point_group": "C3",
            "candidate_rotation_angles_deg": [120, 240],
            "direction_star": [1, 2, 3],
            "c3_relates_directions": True,
            "single_candidate_has_c3": True,
        },
        "symmetry_class": "symmetry_preserved",
        "strict_c3_valid": not errors,
        "validation_errors": list(errors),
    }
    return not errors, metrics, errors


def surface_c3_triangle_boundary_candidates(
    structure: Any,
    center_atom: int,
    size: int,
    orientation: str = "up",
    delta_n: Sequence[int] | None = None,
    delta_n_range: Sequence[int] | None = None,
    candidates_per_delta: int = DEFAULT_C3_CANDIDATES_PER_DELTA,
    max_candidates: int | None = None,
    max_boundary_shell_rows: int = 1,
    c3_center: str = "auto",
    *,
    boundary_shell_rows: int | None = None,
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    gap_alpha: float = DEFAULT_GAP_ALPHA,
    boundary_element: str | None = None,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
    connection_zone_policy: str = "cross_domain_seam",
    height_mode: str = "both",
    include_exchange: bool = False,
    max_trials_per_delta: int | None = None,
) -> SurfaceBoundaryEnsemble:
    """Rapidly construct a small deterministic ensemble with exact periodic C3 symmetry."""

    started = time.perf_counter()
    if int(size) < 2:
        raise ValueError("triangle_c3_fast requires size >= 2 so both registry domains remain present.")
    normalized_orientation = str(orientation).strip().lower()
    if normalized_orientation in {"1", "3", "5"}:
        normalized_orientation = "up"
    elif normalized_orientation in {"2", "4", "6"}:
        normalized_orientation = "down"
    if normalized_orientation not in {"up", "down"}:
        raise ValueError("orientation must be up/down or a compatible legacy value 1..6.")
    explicit_requested_deltas, requested_delta_range = _normalize_c3_delta_request(
        delta_n, delta_n_range
    )
    if candidates_per_delta <= 0:
        raise ValueError("candidates_per_delta must be positive.")
    if max_candidates is not None and max_candidates <= 0:
        raise ValueError("max_candidates must be positive when provided.")
    if max_trials_per_delta is not None and int(max_trials_per_delta) < 1:
        raise ValueError("max_trials_per_delta must be positive when provided.")
    if not 1 <= int(max_boundary_shell_rows) <= 3:
        raise ValueError("max_boundary_shell_rows must be between 1 and 3.")
    requested_boundary_shell_rows = int(
        max_boundary_shell_rows if boundary_shell_rows is None else boundary_shell_rows
    )
    if not 1 <= requested_boundary_shell_rows <= 3:
        raise ValueError("boundary_shell_rows must be between 1 and 3.")
    normalized_connection_zone = str(connection_zone_policy).strip().lower()
    if normalized_connection_zone != "cross_domain_seam":
        raise ValueError("connection_zone_policy must be cross_domain_seam.")
    normalized_height_mode = _normalize_c3_height_mode(height_mode)
    analysis = analyze_close_packed_surface(structure, layer_tolerance_A=layer_tolerance_A)
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    center_index = int(center_atom) - 1
    if center_index not in top_indices:
        raise ValueError(f"center_atom={center_atom} is not in the detected top layer.")
    top_symbols = {structure[index].specie.symbol for index in top_indices}
    element = boundary_element or structure[center_index].specie.symbol
    if len(top_symbols) > 1 and boundary_element is None:
        raise ValueError("The top layer contains multiple elements; boundary_element must be specified explicitly.")
    if element not in top_symbols:
        raise ValueError("triangle_c3_fast only adds an element already present in the top layer.")
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    d_nn = float(analysis["d_nn_A"])
    second_layer_coordinates = [
        np.asarray(structure[int(index) - 1].coords, dtype=float)
        for index in analysis["second_indices_1based"]
    ]
    top_index_set = set(top_indices)
    deeper_coordinates = [
        np.asarray(site.coords, dtype=float)
        for index, site in enumerate(structure)
        if index not in top_index_set
    ]
    original_minimum = float(
        _minimum_interatomic_distance(structure, search_cutoff_A=1.5 * d_nn) or d_nn
    )
    top_coordinates = [np.asarray(structure[index].coords, dtype=float) for index in top_indices]
    target_shift = np.asarray(analysis["slip_vectors_cart_A"][0], dtype=float)
    target_coordinates = [_wrap_cartesian_xy(structure, cart + target_shift) for cart in top_coordinates]
    triangular_count = int(size) * (int(size) + 1) // 2
    desired_count = triangular_count
    if desired_count >= len(top_indices) - 2:
        raise ValueError(
            f"The requested C3 triangle needs exactly {desired_count} top sites but the slab has only {len(top_indices)}. "
            "Increase the lateral N x N supercell or reduce the triangle size."
        )
    compatible_centers, center_mapping_failures = _validate_c3_compatible_centers(
        structure, analysis, center_index, c3_center
    )
    center_trials: list[dict[str, Any]] = []
    valid_center_trials: list[
        tuple[
            tuple[float, float, str],
            dict[str, Any],
            list[int],
            list[tuple[int, ...]],
            set[int],
            list[int],
            float,
            float,
        ]
    ] = []
    anchor = np.asarray(structure[center_index].coords, dtype=float)
    for candidate_center in compatible_centers:
        label = str(candidate_center["center_type"])
        center_cart = np.asarray(candidate_center["center_cart_A"], dtype=float)
        reference_distance = float(
            np.linalg.norm(_mic_vector(structure, anchor, center_cart))
        )
        try:
            (
                selected,
                selected_orbits,
                perimeter,
                row_counts,
                target_residual,
                shell_cutoff,
            ) = _select_exact_c3_triangle_sites(
                structure,
                target_coordinates,
                center_cart,
                u,
                v,
                normalized_orientation,
                int(size),
                float(candidate_center["mapping_tolerance_A"]),
            )
            audit = {
                "center_type": label,
                "center_cart_A": center_cart.tolist(),
                "valid_for_requested_triangle": True,
                "reference_distance_A": reference_distance,
                "triangle_site_count": len(selected),
                "triangle_perimeter_count": len(perimeter),
                "triangle_row_counts": row_counts,
                "triangle_shell_cutoff": shell_cutoff,
                "target_mapping_residual_A": target_residual,
                "rejection_reason": None,
            }
            center_trials.append(audit)
            valid_center_trials.append(
                (
                    (
                        reference_distance,
                        float(candidate_center["maximum_atomic_mapping_residual_A"]),
                        label,
                    ),
                    candidate_center,
                    selected,
                    selected_orbits,
                    perimeter,
                    row_counts,
                    target_residual,
                    shell_cutoff,
                )
            )
        except ValueError as exc:
            center_trials.append(
                {
                    "center_type": label,
                    "center_cart_A": center_cart.tolist(),
                    "valid_for_requested_triangle": False,
                    "reference_distance_A": reference_distance,
                    "triangle_site_count": 0,
                    "triangle_perimeter_count": 0,
                    "triangle_row_counts": [],
                    "triangle_shell_cutoff": None,
                    "target_mapping_residual_A": None,
                    "rejection_reason": str(exc),
                }
            )
    if not valid_center_trials:
        details = " | ".join(
            f"{item['center_type']}: {item['rejection_reason']}" for item in center_trials
        )
        raise ValueError(
            f"No C3 center can form an exact size-{size} {normalized_orientation} triangle with "
            f"{triangular_count} sites. {details}"
        )
    valid_center_trials.sort(key=lambda item: item[0])
    (
        _,
        c3,
        target_local,
        target_orbits,
        target_perimeter_indices,
        triangle_row_counts,
        target_residual,
        triangle_shell_cutoff,
    ) = valid_center_trials[0]
    center = np.asarray(c3["center_cart_A"], dtype=float)
    target_selected = list(target_local)
    top_mapping, original_residual = _c3_mapping(
        structure,
        top_coordinates,
        center,
        tolerance_A=float(c3["mapping_tolerance_A"]),
    )
    all_original_orbits = _c3_orbits(top_mapping)
    target_original_distances = _distance_matrix_2d_pbc(
        structure,
        [target_coordinates[index] for index in target_selected],
        top_coordinates,
    )
    mandatory_original = {
        int(column)
        for column in range(len(top_coordinates))
        if bool(np.any(target_original_distances[:, column] < conflict_alpha * d_nn - 1.0e-10))
    }
    score_orbit = lambda orbit: max(
        _triangle_c3_score(
            structure, top_coordinates[index], center, u, v, normalized_orientation
        )[0]
        for index in orbit
    )
    mandatory_removed_orbits = [orbit for orbit in all_original_orbits if set(orbit) & mandatory_original]
    mandatory_removed_orbits.sort(key=lambda orbit: (score_orbit(orbit), orbit))
    mandatory_removed_local = sorted({index for orbit in mandatory_removed_orbits for index in orbit})
    fixed_center_orbits = [orbit for orbit in mandatory_removed_orbits if len(orbit) == 1]
    triplet_mandatory_orbits = [orbit for orbit in mandatory_removed_orbits if len(orbit) == 3]
    unsupported_orbits = [orbit for orbit in mandatory_removed_orbits if len(orbit) not in {1, 3}]
    if unsupported_orbits:
        raise ValueError(
            "The mandatory source-registry replacement contains a non-C3 orbit with neither one nor "
            "three sites; the periodic C3 mapping is inconsistent."
        )
    fixed_composition_offset = desired_count - len(mandatory_removed_local)
    composition_residue = fixed_composition_offset % 3
    requested_deltas = _resolve_c3_delta_values(
        explicit_requested_deltas,
        requested_delta_range,
        composition_residue,
    )
    # Determine the active seam from the original nearest-neighbour graph,
    # independently of the requested delta-N interval.  Depth one contains
    # mandatory source orbits directly adjacent to the retained unshifted
    # lattice.  Wider seams are an explicit advanced request only.
    mandatory_set = set(mandatory_removed_local)
    retained_original_local = [
        index for index in range(len(top_coordinates)) if index not in mandatory_set
    ]
    if not retained_original_local:
        raise ValueError(
            "The exact triangle leaves no protected unshifted core. Increase the lateral supercell."
        )
    nn_cutoff = 1.15 * d_nn
    seam_depth_by_orbit: dict[int, int] = {}
    retained_coords = [top_coordinates[index] for index in retained_original_local]
    for orbit_index, orbit in enumerate(triplet_mandatory_orbits):
        if float(
            np.min(
                _distance_matrix_2d_pbc(
                    structure,
                    [top_coordinates[index] for index in orbit],
                    retained_coords,
                )
            )
        ) <= nn_cutoff + 1.0e-8:
            seam_depth_by_orbit[orbit_index] = 1
    for depth in range(2, requested_boundary_shell_rows + 1):
        previous = [
            index for index, value in seam_depth_by_orbit.items() if value == depth - 1
        ]
        if not previous:
            break
        previous_coords = [
            top_coordinates[index]
            for orbit_index in previous
            for index in triplet_mandatory_orbits[orbit_index]
        ]
        for orbit_index, orbit in enumerate(triplet_mandatory_orbits):
            if orbit_index in seam_depth_by_orbit:
                continue
            if float(
                np.min(
                    _distance_matrix_2d_pbc(
                        structure,
                        [top_coordinates[index] for index in orbit],
                        previous_coords,
                    )
                )
            ) <= nn_cutoff + 1.0e-8:
                seam_depth_by_orbit[orbit_index] = depth
    boundary_source_orbits = [
        triplet_mandatory_orbits[index]
        for index, depth in sorted(
            seam_depth_by_orbit.items(),
            key=lambda item: (
                item[1],
                score_orbit(triplet_mandatory_orbits[item[0]]),
                item[0],
            ),
        )
        if depth <= requested_boundary_shell_rows
    ]
    actual_boundary_shell_rows = max(
        [
            depth
            for depth in seam_depth_by_orbit.values()
            if depth <= requested_boundary_shell_rows
        ]
        or [0]
    )
    if not boundary_source_orbits or actual_boundary_shell_rows != requested_boundary_shell_rows:
        raise ValueError(
            f"The slab cannot provide the explicitly requested {requested_boundary_shell_rows} C3 seam row(s) "
            "while retaining both ideal registry cores. Increase the lateral supercell or request fewer rows."
        )
    boundary_orbit_count = len(boundary_source_orbits)
    # The reference registry join is the allowed one-row occupancy closest to
    # the input composition.  The search itself starts from the complete set of
    # source-like seam positions, so keep that accounting value separate.
    reference_transition_orbit_count = min(
        boundary_orbit_count,
        max(0, int(math.floor(-float(fixed_composition_offset) / 3.0 + 0.5))),
    )
    reference_delta_n = (
        fixed_composition_offset + 3 * reference_transition_orbit_count
    )
    full_source_seam_delta_n = fixed_composition_offset + 3 * boundary_orbit_count
    relative_orbit_delta_by_value = {
        int(value): (int(value) - int(full_source_seam_delta_n)) // 3
        for value in requested_deltas
    }
    removed_orbits = list(mandatory_removed_orbits)
    removed_local = list(mandatory_removed_local)
    boundary_shell_rows = requested_boundary_shell_rows
    if len(removed_local) >= len(top_indices) - 2:
        raise ValueError(
            f"The target registry plus conflict-free C3 boundary consumes {len(removed_local)} of "
            f"{len(top_indices)} top sites. Increase the lateral N x N supercell."
        )
    removed_top = [top_indices[index] for index in removed_local]
    target_orbits_selected = [orbit for orbit in target_orbits if set(orbit).issubset(set(target_selected))]
    target_orbits_selected.sort(
        key=lambda orbit: max(
            _triangle_c3_score(structure, target_coordinates[index], center, u, v, normalized_orientation)[0]
            for index in orbit
        )
    )
    if not target_orbits_selected or not target_perimeter_indices:
        raise ValueError("The requested triangle does not expose a complete C3 perimeter.")
    if len(boundary_source_orbits) != boundary_orbit_count:
        raise ValueError(
            "The active seam does not contain enough complete three-site C3 source orbits. "
            "Increase the lateral supercell or reduce the requested negative delta-N range."
        )
    if any(len(orbit) != 3 for orbit in boundary_source_orbits):
        raise ValueError("The active boundary contains a non-three-site orbit and cannot preserve strict C3.")
    outside_original = [index for index in range(len(top_indices)) if index not in set(removed_local)]
    outside_coords = [top_coordinates[index] for index in outside_original]
    fixed_top_coordinates = [
        *[target_coordinates[index] for index in target_selected],
        *outside_coords,
    ]
    fixed_top_matrix = _distance_matrix_2d_pbc(structure, fixed_top_coordinates)
    np.fill_diagonal(fixed_top_matrix, math.inf)
    fixed_top_minimum = float(np.min(fixed_top_matrix))
    shifted_target_deeper_minimum = (
        float(
            np.min(
                _distance_matrix_2d_pbc(
                    structure,
                    [target_coordinates[index] for index in target_selected],
                    deeper_coordinates,
                )
            )
        )
        if deeper_coordinates
        else math.inf
    )
    transition_orbits: list[list[np.ndarray]] = []
    transition_records: list[dict[str, Any]] = []
    fixed_coordinates: list[np.ndarray] = (
        [target_coordinates[index] for index in target_selected]
        + [top_coordinates[index] for index in outside_original]
    )
    for orbit_number, original_orbit in enumerate(boundary_source_orbits):
        desired_fraction = (boundary_orbit_count - orbit_number) / (boundary_orbit_count + 1.0)
        representative = np.asarray(top_coordinates[int(original_orbit[0])], dtype=float)
        orbit, record = _best_c3_transition_orbit(
            structure,
            center,
            representative,
            analysis["slip_vectors_cart_A"],
            desired_fraction,
            fixed_coordinates,
            d_nn,
        )
        transition_orbits.append(orbit)
        transition_records.append(record)
        fixed_coordinates.extend(orbit)
    transition_coordinates = [cart for orbit in transition_orbits for cart in orbit]
    maximum_addition_orbits = max(
        0,
        max(relative_orbit_delta_by_value.values()),
    ) + 2
    boundary_target_indices = set(target_perimeter_indices)
    addition_variants, connection_zone_audit = _cross_domain_seam_addition_variants(
        structure,
        center,
        [target_coordinates[index] for index in target_selected],
        [top_indices[index] + 1 for index in target_selected],
        outside_coords,
        [top_indices[index] + 1 for index in outside_original],
        second_layer_coordinates,
        d_nn,
        gap_alpha,
        normalized_height_mode,
    )
    outside_source_ids = [top_indices[index] + 1 for index in outside_original]
    outside_by_source = {
        int(source_id): outside_coords[index]
        for index, source_id in enumerate(outside_source_ids)
    }
    boundary_outside_coords = [
        outside_by_source[int(source_id)]
        for source_id in connection_zone_audit.get(
            "unshifted_edge_source_indices_1based", []
        )
        if int(source_id) in outside_by_source
    ]
    addition_variants.sort(
        key=lambda item: (int(item["group_id"]), str(item["family"]))
    )
    addition_fixed_coordinates = [target_coordinates[index] for index in target_selected] + outside_coords
    group_scores: dict[int, tuple[float, float, int]] = {}
    group_orbits: dict[int, Sequence[Sequence[float]]] = {}
    for variant in addition_variants:
        minimum_fixed = float(
            np.min(
                _distance_matrix_2d_pbc(
                    structure,
                    variant["orbit"],
                    addition_fixed_coordinates,
                )
            )
        )
        variant["minimum_fixed_A"] = minimum_fixed
        group = int(variant["group_id"])
        group_orbits.setdefault(group, variant["orbit"])
        zone_distance = float(variant.get("support", {}).get("connection_zone_distance_A", math.inf))
        score = (minimum_fixed, -zone_distance, -group)
        if group not in group_scores or score > group_scores[group]:
            group_scores[group] = score
    retained_group_limit = max(12, maximum_addition_orbits + 2)
    eligible_groups = {
        group
        for group, score in group_scores.items()
        if score[0] >= conflict_alpha * d_nn - 1.0e-8
    }
    retained_groups: set[int] = set()
    while eligible_groups and len(retained_groups) < retained_group_limit:
        ranked_groups: list[tuple[tuple[float, float, float, int], int]] = []
        for group in eligible_groups:
            separation = math.inf
            if retained_groups:
                separation = min(
                    float(
                        np.min(
                            _distance_matrix_2d_pbc(
                                structure,
                                group_orbits[group],
                                group_orbits[selected],
                            )
                        )
                    )
                    for selected in retained_groups
                )
            score = group_scores[group]
            ranked_groups.append(((separation, score[0], score[1], -group), group))
        ranked_groups.sort(reverse=True)
        chosen_group = ranked_groups[0][1]
        retained_groups.add(chosen_group)
        eligible_groups.remove(chosen_group)
    addition_variants = [
        variant for variant in addition_variants if int(variant["group_id"]) in retained_groups
    ]
    requested_deltas_before_capacity = list(requested_deltas)
    seam_capacity_min_delta_n = int(fixed_composition_offset)
    seam_capacity_max_delta_n = int(full_source_seam_delta_n + 3 * len(retained_groups))
    requested_deltas = [
        int(value)
        for value in requested_deltas_before_capacity
        if seam_capacity_min_delta_n <= int(value) <= seam_capacity_max_delta_n
    ]
    skipped_capacity_deltas = [
        int(value)
        for value in requested_deltas_before_capacity
        if int(value) not in set(requested_deltas)
    ]
    if not requested_deltas:
        raise ValueError(
            "The requested delta-N interval has no composition inside the explicitly fixed "
            f"{boundary_shell_rows}-row C3 seam capacity "
            f"[{seam_capacity_min_delta_n}, {seam_capacity_max_delta_n}]. "
            "Change the delta-N bounds or explicitly request a wider seam through the CLI/Python API."
        )
    relative_orbit_delta_by_value = {
        int(value): (int(value) - int(full_source_seam_delta_n)) // 3
        for value in requested_deltas
    }
    variant_pair_minimums = np.full(
        (len(addition_variants), len(addition_variants)), math.inf, dtype=float
    )
    if addition_variants:
        flattened_variant_coordinates = [
            np.asarray(cart, dtype=float)
            for variant in addition_variants
            for cart in variant["orbit"]
        ]
        flattened_distances = _distance_matrix_2d_pbc(
            structure, flattened_variant_coordinates
        )
        for left in range(len(addition_variants)):
            left_slice = slice(3 * left, 3 * left + 3)
            internal = np.asarray(flattened_distances[left_slice, left_slice], dtype=float).copy()
            np.fill_diagonal(internal, math.inf)
            addition_variants[left]["minimum_internal_A"] = float(np.min(internal))
            for right in range(left + 1, len(addition_variants)):
                right_slice = slice(3 * right, 3 * right + 3)
                minimum = float(np.min(flattened_distances[left_slice, right_slice]))
                variant_pair_minimums[left, right] = minimum
                variant_pair_minimums[right, left] = minimum
    transition_layout_cache: dict[
        tuple[int, ...], tuple[list[list[np.ndarray]], list[dict[str, Any]]]
    ] = {}

    def transition_layout(kept_indices: tuple[int, ...]) -> tuple[list[list[np.ndarray]], list[dict[str, Any]]]:
        cached = transition_layout_cache.get(kept_indices)
        if cached is not None:
            return cached
        layout: list[list[np.ndarray]] = []
        records: list[dict[str, Any]] = []
        layout_fixed: list[np.ndarray] = (
            [target_coordinates[index] for index in target_selected]
            + list(outside_coords)
        )
        count = len(kept_indices)
        for position, source_index in enumerate(kept_indices):
            original_orbit = boundary_source_orbits[source_index]
            desired_fraction = (count - position) / (count + 1.0)
            representative = np.asarray(top_coordinates[int(original_orbit[0])], dtype=float)
            orbit, record = _best_c3_transition_orbit(
                structure,
                center,
                representative,
                analysis["slip_vectors_cart_A"],
                desired_fraction,
                layout_fixed,
                d_nn,
            )
            layout.append(orbit)
            records.append(record)
            layout_fixed.extend(orbit)
        transition_layout_cache[kept_indices] = (layout, records)
        return layout, records

    candidates: list[SurfaceBoundaryCandidate] = []
    rejected: list[dict[str, Any]] = [
        {
            "requested_delta_n": int(value),
            "delta_n": int(value),
            "family": "c3_single_row_capacity",
            "reason": (
                f"delta N={value:+d} is outside the fixed {boundary_shell_rows}-row seam capacity "
                f"[{seam_capacity_min_delta_n:+d}, {seam_capacity_max_delta_n:+d}]; "
                "the boundary was not widened"
            ),
        }
        for value in skipped_capacity_deltas
    ]
    fingerprints: set[str] = set()
    beam_states_by_count: dict[int, tuple[list[tuple[int, ...]], int]] = {}
    beam_state_count = 0
    coordinate_validation_count = 0
    trials_by_delta: dict[int, int] = {}
    for requested_delta in requested_deltas:
        orbit_delta = relative_orbit_delta_by_value[int(requested_delta)]
        accepted_for_delta = 0
        evaluated_for_delta = 0
        trial_limit = 512 if orbit_delta < 0 else 192
        if max_trials_per_delta is not None:
            trial_limit = min(trial_limit, int(max_trials_per_delta))
        # Jointly solve the one-row occupancy.  Replacing a provisional
        # transition orbit with a mixed-support connector is ordinary seam
        # reconstruction, not an excursion into either ideal core.  The old
        # default prohibited this simultaneous remove/add move, which caused
        # the n=7 opposite orientation to retain a 1.528 dNN gap.
        automatic_reconstruction_limit = min(
            len(transition_orbits), len(retained_groups), 3
        )
        maximum_reconstruction = (
            min(len(transition_orbits), len(retained_groups))
            if bool(include_exchange)
            else automatic_reconstruction_limit
        )
        for reconstruction_count in range(maximum_reconstruction + 1):
            removal_count = max(0, -orbit_delta) + reconstruction_count
            addition_count = max(0, orbit_delta) + reconstruction_count
            if removal_count > len(transition_orbits):
                continue
            if addition_count not in beam_states_by_count:
                beam_states_by_count[addition_count] = _bounded_c3_addition_states(
                    structure,
                    addition_variants,
                    addition_count,
                    d_nn,
                    fixed_coordinates=addition_fixed_coordinates,
                    conflict_alpha=conflict_alpha,
                    variant_pair_minimums=variant_pair_minimums,
                )
                beam_state_count += beam_states_by_count[addition_count][1]
            addition_states, evaluated = beam_states_by_count[addition_count]
            if not addition_states:
                continue
            removal_states = list(itertools.combinations(range(len(transition_orbits)), removal_count))
            removal_states.sort(
                key=lambda values: (
                    -len(set(values)),
                    abs(sum(values) - 0.5 * len(values) * max(0, len(transition_orbits) - 1)),
                    values,
                )
            )
            removal_states = removal_states[:48]
            for removed_transition in removal_states:
                for addition_state in addition_states:
                    if evaluated_for_delta >= trial_limit or accepted_for_delta >= int(candidates_per_delta):
                        break
                    evaluated_for_delta += 1
                    kept_indices = tuple(
                        index for index in range(len(transition_orbits)) if index not in set(removed_transition)
                    )
                    kept_transition, kept_transition_records = transition_layout(kept_indices)
                    selected_additions = [addition_variants[index] for index in addition_state]
                    connector_coordinates = [
                        cart for orbit in kept_transition for cart in orbit
                    ] + [
                        cart
                        for variant in selected_additions
                        for cart in variant["orbit"]
                    ]
                    coordinate_valid, coordinate_metrics = _fast_c3_coordinate_screen(
                        structure,
                        [target_coordinates[index] for index in target_selected],
                        outside_coords,
                        connector_coordinates,
                        [target_coordinates[index] for index in sorted(boundary_target_indices)],
                        d_nn,
                        conflict_alpha,
                        gap_alpha,
                        boundary_outside_coords,
                        fixed_top_minimum,
                    )
                    if not coordinate_valid:
                        if len([item for item in rejected if item.get("requested_delta_n") == requested_delta]) < 2:
                            rejected.append(
                                {
                                    "delta_n": int(requested_delta),
                                    "requested_delta_n": int(requested_delta),
                                    "family": "coordinate_screen",
                                    "reason": (
                                        f"minimum={coordinate_metrics['coordinate_screen_minimum_A'] / d_nn:.3f} dNN, "
                                        f"maximum connector={coordinate_metrics['coordinate_screen_max_connector_A'] / d_nn:.3f} dNN"
                                    ),
                                }
                            )
                        continue
                    coordinate_validation_count += 1
                    if reconstruction_count:
                        family = (
                            "c3_exchange_orbits"
                            if bool(include_exchange)
                            else "c3_seam_reconstructed"
                        )
                    elif int(requested_delta) < int(reference_delta_n):
                        family = "c3_vacancy_orbits"
                    elif int(requested_delta) > int(reference_delta_n):
                        family = "c3_connector_orbits"
                    else:
                        family = "c3_registry_join"
                    height_families = sorted(
                        {str(variant["family"]) for variant in selected_additions}
                    ) or ["no_added_atoms"]
                    valid, metrics, errors = _fast_c3_coordinate_metrics(
                        structure,
                        [target_coordinates[index] for index in target_selected],
                        outside_coords,
                        connector_coordinates,
                        [target_coordinates[index] for index in sorted(boundary_target_indices)],
                        second_layer_coordinates,
                        deeper_coordinates,
                        original_minimum,
                        d_nn,
                        conflict_alpha,
                        gap_alpha,
                        boundary_outside_coords,
                        fixed_top_minimum,
                        shifted_target_deeper_minimum,
                    )
                    if not valid:
                        if len([item for item in rejected if item.get("requested_delta_n") == requested_delta]) < 8:
                            rejected.append(
                                {
                                    "delta_n": int(requested_delta),
                                    "requested_delta_n": requested_delta,
                                    "reason": "; ".join(errors),
                                    "family": family,
                                }
                            )
                        continue
                    candidate_structure, provenance, mapping, added, deleted = _build_c3_candidate_structure(
                        structure,
                        top_indices,
                        removed_top,
                        target_coordinates,
                        target_selected,
                        boundary_target_indices,
                        element,
                        connector_coordinates=connector_coordinates,
                    )
                    actual_delta = len(candidate_structure) - len(structure)
                    if actual_delta != int(requested_delta):
                        rejected.append(
                            {
                                "delta_n": actual_delta,
                                "requested_delta_n": requested_delta,
                                "reason": "candidate atom-count audit mismatch",
                                "family": family,
                            }
                        )
                        continue
                    addition_records = [
                        {
                            "seed_type": "c3_connector_orbit",
                            "height_family": variant["family"],
                            "group_id": int(variant["group_id"]),
                            **variant["support"],
                        }
                        for variant in selected_additions
                    ]
                    metrics.update(
                        {
                            **coordinate_metrics,
                            "candidate_family": family,
                            "height_families": height_families,
                            "maximum_added_normal_offset_A": max(
                                [float(record.get("normal_offset_A", 0.0)) for record in addition_records] or [0.0]
                            ),
                            "addition_seed_records": addition_records,
                            "connection_zone_policy": normalized_connection_zone,
                            "connection_zone_valid": all(
                                bool(record.get("cross_domain_support_valid"))
                                for record in addition_records
                            ),
                            "maximum_connection_zone_distance_A": max(
                                [float(record.get("connection_zone_distance_A", 0.0)) for record in addition_records]
                                or [0.0]
                            ),
                            "connection_site_types": sorted(
                                {str(record.get("site_type")) for record in addition_records}
                            ),
                            "c3_edge_fingerprints": [family] * 3,
                            "c3_orbit_atom_count": 3,
                            "added_c3_orbit_count": len(addition_state),
                            "removed_c3_orbit_count": len(removed_transition),
                            "net_c3_orbit_count": len(addition_state) - len(removed_transition),
                            "c3_reference_delta_n": int(reference_delta_n),
                            "c3_full_source_seam_delta_n": int(full_source_seam_delta_n),
                            "c3_total_delta_n": int(actual_delta),
                            "occupied_seam_orbit_count": int(
                                len(kept_indices) + len(addition_state)
                            ),
                            "actual_domain_site_count": desired_count,
                            "requested_triangular_site_count": triangular_count,
                            "exact_triangle_complete": desired_count == triangular_count,
                            "triangle_row_counts": list(triangle_row_counts),
                            "triangle_perimeter_atom_count": len(target_perimeter_indices),
                            "ideal_shifted_triangle_unchanged": True,
                            "ideal_unshifted_core_unchanged": True,
                            "candidate_changes_confined_to_active_seam": True,
                            "simultaneous_delete_add_exchange": bool(
                                removed_transition and addition_state
                            ),
                            "seam_reconstruction_orbit_count": int(reconstruction_count),
                            "advanced_exchange_requested": bool(include_exchange),
                            "boundary_shell_rows": boundary_shell_rows,
                            "boundary_shell_rows_requested": requested_boundary_shell_rows,
                            "boundary_width_expanded": False,
                            "direction_star": [1, 2, 3],
                            "transition_orbit_records": kept_transition_records,
                            "occupancy_fingerprint": {
                                "removed_transition_orbits": list(removed_transition),
                                "addition_variant_indices": list(addition_state),
                            },
                        }
                    )
                    fingerprint = _candidate_structure_fingerprint(candidate_structure)
                    if fingerprint in fingerprints:
                        continue
                    fingerprints.add(fingerprint)
                    candidates.append(
                        SurfaceBoundaryCandidate(
                            structure=candidate_structure,
                            candidate_id="",
                            direction=1,
                            transition_width_rows=boundary_shell_rows,
                            delta_n=actual_delta,
                            boundary_element=element,
                            provenance=provenance,
                            original_to_output_index_1based=mapping,
                            added_indices_1based=added,
                            deleted_indices_1based=deleted,
                            geometry_metrics=metrics,
                            warnings=["Exact C3 geometry seed; final stability requires constrained relaxation."],
                        )
                    )
                    accepted_for_delta += 1
                if evaluated_for_delta >= trial_limit or accepted_for_delta >= int(candidates_per_delta):
                    break
            if accepted_for_delta >= int(candidates_per_delta):
                break
        trials_by_delta[int(requested_delta)] = evaluated_for_delta
        if accepted_for_delta == 0:
            rejected.append(
                {
                    "requested_delta_n": int(requested_delta),
                    "delta_n": int(requested_delta),
                    "family": "c3_composition_group",
                    "reason": (
                        "No geometry-valid C3 occupancy was found within the protected cross-domain seam; "
                        f"available removal orbits={len(transition_orbits)}, mixed-support addition groups={len(retained_groups)}. "
                        "The search did not expand into either ideal registry core."
                    ),
                }
            )
    candidates.sort(
        key=lambda candidate: (
            int(candidate.delta_n),
            float(candidate.geometry_metrics.get("patch_edge_max_connector_distance_ratio", math.inf)),
            -int(candidate.geometry_metrics.get("boundary_minimum_coordination", 0)),
            str(candidate.geometry_metrics.get("candidate_family")),
            str(candidate.geometry_metrics.get("height_families")),
        )
    )
    if max_candidates is not None and len(candidates) > int(max_candidates):
        balanced: list[SurfaceBoundaryCandidate] = []
        groups = {
            delta: [candidate for candidate in candidates if int(candidate.delta_n) == delta]
            for delta in requested_deltas
        }
        depth = 0
        while len(balanced) < int(max_candidates):
            added_any = False
            for delta in requested_deltas:
                if depth < len(groups[delta]) and len(balanced) < int(max_candidates):
                    balanced.append(groups[delta][depth])
                    added_any = True
            if not added_any:
                break
            depth += 1
        candidates = balanced
    if not candidates:
        reasons = "; ".join(str(item.get("reason")) for item in rejected[:8])
        raise ValueError(
            "No exact-C3 fast boundary template passed the short-contact and connector checks. "
            + reasons
            + " Increase the triangle/supercell or use the explicit exhaustive API for research diagnostics."
        )
    for number, candidate in enumerate(candidates, start=1):
        candidate.candidate_id = f"candidate_{number:03d}_{candidate.geometry_metrics['candidate_family']}_dn{candidate.delta_n:+d}"
    accepted_counts = {
        int(delta): sum(int(candidate.delta_n) == int(delta) for candidate in candidates)
        for delta in requested_deltas_before_capacity
    }
    feasible_deltas = [delta for delta, count in accepted_counts.items() if count]
    analysis.update(
        {
            "construction_mode": "triangle_c3_fast",
            "search_engine": "c3_fast",
            "domain_topology": "patch",
            "boundary_model": "triangle_c3_fast",
            "requested_shape": "triangle",
            "requested_size": int(size),
            "requested_orientation": normalized_orientation,
            "requested_triangular_site_count": triangular_count,
            "actual_c3_domain_site_count": desired_count,
            "requested_domain_indices_1based": sorted(
                top_indices[index] + 1 for index in target_selected
            ),
            "c3_center": {key: value for key, value in c3.items() if key != "mapping"},
            "c3_center_candidates": center_trials,
            "c3_center_mapping_failures": center_mapping_failures,
            "c3_direction_star": [1, 2, 3],
            "slip_vector_branches_cart_A": analysis["slip_vectors_cart_A"],
            "c3_original_orbit_residual_A": original_residual,
            "c3_target_orbit_residual_A": target_residual,
            "triangle_shell_cutoff": triangle_shell_cutoff,
            "triangle_row_counts": triangle_row_counts,
            "triangle_row_counts_valid": triangle_row_counts == list(range(int(size), 0, -1)),
            "shifted_triangle_indices_1based": sorted(
                top_indices[index] + 1 for index in target_selected
            ),
            "shifted_perimeter_indices_1based": sorted(
                top_indices[index] + 1 for index in target_perimeter_indices
            ),
            "active_seam_source_indices_1based": sorted(
                top_indices[index] + 1
                for orbit in boundary_source_orbits
                for index in orbit
            ),
            "registry_replacement_removed_source_indices_1based": sorted(
                top_indices[index] + 1
                for index in set(removed_local)
                - {member for orbit in boundary_source_orbits for member in orbit}
            ),
            "removed_original_top_indices_1based": sorted(index + 1 for index in removed_top),
            "include_exchange": bool(include_exchange),
            "c3_delta_n_values": requested_deltas,
            "c3_delta_n_range": list(requested_delta_range) if requested_delta_range is not None else None,
            "c3_requested_delta_bounds": (
                list(requested_delta_range) if requested_delta_range is not None else None
            ),
            "c3_orientation_allowed_delta_n_values": requested_deltas_before_capacity,
            "c3_allowed_delta_n_values": requested_deltas,
            "c3_composition_residue_mod3": int(composition_residue),
            "c3_fixed_composition_offset": int(fixed_composition_offset),
            "c3_reference_delta_n": int(reference_delta_n),
            "c3_reference_occupied_seam_orbits": int(reference_transition_orbit_count),
            "c3_full_source_seam_delta_n": int(full_source_seam_delta_n),
            "c3_fixed_center_orbits": [
                {
                    "source_indices_1based": [top_indices[index] + 1 for index in orbit],
                    "triangle_score": float(score_orbit(orbit)),
                    "occupancy_change": "source_registry_site_replaced_by_exact_target_registry",
                }
                for orbit in fixed_center_orbits
            ],
            "c3_feasible_delta_n_values": feasible_deltas,
            "c3_candidate_counts_by_delta": accepted_counts,
            "c3_candidates_per_delta": int(candidates_per_delta),
            "c3_available_removal_orbits": len(transition_orbits),
            "c3_available_addition_groups": len(retained_groups),
            "c3_single_row_capacity_delta_n_values": list(
                range(seam_capacity_min_delta_n, seam_capacity_max_delta_n + 1, 3)
            ),
            "c3_single_row_capacity_bounds": [
                seam_capacity_min_delta_n,
                seam_capacity_max_delta_n,
            ],
            "c3_requested_values_in_capacity": requested_deltas,
            "c3_requested_values_outside_capacity": skipped_capacity_deltas,
            "c3_seam_graph_depth_by_source_orbit": [
                {
                    "source_indices_1based": [top_indices[index] + 1 for index in orbit],
                    "graph_depth": int(seam_depth_by_orbit[orbit_index]),
                }
                for orbit_index, orbit in enumerate(triplet_mandatory_orbits)
                if orbit_index in seam_depth_by_orbit
                and seam_depth_by_orbit[orbit_index] <= requested_boundary_shell_rows
            ],
            **connection_zone_audit,
            "connection_zone_policy": normalized_connection_zone,
            "height_mode": normalized_height_mode,
            "c3_beam_states_evaluated": int(beam_state_count),
            "c3_coordinate_candidates_validated": int(coordinate_validation_count),
            "c3_full_structures_built": int(len(candidates)),
            "c3_final_trials_by_delta": trials_by_delta,
            "boundary_shell_rows": boundary_shell_rows,
            "boundary_shell_rows_requested": requested_boundary_shell_rows,
            "boundary_shell_rows_actual": boundary_shell_rows,
            "boundary_width_expanded": False,
            "max_boundary_shell_rows": int(max_boundary_shell_rows),
            "timings": {
                "candidate_pool_seconds": 0.0,
                "milp_seconds": 0.0,
                "strict_topology_seconds": 0.0,
                "symmetry_audit_seconds": 0.0,
                "total_compact_search_seconds": time.perf_counter() - started,
                "fast_c3_total_seconds": time.perf_counter() - started,
            },
        }
    )
    evaluation = {
        "direction": 1,
        "direction_star": [1, 2, 3],
        "shift_vector_cart_A": analysis["slip_vectors_cart_A"][0],
        "boundary_shell_rows": boundary_shell_rows,
        "candidate_count": len(candidates),
        "patch_edge_max_connector_distance_ratio": min(
            float(candidate.geometry_metrics["patch_edge_max_connector_distance_ratio"])
            for candidate in candidates
        ),
        "valid": True,
        "attempts": [{"shell_rows": boundary_shell_rows, "valid": True}],
    }
    return SurfaceBoundaryEnsemble(
        analysis=analysis,
        requested_patch_indices_1based=sorted(
            top_indices[index] + 1 for index in target_selected
        ),
        direction_evaluations=[evaluation],
        selected_direction=1,
        selected_transition_width_rows=boundary_shell_rows,
        candidates=candidates,
        rejected_density_candidates=rejected,
        warnings=[
            "The two registry cores occupy exact ideal sites; only C3-related boundary orbits differ.",
            "Added atoms are restricted to mixed-support cross-domain seam sites; no radial core/exterior offsets are used.",
            "Fast C3 candidates are relaxation starting points, not predicted stable structures.",
        ],
    )


def surface_deterministic_patch_candidates(
    structure: Any,
    *,
    shape: str,
    center_atom: int,
    size: int | Sequence[int],
    orientation: int = 1,
    boundary_element: str | None = None,
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
) -> SurfaceBoundaryEnsemble:
    """Fast single-template fallback for non-triangular menu patches.

    It intentionally performs no MILP, Delaunay enumeration, symmetry audit,
    or energetic relaxation.  Exact C3 is not claimed for these shapes.
    """

    started = time.perf_counter()
    result = surface_slip(
        structure,
        shape=shape,
        center_atom=center_atom,
        size=size,
        orientation=orientation,
        slip_direction=1,
        boundary_mode="preserve_shifted",
        conflict_alpha=conflict_alpha,
        layer_tolerance_A=layer_tolerance_A,
    )
    analysis = dict(result.analysis)
    top = {int(index) for index in analysis["top_indices_1based"]}
    selected = set(int(index) for index in result.selected_indices_1based)
    deleted = set(int(index) for index in result.deleted_indices_1based)
    provenance: list[str] = []
    for original in range(1, len(structure) + 1):
        output = result.original_to_output_index_1based.get(original)
        if output is None:
            continue
        if original in selected:
            provenance.append("shifted_interior")
        elif original in top:
            provenance.append("unshifted_interior")
        else:
            provenance.append("deeper_layer")
    minimum = _minimum_interatomic_distance(result.structure)
    element = boundary_element or structure[int(center_atom) - 1].specie.symbol
    candidate = SurfaceBoundaryCandidate(
        structure=result.structure,
        candidate_id="candidate_001_deterministic_fast",
        direction=int(result.selected_direction),
        transition_width_rows=0,
        delta_n=len(result.structure) - len(structure),
        boundary_element=element,
        provenance=provenance,
        original_to_output_index_1based=result.original_to_output_index_1based,
        added_indices_1based=[],
        deleted_indices_1based=sorted(deleted),
        geometry_metrics={
            "candidate_family": "deterministic_rigid_patch",
            "height_families": ["planar"],
            "minimum_distance_after_density_change_A": minimum,
            "patch_edge_max_connector_distance_ratio": math.nan,
            "shifted_core_count": len(selected),
            "unshifted_core_count": len(top - selected - deleted),
            "active_boundary_atom_count_before": 0,
            "core_max_lateral_error_A": 0.0,
            "symmetry": {"candidate_point_group": "not_enforced", "single_candidate_has_c3": False},
            "symmetry_class": "not_enforced",
        },
        warnings=["Fast deterministic non-triangular patch; boundary symmetry and long-gap repair are not exhaustive."],
    )
    analysis.update(
        {
            "construction_mode": "deterministic_fast",
            "search_engine": "deterministic_fast",
            "domain_topology": "patch",
            "boundary_model": "deterministic_fast_patch",
            "requested_shape": shape,
            "requested_size": list(size) if isinstance(size, (tuple, list)) else int(size),
            "requested_orientation": int(orientation),
            "timings": {
                "candidate_pool_seconds": 0.0,
                "milp_seconds": 0.0,
                "strict_topology_seconds": 0.0,
                "symmetry_audit_seconds": 0.0,
                "total_compact_search_seconds": time.perf_counter() - started,
            },
        }
    )
    return SurfaceBoundaryEnsemble(
        analysis=analysis,
        requested_patch_indices_1based=sorted(selected),
        direction_evaluations=[result.candidates[result.selected_direction - 1]],
        selected_direction=result.selected_direction,
        selected_transition_width_rows=0,
        candidates=[candidate],
        rejected_density_candidates=[],
        warnings=["Non-triangular fast mode is deterministic and does not claim exact C3."],
    )


def surface_registry_boundary_candidates(
    structure: Any,
    shape: str = "triangle",
    center_atom: int = 1,
    size: int | Sequence[int] = 5,
    orientation: int = 1,
    slip_direction: str | int = "auto",
    transition_width_rows: str | int = "auto",
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    gap_alpha: float = DEFAULT_GAP_ALPHA,
    density_deltas: Sequence[int] = DEFAULT_DENSITY_DELTAS,
    max_candidates: int = 50,
    boundary_element: str | None = None,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
    domain_topology: str = "patch",
    disregistry_paths_cart_A: dict[int, Sequence[Sequence[float]]] | None = None,
    construction_mode: str = "boundary_ensemble",
    search_preset: str = "balanced",
    core_policy: str = "staged",
    wall_pairing: str = "equivalent",
    delta_n_per_wall: Sequence[int] | None = None,
    height_policy: str = "planar_and_outward",
    buckling_max_ratio: float = 0.30,
    bridge_adatom_max_ratio: float = 0.75,
    symmetry_mode: str = "both",
    expand_direction_star: bool = False,
) -> SurfaceBoundaryEnsemble:
    """Generate ideal-core fcc/hcp registry-boundary initial structures.

    Geometry screening only establishes usable relaxation starting points; it
    is not an energetic stability ranking.
    """

    if not 0.0 < conflict_alpha < 1.0:
        raise ValueError("conflict_alpha must be between 0 and 1.")
    if gap_alpha <= 1.0:
        raise ValueError("gap_alpha must be greater than 1.")
    mode = str(construction_mode).strip().lower()
    if mode not in {"boundary_ensemble", "continuous_wall"}:
        raise ValueError("construction_mode must be boundary_ensemble or continuous_wall.")
    preset = str(search_preset).strip().lower()
    if preset not in {"conservative", "balanced", "broad"}:
        raise ValueError("search_preset must be conservative, balanced, or broad.")
    if str(core_policy).strip().lower() != "staged":
        raise ValueError("core_policy currently supports only staged.")
    pairing = str(wall_pairing).strip().lower()
    if pairing not in {"equivalent", "independent"}:
        raise ValueError("wall_pairing must be equivalent or independent.")
    deltas = sorted(set(int(value) for value in density_deltas))
    if any(abs(value) > 3 for value in deltas):
        raise ValueError("density_deltas entries must be between -3 and 3.")
    if max_candidates <= 0:
        raise ValueError("max_candidates must be positive.")
    normalized_height_policy = str(height_policy).strip().lower()
    if normalized_height_policy not in {"planar", "planar_and_outward"}:
        raise ValueError("height_policy must be planar or planar_and_outward.")
    if not 0.0 < float(buckling_max_ratio) <= float(bridge_adatom_max_ratio) <= 1.0:
        raise ValueError("Require 0 < buckling_max_ratio <= bridge_adatom_max_ratio <= 1.")
    normalized_symmetry_mode = str(symmetry_mode).strip().lower()
    if normalized_symmetry_mode not in {"both", "preserve", "annotate"}:
        raise ValueError("symmetry_mode must be both, preserve, or annotate.")
    preset_deltas = {
        "conservative": (0,),
        "balanced": DEFAULT_DELTA_N_PER_WALL,
        "broad": (-2, -1, 0, 1, 2),
    }
    per_wall_deltas = sorted(set(int(value) for value in (delta_n_per_wall or preset_deltas[preset])))
    if any(abs(value) > 3 for value in per_wall_deltas):
        raise ValueError("delta_n_per_wall entries must be between -3 and 3.")
    analysis = analyze_close_packed_surface(structure, layer_tolerance_A=layer_tolerance_A)
    center_index = int(center_atom) - 1
    top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
    if center_index not in top_indices:
        raise ValueError(f"center_atom={center_atom} is not in the detected top layer.")
    u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
    v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
    normalized_topology = str(domain_topology).strip().lower()
    if normalized_topology not in {"patch", "periodic_stripe_pair"}:
        raise ValueError("domain_topology must be patch or periodic_stripe_pair.")
    if normalized_topology == "periodic_stripe_pair":
        band_width = int(size[0]) if isinstance(size, (tuple, list)) else int(size)
        selected = set(_periodic_stripe_indices(structure, top_indices, center_index, band_width, orientation))
        points: list[tuple[int, int]] = []
        capacity_shape = "periodic_stripe_pair"
    else:
        points = regular_slip_region_points(shape, size, orientation, u, v)
        selected = set(_match_region_atoms(structure, top_indices, center_index, points, u, v, float(analysis["d_nn_A"])))
        capacity_shape = shape
    edges = _top_neighbor_edges(structure, top_indices, float(analysis["d_nn_A"]))
    top_symbols = {structure[index].specie.symbol for index in top_indices}
    element = boundary_element or structure[center_index].specie.symbol
    if len(top_symbols) > 1 and boundary_element is None:
        raise ValueError("The top layer contains multiple elements; boundary_element must be specified explicitly.")
    if element not in top_symbols:
        raise ValueError(
            f"boundary_element={element} is not present in the detected top layer. "
            "04 only rearranges substrate elements; use 05 for foreign adsorbates."
        )
    if mode == "boundary_ensemble" and normalized_topology == "patch":
        return _compact_patch_boundary_ensemble(
            structure,
            analysis,
            selected,
            shape=shape,
            size=size,
            orientation=orientation,
            center_atom=center_atom,
            slip_direction=slip_direction,
            shell_rows=transition_width_rows,
            conflict_alpha=conflict_alpha,
            gap_alpha=gap_alpha,
            delta_values=per_wall_deltas,
            max_candidates=max_candidates,
            boundary_element=element,
            search_preset=preset,
            height_policy=normalized_height_policy,
            buckling_max_ratio=float(buckling_max_ratio),
            bridge_adatom_max_ratio=float(bridge_adatom_max_ratio),
            symmetry_mode=normalized_symmetry_mode,
            expand_direction_star=bool(expand_direction_star),
        )
    capacity = _transition_capacity(top_indices, edges, selected, shape=capacity_shape, size=size)
    if str(transition_width_rows).lower() != "auto":
        requested_width = int(transition_width_rows)
        if requested_width not in capacity["feasible_widths"]:
            raise ValueError(_transition_capacity_error(requested_width, capacity))
    elif not capacity["feasible_widths"]:
        raise ValueError(_transition_capacity_error(1, capacity))
    analysis.update(
        {
            "domain_topology": normalized_topology,
            "requested_shape": shape,
            "requested_size": list(size) if isinstance(size, (tuple, list)) else int(size),
            "requested_orientation": int(orientation),
            "requested_domain_indices_1based": sorted(index + 1 for index in selected),
            "transition_capacity": capacity,
        }
    )
    evaluations: list[dict[str, Any]] = []
    transformed_by_direction: dict[int, Any] = {}
    provenance_by_direction: dict[int, dict[int, str]] = {}
    for direction in (1, 2, 3):
        evaluation, transformed, provenance = _evaluate_continuous_direction(
            structure,
            analysis,
            selected,
            direction,
            transition_width_rows,
            conflict_alpha,
            gap_alpha,
            capacity,
            None,
            "linear",
        )
        evaluations.append(evaluation)
        if transformed is not None and provenance is not None:
            transformed_by_direction[direction] = transformed
            provenance_by_direction[direction] = provenance
    valid = [item for item in evaluations if item.get("valid")]
    if not valid:
        details = "; ".join(f"direction {item['direction']}: {item.get('validation_errors')}" for item in evaluations)
        raise ValueError("No continuous slip direction passed validation. " + details)
    if str(slip_direction).strip().lower() == "auto":
        chosen = min(
            valid,
            key=lambda item: (
                int(item.get("undercoordinated_boundary_count", 10**9)),
                int(item.get("insufficient_second_layer_support_count", 10**9)),
                int(item.get("long_edge_count", 10**9)),
                int(item.get("short_edge_count", 10**9)),
                float(item.get("boundary_delaunay_max_edge_ratio", math.inf)),
                float(item.get("boundary_max_void_radius_ratio", math.inf)),
                float(item.get("maximum_absolute_bond_strain", math.inf)),
                float(item.get("rms_bond_strain", math.inf)),
                int(item.get("transition_width_rows", 10**9)),
                int(item["direction"]),
            ),
        )
    else:
        requested = int(slip_direction)
        chosen = next((item for item in valid if int(item["direction"]) == requested), None)
        if chosen is None:
            raise ValueError(f"slip_direction={requested} did not pass continuous-boundary validation.")
    direction = int(chosen["direction"])
    d_nn = float(analysis["d_nn_A"])
    chosen_width = int(chosen["transition_width_rows"])
    raw_weights, base_provenance_map, regions = _continuous_disregistry_weights(
        top_indices, edges, selected, chosen_width
    )
    profile_specs: list[tuple[str, str, Sequence[Sequence[float]] | None]]
    if mode == "boundary_ensemble":
        profile_specs = [
            ("linear", "continuous_linear", None),
            ("cosine", "continuous_cosine", None),
            ("tanh", "fk_tanh", None),
            ("bridge", "bridge_disregistry", None),
        ]
        path = (disregistry_paths_cart_A or {}).get(direction)
        if path:
            profile_specs.append(("linear", "calculator_pes_path", path))
    else:
        profile_specs = [("linear", "continuous_linear", (disregistry_paths_cart_A or {}).get(direction))]

    base_records: list[dict[str, Any]] = []
    rejected_density_candidates: list[dict[str, Any]] = []
    shift = np.asarray(analysis["slip_vectors_cart_A"][direction - 1], dtype=float)
    for profile, family, path in profile_specs:
        profiled = _profiled_disregistry_weights(raw_weights, profile)
        transformed = _weighted_shift_structure(
            structure, top_indices, profiled, shift, disregistry_path_cart_A=path
        )
        fidelity = _core_fidelity_metrics(structure, transformed, base_provenance_map, shift)
        if not fidelity["core_seed_valid"]:
            rejected_density_candidates.append({"candidate_family": family, "reason": "ideal registry core changed", **fidelity})
            continue
        metrics = _continuous_boundary_metrics(
            structure,
            transformed,
            top_indices,
            edges,
            base_provenance_map,
            d_nn,
            conflict_alpha,
            gap_alpha,
            [int(value) - 1 for value in analysis["second_indices_1based"]],
        )
        if not metrics["valid"]:
            rejected_density_candidates.append(
                {"candidate_family": family, "reason": "; ".join(metrics["validation_errors"]), "topology": metrics}
            )
            continue
        boundary_indices = {index for index, label in base_provenance_map.items() if label.startswith("boundary_")}
        walls, wall_by_index = _boundary_wall_components(transformed, boundary_indices, d_nn)
        if normalized_topology == "periodic_stripe_pair" and len(walls) != 2:
            rejected_density_candidates.append(
                {"candidate_family": family, "reason": f"expected two periodic walls, detected {len(walls)}"}
            )
            continue
        base_records.append(
            {
                "structure": transformed,
                "profile": profile,
                "family": family,
                "path": path,
                "metrics": {**regions, **fidelity, **metrics},
                "provenance_map": dict(base_provenance_map),
                "boundary_indices": boundary_indices,
                "walls": walls,
                "wall_by_index": wall_by_index,
            }
        )
    if not base_records:
        details = "; ".join(str(item.get("reason")) for item in rejected_density_candidates[:8])
        raise ValueError("No ideal-core boundary profile passed geometry screening. " + details)

    candidates: list[SurfaceBoundaryCandidate] = []
    counter = 0
    fingerprints: set[str] = set()
    solutions_per_wall = {"conservative": 2, "balanced": 4, "broad": 8}[preset]
    for base_record in base_records:
        if len(candidates) >= max_candidates:
            break
        base = base_record["structure"]
        provenance = ["deeper_layer"] * len(base)
        for index, label in base_record["provenance_map"].items():
            provenance[index] = label
        boundary_indices = set(base_record["boundary_indices"])
        walls = list(base_record["walls"])
        wall_by_index = dict(base_record["wall_by_index"])
        row_seeds = _row_densification_seeds(
            structure, base, top_indices, boundary_indices, d_nn, np.asarray(analysis["basis_u_cart_A"], dtype=float)
        )
        if mode == "boundary_ensemble":
            row_seeds = [
                seed for seed in row_seeds
                if set(int(value) - 1 for value in seed.get("modified_indices_1based", [])) <= boundary_indices
            ]
            addition_seeds = _addition_seeds(base, top_indices, boundary_indices, d_nn, conflict_alpha)
            addition_seeds.extend(_bridge_boundary_seeds(base, top_indices, base_record["provenance_map"], d_nn, wall_by_index))
            addition_seeds.extend(row_seeds)
        else:
            addition_seeds = row_seeds + _addition_seeds(
                base, top_indices, boundary_indices, d_nn, conflict_alpha
            )
        addition_seeds = _assign_seed_walls(base, addition_seeds, wall_by_index, boundary_indices)

        wall_delta_specs: list[tuple[int, ...]]
        if mode == "continuous_wall":
            wall_delta_specs = [(int(value),) for value in (([0] if 0 in deltas else []) + [v for v in deltas if v != 0])]
            walls_for_search = [sorted(boundary_indices)]
        else:
            walls_for_search = walls
            ordered_per_wall = ([0] if 0 in per_wall_deltas else []) + [value for value in per_wall_deltas if value != 0]
            if pairing == "equivalent":
                wall_delta_specs = [tuple([int(value)] * len(walls_for_search)) for value in ordered_per_wall]
            else:
                wall_delta_specs = list(itertools.product(ordered_per_wall, repeat=len(walls_for_search)))

        for delta_by_wall in wall_delta_specs:
            if len(candidates) >= max_candidates:
                break
            if mode == "continuous_wall":
                legacy_delta = int(delta_by_wall[0])
                local_scores = chosen.get("coordination_by_index_1based", {})
                deletion_pool = sorted(
                    boundary_indices,
                    key=lambda index: (int(local_scores.get(str(index + 1), 99)), index),
                )[:12]
                if legacy_delta == 0:
                    legacy_combinations: Iterable[tuple[Any, ...]] = [tuple()]
                elif legacy_delta > 0:
                    legacy_combinations = itertools.combinations(addition_seeds[:16], legacy_delta)
                else:
                    legacy_combinations = itertools.combinations(deletion_pool, -legacy_delta)
                solution_sets = (
                    (
                        {
                            "deleted_indices_0based": list(combo) if legacy_delta < 0 else [],
                            "additions": list(combo) if legacy_delta > 0 else [],
                            "objective": 0.0,
                        },
                    )
                    for combo in legacy_combinations
                )
            else:
                wall_solutions: list[list[dict[str, Any]]] = []
                for wall_number, wall_indices in enumerate(walls_for_search, start=1):
                    wall_seeds = [
                        seed for seed in addition_seeds if int(seed.get("wall_id", -1)) == wall_number
                    ]
                    fixed_top = sorted(set(top_indices) - set(wall_indices))
                    target_count = len(wall_indices) + int(delta_by_wall[wall_number - 1])
                    solved = _milp_wall_occupancies(
                        base,
                        wall_indices,
                        fixed_top,
                        wall_seeds,
                        target_count,
                        conflict_alpha * d_nn,
                        max_solutions=solutions_per_wall,
                    )
                    wall_solutions.append(solved)
                if any(not values for values in wall_solutions):
                    rejected_density_candidates.append(
                        {
                            "candidate_family": base_record["family"],
                            "delta_n_by_wall": list(delta_by_wall),
                            "reason": "MILP found no exact-count non-overlapping wall occupancy",
                        }
                    )
                    continue
                if pairing == "equivalent" and len(wall_solutions) > 1:
                    paired: list[tuple[dict[str, Any], ...]] = []
                    for values in zip(*wall_solutions):
                        signatures = {
                            (
                                len(value["deleted_indices_0based"]),
                                tuple(sorted(str(seed.get("seed_type", "delaunay_void")) for seed in value["additions"])),
                            )
                            for value in values
                        }
                        if len(signatures) == 1:
                            paired.append(tuple(values))
                    solution_sets = paired
                else:
                    solution_sets = itertools.product(*wall_solutions)
            for wall_solution_set in solution_sets:
                if len(candidates) >= max_candidates:
                    break
                deletions = sorted({int(index) for solved in wall_solution_set for index in solved["deleted_indices_0based"]})
                additions = [dict(seed) for solved in wall_solution_set for seed in solved["additions"]]
                modified_sets = [set(seed.get("modified_indices_1based", [])) for seed in additions]
                if any(left & right for left, right in itertools.combinations(modified_sets, 2)):
                    continue
                candidate_structure, candidate_provenance, mapping, added = _density_candidate_structure(
                    base, provenance, element, additions, deletions
                )
                delta = len(candidate_structure) - len(base)
                fingerprint = _candidate_structure_fingerprint(candidate_structure)
                if fingerprint in fingerprints:
                    rejected_density_candidates.append(
                        {"candidate_family": base_record["family"], "delta_n": delta, "reason": "duplicate structure fingerprint"}
                    )
                    continue
                final_min = _minimum_interatomic_distance(candidate_structure, 1.5 * d_nn)
                if final_min is not None and final_min < conflict_alpha * d_nn - 1e-10:
                    rejected_density_candidates.append(
                        {
                            "delta_n": delta,
                            "reason": "minimum interatomic distance is below the short-contact threshold",
                            "minimum_distance_A": final_min,
                        }
                    )
                    continue
                candidate_top = [index for index, label in enumerate(candidate_provenance) if label != "deeper_layer"]
                candidate_boundary = {
                    index for index, label in enumerate(candidate_provenance) if "boundary" in str(label)
                }
                candidate_second = [
                    int(mapped) - 1
                    for original in analysis["second_indices_1based"]
                    for mapped in [mapping.get(int(original))]
                    if mapped is not None
                ]
                topology = _periodic_boundary_topology_metrics(
                    candidate_structure,
                    candidate_top,
                    candidate_boundary,
                    candidate_second,
                    d_nn,
                    conflict_alpha,
                    gap_alpha,
                )
                topology_errors: list[str] = []
                if float(topology["boundary_delaunay_max_edge_ratio"]) > gap_alpha + 1e-10:
                    topology_errors.append(
                        f"boundary Delaunay edge is {float(topology['boundary_delaunay_max_edge_ratio']):.3f} dNN"
                    )
                if float(topology["boundary_max_void_radius_ratio"]) > 0.85 + 1e-10:
                    topology_errors.append(
                        f"boundary void radius is {float(topology['boundary_max_void_radius_ratio']):.3f} dNN"
                    )
                if int(topology["undercoordinated_boundary_count"]):
                    topology_errors.append(
                        f"{int(topology['undercoordinated_boundary_count'])} boundary atom(s) have coordination below 4"
                    )
                if int(topology["insufficient_second_layer_support_count"]):
                    topology_errors.append(
                        f"{int(topology['insufficient_second_layer_support_count'])} boundary atom(s) lack two second-layer supports"
                    )
                if topology_errors:
                    rejected_density_candidates.append(
                        {
                            "delta_n": delta,
                            "reason": "; ".join(topology_errors),
                            "topology": topology,
                        }
                    )
                    continue
                fingerprints.add(fingerprint)
                counter += 1
                candidate_id = f"candidate_{counter:03d}_{base_record['family']}_dn{delta:+d}"
                geometry = {
                    **{key: value for key, value in chosen.items() if key not in {"attempts"}},
                    **base_record["metrics"],
                    "construction_mode": mode,
                    "candidate_family": base_record["family"],
                    "boundary_profile": base_record["profile"],
                    "search_preset": preset,
                    "core_policy": "staged",
                    "wall_pairing": pairing,
                    "wall_equivalence_method": "rank-matched template equivalence" if pairing == "equivalent" else None,
                    "active_wall_count": len(walls_for_search),
                    "active_wall_indices_1based": {
                        str(number): [index + 1 for index in values]
                        for number, values in enumerate(walls_for_search, start=1)
                    },
                    "wall_by_original_index_1based": {str(index + 1): wall for index, wall in wall_by_index.items()},
                    "delta_n_by_wall": list(delta_by_wall),
                    "delta_n": delta,
                    "minimum_distance_after_density_change_A": final_min,
                    "addition_seed_records": additions,
                    "milp_objective_by_wall": [float(value["objective"]) for value in wall_solution_set],
                    "strict_transformed_topology": topology,
                    "geometry_screening_only": True,
                    "energy_rank_available": False,
                }
                candidates.append(
                    SurfaceBoundaryCandidate(
                        structure=candidate_structure,
                        candidate_id=candidate_id,
                        direction=direction,
                        transition_width_rows=int(chosen["transition_width_rows"]),
                        delta_n=delta,
                        boundary_element=element,
                        provenance=candidate_provenance,
                        original_to_output_index_1based=mapping,
                        added_indices_1based=added,
                        deleted_indices_1based=[index + 1 for index in deletions],
                        geometry_metrics=geometry,
                        warnings=["Geometry screening does not establish thermodynamic stability."],
                    )
                )
    if not candidates:
        details = "; ".join(str(item.get("reason")) for item in rejected_density_candidates[:8])
        raise ValueError("No density candidate passed strict geometry screening. " + details)
    candidates.sort(
        key=lambda candidate: (
            float(candidate.geometry_metrics["strict_transformed_topology"]["boundary_delaunay_max_edge_ratio"]),
            float(candidate.geometry_metrics["strict_transformed_topology"]["boundary_max_void_radius_ratio"]),
            float(candidate.geometry_metrics.get("maximum_absolute_bond_strain", math.inf)),
            float(candidate.geometry_metrics.get("rms_bond_strain", math.inf)),
            abs(int(candidate.delta_n)),
            str(candidate.geometry_metrics.get("candidate_family", "")),
            int(candidate.transition_width_rows),
            int(candidate.direction),
            candidate.candidate_id,
        )
    )
    analysis.update(
        {
            "construction_mode": mode,
            "search_preset": preset,
            "core_policy": "staged",
            "wall_pairing": pairing,
            "delta_n_per_wall": per_wall_deltas if mode == "boundary_ensemble" else None,
            "shape": str(shape).lower(),
            "size": list(size) if isinstance(size, (tuple, list)) else int(size),
            "orientation": int(orientation),
            "center_atom_1based": int(center_atom),
            "conflict_alpha": float(conflict_alpha),
            "gap_alpha": float(gap_alpha),
            "boundary_element": element,
        }
    )
    return SurfaceBoundaryEnsemble(
        analysis=analysis,
        requested_patch_indices_1based=[index + 1 for index in sorted(selected)],
        direction_evaluations=evaluations,
        selected_direction=direction,
        selected_transition_width_rows=int(chosen["transition_width_rows"]),
        candidates=candidates,
        rejected_density_candidates=rejected_density_candidates,
        warnings=[
            "Ideal-core boundary ensembles are relaxation starting points, not predicted stable structures."
        ],
    )


def _format_fast_c3_preview(ensemble: SurfaceBoundaryEnsemble) -> str:
    analysis = ensemble.analysis
    center = analysis.get("c3_center", {})
    lines = [
        "Surface local registry slip preview - fast exact-C3 triangle",
        "------------------------------------------------------------",
        f"registry: {analysis['registry']} -> {analysis['target_registry']}",
        f"C3 center: {center.get('center_type', 'unknown')} at "
        f"({', '.join(f'{float(value):.6f}' for value in center.get('center_cart_A', [0, 0, 0]))}) A",
        f"triangle orientation: {analysis.get('requested_orientation')}",
        f"requested/actual ideal-domain sites: {analysis.get('requested_triangular_site_count')} / "
        f"{analysis.get('actual_c3_domain_site_count')}",
        f"exact triangle rows: {analysis.get('triangle_row_counts', [])}; "
        f"perimeter={len(analysis.get('shifted_perimeter_indices_1based', []))}",
        f"ideal shifted triangle / active seam / removed source top sites: "
        f"{len(analysis.get('shifted_triangle_indices_1based', []))} / "
        f"{len(analysis.get('active_seam_source_indices_1based', []))} / "
        f"{len(analysis.get('removed_original_top_indices_1based', []))}",
        "registry displacement branches: C3 direction star 1/2/3 (no single Burgers-vector branch selected)",
        f"d_NN: {float(analysis['d_nn_A']):.6f} A",
        f"C3 atomic mapping residual: {float(center.get('maximum_atomic_mapping_residual_A', 0.0)):.3e} A",
        f"requested delta N bounds: {analysis.get('c3_requested_delta_bounds')}; "
        f"orientation-allowed values: {analysis.get('c3_orientation_allowed_delta_n_values', analysis.get('c3_allowed_delta_n_values', []))}",
        f"C3 composition rule: delta N mod 3 = {analysis.get('c3_composition_residue_mod3', 0)}; "
        f"reference registry-join delta N={int(analysis.get('c3_reference_delta_n', 0)):+d}",
        f"C3 fixed-center source orbit(s): {len(analysis.get('c3_fixed_center_orbits', []))}; "
        "a one-site rotation-center orbit can shift the allowed total delta N away from multiples of 3",
        f"boundary rows requested/actual: "
        f"{analysis.get('boundary_shell_rows_requested', analysis.get('boundary_shell_rows', 1))} / "
        f"{analysis.get('boundary_shell_rows_actual', analysis.get('boundary_shell_rows', 1))}; "
        f"automatic expansion={'yes' if analysis.get('boundary_width_expanded') else 'no'}",
        f"boundary orbit pool: remove={analysis.get('c3_available_removal_orbits', 0)}, "
        f"add={analysis.get('c3_available_addition_groups', 0)}; "
        f"single-row capacity={analysis.get('c3_single_row_capacity_delta_n_values', [])}",
        f"requested values inside capacity: {analysis.get('c3_requested_values_in_capacity', [])}; "
        f"skipped outside capacity: {analysis.get('c3_requested_values_outside_capacity', [])}",
        f"connection zone: {analysis.get('connection_zone_policy', 'cross_domain_seam')}, "
        f"cross-domain bonds={analysis.get('cross_domain_bond_count', 0)}, "
        f"half-width={float(analysis.get('connection_zone_half_width_A', 0.0)):.6f} A",
        f"added-atom height mode: {analysis.get('height_mode', 'both')}",
        "joint seam reconstruction: enabled (only inside the requested row; ideal cores remain fixed)",
        f"additional advanced exchange families: "
        f"{'enabled' if analysis.get('include_exchange') else 'disabled'}",
        "",
        "Composition groups:",
    ]
    counts = analysis.get("c3_candidate_counts_by_delta", {})
    trials = analysis.get("c3_final_trials_by_delta", {})
    for delta in analysis.get("c3_delta_n_values", []):
        lines.append(
            f"  delta N={int(delta):+d}: accepted={int(counts.get(int(delta), counts.get(str(delta), 0)))}, "
            f"trial states={int(trials.get(int(delta), trials.get(str(delta), 0)))}"
        )
    lines.extend(["", "Accepted deterministic boundary candidates:"])
    for candidate in ensemble.candidates:
        metrics = candidate.geometry_metrics
        lines.append(
            f"  {candidate.candidate_id}: delta N={candidate.delta_n:+d}, "
            f"family={metrics.get('candidate_family')}, height={'+'.join(metrics.get('height_families', ['planar']))}, "
            f"min={float(metrics.get('minimum_distance_after_density_change_A', 0.0)):.4f} A, "
            f"max connector={float(metrics.get('patch_edge_max_connector_distance_ratio', 0.0)):.3f} dNN, C3=yes"
        )
    lines.append(f"  rejected deterministic templates: {len(ensemble.rejected_density_candidates)}")
    timing = analysis.get("timings", {})
    lines.append(f"  fast C3 construction time: {float(timing.get('fast_c3_total_seconds', 0.0)):.3f} s")
    lines.extend(
        [
            "",
            "The ideal shifted and unshifted registries are fixed exactly; only C3-related boundary orbits differ.",
            "Every added atom has mixed shifted/unshifted support inside the cross-domain seam.",
            "[WARN] These are constrained-relaxation starting points, not predicted stable structures.",
        ]
    )
    return "\n".join(lines)


def format_surface_boundary_ensemble_preview(ensemble: SurfaceBoundaryEnsemble) -> str:
    analysis = ensemble.analysis
    if analysis.get("boundary_model") == "triangle_c3_fast":
        return _format_fast_c3_preview(ensemble)
    compact = analysis.get("boundary_model") == "compact_patch_shell"
    lines = [
        "Ideal-core surface registry-boundary preview",
        "--------------------------------------------",
        f"construction: {analysis.get('construction_mode', 'boundary_ensemble')}",
        f"domain topology: {analysis.get('domain_topology', 'patch')}",
        f"registry: {analysis['registry']} -> {analysis['target_registry']}",
        f"d_NN: {float(analysis['d_nn_A']):.6f} A",
        f"requested shifted-domain atoms: {len(ensemble.requested_patch_indices_1based)}",
        f"selected direction: {ensemble.selected_direction}",
    ]
    if compact:
        lines.extend(
            [
                f"mutable outer boundary shell: {int(analysis.get('boundary_shell_rows', 1))} atomic row(s)",
                "soliton wall / shifted band: not used",
                "",
                " dir   shift vector (A)                         shell  candidates  max connector  valid",
            ]
        )
    else:
        lines.extend(
            [
                f"transition width: {ensemble.selected_transition_width_rows} atomic row(s)",
                (
                    "core capacity: selected depth="
                    f"{analysis.get('transition_capacity', {}).get('selected_max_depth_rows', '?')}, "
                    "unshifted depth="
                    f"{analysis.get('transition_capacity', {}).get('unshifted_max_depth_rows', '?')}, "
                    "feasible widths="
                    f"{analysis.get('transition_capacity', {}).get('feasible_widths', [])}"
                ),
                "",
                " dir   shift vector (A)                         width  Delaunay  void   support  max strain  RMS strain  valid",
            ]
        )
    for item in ensemble.direction_evaluations:
        vector = item.get("shift_vector_cart_A", [0.0, 0.0, 0.0])
        marker = "*" if int(item["direction"]) == ensemble.selected_direction else " "
        if compact:
            connector = item.get("patch_edge_max_connector_distance_ratio")
            lines.append(
                f"{marker}{int(item['direction']):>2}   ({float(vector[0]):>9.5f}, {float(vector[1]):>9.5f}, {float(vector[2]):>9.5f})"
                f"  {str(item.get('boundary_shell_rows') or '-'):>5}  {int(item.get('candidate_count', 0)):>10}"
                f"  {('-' if connector is None else f'{float(connector):.3f} dNN'):>13}  {'yes' if item.get('valid') else 'no'}"
            )
        else:
            lines.append(
                f"{marker}{int(item['direction']):>2}   ({float(vector[0]):>9.5f}, {float(vector[1]):>9.5f}, {float(vector[2]):>9.5f})"
                f"  {str(item.get('transition_width_rows', '-')):>5}  {float(item.get('boundary_delaunay_max_edge_ratio', 0.0)):>8.3f}"
                f"  {float(item.get('boundary_max_void_radius_ratio', 0.0)):>5.3f}"
                f"  {int(item.get('insufficient_second_layer_support_count', 0)):>7}"
                f"  {float(item.get('maximum_absolute_bond_strain', 0.0)):>10.4f}"
                f"  {float(item.get('rms_bond_strain', 0.0)):>10.4f}  {'yes' if item.get('valid') else 'no'}"
            )
        attempts = list(item.get("attempts", []))
        if attempts:
            width_key = "shell_rows" if compact else "width"
            valid_widths = [str(attempt.get(width_key)) for attempt in attempts if attempt.get("valid")]
            lines.append(
                f"      evaluated {'shells' if compact else 'widths'}: {', '.join(str(attempt.get(width_key)) for attempt in attempts)}; "
                f"valid widths: {', '.join(valid_widths) if valid_widths else 'none'}"
            )
        if not item.get("valid"):
            for error in item.get("validation_errors", [])[:2]:
                lines.append(f"      rejected: {error}")
    counts: dict[int, int] = {}
    families: dict[str, int] = {}
    height_families: dict[str, int] = {}
    point_groups: dict[str, int] = {}
    for candidate in ensemble.candidates:
        counts[candidate.delta_n] = counts.get(candidate.delta_n, 0) + 1
        family = str(candidate.geometry_metrics.get("candidate_family", "continuous"))
        families[family] = families.get(family, 0) + 1
        for height_family in candidate.geometry_metrics.get("height_families", ["planar"]):
            height_families[str(height_family)] = height_families.get(str(height_family), 0) + 1
        point_group = str((candidate.geometry_metrics.get("symmetry") or {}).get("candidate_point_group", "not-audited"))
        point_groups[point_group] = point_groups.get(point_group, 0) + 1
    if ensemble.candidates:
        first = ensemble.candidates[0].geometry_metrics
        lines.extend(
            [
                "",
                "Strict ideal-core partition:",
                f"  unshifted core atoms: {int(first.get('unshifted_core_count', 0))}",
                f"  shifted core atoms: {int(first.get('shifted_core_count', 0))}",
                (
                    f"  mutable outer-shell atoms: {int(first.get('active_boundary_atom_count_before', 0))}"
                    if compact else f"  active walls: {int(first.get('active_wall_count', 0))}"
                ),
                f"  seed core maximum lateral error: {float(first.get('core_max_lateral_error_A', 0.0)):.3e} A",
            ]
        )
    lines.extend(["", "Boundary candidates (geometry-screened only):"])
    for family, count in sorted(families.items()):
        lines.append(f"  family {family}: {count}")
    for delta, count in sorted(counts.items()):
        lines.append(f"  total delta N = {delta:+d}: {count}")
    lines.append("  height families: " + ", ".join(f"{name}={count}" for name, count in sorted(height_families.items())))
    lines.append("  actual candidate point groups: " + ", ".join(f"{name}={count}" for name, count in sorted(point_groups.items())))
    timings = analysis.get("timings", {})
    if timings:
        lines.append(
            "  search timing (s): pool={:.3f}, MILP={:.3f}, topology={:.3f}, symmetry={:.3f}, total={:.3f}".format(
                float(timings.get("candidate_pool_seconds", 0.0)),
                float(timings.get("milp_seconds", 0.0)),
                float(timings.get("strict_topology_seconds", 0.0)),
                float(timings.get("symmetry_audit_seconds", 0.0)),
                float(timings.get("total_compact_search_seconds", 0.0)),
            )
        )
    if ensemble.rejected_density_candidates:
        lines.append(f"  rejected density variants: {len(ensemble.rejected_density_candidates)}")
        for item in ensemble.rejected_density_candidates[:5]:
            lines.append(f"    delta N = {int(item.get('delta_n', 0)):+d}: {item.get('reason')}")
    lines.append("[WARN] Final stability requires relaxation and energy comparison.")
    return "\n".join(lines)


def format_surface_slip_preview(result: SurfaceSlipResult) -> str:
    analysis = result.analysis
    lines = [
        "Surface local registry slip preview",
        "-----------------------------------",
        f"registry: {analysis['registry']} -> {analysis['target_registry']}",
        f"top-layer nearest-neighbor distance: {float(analysis['d_nn_A']):.6f} A",
        f"shape: {analysis['shape']}, size: {analysis['size']}, orientation: {analysis['orientation']}",
        f"center atom: {analysis['center_atom_1based']}, selected atoms: {analysis['region_atom_count']}",
        f"boundary mode: {analysis['boundary_mode']}, conflict alpha: {float(analysis['conflict_alpha']):.3f}",
        "",
        " dir   shift vector (A)                         conflicts   delete(total/shifted/unshifted)   valid",
    ]
    for candidate in result.candidates:
        vector = candidate.get("shift_vector_cart_A", [0.0, 0.0, 0.0])
        marker = "*" if int(candidate["direction"]) == result.selected_direction else " "
        lines.append(
            f"{marker}{int(candidate['direction']):>2}   "
            f"({float(vector[0]):>10.6f}, {float(vector[1]):>10.6f}, {float(vector[2]):>10.6f})   "
            f"{int(candidate.get('conflict_edge_count', 0)):>9}   "
            f"{int(candidate.get('deleted_total', 0)):>5}/{int(candidate.get('deleted_shifted', 0)):>3}/{int(candidate.get('deleted_unshifted', 0)):<3}                  "
            f"{'yes' if candidate.get('valid') else 'no'}"
        )
        for error in candidate.get("validation_errors", []):
            lines.append(f"      warning: {error}")
    lines.append("* auto-selected direction")
    return "\n".join(lines)


def _source_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _surface_slip_output_dir(root: Path, label: str) -> Path:
    """Return the flat output directory used by new surface-slip runs.

    Historical releases inserted ``source.stem`` (normally the unhelpful
    directory name ``POSCAR``) between the configured root and the parameter
    label.  Readers intentionally remain recursive so those directories stay
    usable, while every new writer uses the shallower layout.
    """

    return root / label


def _parameter_label(shape: str, size: int | Sequence[int], orientation: int | str, direction: str | int, mode: str, center: int) -> str:
    size_text = "x".join(str(int(item)) for item in size) if isinstance(size, (tuple, list)) else str(int(size))
    return f"{shape}_n{size_text}_o{orientation}_center{center}_dir{direction}_{mode}"


def _filter_site_array(values: Any, keep: list[int]) -> Any:
    if values is None:
        return None
    return [values[index] for index in keep]


def _write_preview_xyz(path: Path, original: Any, result: SurfaceSlipResult) -> None:
    _, _, ase_write, AseAtomsAdaptor, *_ = _require_geometry_dependencies()
    selected = {index - 1 for index in result.selected_indices_1based}
    deleted = {index - 1 for index in result.deleted_indices_1based}
    shift = np.asarray(result.candidates[result.selected_direction - 1]["shift_vector_cart_A"], dtype=float)
    original_atoms = AseAtomsAdaptor.get_atoms(original)
    original_atoms.pbc = (True, True, False)
    original_atoms.arrays["original_index"] = np.arange(1, len(original) + 1, dtype=int)
    original_atoms.arrays["selected"] = np.asarray([1 if index in selected else 0 for index in range(len(original))], dtype=int)
    original_atoms.arrays["will_delete"] = np.asarray([1 if index in deleted else 0 for index in range(len(original))], dtype=int)
    original_atoms.info["frame"] = "input_selection"
    shifted_atoms = original_atoms.copy()
    positions = shifted_atoms.get_positions()
    for index in selected:
        positions[index] += shift
    shifted_atoms.set_positions(positions)
    shifted_atoms.wrap(pbc=(True, True, False))
    shifted_atoms.info["frame"] = "shifted_before_boundary_deletion"
    ase_write(str(path), [original_atoms, shifted_atoms], format="extxyz")


def _write_surface_slip_report(path: Path, payload: dict[str, Any]) -> None:
    result = payload["result"]
    lines = [format_surface_slip_preview(payload["result_object"]), "", "Selected result", "---------------"]
    lines.extend(
        [
            f"source POSCAR: {payload['source_poscar']}",
            f"output POSCAR: {payload.get('poscar', '')}",
            f"selected direction: {result['selected_direction']}",
            f"selected original indices: {result['selected_indices_1based']}",
            f"deleted original indices: {result['deleted_indices_1based']}",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate_surface_local_slip(
    project: Project,
    poscar: str | Path,
    shape: str = "triangle",
    center_atom: int = 1,
    size: int | Sequence[int] = 1,
    orientation: int = 1,
    slip_direction: str | int = "auto",
    boundary_mode: str = "preserve_shifted",
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
    kspacing: float | None = None,
    output_root: str | Path | None = None,
    prepare_potcar: bool = True,
    preview_only: bool = False,
) -> dict[str, Any]:
    *_, CifWriter, Poscar, XYZ = _require_geometry_dependencies()
    source = resolve_project_path(project, poscar)
    if not source.is_file():
        raise FileNotFoundError(f"POSCAR not found: {source}")
    source_poscar = Poscar.from_file(str(source), check_for_potcar=False, read_velocities=True)
    result = surface_slip(
        source_poscar.structure,
        shape=shape,
        center_atom=center_atom,
        size=size,
        orientation=orientation,
        slip_direction=slip_direction,
        boundary_mode=boundary_mode,
        conflict_alpha=conflict_alpha,
        layer_tolerance_A=layer_tolerance_A,
    )
    serializable = result.as_dict()
    parameters = {
        "selective_dynamics_policy": "preserve_source_release_modified",
        "shape": shape,
        "center_atom": int(center_atom),
        "size": list(size) if isinstance(size, (tuple, list)) else int(size),
        "orientation": int(orientation),
        "slip_direction": slip_direction,
        "boundary_mode": boundary_mode,
        "conflict_alpha": float(conflict_alpha),
        "layer_tolerance_A": float(layer_tolerance_A),
        "kspacing": kspacing,
    }
    payload: dict[str, Any] = {
        "task_type": "surface.local_registry_slip",
        "status": "preview" if preview_only else "created",
        "job_submitted": False,
        "lsf_created": False,
        "source_poscar": str(source),
        "source_sha256": _source_sha256(source),
        "parameters": parameters,
        "result": serializable,
        "preview": format_surface_slip_preview(result),
    }
    if preview_only:
        return payload

    root = (
        resolve_project_path(project, output_root)
        if output_root
        else project.path("generated", "surface_slip")
    )
    label = _parameter_label(shape, size, orientation, slip_direction, boundary_mode, center_atom)
    workdir = _surface_slip_output_dir(root, label)
    metadata_path = workdir / "surface_slip_info.json"
    if workdir.exists():
        if metadata_path.is_file() and (workdir / "POSCAR").is_file():
            existing = json.loads(metadata_path.read_text(encoding="utf-8"))
            if existing.get("source_sha256") == payload["source_sha256"] and existing.get("parameters") == parameters:
                existing["status"] = "reused_existing"
                return existing
        raise FileExistsError(f"Surface-slip output already exists with different or incomplete metadata: {workdir}")
    deleted = {index - 1 for index in result.deleted_indices_1based}
    keep = [index for index in range(len(source_poscar.structure)) if index not in deleted]
    predictor = source_poscar.predictor_corrector
    if predictor is not None:
        result.warnings.append(
            "POSCAR predictor-corrector data was omitted because it cannot be safely transformed for a registry-slip restart."
        )
    output_poscar = Poscar(
        result.structure,
        comment=getattr(source_poscar, "comment", None),
        selective_dynamics=_mapped_source_selective_dynamics(
            source_poscar, result.structure, {original + 1: output + 1 for output, original in enumerate(keep)}
        ),
        true_names=getattr(source_poscar, "true_names", True),
        velocities=_filter_site_array(source_poscar.velocities, keep),
        predictor_corrector=None,
        lattice_velocities=source_poscar.lattice_velocities,
        sort_structure=False,
    )
    poscar_path = workdir / "POSCAR"
    with tempfile.TemporaryDirectory(prefix="surfacekit-slip-preflight-") as temporary:
        temporary_poscar = Path(temporary) / "POSCAR"
        output_poscar.write_file(str(temporary_poscar))
        preview = vasp_package_preview(
            workdir,
            temporary_poscar,
            project.config,
            profile="surface_relax",
            prepare_potcar=prepare_potcar,
            expected_vacuum_axis="c",
            kspacing=kspacing,
        )
    errors = list(preview.get("potcar_errors", [])) + list(preview.get("kpoints_errors", []))
    if errors:
        raise RuntimeError("VASP package preflight failed: " + "; ".join(str(error) for error in errors))

    workdir.mkdir(parents=True, exist_ok=False)
    output_poscar.write_file(str(poscar_path))
    CifWriter(result.structure).write_file(str(workdir / "slip.cif"))
    XYZ(result.structure).write_file(str(workdir / "slip.xyz"))
    _write_preview_xyz(workdir / "surface_slip_preview.xyz", source_poscar.structure, result)

    from .surface_slip_plots import write_registry_top_views
    top = set(result.analysis["top_indices_1based"])
    selected = set(result.selected_indices_1based)
    plot_labels = [
        "shifted_interior" if index + 1 in selected else
        "unshifted_interior" if index + 1 in top else "deeper_layer"
        for index in keep
    ]
    plot_files = write_registry_top_views(
        result.structure, plot_labels, workdir, delta_n=-len(deleted),
    )

    preview["workdir"] = str(workdir)
    preview["poscar"] = str(poscar_path)
    written = prepare_vasp_package(
        workdir,
        poscar_path,
        project.config,
        profile="surface_relax",
        overwrite=True,
        prepare_potcar=prepare_potcar,
        prepare_lsf=False,
        kspacing=kspacing,
        incar_extra={"SYSTEM": f"surface_local_slip_{source.stem}"},
        expected_vacuum_axis="c",
    )
    payload.update(
        {
            "workdir": str(workdir),
            "recommended_workdir": str(workdir / "boundary_relax_constrained"),
            "poscar": str(poscar_path),
            "files": {
                "POSCAR": str(poscar_path),
                "CIF": str(workdir / "slip.cif"),
                "XYZ": str(workdir / "slip.xyz"),
                "preview_XYZ": str(workdir / "surface_slip_preview.xyz"),
                **plot_files,
                "report": str(workdir / "surface_slip_report.txt"),
                **written,
            },
            "vasp_preview": preview,
            "result": result.as_dict(),
        }
    )
    payload["result_object"] = result
    _write_surface_slip_report(workdir / "surface_slip_report.txt", payload)
    payload.pop("result_object", None)
    write_workflow_json(metadata_path, payload)
    try:
        db = project.db()
        try:
            db.record_task(
                "surface.local_registry_slip",
                label,
                "created",
                input_path=source,
                output_path=workdir,
                parameters=parameters,
                metrics={
                    "selected_atoms": len(result.selected_indices_1based),
                    "deleted_atoms": len(result.deleted_indices_1based),
                    "direction": result.selected_direction,
                },
            )
        finally:
            db.close()
    except Exception as exc:
        payload["task_record_warning"] = f"Workflow task record was not written: {exc}"
        write_workflow_json(metadata_path, payload)
    return payload


def _mapped_source_selective_dynamics(
    source_poscar: Any, structure: Any, original_to_output: dict[int, int | None],
) -> list[list[bool]]:
    """Keep untouched source flags; release moved/replaced/new atoms in all axes.

    Periodic wrapping alone is not a displacement. Mapping is 1-based and comes
    from the generator, so equal elements never make atom identity ambiguous.
    """
    flags = [[True, True, True] for _ in structure]
    source_flags = source_poscar.selective_dynamics
    if source_flags is None:
        return flags
    original = source_poscar.structure
    for source_index, output_index in original_to_output.items():
        if output_index is None:
            continue
        before, after = original[int(source_index) - 1], structure[int(output_index) - 1]
        distance = original.lattice.get_distance_and_image(
            before.frac_coords, original.lattice.get_fractional_coords(after.coords)
        )[0]
        if before.species == after.species and distance <= 1e-8:
            flags[int(output_index) - 1] = list(map(bool, source_flags[int(source_index) - 1]))
    return flags


def _candidate_poscar_from_source(source_poscar: Any, candidate: SurfaceBoundaryCandidate) -> Any:
    *_, Poscar, _ = _require_geometry_dependencies()
    mapped_selective = _mapped_source_selective_dynamics(
        source_poscar, candidate.structure, candidate.original_to_output_index_1based
    )
    velocities = None
    identity_mapping = (
        not candidate.added_indices_1based
        and not candidate.deleted_indices_1based
        and all(output == original for original, output in candidate.original_to_output_index_1based.items())
    )
    if identity_mapping and source_poscar.velocities is not None:
        velocities = list(source_poscar.velocities)
    return Poscar(
        candidate.structure,
        comment=getattr(source_poscar, "comment", None),
        selective_dynamics=mapped_selective,
        true_names=getattr(source_poscar, "true_names", True),
        velocities=velocities,
        predictor_corrector=None,
        lattice_velocities=source_poscar.lattice_velocities,
        sort_structure=False,
    )


def _candidate_wall_ids(candidate: SurfaceBoundaryCandidate) -> list[int]:
    wall_ids = [0] * len(candidate.structure)
    raw = candidate.geometry_metrics.get("wall_by_original_index_1based", {})
    for original_text, wall in raw.items():
        output = candidate.original_to_output_index_1based.get(int(original_text))
        if output is not None and 1 <= int(output) <= len(wall_ids):
            wall_ids[int(output) - 1] = int(wall)
    for output, seed in zip(candidate.added_indices_1based, candidate.geometry_metrics.get("addition_seed_records", [])):
        if 1 <= int(output) <= len(wall_ids):
            wall_ids[int(output) - 1] = int(seed.get("wall_id", 0))
    return wall_ids


def _write_boundary_region_xyz(path: Path, structure: Any, candidate: SurfaceBoundaryCandidate) -> None:
    wall_ids = _candidate_wall_ids(candidate)
    lines = [
        str(len(structure)),
        'Properties=species:S:1:pos:R:3:surface_region:S:1:wall_id:I:1 pbc="T T F"',
    ]
    for index, site in enumerate(structure):
        x, y, z = map(float, site.coords)
        display_region = {
            "shifted_interior": "shifted_triangle_interior",
            "boundary_shifted_side": "shifted_triangle_perimeter",
            "unshifted_interior": "unshifted_core",
            "added_cross_boundary": "active_seam",
        }.get(candidate.provenance[index], candidate.provenance[index])
        lines.append(
            f"{site.species_string} {x:.10f} {y:.10f} {z:.10f} "
            f"{display_region} {wall_ids[index]}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_boundary_top_views(directory: Path, structure: Any, candidate: SurfaceBoundaryCandidate, analysis: dict[str, Any]) -> dict[str, str]:
    from .surface_slip_plots import write_registry_top_views

    return write_registry_top_views(
        structure, candidate.provenance, directory, delta_n=candidate.delta_n,
        center=analysis.get("c3_center", {}).get("center_cart_A"),
        outline_triangle=bool(candidate.geometry_metrics.get("exact_triangle_complete", False)),
    )


def _tagged_boundary_structure(structure: Any, candidate: SurfaceBoundaryCandidate) -> Any:
    tagged = structure.copy()
    display_regions = [
        {
            "shifted_interior": "shifted_triangle_interior",
            "boundary_shifted_side": "shifted_triangle_perimeter",
            "unshifted_interior": "unshifted_core",
            "added_cross_boundary": "active_seam",
        }.get(label, label)
        for label in candidate.provenance
    ]
    tagged.add_site_property("surface_region", display_regions)
    tagged.add_site_property("wall_id", _candidate_wall_ids(candidate))
    return tagged


def _boundary_relax_selective_dynamics(
    structure: Any,
    provenance: Sequence[str],
    d_nn: float,
    *,
    lock_shifted_perimeter: bool = False,
    source_flags: Sequence[Sequence[bool]] | None = None,
) -> tuple[list[list[bool]], dict[str, Any]]:
    """Use mapped source flags, without imposing new partial core constraints.

    Legacy geometry arguments remain accepted; perimeter locking no longer
    overrides the source/changed-atom relaxation policy.
    """

    normal = _surface_normal(structure)
    c_vec = np.asarray(structure.lattice.matrix[2], dtype=float)
    c_unit = c_vec / np.linalg.norm(c_vec)
    alignment = abs(float(np.dot(c_unit, normal)))
    boundary = [
        index
        for index, label in enumerate(provenance)
        if "boundary" in str(label)
    ]
    flags = ([list(map(bool, values)) for values in source_flags] if source_flags is not None
             else [[True, True, True] for _ in structure])
    return flags, {
        "selective_dynamics_policy": "preserve_source_release_modified",
        "generated_partial_constraints": False,
        "c_surface_normal_alignment_cosine": alignment,
        "core_normal_motion_representable": True,
        "misaligned_core_fallback": None,
        "shifted_triangle_perimeter_locked_in_plane": False,
        "active_boundary_indices_1based": [index + 1 for index in boundary if all(flags[index])],
        "locally_mobile_subsurface_indices_1based": [i + 1 for i, label in enumerate(provenance)
                                                     if label == "deeper_layer" and all(flags[i])],
    }


def pre_relax_surface_boundary_ensemble(
    ensemble: SurfaceBoundaryEnsemble,
    *,
    calculator_factory: str,
    calculator_config: str | Path | None,
    output_root: str | Path,
    registry_grid: int = 7,
    fmax: float = 0.05,
    max_steps: int = 1000,
) -> dict[str, Any]:
    """Pre-relax every geometry candidate with a trusted ASE factory.

    This low-level API writes optimizer trajectories/logs only.  The project
    generator additionally writes POSCAR/CIF/XYZ/VASP packages for each stage.
    """

    spec = load_external_calculator_spec(calculator_factory, calculator_config)
    root = Path(output_root)
    root.mkdir(parents=True, exist_ok=True)
    results: dict[str, Any] = {}
    for candidate in ensemble.candidates:
        try:
            results[candidate.candidate_id] = pre_relax_boundary_candidate(
                candidate.structure,
                candidate.provenance,
                ensemble.analysis,
                candidate.direction,
                spec,
                root / candidate.candidate_id,
                fmax=fmax,
                max_steps=max_steps,
            )
        except Exception as exc:
            results[candidate.candidate_id] = {"status": "failed", "error": str(exc), "calculator": spec.identity}
    return {"calculator": spec.identity, "registry_grid": int(registry_grid), "results": results}


def _select_vasp_shortlist(
    candidates: Sequence[SurfaceBoundaryCandidate],
    per_delta: int,
) -> tuple[set[str], dict[str, str]]:
    """Select a composition-balanced, family-diverse VASP shortlist."""

    selected: set[str] = set()
    reasons: dict[str, str] = {}
    for delta_n in sorted({int(candidate.delta_n) for candidate in candidates}):
        group = [candidate for candidate in candidates if int(candidate.delta_n) == delta_n]
        buckets: dict[tuple[str, str, str], list[SurfaceBoundaryCandidate]] = {}
        for candidate in group:
            metrics = candidate.geometry_metrics
            key = (
                str(metrics.get("candidate_family", "unknown")),
                "+".join(metrics.get("height_families", ["planar"])),
                str(metrics.get("symmetry_class", "unclassified")),
            )
            buckets.setdefault(key, []).append(candidate)
        ordered_keys = sorted(buckets)
        shortlist: list[SurfaceBoundaryCandidate] = []
        depth = 0
        while len(shortlist) < int(per_delta):
            added = False
            for key in ordered_keys:
                values = buckets[key]
                if depth < len(values):
                    shortlist.append(values[depth])
                    added = True
                    if len(shortlist) >= int(per_delta):
                        break
            if not added:
                break
            depth += 1
        for rank, candidate in enumerate(shortlist, start=1):
            selected.add(candidate.candidate_id)
            reasons[candidate.candidate_id] = (
                f"delta_n={delta_n} diverse constrained-VASP shortlist rank {rank}/{len(shortlist)}"
            )
    return selected, reasons


def generate_surface_registry_boundary_ensemble(
    project: Project,
    poscar: str | Path,
    shape: str = "triangle",
    center_atom: int = 1,
    size: int | Sequence[int] = 5,
    orientation: int = 1,
    slip_direction: str | int = "auto",
    transition_width_rows: str | int = "auto",
    conflict_alpha: float = DEFAULT_CONFLICT_ALPHA,
    gap_alpha: float = DEFAULT_GAP_ALPHA,
    density_deltas: Sequence[int] = DEFAULT_DENSITY_DELTAS,
    max_candidates: int = 100,
    boundary_element: str | None = None,
    layer_tolerance_A: float = DEFAULT_LAYER_TOLERANCE_A,
    kspacing: float | None = None,
    output_root: str | Path | None = None,
    prepare_potcar: bool = True,
    preview_only: bool = False,
    domain_topology: str = "patch",
    calculator_factory: str | None = None,
    calculator_config: str | Path | None = None,
    pre_relax: bool | None = None,
    registry_grid: int | None = None,
    fmax: float | None = None,
    max_steps: int | None = None,
    construction_mode: str = "boundary_ensemble",
    search_preset: str = "balanced",
    core_policy: str = "staged",
    wall_pairing: str = "equivalent",
    delta_n_per_wall: Sequence[int] | None = None,
    height_policy: str = "planar_and_outward",
    buckling_max_ratio: float = 0.30,
    bridge_adatom_max_ratio: float = 0.75,
    symmetry_mode: str = "both",
    expand_direction_star: bool = False,
    output_policy: str = "funnel",
    vasp_shortlist_per_delta: int | None = None,
    pre_relax_per_delta: int = 3,
    write_full_release_validation: bool = False,
    search_engine: str = "exhaustive",
    triangle_orientation: str | None = None,
    c3_center: str = "auto",
    c3_delta_n: Sequence[int] | None = None,
    c3_delta_range: Sequence[int] | None = None,
    c3_candidates_per_delta: int = DEFAULT_C3_CANDIDATES_PER_DELTA,
    c3_max_boundary_shell_rows: int = 1,
    c3_boundary_shell_rows: int | None = None,
    c3_connection_zone_policy: str = "cross_domain_seam",
    c3_height_mode: str | None = None,
    include_c3_exchange: bool = False,
    output_layout: str = "auto",
    complete_vasp_for_all: bool | None = None,
    prepared_ensemble: SurfaceBoundaryEnsemble | None = None,
    return_ensemble_object: bool = False,
    seam_atoms_per_band: Sequence[int] | None = None,
) -> dict[str, Any]:
    """Generate a complete ideal-core registry-boundary VASP ensemble."""

    _, _, _, _, CifWriter, Poscar, XYZ = _require_geometry_dependencies()
    source = resolve_project_path(project, poscar)
    if not source.is_file():
        raise FileNotFoundError(f"POSCAR not found: {source}")
    source_poscar = Poscar.from_file(str(source), check_for_potcar=False, read_velocities=True)
    normalized_output_policy = str(output_policy).strip().lower()
    if normalized_output_policy not in {"funnel", "full"}:
        raise ValueError("output_policy must be funnel or full.")
    normalized_search_engine = str(search_engine).strip().lower()
    if normalized_search_engine not in {"c3_fast", "deterministic_fast", "exhaustive"}:
        raise ValueError("search_engine must be c3_fast, deterministic_fast, or exhaustive.")
    if normalized_search_engine == "c3_fast" and (str(shape).lower() != "triangle" or str(domain_topology).lower() != "patch"):
        raise ValueError("c3_fast requires shape=triangle and domain_topology=patch.")
    normalized_output_layout = str(output_layout).strip().lower()
    if normalized_output_layout == "auto":
        normalized_output_layout = "flat_constrained" if normalized_search_engine == "c3_fast" else "staged_legacy"
    if normalized_output_layout not in {"flat_constrained", "staged_legacy"}:
        raise ValueError("output_layout must be auto, flat_constrained, or staged_legacy.")
    effective_complete_vasp = (
        bool(complete_vasp_for_all)
        if complete_vasp_for_all is not None
        else normalized_output_layout == "flat_constrained"
    )
    if normalized_output_layout == "flat_constrained" and not effective_complete_vasp:
        raise ValueError("flat_constrained requires complete_vasp_for_all=True.")
    effective_c3_height_mode = _normalize_c3_height_mode(
        c3_height_mode if c3_height_mode is not None else height_policy
    )
    effective_vasp_shortlist_per_delta = (
        int(vasp_shortlist_per_delta)
        if vasp_shortlist_per_delta is not None
        else (2 if normalized_search_engine == "c3_fast" else 5)
    )
    if effective_vasp_shortlist_per_delta <= 0 or int(pre_relax_per_delta) <= 0:
        raise ValueError("vasp_shortlist_per_delta and pre_relax_per_delta must be positive.")
    workflow_started = time.perf_counter()
    effective_factory = str(calculator_factory if calculator_factory is not None else project.config.surface_slip_calculator_factory).strip()
    effective_config = calculator_config if calculator_config is not None else project.config.surface_slip_calculator_kwargs_file
    effective_pre_relax = (
        bool(project.config.surface_slip_pre_relax if pre_relax is None else pre_relax)
        and bool(effective_factory)
        and normalized_search_engine == "exhaustive"
    )
    effective_grid = int(registry_grid if registry_grid is not None else project.config.surface_slip_registry_grid)
    effective_fmax = float(fmax if fmax is not None else project.config.surface_slip_fmax)
    effective_max_steps = int(max_steps if max_steps is not None else project.config.surface_slip_max_steps)
    calculator_spec = None
    calculator_preflight: dict[str, Any] | None = None
    registry_surface: dict[str, Any] | None = None
    disregistry_paths: dict[int, Sequence[Sequence[float]]] | None = None
    pre_relax_setup_warning: str | None = None
    if effective_pre_relax and not preview_only:
        try:
            calculator_spec = load_external_calculator_spec(effective_factory, effective_config)
            calculator_preflight = validate_external_calculator(source_poscar.structure, calculator_spec)
            source_digest = _source_sha256(source)
            cache_name = (
                f"{source_digest[:16]}_{calculator_spec.identity['identity_sha256'][:16]}_g{effective_grid}.json"
            )
            cache_path = project.path("analysis", "surface_slip_registry", cache_name)
            registry_surface = sample_registry_energy_surface(
                source_poscar.structure,
                analyze_close_packed_surface(source_poscar.structure, layer_tolerance_A=layer_tolerance_A),
                calculator_spec,
                grid=effective_grid,
                relax_normal=True,
                cache_path=cache_path,
            )
            disregistry_paths = registry_paths_for_slips(
                registry_surface,
                analyze_close_packed_surface(source_poscar.structure, layer_tolerance_A=layer_tolerance_A),
            )
        except Exception as exc:
            pre_relax_setup_warning = f"External-calculator setup failed; geometry seeds were retained: {exc}"
            calculator_spec = None
            registry_surface = None
            disregistry_paths = None
    candidate_kwargs = dict(
        shape=shape,
        center_atom=center_atom,
        size=size,
        orientation=orientation,
        slip_direction=slip_direction,
        transition_width_rows=transition_width_rows,
        conflict_alpha=conflict_alpha,
        gap_alpha=gap_alpha,
        density_deltas=density_deltas,
        max_candidates=max_candidates,
        boundary_element=boundary_element,
        layer_tolerance_A=layer_tolerance_A,
        domain_topology=domain_topology,
        construction_mode=construction_mode,
        search_preset=search_preset,
        core_policy=core_policy,
        wall_pairing=wall_pairing,
        delta_n_per_wall=delta_n_per_wall,
        height_policy=height_policy,
        buckling_max_ratio=buckling_max_ratio,
        bridge_adatom_max_ratio=bridge_adatom_max_ratio,
        symmetry_mode=symmetry_mode,
        expand_direction_star=expand_direction_star,
    )
    candidate_started = time.perf_counter()
    if prepared_ensemble is not None:
        ensemble = prepared_ensemble
    elif normalized_search_engine == "c3_fast":
        effective_orientation = triangle_orientation or ("up" if int(orientation) in {1, 3, 5} else "down")
        ensemble = surface_c3_triangle_boundary_candidates(
            source_poscar.structure,
            center_atom=int(center_atom),
            size=int(size[0]) if isinstance(size, (tuple, list)) else int(size),
            orientation=effective_orientation,
            delta_n=c3_delta_n,
            delta_n_range=c3_delta_range,
            candidates_per_delta=int(c3_candidates_per_delta),
            max_candidates=int(max_candidates) if max_candidates is not None else None,
            max_boundary_shell_rows=int(c3_max_boundary_shell_rows),
            boundary_shell_rows=(
                int(c3_boundary_shell_rows)
                if c3_boundary_shell_rows is not None
                else None
            ),
            c3_center=c3_center,
            conflict_alpha=conflict_alpha,
            gap_alpha=gap_alpha,
            boundary_element=boundary_element,
            layer_tolerance_A=layer_tolerance_A,
            connection_zone_policy=c3_connection_zone_policy,
            height_mode=effective_c3_height_mode,
            include_exchange=bool(include_c3_exchange),
        )
    elif normalized_search_engine == "deterministic_fast":
        if str(domain_topology).lower() != "patch":
            raise ValueError("deterministic_fast currently requires domain_topology=patch.")
        ensemble = surface_deterministic_patch_candidates(
            source_poscar.structure,
            shape=shape,
            center_atom=int(center_atom),
            size=size,
            orientation=int(orientation),
            boundary_element=boundary_element,
            conflict_alpha=conflict_alpha,
            layer_tolerance_A=layer_tolerance_A,
        )
    else:
        try:
            ensemble = surface_registry_boundary_candidates(
                source_poscar.structure,
                **candidate_kwargs,
                disregistry_paths_cart_A=disregistry_paths,
            )
        except Exception as exc:
            if not disregistry_paths:
                raise
            pre_relax_setup_warning = (
                f"Calculator-derived disregistry paths did not pass seed geometry screening ({exc}); "
                "straight hollow-to-hollow geometry seeds were retained for pre-relaxation."
            )
            ensemble = surface_registry_boundary_candidates(source_poscar.structure, **candidate_kwargs)
    candidate_generation_seconds = time.perf_counter() - candidate_started
    seam_filter_report = None
    if normalized_search_engine == "c3_fast":
        from .surface_slip_output import filter_seam_candidates
        ensemble, seam_filter_report = filter_seam_candidates(ensemble, seam_atoms_per_band)
    elif seam_atoms_per_band is not None:
        raise ValueError("Per-band output filtering currently requires the c3_fast triangle workflow.")
    if pre_relax_setup_warning:
        ensemble.warnings.append(pre_relax_setup_warning)
    preview_shortlist_ids, preview_shortlist_reasons = _select_vasp_shortlist(
        ensemble.candidates,
        effective_vasp_shortlist_per_delta,
    )
    if normalized_output_policy == "full" or effective_complete_vasp:
        preview_shortlist_ids = {candidate.candidate_id for candidate in ensemble.candidates}
        preview_shortlist_reasons = {
            candidate.candidate_id: (
                "complete_vasp_for_all=true" if effective_complete_vasp else "output_policy=full"
            )
            for candidate in ensemble.candidates
        }
    preview_pre_relax_ids: set[str] = set()
    if effective_pre_relax:
        preview_pre_relax_ids, _ = _select_vasp_shortlist(
            [candidate for candidate in ensemble.candidates if candidate.candidate_id in preview_shortlist_ids],
            int(pre_relax_per_delta),
        )
    parameters = {
        "search_engine": normalized_search_engine,
        "construction_mode": str(construction_mode),
        "search_preset": str(search_preset),
        "core_policy": str(core_policy),
        "wall_pairing": str(wall_pairing),
        "delta_n_per_wall": sorted(set(int(value) for value in delta_n_per_wall)) if delta_n_per_wall is not None else None,
        "domain_topology": str(domain_topology),
        "shape": shape,
        "center_atom": int(center_atom),
        "size": list(size) if isinstance(size, (tuple, list)) else int(size),
        "orientation": int(orientation),
        "triangle_orientation": triangle_orientation,
        "c3_center": c3_center,
        "c3_delta_n": sorted(set(int(value) for value in c3_delta_n)) if c3_delta_n is not None else None,
        "c3_delta_range": list(c3_delta_range) if c3_delta_range is not None else None,
        "c3_candidates_per_delta": int(c3_candidates_per_delta),
        "c3_max_boundary_shell_rows": int(c3_max_boundary_shell_rows),
        "c3_boundary_shell_rows": (
            int(c3_boundary_shell_rows)
            if c3_boundary_shell_rows is not None
            else int(c3_max_boundary_shell_rows)
        ),
        "c3_connection_zone_policy": str(c3_connection_zone_policy),
        "c3_height_mode": effective_c3_height_mode,
        "include_c3_exchange": bool(include_c3_exchange),
        "slip_direction": slip_direction,
        "transition_width_rows": transition_width_rows,
        "conflict_alpha": float(conflict_alpha),
        "gap_alpha": float(gap_alpha),
        "density_deltas": sorted(set(int(value) for value in density_deltas)),
        "max_candidates": int(max_candidates),
        "boundary_element": boundary_element,
        "layer_tolerance_A": float(layer_tolerance_A),
        "kspacing": kspacing,
        "calculator_factory": effective_factory or None,
        "calculator_config": str(effective_config) if effective_config else None,
        "calculator_identity_sha256": calculator_spec.identity.get("identity_sha256") if calculator_spec is not None else None,
        "pre_relax": bool(effective_pre_relax),
        "registry_grid": int(effective_grid),
        "fmax_eV_per_A": float(effective_fmax),
        "max_steps": int(effective_max_steps),
        "height_policy": str(height_policy),
        "buckling_max_ratio": float(buckling_max_ratio),
        "bridge_adatom_max_ratio": float(bridge_adatom_max_ratio),
        "symmetry_mode": str(symmetry_mode),
        "expand_direction_star": bool(expand_direction_star),
        "output_policy": normalized_output_policy,
        "output_layout": normalized_output_layout,
        "complete_vasp_for_all": bool(effective_complete_vasp),
        "vasp_shortlist_per_delta": effective_vasp_shortlist_per_delta,
        "pre_relax_per_delta": int(pre_relax_per_delta),
        "write_full_release_validation": bool(write_full_release_validation),
    }
    if seam_filter_report and seam_filter_report["requested_counts"] is not None:
        parameters["seam_atoms_per_band"] = seam_filter_report["requested_counts"]
    payload: dict[str, Any] = {
        "task_type": "surface.registry_boundary_ensemble",
        "status": "preview" if preview_only else "created",
        "job_submitted": False,
        "lsf_created": False,
        "source_poscar": str(source),
        "source_sha256": _source_sha256(source),
        "parameters": parameters,
        "ensemble": ensemble.as_dict(),
        "seam_output_filter": seam_filter_report,
        "preview": format_surface_boundary_ensemble_preview(ensemble),
        "calculator_configured": bool(effective_factory),
        "pre_relax_requested": bool(effective_pre_relax),
        "pre_relax_estimate": {
            "registry_grid_points": int(effective_grid * effective_grid),
            "normal_relax_energy_calls": f"approximately {effective_grid * effective_grid} to {20 * effective_grid * effective_grid}",
            "candidate_relaxations": int(
                len(preview_pre_relax_ids) * (2 if write_full_release_validation else 1)
            ),
        },
        "calculator_preflight": calculator_preflight,
        "registry_energy_surface": registry_surface,
        "pre_relax_setup_warning": pre_relax_setup_warning,
        "timings": {"candidate_generation_seconds": candidate_generation_seconds},
        "lightweight_seed_count": 0 if normalized_output_layout == "flat_constrained" else len(ensemble.candidates),
        "constrained_vasp_count": len(preview_shortlist_ids),
        "full_release_validation_count": (
            len(preview_shortlist_ids) if write_full_release_validation else 0
        ),
    }
    if preview_only:
        if return_ensemble_object:
            payload["_ensemble_object"] = ensemble
        return payload
    root = resolve_project_path(project, output_root) if output_root else project.path("generated", "surface_slip")
    label = _parameter_label(
        shape,
        size,
        triangle_orientation or orientation,
        "c3star" if normalized_search_engine == "c3_fast" else slip_direction,
        (
            f"{normalized_search_engine}_{construction_mode}_{domain_topology}_h{effective_c3_height_mode}_{normalized_output_layout}"
            if normalized_search_engine == "c3_fast"
            else f"{normalized_search_engine}_{construction_mode}_{domain_topology}"
        ),
        center_atom,
    )
    ensemble_dir = _surface_slip_output_dir(root, label)
    if seam_filter_report and seam_filter_report["requested_counts"] is not None:
        ensemble_dir = ensemble_dir.with_name(
            ensemble_dir.name + "_seam" + "-".join(map(str, seam_filter_report["requested_counts"]))
        )
    manifest_path = ensemble_dir / "surface_slip_ensemble.json"
    if ensemble_dir.exists():
        if manifest_path.is_file():
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
            if existing.get("source_sha256") == payload["source_sha256"] and existing.get("parameters") == parameters:
                existing["status"] = "reused_existing"
                return existing
        raise FileExistsError(f"Surface-boundary ensemble already exists with different metadata: {ensemble_dir}")

    shortlist_ids = preview_shortlist_ids
    shortlist_reasons = preview_shortlist_reasons
    pre_relax_ids: set[str] = set()
    if effective_pre_relax:
        requested_pre_relax_ids, _ = _select_vasp_shortlist(
            [candidate for candidate in ensemble.candidates if candidate.candidate_id in shortlist_ids],
            int(pre_relax_per_delta),
        )
        pre_relax_ids = requested_pre_relax_ids & shortlist_ids
    payload["vasp_shortlist_candidate_ids"] = sorted(shortlist_ids)
    payload["pre_relax_candidate_ids"] = sorted(pre_relax_ids)
    payload["pre_relax_estimate"]["candidate_relaxations"] = int(
        len(pre_relax_ids) * (2 if write_full_release_validation else 1)
    )

    preflight_started = time.perf_counter()
    prepared: list[tuple[SurfaceBoundaryCandidate, Any, dict[str, Any] | None]] = []
    preflight_cache: dict[str, dict[str, Any]] = {}
    with tempfile.TemporaryDirectory(prefix="surfacekit-boundary-preflight-") as temporary:
        temp_root = Path(temporary)
        for candidate in ensemble.candidates:
            output_poscar = _candidate_poscar_from_source(source_poscar, candidate)
            preview = None
            if candidate.candidate_id in shortlist_ids:
                temp_poscar = temp_root / f"{candidate.candidate_id}.POSCAR"
                output_poscar.write_file(str(temp_poscar))
                preflight_key = hashlib.sha256(
                    np.round(output_poscar.structure.lattice.matrix, 10).tobytes()
                    + "|".join(str(value) for value in output_poscar.site_symbols).encode("utf-8")
                ).hexdigest()
                if preflight_key not in preflight_cache:
                    preview_target = ensemble_dir / candidate.candidate_id
                    if normalized_output_layout == "staged_legacy":
                        preview_target = preview_target / "boundary_relax_constrained"
                    preflight_cache[preflight_key] = vasp_package_preview(
                        preview_target,
                        temp_poscar,
                        project.config,
                        profile="surface_relax",
                        prepare_potcar=prepare_potcar,
                        expected_vacuum_axis="c",
                        kspacing=kspacing,
                    )
                preview = dict(preflight_cache[preflight_key])
                preview_target = ensemble_dir / candidate.candidate_id
                if normalized_output_layout == "staged_legacy":
                    preview_target = preview_target / "boundary_relax_constrained"
                preview["workdir"] = str(preview_target)
                errors = list(preview.get("potcar_errors", [])) + list(preview.get("kpoints_errors", []))
                if errors:
                    raise RuntimeError(f"VASP package preflight failed for {candidate.candidate_id}: " + "; ".join(map(str, errors)))
            prepared.append((candidate, output_poscar, preview))
    payload["timings"]["vasp_preflight_seconds"] = time.perf_counter() - preflight_started

    ensemble_dir.mkdir(parents=True, exist_ok=False)
    write_started = time.perf_counter()
    rows: list[dict[str, Any]] = []
    for candidate, output_poscar, preview in prepared:
        workdir = ensemble_dir / candidate.candidate_id
        workdir.mkdir()
        seed_written: dict[str, Any] = {}
        seed_poscar: Path | None = None
        if normalized_output_layout == "staged_legacy":
            seed_dir = workdir / "seed"
            seed_dir.mkdir()
            seed_poscar = seed_dir / "POSCAR"
            output_poscar.write_file(str(seed_poscar))
            CifWriter(_tagged_boundary_structure(candidate.structure, candidate)).write_file(str(seed_dir / "boundary.cif"))
            XYZ(candidate.structure).write_file(str(seed_dir / "boundary.xyz"))
            _write_boundary_region_xyz(seed_dir / "boundary_regions.xyz", candidate.structure, candidate)
            seed_written = {
                "POSCAR": str(seed_poscar),
                "CIF": str(seed_dir / "boundary.cif"),
                "XYZ": str(seed_dir / "boundary.xyz"),
                "region_XYZ": str(seed_dir / "boundary_regions.xyz"),
                "stage_role": "geometry_seed",
                "vasp_input_complete": False,
            }
            seed_written.update(_write_boundary_top_views(seed_dir, candidate.structure, candidate, ensemble.analysis))
        pre_relax_payload: dict[str, Any] = {
            "status": "not_requested" if candidate.candidate_id not in pre_relax_ids else "unavailable",
            "domain_collapsed": None,
            "core_distorted": None,
            "recommended_variant": (
                "flat_constrained" if normalized_output_layout == "flat_constrained"
                else ("boundary_relax_constrained" if candidate.candidate_id in shortlist_ids else "seed")
            ),
        }
        boundary_flags, boundary_constraint_info = _boundary_relax_selective_dynamics(
            candidate.structure,
            candidate.provenance,
            float(ensemble.analysis["d_nn_A"]),
            source_flags=output_poscar.selective_dynamics,
            lock_shifted_perimeter=bool(
                candidate.geometry_metrics.get("exact_triangle_complete", False)
            ),
        )
        constrained_structure = candidate.structure
        released_structure = candidate.structure
        if candidate.candidate_id in pre_relax_ids and calculator_spec is not None:
            try:
                result = pre_relax_boundary_candidate(
                    candidate.structure,
                    candidate.provenance,
                    ensemble.analysis,
                    candidate.direction,
                    calculator_spec,
                    workdir / "pre_relax_logs",
                    fmax=effective_fmax,
                    max_steps=effective_max_steps,
                    selective_dynamics=output_poscar.selective_dynamics,
                    run_full_release=bool(write_full_release_validation),
                )
                constrained_structure = result.pop("constrained_structure")
                released_structure = result.pop("released_structure")
                constrained_usable = bool(result.get("constrained_converged"))
                pre_relax_payload = {
                    "status": "completed",
                    "recommended_variant": (
                        "flat_constrained"
                        if normalized_output_layout == "flat_constrained" and constrained_usable
                        else ("boundary_relax_constrained" if constrained_usable else "seed")
                    ),
                    **result,
                }
            except Exception as exc:
                pre_relax_payload = {
                    "status": "failed",
                    "error": str(exc),
                    "domain_collapsed": None,
                    "core_distorted": None,
                    "recommended_variant": "flat_constrained" if normalized_output_layout == "flat_constrained" else "seed",
                    "calculator": calculator_spec.identity,
                }
        relaxed_files: dict[str, Any] = {}
        variants: list[tuple[str, Any, Any]] = []
        if candidate.candidate_id in shortlist_ids:
            variants.append(
                (
                    "flat_constrained" if normalized_output_layout == "flat_constrained" else "boundary_relax_constrained",
                    constrained_structure,
                    boundary_flags,
                )
            )
            if write_full_release_validation:
                variants.append(("full_release_validation", released_structure, output_poscar.selective_dynamics))
        for variant_name, variant_structure, variant_selective in variants:
            variant_selective = _mapped_source_selective_dynamics(
                source_poscar, variant_structure, candidate.original_to_output_index_1based
            )
            variant_dir = workdir if variant_name == "flat_constrained" else workdir / variant_name
            if variant_dir != workdir:
                variant_dir.mkdir()
            variant_poscar = variant_dir / "POSCAR"
            variant_poscar_data = Poscar(
                variant_structure,
                comment=f"{variant_name} {candidate.candidate_id}",
                selective_dynamics=variant_selective,
                sort_structure=False,
            )
            variant_poscar_data.write_file(str(variant_poscar))
            CifWriter(_tagged_boundary_structure(variant_structure, candidate)).write_file(str(variant_dir / "boundary.cif"))
            XYZ(variant_structure).write_file(str(variant_dir / "boundary.xyz"))
            _write_boundary_region_xyz(variant_dir / "boundary_regions.xyz", variant_structure, candidate)
            variant_written = prepare_vasp_package(
                variant_dir,
                variant_poscar,
                project.config,
                profile="surface_relax",
                overwrite=True,
                prepare_potcar=prepare_potcar,
                prepare_lsf=False,
                kspacing=kspacing,
                incar_extra={"SYSTEM": f"{variant_name}_{candidate.candidate_id}"},
                expected_vacuum_axis="c",
            )
            relaxed_files[variant_name] = {
                "POSCAR": str(variant_poscar),
                "CIF": str(variant_dir / "boundary.cif"),
                "XYZ": str(variant_dir / "boundary.xyz"),
                "region_XYZ": str(variant_dir / "boundary_regions.xyz"),
                **variant_written,
                "stage_role": (
                    "recommended_constrained_relaxation"
                    if variant_name in {"boundary_relax_constrained", "flat_constrained"}
                    else "diagnostic_full_release"
                ),
                "vasp_input_complete": True,
            }
            relaxed_files[variant_name].update(_write_boundary_top_views(variant_dir, variant_structure, candidate, ensemble.analysis))
        recommended_workdir = (
            workdir
            if normalized_output_layout == "flat_constrained"
            else (
                workdir / "boundary_relax_constrained"
                if candidate.candidate_id in shortlist_ids
                else workdir / "seed"
            )
        )
        primary_poscar = workdir / "POSCAR" if normalized_output_layout == "flat_constrained" else seed_poscar
        if primary_poscar is None:
            raise RuntimeError(f"No primary POSCAR was written for {candidate.candidate_id}.")
        files_payload: dict[str, Any]
        if normalized_output_layout == "flat_constrained":
            files_payload = {"flat_constrained": relaxed_files["flat_constrained"]}
        else:
            files_payload = {"seed": seed_written, **relaxed_files}
        candidate_payload = {
            "task_type": "surface.registry_boundary_candidate",
            "source_poscar": str(source),
            "source_sha256": payload["source_sha256"],
            "ensemble_dir": str(ensemble_dir),
            "parameters": parameters,
            "candidate": candidate.as_dict(),
            "workdir": str(workdir),
            "recommended_workdir": str(recommended_workdir),
            "poscar": str(primary_poscar),
            "files": files_payload,
            "vasp_preview": preview,
            "vacuum_axis": "c",
            "pre_relax": pre_relax_payload,
            "boundary_constraint": boundary_constraint_info,
            "output_layout": normalized_output_layout,
            "geometry_relaxed": bool(pre_relax_payload.get("status") == "completed"),
            "relaxation_constraint_semantics": "unchanged atoms inherit source flags; moved/replaced/added atoms fully free",
            "selective_dynamics_c3_valid": bool(
                normalized_search_engine != "c3_fast"
                or candidate.geometry_metrics.get("strict_c3_valid")
            ),
            "c3_validation_basis": (
                "one-site fixed-center orbit plus complete three-site seam occupancy/height/provenance orbits"
                if normalized_search_engine == "c3_fast"
                else "not applicable"
            ),
            "registry_domain_analysis": (
                {
                    "strict_c3": True,
                    "c3_center": ensemble.analysis.get("c3_center"),
                    "c3_rotation_cartesian": _c3_rotation(candidate.structure).tolist(),
                    "surface_normal": ensemble.analysis.get("surface_normal"),
                    "basis_u_cart_A": ensemble.analysis.get("basis_u_cart_A"),
                    "basis_v_cart_A": ensemble.analysis.get("basis_v_cart_A"),
                    "d_nn_A": ensemble.analysis.get("d_nn_A"),
                    "registry": ensemble.analysis.get("registry"),
                    "target_registry": ensemble.analysis.get("target_registry"),
                    "triangle_orientation": ensemble.analysis.get("requested_orientation"),
                    "triangle_size": ensemble.analysis.get("requested_size"),
                    "triangle_row_counts": ensemble.analysis.get("triangle_row_counts"),
                    "output_region_indices_1based": {
                        "shifted_interior": [
                            index + 1 for index, label in enumerate(candidate.provenance)
                            if label == "shifted_interior"
                        ],
                        "shifted_perimeter": [
                            index + 1 for index, label in enumerate(candidate.provenance)
                            if label == "boundary_shifted_side"
                        ],
                        "unshifted_interior": [
                            index + 1 for index, label in enumerate(candidate.provenance)
                            if label == "unshifted_interior"
                        ],
                        "unshifted_edge": [
                            index + 1 for index, label in enumerate(candidate.provenance)
                            if label == "boundary_unshifted_side"
                        ],
                        "active_seam": [
                            index + 1 for index, label in enumerate(candidate.provenance)
                            if "boundary" in label
                        ],
                    },
                }
                if normalized_search_engine == "c3_fast"
                else None
            ),
            "c3_composition_audit": (
                {
                    "fixed_center_orbits": ensemble.analysis.get("c3_fixed_center_orbits", []),
                    "composition_residue_mod3": ensemble.analysis.get("c3_composition_residue_mod3"),
                    "reference_delta_n": ensemble.analysis.get("c3_reference_delta_n"),
                    "requested_delta_bounds": ensemble.analysis.get("c3_requested_delta_bounds"),
                    "allowed_delta_n_values": ensemble.analysis.get("c3_allowed_delta_n_values", []),
                    "registry_replacement_removed_source_indices_1based": ensemble.analysis.get(
                        "registry_replacement_removed_source_indices_1based", []
                    ),
                }
                if normalized_search_engine == "c3_fast"
                else None
            ),
            "energy_rank_available": bool(pre_relax_payload.get("status") == "completed"),
            "vasp_shortlisted": candidate.candidate_id in shortlist_ids,
            "vasp_shortlist_reason": shortlist_reasons.get(candidate.candidate_id),
            "relaxation_required": True,
            "full_release_validation_written": bool(
                "full_release_validation" in relaxed_files
            ),
            "job_submitted": False,
            "lsf_created": False,
        }
        write_workflow_json(workdir / "surface_slip_info.json", candidate_payload)
        rows.append(
            {
                "candidate_id": candidate.candidate_id,
                "delta_n": candidate.delta_n,
                "direction": candidate.direction,
                "transition_width_rows": candidate.transition_width_rows,
                "atom_count": len(candidate.structure),
                "minimum_distance_A": candidate.geometry_metrics.get("minimum_distance_after_density_change_A"),
                "maximum_absolute_bond_strain": candidate.geometry_metrics.get("maximum_absolute_bond_strain"),
                "rms_bond_strain": candidate.geometry_metrics.get("rms_bond_strain"),
                "workdir": str(workdir),
                "recommended_workdir": str(recommended_workdir),
                "output_layout": normalized_output_layout,
                "geometry_relaxed": bool(pre_relax_payload.get("status") == "completed"),
                "vasp_input_complete": candidate.candidate_id in shortlist_ids,
                "selective_dynamics_c3_valid": bool(
                    normalized_search_engine != "c3_fast"
                    or candidate.geometry_metrics.get("strict_c3_valid")
                ),
                "vasp_shortlisted": candidate.candidate_id in shortlist_ids,
                "vasp_shortlist_reason": shortlist_reasons.get(candidate.candidate_id, ""),
                "energy_eV": "",
                "constrained_energy_eV": pre_relax_payload.get("constrained_energy_eV", ""),
                "released_energy_eV": pre_relax_payload.get("released_energy_eV", ""),
                "domain_collapsed": pre_relax_payload.get("domain_collapsed", ""),
                "core_distorted": pre_relax_payload.get("core_distorted", ""),
                "candidate_family": candidate.geometry_metrics.get("candidate_family", ""),
                "seam_atoms_per_band": candidate.geometry_metrics.get("seam_output_occupancy", {}).get("atoms_per_band", ""),
                "seam_band_counts": json.dumps(candidate.geometry_metrics.get("seam_output_occupancy", {}).get("band_counts", [])),
                "height_families": "+".join(candidate.geometry_metrics.get("height_families", ["planar"])),
                "maximum_added_normal_offset_A": candidate.geometry_metrics.get("maximum_added_normal_offset_A", 0.0),
                "connection_zone_policy": candidate.geometry_metrics.get("connection_zone_policy", ""),
                "connection_zone_valid": candidate.geometry_metrics.get("connection_zone_valid", ""),
                "maximum_connection_zone_distance_A": candidate.geometry_metrics.get("maximum_connection_zone_distance_A", 0.0),
                "connection_site_types": "+".join(candidate.geometry_metrics.get("connection_site_types", [])),
                "candidate_point_group": (candidate.geometry_metrics.get("symmetry") or {}).get("candidate_point_group", ""),
                "symmetry_class": candidate.geometry_metrics.get("symmetry_class", ""),
                "delta_n_by_wall": json.dumps(candidate.geometry_metrics.get("delta_n_by_wall", [])),
                "added_c3_orbit_count": candidate.geometry_metrics.get("added_c3_orbit_count", ""),
                "removed_c3_orbit_count": candidate.geometry_metrics.get("removed_c3_orbit_count", ""),
                "c3_reference_delta_n": candidate.geometry_metrics.get("c3_reference_delta_n", ""),
                "c3_composition_residue_mod3": ensemble.analysis.get("c3_composition_residue_mod3", ""),
                "c3_requested_delta_bounds": json.dumps(
                    ensemble.analysis.get("c3_requested_delta_bounds")
                ),
                "c3_allowed_delta_n_values": json.dumps(
                    ensemble.analysis.get("c3_allowed_delta_n_values", [])
                ),
                "c3_fixed_center_orbit_count": len(
                    ensemble.analysis.get("c3_fixed_center_orbits", [])
                ),
                "boundary_shell_rows": candidate.geometry_metrics.get("boundary_shell_rows", candidate.transition_width_rows),
                "boundary_shell_rows_requested": candidate.geometry_metrics.get(
                    "boundary_shell_rows_requested", ensemble.analysis.get("boundary_shell_rows_requested", "")
                ),
                "boundary_shell_rows_actual": ensemble.analysis.get(
                    "boundary_shell_rows_actual", candidate.transition_width_rows
                ),
                "boundary_width_expanded": candidate.geometry_metrics.get(
                    "boundary_width_expanded", ensemble.analysis.get("boundary_width_expanded", "")
                ),
                "single_row_capacity_delta_n_values": json.dumps(
                    ensemble.analysis.get("c3_single_row_capacity_delta_n_values", [])
                ),
                "requested_delta_values_outside_capacity": json.dumps(
                    ensemble.analysis.get("c3_requested_values_outside_capacity", [])
                ),
                "shifted_edge_max_connector_ratio": candidate.geometry_metrics.get(
                    "patch_edge_max_connector_distance_ratio", ""
                ),
                "unshifted_edge_max_connector_ratio": candidate.geometry_metrics.get(
                    "unshifted_edge_max_connector_distance_ratio", ""
                ),
                "seam_reconstruction_orbit_count": candidate.geometry_metrics.get(
                    "seam_reconstruction_orbit_count", 0
                ),
                "occupancy_fingerprint": json.dumps(candidate.geometry_metrics.get("occupancy_fingerprint", {}), sort_keys=True),
                "recommended_variant": pre_relax_payload.get("recommended_variant", "seed"),
                "grand_potential_eV": "",
            }
        )
    payload["timings"]["file_write_seconds"] = time.perf_counter() - write_started
    for delta_n in sorted({int(row["delta_n"]) for row in rows}):
        comparable = [
            row for row in rows
            if int(row["delta_n"]) == delta_n
            and row.get("constrained_energy_eV") not in {"", None}
        ]
        for rank, row in enumerate(sorted(comparable, key=lambda item: float(item["constrained_energy_eV"])), start=1):
            row["energy_rank_within_delta_n"] = rank
        for row in rows:
            row.setdefault("energy_rank_within_delta_n", "")
    csv_path = ensemble_dir / "surface_slip_candidates.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    payload.update(
        {
            "ensemble_dir": str(ensemble_dir),
            "candidate_count": len(rows),
            "lightweight_seed_count": 0 if normalized_output_layout == "flat_constrained" else len(rows),
            "constrained_vasp_count": len(shortlist_ids),
            "full_release_validation_count": sum(
                1 for row in rows
                if (Path(str(row["workdir"])) / "full_release_validation").is_dir()
            ),
            "rows": rows,
            "summary_csv": str(csv_path),
            "manifest": str(manifest_path),
            "calculator": calculator_spec.identity if calculator_spec is not None else None,
            "calculator_preflight": calculator_preflight,
            "registry_energy_surface": registry_surface,
            "pre_relax_setup_warning": pre_relax_setup_warning,
            "energy_comparison_note": (
                "Geometry scores are not energies. Cross-delta-N comparison requires "
                "DeltaOmega = DeltaE - DeltaN*mu_substrate after relaxation."
            ),
        }
    )
    payload["timings"]["total_workflow_seconds"] = time.perf_counter() - workflow_started
    write_workflow_json(manifest_path, payload)
    return payload


def prepare_surface_slip_full_release_validation(
    project: Project,
    candidate_dir: str | Path,
    *,
    allow_unconverged: bool = False,
    prepare_potcar: bool = True,
    kspacing: float | None = None,
) -> dict[str, Any]:
    """Prepare a full-release VASP package from a constrained CONTCAR."""

    *_, Poscar, _XYZ = _require_geometry_dependencies()[4:]
    workdir = resolve_project_path(project, candidate_dir)
    metadata_path = workdir / "surface_slip_info.json"
    if not metadata_path.is_file():
        strain_metadata = workdir / "surface_strain_slip_info.json"
        if strain_metadata.is_file():
            metadata_path = strain_metadata
        else:
            raise FileNotFoundError(
                f"Neither surface_slip_info.json nor surface_strain_slip_info.json was found in: {workdir}"
            )
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    candidate = metadata.get("candidate") or {}
    provenance = [str(value) for value in candidate.get("provenance", [])]
    constrained_dir = (
        workdir
        if str(metadata.get("output_layout", "")).lower() == "flat_constrained"
        or ((workdir / "POSCAR").is_file() and not (workdir / "boundary_relax_constrained" / "POSCAR").is_file())
        else workdir / "boundary_relax_constrained"
    )
    contcar = constrained_dir / "CONTCAR"
    outcar = constrained_dir / "OUTCAR"
    converged = False
    if outcar.is_file():
        tail = outcar.read_text(encoding="utf-8", errors="ignore")[-200000:]
        converged = "reached required accuracy" in tail
    if contcar.is_file() and contcar.stat().st_size > 0 and (converged or allow_unconverged):
        source = contcar
    elif allow_unconverged and (constrained_dir / "POSCAR").is_file():
        source = constrained_dir / "POSCAR"
    elif not contcar.is_file():
        raise FileNotFoundError(
            f"Constrained CONTCAR not found: {contcar}. Run the constrained VASP relaxation first."
        )
    else:
        raise RuntimeError(
            "The constrained OUTCAR does not report 'reached required accuracy'. "
            "Use allow_unconverged=True only for an intentional diagnostic."
        )
    source_poscar = Poscar.from_file(str(source), check_for_potcar=False, read_velocities=True)
    seed_path = (
        workdir / "POSCAR"
        if constrained_dir == workdir
        else workdir / "seed" / "POSCAR"
    )
    if not seed_path.is_file():
        raise FileNotFoundError(f"Audited initial POSCAR not found: {seed_path}")
    seed_poscar = Poscar.from_file(str(seed_path), check_for_potcar=False)
    if len(source_poscar.structure) != len(seed_poscar.structure) or [
        site.species_string for site in source_poscar.structure
    ] != [site.species_string for site in seed_poscar.structure]:
        raise ValueError("Constrained CONTCAR atom count/species order differs from the audited seed.")
    if len(provenance) != len(source_poscar.structure):
        raise ValueError("Candidate provenance length differs from the constrained structure.")
    flags = (
        [list(map(bool, values)) for values in source_poscar.selective_dynamics]
        if source_poscar.selective_dynamics is not None
        else [[True, True, True] for _ in source_poscar.structure]
    )
    for index, label in enumerate(provenance):
        if label in {"shifted_interior", "unshifted_interior"}:
            flags[index] = [True, True, True]
    target = workdir / "full_release_validation"
    if target.exists():
        raise FileExistsError(f"Full-release validation directory already exists: {target}")
    target.mkdir(parents=True)
    target_poscar = target / "POSCAR"
    Poscar(
        source_poscar.structure,
        comment=f"full_release_validation {candidate.get('candidate_id', workdir.name)}",
        selective_dynamics=flags,
        sort_structure=False,
    ).write_file(str(target_poscar))
    written = prepare_vasp_package(
        target,
        target_poscar,
        project.config,
        profile="surface_relax",
        overwrite=True,
        prepare_potcar=prepare_potcar,
        prepare_lsf=False,
        kspacing=kspacing,
        incar_extra={"SYSTEM": f"full_release_validation_{candidate.get('candidate_id', workdir.name)}"},
        expected_vacuum_axis="c",
    )
    payload = {
        "task_type": (
            "surface.strain_distributed_registry_slip_full_release_validation"
            if metadata_path.name == "surface_strain_slip_info.json"
            else "surface.registry_boundary_full_release_validation"
        ),
        "candidate_dir": str(workdir),
        "source_structure": str(source),
        "constrained_converged": converged,
        "allow_unconverged": bool(allow_unconverged),
        "output_dir": str(target),
        "files": {"POSCAR": str(target_poscar), **written},
        "stage_role": "diagnostic_full_release",
        "job_submitted": False,
        "lsf_created": False,
    }
    write_workflow_json(target / "full_release_info.json", payload)
    return payload
