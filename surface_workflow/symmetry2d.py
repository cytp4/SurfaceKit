"""Native two-dimensional crystallographic helpers for ideal slab structures.

The affine operation conventions and metric-aware ASU construction were adapted
from the project's STMpat implementation.  This module intentionally contains
only geometry/crystallography code; it has no STM-image or GUI dependency.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import acos, ceil, degrees
from typing import Any, Callable, Iterable

import numpy as np
from scipy.optimize import linear_sum_assignment

OPERATION_SET_VERSION = "stmpat-20260811-v1"

ALIASES = {"p4m": "p4mm", "p4g": "p4gm", "p6m": "p6mm"}
GROUPS = (
    "p1", "p2", "pm", "pg", "cm", "pmm", "pmg", "pgg", "cmm",
    "p3", "p3m1", "p31m", "p4", "p4mm", "p4gm", "p6", "p6mm",
)
MULTIPLICITY = {
    "p1": 1, "p2": 2, "pm": 2, "pg": 2, "cm": 2,
    "pmm": 4, "pmg": 4, "pgg": 4, "cmm": 4,
    "p3": 3, "p3m1": 6, "p31m": 6,
    "p4": 4, "p4mm": 8, "p4gm": 8, "p6": 6, "p6mm": 12,
}


@dataclass(frozen=True)
class AffineOp2D:
    name: str
    matrix: tuple[tuple[float, float], tuple[float, float]]
    translation: tuple[float, float] = (0.0, 0.0)

    @property
    def M(self) -> np.ndarray:
        return np.asarray(self.matrix, dtype=float)

    @property
    def t(self) -> np.ndarray:
        return np.asarray(self.translation, dtype=float)


def canonical_group(group: str) -> str:
    value = str(group).lower().replace(" ", "")
    value = ALIASES.get(value, value)
    if value not in GROUPS:
        raise ValueError(f"Unsupported wallpaper group: {group}")
    return value


def _op(name: str, matrix: Any, translation: Any = (0.0, 0.0)) -> AffineOp2D:
    m = np.asarray(matrix, dtype=float)
    t = np.mod(np.asarray(translation, dtype=float), 1.0)
    return AffineOp2D(name, tuple(map(tuple, m.tolist())), tuple(t.tolist()))


def _compose(left: AffineOp2D, right: AffineOp2D, name: str) -> AffineOp2D:
    return _op(name, left.M @ right.M, left.M @ right.t + left.t)


def _unique(ops: Iterable[AffineOp2D]) -> list[AffineOp2D]:
    result: list[AffineOp2D] = []
    seen: set[tuple[Any, ...]] = set()
    for operation in ops:
        key = tuple(np.round(operation.M, 8).ravel()) + tuple(np.round(np.mod(operation.t, 1.0), 8))
        if key not in seen:
            seen.add(key)
            result.append(_op(operation.name, operation.M, operation.t))
    return result


def _centered_rectangular(ops: list[AffineOp2D]) -> list[AffineOp2D]:
    transform = np.asarray([[0.5, -0.5], [0.5, 0.5]])
    inverse = np.linalg.inv(transform)
    return _unique(_op(op.name, inverse @ op.M @ transform, inverse @ op.t) for op in ops)


def wallpaper_operations(group: str, angle_tag: str | None = None) -> list[AffineOp2D]:
    """Return the authoritative affine representatives for all 17 groups."""
    group = canonical_group(group)
    identity = _op("E", [[1, 0], [0, 1]])
    r2 = _op("C2", [[-1, 0], [0, -1]])
    mx, my = _op("mx", [[1, 0], [0, -1]]), _op("my", [[-1, 0], [0, 1]])
    gx, gy = _op("gx", [[1, 0], [0, -1]], [.5, 0]), _op("gy", [[-1, 0], [0, 1]], [0, .5])
    r4, r42, r43 = _op("C4", [[0, -1], [1, 0]]), r2, _op("C4^3", [[0, 1], [-1, 0]])
    md, ma = _op("md", [[0, 1], [1, 0]]), _op("ma", [[0, -1], [-1, 0]])
    msg = _op("m_shifted_d", [[0, -1], [-1, 0]], [.5, .5])
    r60 = _op("C6", [[0, -1], [1, 1]])
    r120 = _op("C3", [[-1, -1], [1, 0]])
    r240 = _op("C3^2", [[0, 1], [-1, -1]])
    r300 = _op("C6^5", [[1, 1], [-1, 0]])
    m0 = _op("m0", [[1, 1], [0, -1]])
    m30 = _op("m30", [[0, 1], [1, 0]])
    table: dict[str, list[AffineOp2D]] = {
        "p1": [identity], "p2": [identity, r2], "pm": [identity, mx], "pg": [identity, gx],
        "pmm": [identity, mx, my, r2],
        "pmg": [identity, mx, gy, _compose(mx, gy, "c2_t")],
        "pgg": [identity, gx, gy, _compose(gx, gy, "c2_t")],
        "p4": [identity, r4, r42, r43],
        "p4mm": [identity, r4, r42, r43, mx, my, md, ma],
        "p4gm": [identity, r4, r42, r43, msg, _compose(r4, msg, "g_horizontal"),
                  _compose(r42, msg, "m_shifted_other_diagonal"), _compose(r43, msg, "g_vertical")],
        "p3": [identity, r120, r240],
        # International convention verified in STMpat: p3m1=m30, p31m=m0.
        "p3m1": [identity, r120, r240, m30, _compose(r120, m30, "m1"), _compose(r240, m30, "m2")],
        "p31m": [identity, r120, r240, m0, _compose(r120, m0, "m1"), _compose(r240, m0, "m2")],
        "p6": [identity, r60, r120, r2, r240, r300],
        "p6mm": [identity, r60, r120, r2, r240, r300, m0, _compose(r60, m0, "m1"),
                   _compose(r120, m0, "m2"), _compose(r2, m0, "m3"),
                   _compose(r240, m0, "m4"), _compose(r300, m0, "m5")],
    }
    if group == "cm":
        ops = _centered_rectangular([identity, mx])
    elif group == "cmm":
        ops = _centered_rectangular([identity, mx, my, r2])
    else:
        ops = table[group]
    if group in {"p3", "p3m1", "p31m", "p6", "p6mm"} and angle_tag == "120":
        flip = np.diag([1.0, -1.0])
        ops = [_op(op.name, flip @ op.M @ flip, flip @ op.t) for op in ops]
    return _unique(ops)


def lattice_geometry(lattice: Any) -> dict[str, float | str]:
    a, b = np.asarray(lattice.matrix[0], float), np.asarray(lattice.matrix[1], float)
    la, lb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    angle = degrees(acos(float(np.clip(np.dot(a, b) / (la * lb), -1.0, 1.0))))
    ratio = abs(la - lb) / max(la, lb)
    if ratio <= .08 and min(abs(angle - 60), abs(angle - 120)) <= 5:
        family = "hexagonal"
    elif ratio <= .08 and abs(angle - 90) <= 5:
        family = "square"
    elif abs(angle - 90) <= 5:
        family = "rectangular"
    elif ratio <= .08:
        family = "centered_rectangular"
    else:
        family = "oblique"
    return {"a_A": la, "b_A": lb, "angle_deg": angle, "family": family,
            "angle_tag": "120" if abs(angle - 120) <= 12 else "60" if abs(angle - 60) <= 12 else ""}


def compatible_groups(lattice: Any) -> list[str]:
    family = lattice_geometry(lattice)["family"]
    choices = {
        "oblique": ["p1", "p2"],
        "rectangular": ["p1", "p2", "pm", "pg", "pmm", "pmg", "pgg"],
        "centered_rectangular": ["p1", "p2", "cm", "cmm"],
        "square": ["p1", "p2", "pm", "pg", "cm", "pmm", "pmg", "pgg", "cmm", "p4", "p4mm", "p4gm"],
        "hexagonal": ["p1", "p2", "p3", "p3m1", "p31m", "p6", "p6mm"],
    }
    return choices[str(family)]


def metric(lattice: Any) -> np.ndarray:
    basis = np.asarray(lattice.matrix[:2], dtype=float)
    value = basis @ basis.T
    return value / max(float(np.trace(value)) / 2.0, 1e-12)


def equivalent_basis_orientations(lattice: Any) -> list[tuple[str, np.ndarray]]:
    g = metric(lattice)
    result = [("standard", np.eye(2))]
    seen = {(1, 0, 0, 1)}
    for values in product(range(-1, 2), repeat=4):
        q = np.asarray(values, dtype=float).reshape(2, 2)
        if abs(round(float(np.linalg.det(q)))) != 1 or values in seen:
            continue
        if np.allclose(q.T @ g @ q, g, rtol=.08, atol=.08):
            seen.add(values)
            result.append((f"Q[{values[0]},{values[1]};{values[2]},{values[3]}]", q))
    return result[:12]


def transform_operations(ops: list[AffineOp2D], orientation: Any) -> list[AffineOp2D]:
    q = np.asarray(orientation, float)
    inverse = np.linalg.inv(q)
    return [_op(op.name, q @ op.M @ inverse, q @ op.t) for op in ops]


def periodic_xy_vector(lattice: Any, first: Any, second: Any) -> np.ndarray:
    delta = np.asarray(first, float)[:2] - np.asarray(second, float)[:2]
    best = None
    for shift in product((-1, 0, 1), repeat=2):
        cart = (delta + np.asarray(shift)) @ np.asarray(lattice.matrix[:2], float)
        if best is None or np.linalg.norm(cart) < np.linalg.norm(best):
            best = cart
    return np.asarray(best)


def _periodic_xy_distance_matrix(lattice: Any, first: Any, second: Any) -> np.ndarray:
    """Return all minimum-image in-plane distances using vectorized arrays."""
    left = np.asarray(first, dtype=float)[:, :2]
    right = np.asarray(second, dtype=float)[:, :2]
    delta = left[:, None, :] - right[None, :, :]
    basis = np.asarray(lattice.matrix[:2], dtype=float)
    best2 = np.full(delta.shape[:2], np.inf, dtype=float)
    for shift in product((-1, 0, 1), repeat=2):
        cart = (delta + np.asarray(shift, dtype=float)) @ basis
        best2 = np.minimum(best2, np.einsum("...i,...i->...", cart, cart))
    return np.sqrt(best2)


def surface_atom_selection(structure: Any, scope: str = "top", top_layers: int = 1,
                           elements: Iterable[str] | None = None, layer_tolerance_A: float = .20) -> dict[str, Any]:
    normal = np.cross(structure.lattice.matrix[0], structure.lattice.matrix[1])
    normal /= np.linalg.norm(normal)
    heights = np.asarray([np.dot(site.coords, normal) for site in structure], float)
    order = sorted(range(len(structure)), key=lambda i: -heights[i])
    layers: list[list[int]] = []
    for index in order:
        if not layers or abs(heights[index] - np.mean([heights[i] for i in layers[-1]])) > layer_tolerance_A:
            layers.append([index])
        else:
            layers[-1].append(index)
    if scope == "all":
        selected = list(range(len(structure)))
    else:
        count = 1 if scope == "top" else max(1, int(top_layers))
        selected = [index for layer in layers[:count] for index in layer]
    allowed = {str(item) for item in elements or []}
    if allowed:
        selected = [index for index in selected if structure[index].specie.symbol in allowed]
    if not selected:
        raise ValueError("The selected surface atom scope contains no atoms.")
    return {"indices": sorted(selected), "layers": layers, "heights_A": heights.tolist(),
            "scope": scope, "top_layers": top_layers, "elements": sorted(allowed)}


def _match_operation(structure: Any, indices: list[int], operation: AffineOp2D,
                     origin: np.ndarray, xy_tolerance_A: float, z_tolerance_A: float,
                     heights: np.ndarray) -> tuple[bool, list[float], list[int]]:
    transformed = []
    for index in indices:
        uv = np.asarray(structure[index].frac_coords[:2], float)
        transformed.append(np.mod(operation.M @ (uv - origin) + operation.t + origin, 1.0))
    distances: list[float] = []
    unmatched: list[int] = []
    species = sorted({structure[i].specie.symbol for i in indices})
    for symbol in species:
        source_rows = [row for row, i in enumerate(indices) if structure[i].specie.symbol == symbol]
        targets = [i for i in indices if structure[i].specie.symbol == symbol]
        target_uv = [structure[index].frac_coords[:2] for index in targets]
        costs = _periodic_xy_distance_matrix(
            structure.lattice, [transformed[row] for row in source_rows], target_uv,
        )
        source_heights = heights[[indices[row] for row in source_rows]]
        target_heights = heights[targets]
        costs[np.abs(source_heights[:, None] - target_heights[None, :]) > z_tolerance_A] = 1e6
        rows, cols = linear_sum_assignment(costs)
        for row, col in zip(rows, cols):
            value = float(costs[row, col])
            distances.append(value)
            if value > xy_tolerance_A:
                unmatched.append(indices[source_rows[row]])
    return not unmatched, distances, unmatched


_GENERATOR_NAMES = {
    "p1": (), "p2": ("C2",), "pm": ("mx",), "pg": ("gx",), "cm": ("mx",),
    "pmm": ("mx", "my"), "pmg": ("mx", "gy"), "pgg": ("gx", "gy"),
    "cmm": ("mx", "my"), "p3": ("C3",), "p3m1": ("C3", "m30"),
    "p31m": ("C3", "m0"), "p4": ("C4",), "p4mm": ("C4", "mx"),
    "p4gm": ("C4", "m_shifted_d"), "p6": ("C6",), "p6mm": ("C6", "m0"),
}


def _generator_operations(group: str, operations: list[AffineOp2D]) -> list[AffineOp2D]:
    names = set(_GENERATOR_NAMES[canonical_group(group)])
    return [operation for operation in operations if operation.name in names]


def _emit(progress: Callable[[dict[str, Any]], None] | None, stage: str, **details: Any) -> None:
    if progress is not None:
        progress({"stage": stage, **details})


def surface_translation_cosets(structure: Any, selection: dict[str, Any],
                               xy_tolerance_A: float, z_tolerance_A: float,
                               progress: Callable[[dict[str, Any]], None] | None = None) -> list[list[float]]:
    """Find translations inside a non-primitive input cell that preserve the motif."""
    indices = list(selection["indices"]); heights = np.asarray(selection["heights_A"])
    anchor = min(indices); symbol = structure[anchor].specie.symbol
    candidates = [np.mod(np.asarray(structure[j].frac_coords[:2]) - np.asarray(structure[anchor].frac_coords[:2]), 1.0)
                  for j in indices if structure[j].specie.symbol == symbol]
    result: list[np.ndarray] = []
    for candidate_index, translation in enumerate(candidates, 1):
        _emit(progress, "translation", current=candidate_index, total=len(candidates))
        operation = _op("T", np.eye(2), translation)
        ok, _, _ = _match_operation(structure, indices, operation, np.zeros(2), xy_tolerance_A, z_tolerance_A, heights)
        if ok and not any(np.linalg.norm(np.mod(translation - old + .5, 1) - .5) < 1e-7 for old in result):
            result.append(translation)
    result.sort(key=lambda value: (round(float(value[0]), 10), round(float(value[1]), 10)))
    return [value.tolist() for value in result] or [[0.0, 0.0]]


def _origin_candidates(structure: Any, indices: list[int], ops: list[AffineOp2D]) -> list[np.ndarray]:
    candidates = [np.zeros(2)]
    usable = [operation for operation in ops if np.linalg.norm(np.eye(2) - operation.M) >= 1e-10]
    if not usable:
        return candidates
    # One non-identity operation is sufficient to derive the finite origin
    # candidates. Prefer full-rank rotations; mirror-only groups use a
    # least-squares representative because translation along the mirror is
    # symmetry-invariant.
    operation = max(usable, key=lambda op: np.linalg.matrix_rank(np.eye(2) - op.M))
    system = np.eye(2) - operation.M
    anchors = []
    for symbol in sorted({structure[i].specie.symbol for i in indices}):
        anchors.append(next(i for i in indices if structure[i].specie.symbol == symbol))
    for i in anchors:
        for j in indices:
            if structure[i].specie.symbol != structure[j].specie.symbol:
                continue
            source, target = np.asarray(structure[i].frac_coords[:2]), np.asarray(structure[j].frac_coords[:2])
            for shift in product(range(-1, 2), repeat=2):
                rhs = target + np.asarray(shift) - operation.M @ source - operation.t
                origin, _, _, _ = np.linalg.lstsq(system, rhs, rcond=None)
                if np.linalg.norm(system @ origin - rhs) < 1e-7:
                    candidates.append(np.mod(origin, 1.0))
    unique: list[np.ndarray] = []
    for value in candidates:
        if not any(np.linalg.norm(np.mod(value - old + .5, 1.0) - .5) < 1e-7 for old in unique):
            unique.append(value)
    return unique[:256]


def validate_wallpaper_group(structure: Any, group: str, selection: dict[str, Any],
                             xy_tolerance_A: float = .05, z_tolerance_A: float = .05,
                             translation_cosets: list[list[float]] | None = None) -> dict[str, Any]:
    info = lattice_geometry(structure.lattice)
    base_ops = wallpaper_operations(group, str(info["angle_tag"]) or None)
    indices = list(selection["indices"])
    heights = np.asarray(selection["heights_A"])
    best: dict[str, Any] | None = None
    translations = translation_cosets or [[0.0, 0.0]]
    for orientation_index, (orientation_name, orientation) in enumerate(equivalent_basis_orientations(structure.lattice)):
        oriented = transform_operations(base_ops, orientation)
        generators = _generator_operations(group, oriented)
        full_ops = _unique(_op(f"T{tid}:{op.name}", op.M, op.t + translation)
                           for tid, translation in enumerate(translations) for op in oriented)
        for origin in _origin_candidates(structure, indices, oriented):
            all_distances: list[float] = []
            rejected: set[int] = set()
            # A motif preserved by the translation subgroup and by every point-
            # group generator is preserved by the complete generated group.
            # Fail fast here, then evaluate the full operation set only for a
            # surviving origin so final residuals retain their original meaning.
            for operation in generators:
                ok, distances, unmatched = _match_operation(structure, indices, operation, origin, xy_tolerance_A, z_tolerance_A, heights)
                all_distances.extend(distances)
                if not ok:
                    rejected.update(unmatched)
                    break
            if not rejected:
                all_distances = []
                for operation in full_ops:
                    ok, distances, unmatched = _match_operation(
                        structure, indices, operation, origin, xy_tolerance_A, z_tolerance_A, heights,
                    )
                    all_distances.extend(distances)
                    if not ok:
                        rejected.update(unmatched)
                        break
            maximum = max(all_distances, default=0.0)
            rms = float(np.sqrt(np.mean(np.square(all_distances)))) if all_distances else 0.0
            record = {"confirmed": not rejected, "orientation_name": orientation_name,
                      "orientation": orientation.tolist(), "origin_frac": origin.tolist(),
                      "max_residual_A": maximum, "rms_residual_A": rms,
                      "unmatched_indices_1based": [i + 1 for i in sorted(rejected)]}
            key = (not record["confirmed"], len(rejected), maximum, rms, orientation_index, tuple(origin))
            if best is None or key < best["_key"]:
                best = {**record, "_key": key}
            if record["confirmed"] and maximum < 1e-10 and orientation_index == 0:
                best.pop("_key", None)
                best.update({"group": canonical_group(group), "operation_count": len(full_ops),
                             "canonical_operation_count": len(base_ops), "translation_cosets": translations,
                             "operation_set_version": OPERATION_SET_VERSION})
                return best
    assert best is not None
    best.pop("_key", None)
    best.update({"group": canonical_group(group), "operation_count": len(base_ops) * len(translations),
                 "canonical_operation_count": len(base_ops), "translation_cosets": translations,
                 "operation_set_version": OPERATION_SET_VERSION})
    if not best["confirmed"]:
        best["reason"] = "atomic_motif_mismatch"
    return best


def analyze_structure(structure: Any, scope: str = "top", top_layers: int = 1,
                      elements: Iterable[str] | None = None, xy_tolerance_A: float = .05,
                      z_tolerance_A: float = .05, layer_tolerance_A: float = .20,
                      progress: Callable[[dict[str, Any]], None] | None = None) -> dict[str, Any]:
    selection = surface_atom_selection(structure, scope, top_layers, elements, layer_tolerance_A)
    candidates = compatible_groups(structure.lattice)
    _emit(progress, "selection", selected_atoms=len(selection["indices"]), candidates=candidates,
          lattice=lattice_geometry(structure.lattice))
    _emit(progress, "translations_start")
    translations = surface_translation_cosets(
        structure, selection, xy_tolerance_A, z_tolerance_A, progress=progress,
    )
    _emit(progress, "translations_done", count=len(translations))
    rows = []
    for index, group in enumerate(candidates, 1):
        _emit(progress, "group_start", group=group, current=index, total=len(candidates))
        result = validate_wallpaper_group(
            structure, group, selection, xy_tolerance_A, z_tolerance_A, translations,
        )
        rows.append(result)
        _emit(progress, "group_done", group=group, current=index, total=len(candidates),
              confirmed=result["confirmed"])
    confirmed = [row for row in rows if row["confirmed"]]
    confirmed.sort(key=lambda row: (-MULTIPLICITY[row["group"]], row["max_residual_A"], row["rms_residual_A"], GROUPS.index(row["group"])))
    result = {"lattice": lattice_geometry(structure.lattice), "selection": selection,
            "metric_candidates": candidates, "candidate_results": rows,
            "confirmed_groups": [row["group"] for row in confirmed],
            "recommended_group": confirmed[0]["group"] if confirmed else "p1",
            "recommended_result": confirmed[0] if confirmed else next(row for row in rows if row["group"] == "p1"),
            "xy_tolerance_A": xy_tolerance_A, "z_tolerance_A": z_tolerance_A,
            "layer_tolerance_A": layer_tolerance_A, "translation_cosets": translations,
            "input_cell_multiplicity": len(translations), "operation_set_version": OPERATION_SET_VERSION}
    _emit(progress, "complete", recommended_group=result["recommended_group"])
    return result


def transform_ops_for_result(group: str, result: dict[str, Any], angle_tag: str | None) -> list[AffineOp2D]:
    ops = transform_operations(wallpaper_operations(group, angle_tag), result.get("orientation", np.eye(2)))
    origin = np.asarray(result.get("origin_frac", [0, 0]), float)
    translations = result.get("translation_cosets") or [[0.0, 0.0]]
    return _unique(_op(f"T{tid}:{op.name}", op.M, op.t + origin - op.M @ origin + translation)
                   for tid, translation in enumerate(translations) for op in ops)


def input_cell_operations(group: str, lattice: Any, origin: Any = (0.0, 0.0),
                          orientation_name: str = "standard") -> list[AffineOp2D]:
    """Return one input-cell operation set without internal translation cosets.

    This is the operation convention used by the ``input_cell_metric`` workflow:
    the supplied a/b vectors remain the translation lattice and the selected
    origin/orientation only embeds the point operations in that input cell.
    """
    choices = dict(equivalent_basis_orientations(lattice))
    if orientation_name not in choices:
        raise ValueError(
            f"Unknown basis orientation {orientation_name!r}. Available: "
            + ", ".join(choices)
        )
    angle_tag = str(lattice_geometry(lattice).get("angle_tag") or "") or None
    ops = transform_operations(wallpaper_operations(group, angle_tag), choices[orientation_name])
    center = np.mod(np.asarray(origin, dtype=float)[:2], 1.0)
    return _unique(_op(op.name, op.M, op.t + center - op.M @ center) for op in ops)


def operation_fingerprint(operation: AffineOp2D, decimals: int = 8) -> tuple[float, ...]:
    """Stable same-cell affine-operation fingerprint modulo lattice translations."""
    return tuple(np.round(operation.M, decimals).ravel()) + tuple(
        np.round(np.mod(operation.t, 1.0), decimals)
    )


def same_cell_subgroups(parent_group: str, lattice: Any, origin: Any = (0.0, 0.0),
                        orientation_name: str = "standard") -> list[dict[str, Any]]:
    """List metric-compatible groups whose embedded operation set is a subset.

    This deliberately reports only subgroups using the unchanged input-cell
    translation lattice.  It is not a catalogue of all crystallographic
    subgroups with enlarged translation cells.
    """
    parent = input_cell_operations(parent_group, lattice, origin, orientation_name)
    parent_keys = {operation_fingerprint(op) for op in parent}
    records: list[dict[str, Any]] = []
    for group in compatible_groups(lattice):
        for name, _ in equivalent_basis_orientations(lattice):
            operations = input_cell_operations(group, lattice, origin, name)
            keys = {operation_fingerprint(op) for op in operations}
            if keys <= parent_keys:
                records.append({
                    "group": group,
                    "basis_orientation": name,
                    "operation_count": len(operations),
                    "index_in_parent": len(parent) // max(1, len(operations)),
                })
                break
    return sorted(records, key=lambda row: (-int(row["operation_count"]), str(row["group"])))


def validate_operation_set(structure: Any, operations: list[AffineOp2D], scope: str = "all",
                           top_layers: int = 1, elements: Iterable[str] | None = None,
                           xy_tolerance_A: float = .05, z_tolerance_A: float = .05,
                           layer_tolerance_A: float = .20) -> dict[str, Any]:
    """Audit an already embedded input-cell operation set against atom labels/heights."""
    selection = surface_atom_selection(structure, scope, top_layers, elements, layer_tolerance_A)
    heights = np.asarray(selection["heights_A"], float)
    residuals: list[float] = []; unmatched: set[int] = set()
    for operation in operations:
        ok, distances, missing = _match_operation(
            structure, selection["indices"], operation, np.zeros(2),
            xy_tolerance_A, z_tolerance_A, heights,
        )
        residuals.extend(distances)
        if not ok: unmatched.update(missing)
    return {"confirmed": not unmatched,
            "max_residual_A": max(residuals, default=0.0),
            "rms_residual_A": float(np.sqrt(np.mean(np.square(residuals)))) if residuals else 0.0,
            "unmatched_indices_1based": [index + 1 for index in sorted(unmatched)]}


def unique_orbit(point: Any, operations: list[AffineOp2D], tolerance: float = 1e-7) -> list[list[float]]:
    result: list[np.ndarray] = []
    seed = np.asarray(point, float)[:2]
    for operation in operations:
        value = np.mod(operation.M @ seed + operation.t, 1.0)
        if not any(np.linalg.norm(np.mod(value - old + .5, 1.0) - .5) <= tolerance for old in result):
            result.append(value)
    return [value.tolist() for value in result]


def _clip(poly: list[np.ndarray], normal: np.ndarray, limit: float) -> list[np.ndarray]:
    result: list[np.ndarray] = []
    for start, end in zip(poly, poly[1:] + poly[:1]):
        a, b = float(normal @ start - limit), float(normal @ end - limit)
        inside_a, inside_b = a <= 1e-10, b <= 1e-10
        if inside_a:
            result.append(start)
        if inside_a != inside_b:
            result.append(start + a / (a - b) * (end - start))
    return result


def compact_asu_polygon(lattice: Any, operations: list[AffineOp2D], seed: Any = (.371, .419)) -> list[list[float]]:
    seed = np.asarray(seed, float)
    if len(operations) == 1:
        return [[0, 0], [1, 0], [1, 1], [0, 1]]
    g = metric(lattice)
    orbit = [np.asarray(value) for value in unique_orbit(seed, operations)]
    poly = [seed + [-1, -1], seed + [1, -1], seed + [1, 1], seed + [-1, 1]]
    for point in orbit:
        for shift in product(range(-2, 3), repeat=2):
            competitor = point + np.asarray(shift)
            if np.linalg.norm(competitor - seed) < 1e-8:
                continue
            normal = 2 * g @ (competitor - seed)
            limit = float(competitor @ g @ competitor - seed @ g @ seed)
            poly = _clip(poly, normal, limit)
            if not poly:
                raise RuntimeError("Unable to construct the metric-aware asymmetric unit.")
    cleaned: list[np.ndarray] = []
    for point in poly:
        if not cleaned or np.linalg.norm(point - cleaned[-1]) > 1e-9:
            cleaned.append(point)
    return [point.tolist() for point in cleaned]


def polygon_area(polygon: Any) -> float:
    points = np.asarray(polygon, float)
    return float(abs(np.dot(points[:, 0], np.roll(points[:, 1], -1)) - np.dot(points[:, 1], np.roll(points[:, 0], -1))) / 2)


def asu_display_fragments(polygon: Any) -> list[list[list[float]]]:
    """Clip a possibly wrapped ASU polygon into visible unit-cell fragments."""
    fragments: list[list[list[float]]] = []; seen = set()
    for shift in product(range(-2, 3), repeat=2):
        clipped = [np.asarray(point, float) + np.asarray(shift, float) for point in polygon]
        for normal, limit in ((np.asarray([-1., 0.]), 0.), (np.asarray([1., 0.]), 1.),
                              (np.asarray([0., -1.]), 0.), (np.asarray([0., 1.]), 1.)):
            clipped = _clip(clipped, normal, limit)
            if not clipped: break
        if len(clipped) < 3: continue
        value = [point.tolist() for point in clipped]
        key = tuple(tuple(np.round(point, 8)) for point in clipped)
        if key not in seen:
            seen.add(key); fragments.append(value)
    return fragments


def point_in_polygon(point: Any, polygon: Any, include_boundary: bool = True) -> bool:
    x, y = map(float, point[:2]); poly = np.asarray(polygon, float); inside = False
    for first, second in zip(poly, np.vstack([poly[1:], poly[:1]])):
        edge = second - first; relative = np.asarray([x, y]) - first
        cross = abs(float(edge[0] * relative[1] - edge[1] * relative[0]))
        dot = np.dot(np.asarray([x, y]) - first, second - first)
        if include_boundary and cross <= 1e-8 and -1e-8 <= dot <= np.dot(second - first, second - first) + 1e-8:
            return True
        if (first[1] > y) != (second[1] > y):
            intersect = (second[0] - first[0]) * (y - first[1]) / (second[1] - first[1]) + first[0]
            inside ^= x < intersect
    return bool(inside)


def _fixed_line_segments(matrix: np.ndarray, translation: np.ndarray) -> list[list[list[float]]]:
    system = matrix - np.eye(2); row = int(np.argmax(np.linalg.norm(system, axis=1))); normal = system[row]
    if np.linalg.norm(normal) <= 1e-10:
        return []
    result: list[list[list[float]]] = []; seen = set()
    for shift in product(range(-2, 3), repeat=2):
        rhs_full = np.asarray(shift, float) - translation; rhs = float(rhs_full[row]); candidates = []
        if abs(normal[1]) > 1e-10:
            for x in (0.0, 1.0):
                y = (rhs - normal[0] * x) / normal[1]
                if -1e-9 <= y <= 1 + 1e-9: candidates.append(np.asarray([x, np.clip(y, 0, 1)]))
        if abs(normal[0]) > 1e-10:
            for y in (0.0, 1.0):
                x = (rhs - normal[1] * y) / normal[0]
                if -1e-9 <= x <= 1 + 1e-9: candidates.append(np.asarray([np.clip(x, 0, 1), y]))
        unique = [point for n, point in enumerate(candidates)
                  if np.linalg.norm(system @ point - rhs_full) <= 1e-7
                  and not any(np.linalg.norm(point - old) <= 1e-8 for old in candidates[:n])]
        if len(unique) >= 2:
            first, last = unique[0], unique[-1]
            key = tuple(sorted((tuple(np.round(first, 8)), tuple(np.round(last, 8)))))
            if key not in seen and np.linalg.norm(first - last) > 1e-8:
                seen.add(key); result.append([first.tolist(), last.tolist()])
    return result


def symmetry_elements(operations: list[AffineOp2D]) -> dict[str, list[Any]]:
    rotations: dict[tuple[float, float], dict[str, Any]] = {}
    mirrors: list[dict[str, Any]] = []; glides: list[dict[str, Any]] = []
    for operation in operations:
        determinant = float(np.linalg.det(operation.M))
        if determinant > 0 and not np.allclose(operation.M, np.eye(2)):
            system = operation.M - np.eye(2)
            if abs(np.linalg.det(system)) > 1e-9:
                order, power = 1, operation.M.copy()
                while order < 12 and not np.allclose(power, np.eye(2), atol=1e-8):
                    power = power @ operation.M; order += 1
                for shift in product(range(-2, 3), repeat=2):
                    center = np.linalg.solve(system, np.asarray(shift, float) - operation.t)
                    center = np.mod(center, 1.0); key = tuple(np.round(center, 8))
                    current = rotations.get(key)
                    if current is None or order > current["order"]:
                        rotations[key] = {"frac": center.tolist(), "order": order, "operation": operation.name}
        elif determinant < 0:
            representatives = [operation.t + np.asarray(shift, float) for shift in product(range(-2, 3), repeat=2)]
            representative = min(representatives, key=lambda value: (
                float(np.linalg.norm((np.eye(2) + operation.M) @ value)), float(np.linalg.norm(value))))
            square_translation = (np.eye(2) + operation.M) @ representative
            reflection_translation = representative - .5 * square_translation
            target = glides if np.linalg.norm(square_translation) > 1e-8 else mirrors
            for segment in _fixed_line_segments(operation.M, reflection_translation):
                row = {"operation": operation.name, "segment_frac": segment}
                if not any(np.allclose(item["segment_frac"], segment) for item in target): target.append(row)
    return {"rotation_centers": list(rotations.values()), "mirror_lines": mirrors, "glide_lines": glides}


def atom_orbits(structure: Any, selection: dict[str, Any], operations: list[AffineOp2D], tolerance_A: float) -> list[dict[str, Any]]:
    remaining = set(selection["indices"]); result = []
    while remaining:
        representative = min(remaining)
        points = unique_orbit(structure[representative].frac_coords[:2], operations)
        members = []
        for index in sorted(remaining):
            if structure[index].specie.symbol != structure[representative].specie.symbol:
                continue
            if min(float(np.linalg.norm(periodic_xy_vector(structure.lattice, point, structure[index].frac_coords))) for point in points) <= tolerance_A:
                members.append(index)
        remaining.difference_update(members)
        result.append({"orbit_id": len(result) + 1, "representative_index_1based": representative + 1,
                       "element": structure[representative].specie.symbol,
                       "member_indices_1based": [i + 1 for i in members], "multiplicity": len(members),
                       "representative_frac": np.asarray(structure[representative].frac_coords).tolist(),
                       "orbit_frac_2d": points, "stabilizer_order": len(operations) // max(1, len(points))})
    return result


def fixed_spacing_points(lattice: Any, polygon: Any, spacing_A: float, include_boundary: bool) -> list[list[float]]:
    if spacing_A <= 0:
        raise ValueError("site_spacing must be positive.")
    points = np.asarray(polygon, float)
    lo, hi = points.min(axis=0), points.max(axis=0)
    lengths = [np.linalg.norm(lattice.matrix[i]) for i in range(2)]
    nu, nv = max(1, int(np.ceil(lengths[0] * (hi[0] - lo[0]) / spacing_A))), max(1, int(np.ceil(lengths[1] * (hi[1] - lo[1]) / spacing_A)))
    candidates = []
    for i in range(nu + 1):
        for j in range(nv + 1):
            value = [lo[0] + (hi[0] - lo[0]) * (i + .5) / (nu + 1), lo[1] + (hi[1] - lo[1]) * (j + .5) / (nv + 1)]
            if point_in_polygon(value, polygon, include_boundary):
                candidates.append(value)
    return candidates


def fixed_spacing_special_points(lattice: Any, polygon: Any, operations: list[AffineOp2D],
                                 spacing_A: float) -> list[dict[str, Any]]:
    """Return a finite set of symmetry-special points inside an ASU.

    ``fixed_spacing_points`` deliberately samples only the ASU interior.  This
    companion adds vertices, rotation centres, and points sampled on mirror or
    glide segments.  Orbit multiplicity is evaluated by the caller, so this
    routine is independent of wallpaper-group naming conventions.
    """

    if spacing_A <= 0:
        raise ValueError("spacing_A must be positive.")
    polygon_array = np.asarray(polygon, dtype=float)
    raw: list[tuple[np.ndarray, str]] = []
    for point in polygon_array:
        raw.append((np.asarray(point, dtype=float), "asu_boundary"))
    elements = symmetry_elements(operations)
    for row in elements["rotation_centers"]:
        point = np.asarray(row["frac"], dtype=float)
        if point_in_polygon(point, polygon, include_boundary=True):
            raw.append((point, "rotation_center"))
    for family, label in (("mirror_lines", "mirror_line"), ("glide_lines", "glide_line")):
        for row in elements[family]:
            start, end = (np.asarray(value, dtype=float) for value in row["segment_frac"])
            length = float(np.linalg.norm(lattice.get_cartesian_coords([*(end - start), 0.0])))
            count = max(1, int(ceil(length / float(spacing_A))))
            for index in range(count + 1):
                point = start + (end - start) * index / count
                if point_in_polygon(point, polygon, include_boundary=True):
                    raw.append((point, label))
    priority = {"rotation_center": 0, "mirror_line": 1, "glide_line": 2, "asu_boundary": 3}
    unique: list[dict[str, Any]] = []
    tolerance = max(1.0e-7, min(0.05, float(spacing_A) * 0.02))
    for point, classification in sorted(raw, key=lambda item: (priority[item[1]], *item[0])):
        wrapped = np.mod(point, 1.0)
        existing = next((row for row in unique if np.linalg.norm(
            periodic_xy_vector(lattice, wrapped, row["frac_coord"])
        ) <= tolerance), None)
        if existing is None:
            unique.append({"frac_coord": wrapped.tolist(), "position_class": classification})
        elif priority[classification] < priority[str(existing["position_class"])]:
            existing["position_class"] = classification
    return unique
