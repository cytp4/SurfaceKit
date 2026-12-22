"""Post-search C3 seam occupancy selection. Never changes candidate geometry."""
from collections import Counter
from dataclasses import replace
import re

import numpy as np

from .surface_slip_plots import project_registry_top_layer, triangle_outline


def seam_occupancy(candidate, analysis):
    if not candidate.geometry_metrics.get("exact_triangle_complete"):
        raise ValueError("Per-band filtering requires an exact C3 triangle candidate.")
    ids, points, shifted, _ = project_registry_top_layer(
        candidate.structure, candidate.provenance,
        analysis["c3_center"]["center_cart_A"],
    )
    vertices = triangle_outline(points[shifted])
    groups = [[], [], []]
    # The C3 constructor explicitly labels ALL transition/connector atoms,
    # including reused source orbits, as added_cross_boundary. Do not use the
    # generic added_indices list: it also contains the ideal shifted triangle.
    for index, point in zip(ids, points):
        if candidate.provenance[index] != "added_cross_boundary":
            continue
        distances, tangents = [], []
        for a, b in zip(vertices, np.roll(vertices, -1, axis=0)):
            edge = b - a
            t = float((point - a) @ edge / (edge @ edge))
            distances.append(float(np.linalg.norm(point - (a + np.clip(t, 0, 1) * edge))))
            tangents.append(t - .5)
        nearest = [i for i, d in enumerate(distances) if d <= min(distances) + 1e-7]
        # Half-open corner assignment follows oriented edges, hence commutes
        # with C3 rotation and never double-counts a vertex-neighbour atom.
        side = max(nearest, key=lambda i: tangents[i])
        groups[side].append(int(index) + 1)
    counts = [len(g) for g in groups]
    if len(set(counts)) != 1:
        raise ValueError(f"C3 seam occupancy differs between sides: {counts}")
    return {"atoms_per_band": counts[0], "band_counts": counts,
            "band_output_indices_1based": groups,
            "definition": "active seam only; excludes ideal shifted perimeter and unshifted core; corners counted once"}


def filter_seam_candidates(ensemble, requested=None):
    audited = []
    for candidate in ensemble.candidates:
        audit = seam_occupancy(candidate, ensemble.analysis)
        audited.append(replace(candidate, geometry_metrics={**candidate.geometry_metrics,
                                                           "seam_output_occupancy": audit}))
    available = Counter(c.geometry_metrics["seam_output_occupancy"]["atoms_per_band"] for c in audited)
    selected = None if requested is None else sorted(set(requested))
    if selected is not None:
        if not selected or any(not isinstance(n, int) or isinstance(n, bool) or n < 0 for n in selected):
            raise ValueError("Seam atom counts must be nonnegative integers.")
    kept = [c for c in audited if selected is None or c.geometry_metrics["seam_output_occupancy"]["atoms_per_band"] in selected]
    if not kept:
        raise ValueError(f"No candidates match. Available atoms per band: {sorted(available)}")
    report = {"requested_counts": selected, "available_counts": sorted(available),
              "candidates_by_count": dict(sorted(available.items())),
              "searched_candidate_count": len(audited), "selected_candidate_count": len(kept),
              "unavailable_requested_counts": sorted(set(selected or []) - set(available))}
    return replace(ensemble, candidates=kept), report


def parse_seam_counts(text, available):
    """An inclusive range/list is intersected with actual available counts."""
    text = text.strip().lower()
    if text == "all":
        return None
    tokens = text.replace(",", " ").split()
    if not tokens:
        raise ValueError("Enter all, a count, or an inclusive range such as 0-3.")
    selected = set()
    for token in tokens:
        match = re.fullmatch(r"(\d+)(?:[-:](\d+))?", token)
        if not match:
            raise ValueError("Use nonnegative counts, lists (0 1 3), or ranges (0-3).")
        low, high = int(match[1]), int(match[2] or match[1])
        if low > high:
            raise ValueError("Range minimum must not exceed maximum.")
        selected.update(n for n in available if low <= n <= high)
    if not selected:
        raise ValueError(f"No candidates match. Available atoms per band: {list(available)}")
    return sorted(selected)
