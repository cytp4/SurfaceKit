"""Output-only local-slip top views, using the triangle-channel plot conventions.

Coordinates, provenance and occupancy are never modified. In contrast to the
empty-channel workflow, reconstructed seams are NOT labelled as empty bands.
"""
from itertools import product
from pathlib import Path

import numpy as np


def project_registry_top_layer(structure, provenance, center=None):
    """Choose metric-nearest periodic images, not fractional-axis rounding."""
    from ase.geometry import find_mic

    matrix = np.asarray(structure.lattice.matrix)
    normal = np.cross(matrix[0], matrix[1])
    normal /= np.linalg.norm(normal)
    xaxis = matrix[0] / np.linalg.norm(matrix[0])
    basis = np.array([xaxis, np.cross(normal, xaxis)])
    labels = np.asarray(provenance)
    ids = np.flatnonzero(labels != "deeper_layer")
    shifted = np.isin(labels[ids], ["shifted_interior", "boundary_shifted_side"])
    coordinates = np.asarray(structure.cart_coords)[ids]
    if center is None:
        selected = coordinates[shifted] if shifted.any() else coordinates
        delta = find_mic(selected - selected[0], matrix, pbc=(True, True, False))[0]
        center = selected[0] + delta.mean(axis=0)
    vectors = find_mic(coordinates - np.asarray(center), matrix, pbc=(True, True, False))[0]
    return ids, vectors @ basis.T, shifted, basis


def triangle_outline(points):
    """Actual ideal-triangle corners; no compression or registry shift applied."""
    centroid = points.mean(axis=0)
    corners = points[np.argsort(np.linalg.norm(points - centroid, axis=1))[-3:]]
    angles = np.arctan2(*(corners - centroid)[:, ::-1].T)
    return corners[np.argsort(angles)]


def write_registry_top_views(structure, provenance, directory, *, delta_n=0,
                             center=None, outline_triangle=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon

    directory = Path(directory)
    matrix = np.asarray(structure.lattice.matrix)
    labels = np.asarray(provenance)
    ids, points, shifted, basis = project_registry_top_layer(structure, provenance, center)
    region = labels[ids]
    groups = [
        (shifted, "#e5a22a", "o", "Shifted domain (including perimeter)"),
        (np.isin(region, ["unshifted_interior", "boundary_unshifted_side"]),
         "#3885ab", "o", "Unshifted domain"),
        (np.array(["boundary" in label for label in region]) & ~shifted
         & (region != "boundary_unshifted_side") & ~np.char.startswith(region, "added"),
         "#309b46", "s", "Reconstructed seam"),
        (np.char.startswith(region, "added"), "#ad3983", "D", "Added seam atoms"),
    ]
    hull = None
    if outline_triangle and shifted.sum() >= 3:
        domain = points[shifted]
        hull = triangle_outline(domain)
    paths = {}
    for periodic, name in ((False, "top_view"), (True, "periodic_top_view")):
        fig, ax = plt.subplots(figsize=(8, 8), layout="constrained")
        try:
            # Same 3x3 image tiling, marker palette and equal-Angstrom axes as
            # write_flexible_artifacts; the zoom is a viewport, not a new cell.
            for ia, ib in product((-1, 0, 1), repeat=2):
                shift = (ia * matrix[0] + ib * matrix[1]) @ basis.T
                for mask, color, marker, label in groups:
                    if mask.any():
                        xy = points[mask] + shift
                        ax.scatter(*xy.T, color=color, marker=marker, s=28,
                                   label=label if (ia, ib) == (0, 0) else None, zorder=3)
                if hull is not None:
                    ax.add_patch(Polygon(hull + shift, fill=False, edgecolor="#e5a22a", lw=1))
            extent = (1.05 if periodic else .65) * max(np.linalg.norm(matrix[0]), np.linalg.norm(matrix[1]))
            ax.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal",
                   xlabel="x (angstrom)", ylabel="y (angstrom)",
                   title=f"Registry-slip top layer; reconstructed seam (not an empty band)\n"
                         f"N(top)={len(ids)}; delta N={delta_n:+d}")
            ax.legend(loc="upper right", fontsize=7)
            path = directory / (name + ".png")
            fig.savefig(path, dpi=150)
            paths[name + "_PNG"] = str(path)
        finally:
            plt.close(fig)
    return paths
