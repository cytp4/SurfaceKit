"""Translational cell analysis and reciprocal Wigner–Seitz geometry."""
from collections import Counter
from itertools import combinations, product

import numpy as np
from ase import Atoms
from ase.cell import Cell
from ase.geometry import minkowski_reduce
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError

SYMPREC = 0.01  # Angstrom


def _same_translation_lattice(a, b):
    """Two bases give the same periodic lattice only under an integer unimodular change."""
    transform = np.rint(np.linalg.solve(np.asarray(b).T, np.asarray(a).T).T)
    return (abs(round(np.linalg.det(transform))) == 1
            and np.all(np.linalg.norm(a - transform @ b, axis=1) <= 1e-6))


def analyze_cells(atoms):
    """Return public cell metadata and species-resolved standardized structures."""
    import spglib

    cell = np.asarray(atoms.cell)
    result = {'input_cell': cell.tolist(), 'primitive_cell': None,
              'input_atoms': len(atoms), 'primitive_atoms': None,
              'conventional_cell': None, 'conventional_atoms': None,
              'conventional_multiplicity': None, 'multiplicity': None, 'symprec': SYMPREC,
              'equivalent_bases': []}
    structures = {}
    if len(atoms) == 0:
        return result, structures
    source = (cell, atoms.get_scaled_positions(), atoms.numbers)

    def standardize(primitive):
        try:
            geometry = spglib.standardize_cell(source, to_primitive=primitive, no_idealize=True, symprec=SYMPREC)
        except spglib.SpglibError:
            return None
        if geometry is None or not len(geometry[2]):
            return None
        lattice, fractional, species = geometry
        converted = Atoms(numbers=species, cell=lattice, scaled_positions=fractional, pbc=True)
        return converted[np.argsort(converted.get_chemical_symbols(), kind='stable')]

    def multiplicity(structure, primitive):
        count, remainder = divmod(len(structure), len(primitive))
        composition = Counter(primitive.numbers)
        if (not remainder and Counter(structure.numbers) == {z: n*count for z, n in composition.items()}
                and np.isclose(structure.cell.volume / primitive.cell.volume, count, atol=1e-3)):
            return count
        return None

    primitive = standardize(True)
    if primitive is not None and (ratio := multiplicity(atoms, primitive)):
        structures['primitive'] = primitive
        result.update(primitive_cell=primitive.cell.tolist(), primitive_atoms=len(primitive), multiplicity=ratio)
        conventional = standardize(False)
        if conventional is not None and (ratio := multiplicity(conventional, primitive)):
            structures['conventional'] = conventional
            result.update(conventional_cell=conventional.cell.tolist(), conventional_atoms=len(conventional),
                          conventional_multiplicity=ratio)
        bases = {'input': cell, **{key: np.asarray(value.cell) for key, value in structures.items()}}
        result['equivalent_bases'] = [[left, right] for left, right in combinations(bases, 2)
                                      if _same_translation_lattice(bases[left], bases[right])]
    return result, structures


def _zone_special_points(cell, dimension, embedding, reduced, planes):
    """ASE Bravais points in the displayed Cartesian reciprocal coordinate frame."""
    lattice = Cell(cell.copy())
    pbc = [True, True, dimension == 3]
    points = [{'label': 'Γ', 'position': [0.0, 0.0, 0.0]}]
    try:
        name = lattice.get_bravais_lattice(pbc=pbc).name
        path = lattice.bandpath(npoints=0, pbc=pbc)
    except (ValueError, KeyError, np.linalg.LinAlgError, RuntimeError):
        return None, points
    # ASE transforms the fractional labels to the input basis, while path.cell
    # can still be oriented differently from the requested Cartesian cell.
    input_reciprocal = 2 * np.pi * lattice.uncomplete(pbc).reciprocal() @ embedding
    coefficients = np.asarray(list(product((-1, 0, 1), repeat=dimension)))
    for label, fractional in path.special_points.items():
        if label == 'G':
            continue
        coordinate = np.asarray(fractional) @ input_reciprocal
        tolerance = 1e-8 * max(1.0, np.linalg.norm(reduced))
        if np.any(planes[:, :-1] @ coordinate + planes[:, -1] > tolerance):
            center = np.rint(np.linalg.solve(reduced.T, coordinate))
            images = coordinate - (coefficients + center) @ reduced
            coordinate = images[np.argmin(np.linalg.norm(images, axis=1))]
        if np.all(planes[:, :-1] @ coordinate + planes[:, -1] <= tolerance):
            points.append({'label': label, 'position': (coordinate @ embedding.T).tolist()})
    return name, points


def brillouin_zone(cell, dimension):
    cell = np.asarray(cell, dtype=float)
    if dimension == 2:
        # The surface reciprocal lattice is in span(a,b), even if c is tilted.
        embedding, _ = np.linalg.qr(cell[:2].T, mode='reduced')
        reciprocal = 2 * np.pi * np.linalg.inv(cell[:2] @ embedding).T
        lattice = np.eye(3)
        lattice[:2, :2] = reciprocal
        reduced, _ = minkowski_reduce(lattice, pbc=[True, True, False])
        reduced = reduced[:2, :2]
    else:
        embedding = np.eye(3)
        reciprocal = 2 * np.pi * np.linalg.inv(cell).T
        reduced, _ = minkowski_reduce(reciprocal)

    # In the reduced basis, all Voronoi-relevant vectors are in this stencil.
    coefficients = np.asarray(list(product((-1, 0, 1), repeat=dimension)))
    neighbors = coefficients[np.any(coefficients, axis=1)] @ reduced
    lengths = np.linalg.norm(neighbors, axis=1)
    planes = np.column_stack((neighbors / lengths[:, None], -lengths / 2))
    try:
        vertices = HalfspaceIntersection(planes, np.zeros(dimension)).intersections
        hull = ConvexHull(vertices)
    except QhullError as exc:
        raise ValueError('晶格数值条件不足，无法构造布里渊区') from exc

    if dimension == 2:
        polygon = hull.vertices.tolist()
        faces = [[polygon[0], polygon[i], polygon[i+1]] for i in range(1, len(polygon)-1)]
        edges = list(zip(polygon, polygon[1:] + polygon[:1]))
    else:
        faces = hull.simplices.tolist()
        edges = set()
        for i, face in enumerate(faces):
            for opposite, j in enumerate(hull.neighbors[i]):
                # Omit the triangulation diagonals within a planar face.
                if not np.allclose(hull.equations[i], hull.equations[j], atol=1e-9, rtol=0):
                    edges.add(tuple(sorted(v for k, v in enumerate(face) if k != opposite)))
        edges = sorted(edges)
    bravais, points = _zone_special_points(cell, dimension, embedding, reduced, planes)
    return {'dimension': dimension, 'vertices': (vertices @ embedding.T).tolist(),
            'triangles': faces, 'edges': edges, 'reciprocal_vectors': (reciprocal @ embedding.T).tolist(),
            'bravais': bravais, 'special_points': points, 'point_convention': 'ASE / AFLOW',
            'measure': float(hull.volume)}
