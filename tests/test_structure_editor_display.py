from itertools import combinations
import unittest

from ase.build import bulk, fcc111
import numpy as np
from scipy.spatial import ConvexHull

from surface_workflow.web.editor_backend.crystal import analyze_cells, brillouin_zone
from surface_workflow.web.editor_backend.display_geometry import display_scene


class DisplayGeometryTests(unittest.TestCase):
    def test_closed_fcc_cell_is_display_only(self):
        atoms = bulk('Ag', 'fcc', a=4.09, cubic=True)
        for repeat, count in (([1,1,1],14),([2,1,1],23)):
            scene = display_scene(atoms.copy(), list('abcd'), dict(boundary='faces', frameOrigin='input',
                                  repeat=repeat), [True]*3, 'Ag')
            self.assertEqual(scene['baseCount'], 4)
            self.assertEqual(len(scene['atoms']), count)
            self.assertEqual({a['uid'] for a in scene['atoms']}, set('abcd'))
            self.assertEqual(scene['ghostCount'], count - 4 * repeat[0])
            positions = np.array([a['pos'] for a in scene['atoms']])
            expected = {(i,j) for i,j in combinations(range(count),2)
                        if .4 <= np.linalg.norm(positions[i]-positions[j]) < 3.2}
            found = {tuple(sorted((edge['i'],edge['j']))) for edge in scene['edges']}
            self.assertEqual(found, expected)
            self.assertEqual(len(found),len(scene['edges']))

    def test_bcc_supercell_draws_each_interior_contact_once(self):
        for repeat, count, bonds in (([3, 3, 2], 18, 37), ([3, 3, 3], 27, 62)):
            atoms = bulk('Cu', 'bcc', a=2.9)
            result = display_scene(atoms, ['a1'], {'mode': 'fixed', 'max': 2.7, 'repeat': repeat},
                                   [True, True, False], 'BCC')
            self.assertEqual(result['displayPbc'], [True, True, True])
            self.assertEqual((len(result['atoms']), result['displayCount'], result['ghostCount']), (count, count, 0))
            positions = np.array([a['pos'] for a in result['atoms']])
            expected = {(i, j) for i, j in combinations(range(count), 2)
                        if .4 <= np.linalg.norm(positions[j] - positions[i]) <= 2.7}
            actual = {tuple(sorted((edge['i'], edge['j']))) for edge in result['edges']}
            self.assertEqual(actual, expected)
            self.assertEqual(len(result['edges']), len(actual))
            self.assertEqual(len(actual), bonds)
            relative = positions @ np.linalg.inv(atoms.cell) - result['frameOrigin']
            np.testing.assert_allclose(relative.min(axis=0), [.5]*3, atol=1e-8)
            np.testing.assert_allclose(relative.max(axis=0), np.array(repeat)-.5, atol=1e-8)

    def test_primitive_images_cutoff_and_slab_vacuum(self):
        def primitive(**options):
            return display_scene(bulk('Cu','bcc',a=2.9), ['a1'], {'mode': 'fixed', **options},
                                 [True, True, False], 'BCC')
        scene = primitive(max=2.7)
        self.assertEqual((scene['edges'], scene['boundaryBonds'], scene['ghostCount']), ([], [], 0))
        scene = primitive(max=2.7, boundary='auto')
        self.assertEqual((len(scene['atoms']), scene['ghostCount'], len(scene['boundaryBonds'])), (1, 0, 8))
        self.assertEqual(scene['edges'], [])
        endpoint = {tuple(np.round(bond['end'], 8)) for bond in scene['boundaryBonds']}
        self.assertEqual(len(endpoint), 8)
        for bond in scene['boundaryBonds']:
            self.assertEqual((bond['i'], bond['element']), (0, 'Cu'))
            self.assertEqual(bond['endId'], 0)
            self.assertAlmostEqual(np.linalg.norm(bond['end']), bond['distance'])
        scene = primitive(max=2.7, boundary='images')
        self.assertEqual((scene['displayCount'], scene['ghostCount'], len(scene['edges'])), (1, 8, 8))
        self.assertEqual(endpoint, {tuple(np.round(a['pos'], 8)) for a in scene['atoms'] if a['ghost']})
        images = {tuple(a['shift']) for a in scene['atoms'] if a['ghost']}
        self.assertEqual(images, {tuple(-x for x in shift) for shift in images})
        self.assertEqual(primitive(max=2.4, boundary='bonds')['boundaryBonds'], [])
        self.assertEqual(primitive(max=2.7, boundary='inside')['boundaryBonds'], [])
        repeated = primitive(max=2.7, boundary='bonds', repeat=[3, 3, 2])
        self.assertEqual((len(repeated['atoms']), repeated['ghostCount'], len(repeated['edges'])), (18, 0, 37))
        self.assertEqual(len(repeated['boundaryBonds']), 70)
        self.assertEqual(primitive(max=2.7, frameOrigin='input')['frameOrigin'], [0, 0, 0])
        slab = fcc111('Cu', (2, 2, 3), vacuum=10)
        scene = display_scene(slab, list(range(len(slab))), {'repeat': [2, 2, 2]}, [True, True, False], 'slab')
        self.assertEqual(scene['displayPbc'], [True, True, False])
        self.assertEqual(scene['vacuumAxis'], 'c')
        self.assertTrue(all(edge['shift'][2] == 0 for edge in scene['edges']))
        scene = display_scene(slab, list(range(len(slab))), {'periodicMode': 'all'}, [True, True, True], 'slab')
        self.assertEqual(scene['displayPbc'], [True, True, True])
        self.assertEqual(scene['vacuumAxis'], 'c')
        thinner = fcc111('Cu', (2, 2, 3), vacuum=3)
        scene = display_scene(thinner, list(range(len(thinner))), {}, [True, True, False], 'slab')
        self.assertEqual(scene['vacuumAxis'], 'c')

    def test_surface_zone_depends_only_on_in_plane_vectors(self):
        cell = fcc111('Cu', (2, 2, 3), vacuum=10).cell.array
        tilted = cell.copy()
        tilted[2] = cell[2] * 2 + cell[0] / 3
        self.assertEqual(brillouin_zone(cell, 2), brillouin_zone(tilted, 2))

    def test_equivalent_bases_use_lattice_not_just_volume_or_orientation(self):
        bcc = bulk('Cu', 'bcc', a=2.9)
        sheared = bcc.copy()
        sheared.set_cell([[1, 1, 0], [0, 1, 0], [0, 0, 1]] @ np.asarray(bcc.cell))
        for structure in (bcc, sheared):
            info, _ = analyze_cells(structure)
            self.assertEqual(info['equivalent_bases'], [['input', 'primitive']])
        info, _ = analyze_cells(bulk('Cu', 'bcc', a=2.9, cubic=True))
        self.assertEqual(info['equivalent_bases'], [['input', 'conventional']])
        info, _ = analyze_cells(bcc.repeat((2, 1, 1)))
        self.assertEqual(info['multiplicity'], info['conventional_multiplicity'])
        self.assertEqual(info['equivalent_bases'], [])
        info, _ = analyze_cells(bulk('Cu', 'sc', a=2.9))
        self.assertEqual(info['equivalent_bases'],
                         [['input', 'primitive'], ['input', 'conventional'], ['primitive', 'conventional']])

    def test_special_points_bcc_sheared_input_and_hexagonal_surface(self):
        cell = bulk('Cu', 'bcc', a=2.9).cell[:]
        transform = np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]])
        for basis in [cell, transform @ cell]:
            zone = brillouin_zone(basis, 3)
            self.assertEqual(zone['bravais'], 'BCC')
            points = {p['label']: p['position'] for p in zone['special_points']}
            self.assertEqual(set(points), {'Γ', 'H', 'P', 'N'})
            for label, relative in [('H', 1), ('P', np.sqrt(3)/2), ('N', 1/np.sqrt(2))]:
                self.assertAlmostEqual(np.linalg.norm(points[label]), relative*2*np.pi/2.9)
            hull = ConvexHull(zone['vertices'])
            for label, point in points.items():
                residual = np.max(hull.equations[:, :-1] @ point + hull.equations[:, -1])
                if label != 'Γ':
                    self.assertAlmostEqual(residual, 0)
        fcc = bulk('Cu', 'fcc', a=3.6).cell[:]
        surface = brillouin_zone(fcc, 2)
        self.assertEqual(surface['bravais'], 'HEX2D')
        points = {p['label']: p['position'] for p in surface['special_points']}
        self.assertEqual(set(points), {'Γ', 'M', 'K'})
        normal = np.cross(fcc[0], fcc[1])
        np.testing.assert_allclose(np.array(list(points.values())) @ normal, 0, atol=1e-8)
        vertices = np.asarray(surface['vertices'])
        midpoints = np.array([(vertices[i] + vertices[j]) / 2 for i, j in surface['edges']])
        self.assertLess(np.min(np.linalg.norm(vertices - points['K'], axis=1)), 1e-8)
        self.assertLess(np.min(np.linalg.norm(midpoints - points['M'], axis=1)), 1e-8)
