"""04 local-slip rendering and post-search output filter regressions only."""
import contextlib
from dataclasses import replace
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from pymatgen.io.vasp import Poscar
from scipy.spatial import ConvexHull

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.surface_slip import (
    surface_c3_triangle_boundary_candidates, generate_surface_registry_boundary_ensemble,
)
from surface_workflow.workflows.surface_slip_output import (
    seam_occupancy, filter_seam_candidates, parse_seam_counts,
)
from surface_workflow.workflows.surface_slip_plots import project_registry_top_layer, triangle_outline


class LocalSlipOutputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = Path(__file__).resolve().parents[1] / '0921-test/POSCAR'
        cls.slab = Poscar.from_file(cls.source, check_for_potcar=False).structure
        cls.ensemble = surface_c3_triangle_boundary_candidates(
            cls.slab, center_atom=92, size=9, orientation='up',
            delta_n_range=(-30, 6), height_mode='planar', candidates_per_delta=2,
        )

    def test_n9_uncompressed_triangle_periodic_outline(self):
        candidate = next(c for c in self.ensemble.candidates if c.delta_n == -10)
        center = self.ensemble.analysis['c3_center']['center_cart_A']
        ids, points, shifted, basis = project_registry_top_layer(candidate.structure, candidate.provenance, center)
        outline = triangle_outline(points[shifted])
        lengths = np.linalg.norm(outline - np.roll(outline, -1, axis=0), axis=1)
        np.testing.assert_allclose(lengths, 8 * self.ensemble.analysis['d_nn_A'], atol=1e-8)
        expected_area = np.sqrt(3) / 4 * lengths[0] ** 2
        self.assertAlmostEqual(ConvexHull(points[shifted]).volume, expected_area, places=7)
        # Reproduce the old defect: independent fractional rounding is NOT MIC.
        frac = candidate.structure.frac_coords[ids] - candidate.structure.lattice.get_fractional_coords(center)
        frac[:, :2] -= np.floor(frac[:, :2] + .5)
        old = (frac @ candidate.structure.lattice.matrix) @ basis.T
        self.assertGreater(ConvexHull(old[shifted]).volume, expected_area * 1.1)
        # A globally translated/wrapped cell gives exactly the same local shape.
        moved = candidate.structure.copy()
        shift = [.37, -.42, 0]
        moved.translate_sites(range(len(moved)), shift, frac_coords=True, to_unit_cell=True)
        new_center = np.asarray(center) + np.asarray(shift) @ moved.lattice.matrix
        _, translated, mask, _ = project_registry_top_layer(moved, candidate.provenance, new_center)
        np.testing.assert_allclose(np.sort(np.linalg.norm(translated[mask], axis=1)),
                                   np.sort(np.linalg.norm(points[shifted], axis=1)), atol=1e-8)

    def test_counts_exclude_ideal_perimeter_and_include_rebuilt_orbits(self):
        for candidate in self.ensemble.candidates:
            audit = seam_occupancy(candidate, self.ensemble.analysis)
            count = audit['atoms_per_band']
            self.assertEqual(audit['band_counts'], [count] * 3)
            indices = [i for group in audit['band_output_indices_1based'] for i in group]
            self.assertEqual(len(indices), len(set(indices)))
            self.assertEqual(set(indices), {i + 1 for i, label in enumerate(candidate.provenance)
                                            if label == 'added_cross_boundary'})
            self.assertEqual(count, candidate.geometry_metrics['occupied_seam_orbit_count'])
        zero = next(c for c in self.ensemble.candidates if c.delta_n == -10)
        self.assertEqual(seam_occupancy(zero, self.ensemble.analysis)['atoms_per_band'], 0)
        self.assertEqual(sum(l == 'boundary_shifted_side' for l in zero.provenance), 24)

    def test_filter_keeps_geometry_ids_and_original_ensemble(self):
        before = [c.as_dict() for c in self.ensemble.candidates]
        filtered, report = filter_seam_candidates(self.ensemble, [0, 1])
        self.assertLess(len(filtered.candidates), len(self.ensemble.candidates))
        for candidate in filtered.candidates:
            original = next(c for c in self.ensemble.candidates if c.candidate_id == candidate.candidate_id)
            self.assertIs(candidate.structure, original.structure)
            self.assertIn(candidate.geometry_metrics['seam_output_occupancy']['atoms_per_band'], [0, 1])
        self.assertEqual(before, [c.as_dict() for c in self.ensemble.candidates])
        all_, _ = filter_seam_candidates(self.ensemble)
        self.assertEqual(len(all_.candidates), len(before))
        with self.assertRaisesRegex(ValueError, 'Available atoms per band'):
            filter_seam_candidates(self.ensemble, [999])

    def test_n6_to_n9_up_down_height_families(self):
        for size in (6, 7, 8, 9):
            for orientation in ('up', 'down'):
                with self.subTest(size=size, orientation=orientation):
                    ensemble = surface_c3_triangle_boundary_candidates(
                        self.slab, center_atom=92, size=size, orientation=orientation,
                        delta_n_range=(-30, 18), height_mode='both', candidates_per_delta=2,
                    )
                    _, report = filter_seam_candidates(ensemble)
                    self.assertEqual(report['selected_candidate_count'], len(ensemble.candidates))
                    for candidate in ensemble.candidates:
                        audit = seam_occupancy(candidate, ensemble.analysis)
                        self.assertEqual(audit['atoms_per_band'], candidate.geometry_metrics['occupied_seam_orbit_count'])

    def test_count_parser_ranges_lists_and_invalid(self):
        available = [0, 1, 3, 5]
        self.assertIsNone(parse_seam_counts('all', available))
        self.assertEqual(parse_seam_counts('0-3', available), [0, 1, 3])
        self.assertEqual(parse_seam_counts('3, 0 3', available), [0, 3])
        self.assertEqual(parse_seam_counts('0:999999999999', available), available)
        for value in ('-1', '3-0', 'foo', '2', '999', '1.2'):
            with self.subTest(value=value), self.assertRaises(ValueError):
                parse_seam_counts(value, available)

    def test_menu_available_counts_retry_cancel_and_all(self):
        from surface_workflow.interface.menu import choose_surface_seam_output
        _, report = filter_seam_candidates(self.ensemble)
        with patch('surface_workflow.interface.menu.ask_text', side_effect=['999', '0']), \
             contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(choose_surface_seam_output(report), (True, [0]))
        self.assertIn('Available atoms per band', output.getvalue())
        self.assertIn('search is not repeated', output.getvalue())
        for text, result in [('q', (False, None)), ('all', (True, None))]:
            with patch('surface_workflow.interface.menu.ask_text', return_value=text), \
                 contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(choose_surface_seam_output(report), result)

    def test_selected_write_reuses_search_and_no_match_writes_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pots = root / 'pots/Au'
            pots.mkdir(parents=True)
            (pots / 'POTCAR').write_text('Au POTCAR\nENMAX = 250.0; ENMIN = 180.0\n')
            project = Project(root, WorkflowConfig(potcar_root=root / 'pots', dry_run=True))
            options = dict(center_atom=92, size=9, search_engine='c3_fast',
                           prepared_ensemble=self.ensemble, c3_delta_range=(-30, 6),
                           triangle_orientation='up', c3_height_mode='planar')
            with patch('surface_workflow.workflows.surface_slip.surface_c3_triangle_boundary_candidates',
                       side_effect=AssertionError('search repeated')):
                with self.assertRaisesRegex(ValueError, 'Available atoms per band'):
                    generate_surface_registry_boundary_ensemble(project, self.source,
                        seam_atoms_per_band=[999], **options)
                self.assertFalse((root / 'generated').exists())
                result = generate_surface_registry_boundary_ensemble(project, self.source,
                    seam_atoms_per_band=[0], **options)
            self.assertTrue(result['ensemble_dir'].endswith('_seam0'))
            expected = [c for c in self.ensemble.candidates
                        if seam_occupancy(c, self.ensemble.analysis)['atoms_per_band'] == 0]
            self.assertEqual(result['candidate_count'], len(expected))
            self.assertEqual(result['constrained_vasp_count'], len(expected))
            for row in result['rows']:
                self.assertEqual(row['seam_atoms_per_band'], 0)
                directory = Path(row['workdir'])
                for name in ('POSCAR', 'INCAR', 'KPOINTS', 'POTCAR', 'top_view.png', 'periodic_top_view.png'):
                    self.assertTrue((directory / name).is_file())
                self.assertFalse((directory / 'vasp.lsf').exists())
                meta = json.loads((directory / 'surface_slip_info.json').read_text())
                self.assertEqual(meta['parameters']['seam_atoms_per_band'], [0])
                actual = Poscar.from_file(directory / 'POSCAR', check_for_potcar=False)
                original = next(c for c in expected if c.candidate_id == directory.name)
                np.testing.assert_allclose(actual.structure.cart_coords, original.structure.cart_coords, atol=1e-10)
                self.assertEqual(int((directory / 'KPOINTS').read_text().splitlines()[3].split()[2]), 1)


if __name__ == '__main__':
    unittest.main()
