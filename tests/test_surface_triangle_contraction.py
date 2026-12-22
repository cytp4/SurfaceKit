from __future__ import annotations

import tempfile
import unittest
from functools import partial
from pathlib import Path
from unittest.mock import patch

import numpy as np

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.surface_slip import _c3_mapping, _c3_rotation, _top_neighbor_edges
from surface_workflow.workflows.surface_triangle_contraction import (
    _audit,
    _compatible_translations,
    _make_structure,
    generate_surface_c3_triangle_contraction,
    _legacy_triangle_contraction_candidates as surface_c3_triangle_contraction_candidates,
    surface_c3_triangle_contraction_candidates as _candidate_search,
)

redistributed_candidates = partial(_candidate_search, construction_mode='boundary_redistributed')


def make_slab(stacking: str = "fcc", lateral: int = 8):
    from pymatgen.core import Lattice, Structure

    a, b, c = (0.0, 0.0), (2.0 / 3.0, 1.0 / 3.0), (1.0 / 3.0, 2.0 / 3.0)
    sites = [a, b, c, a, b, c] if stacking == "fcc" else [a, b, a, b, a, b]
    structure = Structure(
        Lattice.hexagonal(3.2, 30.0), ["Cu" if stacking == "fcc" else "Mg"] * 6,
        [[sites[index][0], sites[index][1], 0.15 + 0.08 * index] for index in range(6)],
    )
    structure.make_supercell([[lateral, 0, 0], [0, lateral, 0], [0, 0, 1]])
    return structure


def center_index(structure, analysis):
    return min(
        analysis["top_indices_1based"],
        key=lambda index: sum(abs(float(value) - 0.5) for value in structure[index - 1].frac_coords[:2]),
    )


class SurfaceTriangleContractionTests(unittest.TestCase):
    def test_two_strict_periodic_translations(self):
        structure = make_slab()
        vectors = _compatible_translations(structure)
        self.assertEqual(len(vectors), 2)
        rotation = _c3_rotation(structure)
        basis = np.asarray(structure.lattice.matrix[:2]).T
        for vector in vectors:
            self.assertGreater(np.linalg.norm(vector), 0.1)
            coefficients = np.linalg.lstsq(basis, rotation @ vector - vector, rcond=None)[0]
            np.testing.assert_allclose(coefficients, np.rint(coefficients), atol=1e-8)

    def test_fcc_hcp_top_only_uniform_core_and_exact_c3(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface

        for stacking in ("fcc", "hcp"):
            with self.subTest(stacking=stacking):
                structure = make_slab(stacking)
                analysis = analyze_close_packed_surface(structure)
                center = center_index(structure, analysis)
                events = []
                ensemble = surface_c3_triangle_contraction_candidates(
                    structure, center_atom=center, edge_atom_count=4,
                    compression_fractions=(0.02,), max_vertex_edit_atoms=0,
                    progress_callback=events.append,
                )
                self.assertEqual(ensemble.parameters["outer_edge_atom_count"], 7)
                self.assertEqual(len(ensemble.parameters["inner_indices_1based"]), 10)
                self.assertEqual(len(ensemble.provisional) + len(ensemble.accepted), 2)
                self.assertEqual(events[0]["stage"], "preflight")
                top = {index - 1 for index in analysis["top_indices_1based"]}
                for item in ensemble.accepted + ensemble.provisional:
                    self.assertEqual(item.delta_n, 0)
                    np.testing.assert_allclose(item.structure.lattice.matrix, structure.lattice.matrix, atol=0)
                    for index in range(len(structure)):
                        if index not in top:
                            np.testing.assert_allclose(item.structure[index].frac_coords,
                                                       structure[index].frac_coords, atol=1e-12)
                    self.assertAlmostEqual(item.metrics["internal_bond_ratios"]["inner"]["minimum"], 0.98, places=6)
                    self.assertAlmostEqual(item.metrics["internal_bond_ratios"]["inner"]["maximum"], 0.98, places=6)
                    self.assertLess(item.metrics["final_C3_residual_A"], 1e-6)

    def test_au_fixture_n8_both_orientations_report_true_short_contact(self):
        from pymatgen.io.vasp import Poscar

        fixture = Path(__file__).resolve().parents[1] / "0921-test" / "POSCAR"
        structure = Poscar.from_file(str(fixture)).structure
        for orientation in ("up", "down"):
            with self.subTest(orientation=orientation):
                ensemble = surface_c3_triangle_contraction_candidates(
                    structure, center_atom=92, edge_atom_count=8,
                    orientation=orientation, compression_fractions=(0.02,),
                    max_vertex_edit_atoms=0,
                )
                self.assertEqual(ensemble.parameters["outer_edge_atom_count"], 11)
                self.assertEqual(len(ensemble.accepted), 0)
                self.assertEqual(len(ensemble.provisional), 2)
                for item in ensemble.provisional:
                    self.assertLess(item.metrics["minimum_top_top_A"], item.metrics["top_top_hard_floor_A"])
                    self.assertTrue(any("top_short_contact" in message for message in item.metrics["validation_errors"]))
                    self.assertLess(item.metrics["final_C3_residual_A"], 1e-6)

    def test_compression_bounds_and_incompatible_lattice(self):
        structure = make_slab()
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface

        center = center_index(structure, analyze_close_packed_surface(structure))
        for value in (-0.01, 0.31):
            with self.assertRaisesRegex(ValueError, "compression_fractions"):
                surface_c3_triangle_contraction_candidates(
                    structure, center_atom=center, edge_atom_count=4,
                    compression_fractions=(value,),
                )
        maximum_request = surface_c3_triangle_contraction_candidates(
            structure, center_atom=center, edge_atom_count=4,
            compression_fractions=(0.30,), max_vertex_edit_atoms=0,
        )
        self.assertEqual(maximum_request.parameters["compression_fractions"], [0.30])
        self.assertFalse(maximum_request.accepted)
        self.assertTrue(any(
            "top_short_contact" in error for item in maximum_request.provisional
            for error in item.metrics["validation_errors"]
        ))
        altered = structure.copy()
        altered.make_supercell([[2, 0, 0], [0, 1, 0], [0, 0, 1]])
        altered_center = center_index(altered, analyze_close_packed_surface(altered))
        with self.assertRaisesRegex(ValueError, "120-degree rotation"):
            surface_c3_triangle_contraction_candidates(
                altered, center_atom=altered_center, edge_atom_count=4,
                compression_fractions=(0.02,),
            )

    def test_second_layer_short_contact_is_hard_failure(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface

        source = make_slab()
        analysis = analyze_close_packed_surface(source)
        center = center_index(source, analysis)
        ensemble = surface_c3_triangle_contraction_candidates(
            source, center_atom=center, edge_atom_count=4,
            compression_fractions=(0.02,), max_vertex_edit_atoms=0,
        )
        item = ensemble.provisional[0]
        moved = item.structure.copy()
        top_source = [index - 1 for index in analysis["top_indices_1based"]]
        second_source = [index - 1 for index in analysis["second_indices_1based"]]
        first_top = item.original_to_output_index_1based[str(top_source[0] + 1)] - 1
        moved.translate_sites([first_top], [0, 0, -2.0], frac_coords=False)
        core = {index - 1 for index in ensemble.parameters["inner_indices_1based"]}
        outer = {index - 1 for index in ensemble.parameters["outer_frame_indices_1based"]}
        metrics = _audit(
            source, moved, top_source, second_source, core, outer,
            item.original_to_output_index_1based,
            np.array(ensemble.parameters["center_cart_A"]),
            analysis["d_nn_A"], _top_neighbor_edges(source, top_source, analysis["d_nn_A"]),
            source.get_distance(top_source[0], second_source[0]), 0.98,
        )
        self.assertTrue(any("top_second_short_contact" in error for error in metrics["validation_errors"]))

    def test_periodic_seam_long_connection_is_hard_failure(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface, _distance_matrix_2d_pbc
        import surface_workflow.workflows.surface_triangle_contraction as module

        source = make_slab()
        analysis = analyze_close_packed_surface(source)
        center = center_index(source, analysis)
        ensemble = surface_c3_triangle_contraction_candidates(
            source, center_atom=center, edge_atom_count=4,
            compression_fractions=(0.0,), max_vertex_edit_atoms=0,
        )
        top = [index - 1 for index in analysis["top_indices_1based"]]
        second = [index - 1 for index in analysis["second_indices_1based"]]
        old_second = float(np.min(_distance_matrix_2d_pbc(
            source, [source[index].coords for index in top],
            [source[index].coords for index in second],
        )))
        with patch.object(module, "_periodic_boundary_topology_metrics", return_value={
            "boundary_max_void_radius_ratio": 0.5,
            "boundary_delaunay_max_edge_ratio": 1.5,
            "undercoordinated_boundary_count": 0,
        }):
            metrics = _audit(
                source, source, top, second,
                {index - 1 for index in ensemble.parameters["inner_indices_1based"]},
                {index - 1 for index in ensemble.parameters["outer_frame_indices_1based"]},
                {str(index + 1): index + 1 for index in range(len(source))},
                np.array(ensemble.parameters["center_cart_A"]),
                analysis["d_nn_A"], _top_neighbor_edges(source, top, analysis["d_nn_A"]),
                old_second, 1.0,
            )
        self.assertTrue(any("periodic_seam_long_connection" in error
                            for error in metrics["validation_errors"]))

    def test_complete_vertex_orbit_deletion_search(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface
        import surface_workflow.workflows.surface_triangle_contraction as module

        source = make_slab()
        analysis = analyze_close_packed_surface(source)
        center = center_index(source, analysis)
        probe = surface_c3_triangle_contraction_candidates(
            source, center_atom=center, edge_atom_count=4,
            compression_fractions=(0.02,), max_vertex_edit_atoms=0,
        )
        orbit = probe.parameters["eligible_vertex_delete_orbits_1based"][0]
        real_audit = module._audit
        calls = [0]

        def forced_first_collision(*args, **kwargs):
            metrics = real_audit(*args, **kwargs)
            calls[0] += 1
            if calls[0] == 1:
                metrics["short_pairs_output_indices_1based"] = [[orbit[0], orbit[1], 0.1]]
            return metrics

        with patch.object(module, "_audit", side_effect=forced_first_collision):
            ensemble = surface_c3_triangle_contraction_candidates(
                source, center_atom=center, edge_atom_count=4,
                compression_fractions=(0.02,), translation_branch=1,
                max_vertex_edit_atoms=3, max_composition_trials=1,
            )
        self.assertEqual(ensemble.parameters["trial_counts"]["composition"], 1)
        edited = next(item for item in ensemble.provisional + ensemble.accepted if item.delta_n == -3)
        self.assertEqual(edited.deleted_orbits_1based, [orbit])
        self.assertLess(edited.metrics["final_C3_residual_A"], 1e-6)

    def test_complete_orbit_edit_compositions_preserve_c3(self):
        from pymatgen.core import Element
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface

        source = make_slab()
        analysis = analyze_close_packed_surface(source)
        center = center_index(source, analysis)
        ensemble = surface_c3_triangle_contraction_candidates(
            source, center_atom=center, edge_atom_count=4,
            compression_fractions=(0.02,), max_vertex_edit_atoms=0,
        )
        seed = ensemble.provisional[0]
        orbit_indices = ensemble.parameters["eligible_vertex_delete_orbits_1based"]
        self.assertGreaterEqual(len(orbit_indices), 3)
        center_cart = np.array(ensemble.parameters["center_cart_A"])
        for count in (1, 2, 3):
            deleted = {index - 1 for orbit in orbit_indices[:count] for index in orbit}
            edited, mapping = _make_structure(source, np.asarray(seed.structure.cart_coords), deleted, [])
            self.assertEqual(len(edited) - len(source), -3 * count)
            self.assertEqual(sum(value is None for value in mapping.values()), 3 * count)
            _, residual = _c3_mapping(
                edited, [site.coords for site in edited], center_cart,
                tolerance_A=1e-6, keys=[site.species_string for site in edited],
            )
            self.assertLess(residual, 1e-6)
        rotation = _c3_rotation(source)
        point = center_cart + np.array([1.234, 0.321, 0.0])
        added = [(Element("Cu"), center_cart + np.linalg.matrix_power(rotation, power) @ (point - center_cart))
                 for power in range(3)]
        edited, _ = _make_structure(source, np.asarray(seed.structure.cart_coords), set(), added)
        self.assertEqual(len(edited) - len(source), 3)
        _, residual = _c3_mapping(
            edited, [site.coords for site in edited], center_cart,
            tolerance_A=1e-6, keys=[site.species_string for site in edited],
        )
        self.assertLess(residual, 1e-6)

    def test_preview_reuse_and_diagnostic_has_no_vasp_inputs(self):
        from pymatgen.io.vasp import Poscar

        fixture = Path(__file__).resolve().parents[1] / "0921-test" / "POSCAR"
        with tempfile.TemporaryDirectory() as tmp:
            project = Project(Path(tmp), config=WorkflowConfig(encut_mode="fixed", encut=400))
            preview = generate_surface_c3_triangle_contraction(
                project, fixture, center_atom=92, edge_atom_count=8,
                compression_fractions=(0.02,), max_vertex_edit_atoms=0,
                preview_only=True,
                construction_mode='legacy_rigid',
            )
            self.assertEqual(preview["accepted_count"], 0)
            self.assertFalse(list(Path(tmp).rglob("surface_triangle_contraction_summary.json")))
            with patch("surface_workflow.workflows.surface_triangle_contraction.surface_c3_triangle_contraction_candidates",
                       side_effect=AssertionError("preview was recomputed")):
                output = generate_surface_c3_triangle_contraction(
                    project, fixture, prepared_ensemble=preview["_ensemble_object"],
                    write_provisional=True, prepare_potcar=False,
                )
            with self.assertRaisesRegex(ValueError, "prepared_ensemble does not match"):
                other = Path(tmp) / "other_POSCAR"
                Poscar(make_slab(), sort_structure=False).write_file(str(other))
                generate_surface_c3_triangle_contraction(
                    project, other, prepared_ensemble=preview["_ensemble_object"],
                    preview_only=True,
                )
            self.assertEqual(output["constrained_vasp_count"], 0)
            summary_header = Path(output["summary_csv"]).read_text(encoding="utf-8").splitlines()[0]
            self.assertIn("source_to_output_index_1based", summary_header)
            self.assertIn("deleted_orbits_1based", summary_header)
            for directory in Path(output["output_dir"]).glob("candidate_*"):
                self.assertTrue((directory / "POSCAR").exists())
                self.assertTrue((directory / "DIAGNOSTIC_FAILED.txt").exists())
                self.assertFalse((directory / "INCAR").exists())
                self.assertFalse((directory / "vasp.lsf").exists())
                self.assertEqual(len(Poscar.from_file(str(directory / "POSCAR")).structure), 333)

    def test_independent_surface_menu_entry(self):
        from surface_workflow.interface.menu import MenuContext, surface_menu

        with tempfile.TemporaryDirectory() as tmp:
            project = Project(Path(tmp), config=WorkflowConfig())
            with patch("surface_workflow.interface.menu.run_loop") as run:
                surface_menu(project, MenuContext(Path(tmp), Path(tmp)))
            items = run.call_args.args[2]
            self.assertEqual([item.code for item in items][-2:], ["04", "05"])
            self.assertNotIn("06", [item.code for item in items])
            self.assertEqual(items[-1].label, "Strain-distributed registry slip with three empty channels")

    def test_selective_dynamics_source_flags_are_preserved(self):
        import json
        from pymatgen.io.vasp import Poscar
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface

        source = make_slab()
        analysis = analyze_close_packed_surface(source)
        top = set(analysis["top_indices_1based"])
        flags = [[False, False, True] if index + 1 in top else [False] * 3 for index in range(len(source))]
        with tempfile.TemporaryDirectory() as tmp:
            poscar = Path(tmp) / "POSCAR"
            Poscar(source, selective_dynamics=flags, sort_structure=False).write_file(str(poscar))
            project = Project(Path(tmp), config=WorkflowConfig(encut_mode="fixed", encut=400))
            result = generate_surface_c3_triangle_contraction(
                project, poscar, center_atom=center_index(source, analysis),
                edge_atom_count=4, compression_fractions=(0.02,),
                max_vertex_edit_atoms=0, write_provisional=True,
                prepare_potcar=False,
                construction_mode='legacy_rigid',
            )
            candidate = next(Path(result["output_dir"]).glob("candidate_*/POSCAR"))
            written = Poscar.from_file(str(candidate), check_for_potcar=False)
            meta = json.loads((candidate.parent/'surface_triangle_contraction_info.json').read_text())
            mapping = meta['candidate']['original_to_output_index_1based']
            for old, new in mapping.items():
                if new is None:
                    continue
                old = int(old)-1; new = int(new)-1
                displacement = source.lattice.get_distance_and_image(source[old].frac_coords,
                    source.lattice.get_fractional_coords(written.structure[new].coords))[0]
                expected = [True]*3 if displacement > 1e-8 else flags[old]
                np.testing.assert_array_equal(written.selective_dynamics[new], expected)


class RedistributedTriangleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pymatgen.io.vasp import Poscar
        cls.fixture = Path(__file__).resolve().parents[1] / '0921-test' / 'POSCAR'
        cls.source = Poscar.from_file(cls.fixture).structure
        cls.events = []
        cls.ensemble = redistributed_candidates(cls.source, center_atom=111, edge_atom_count=8,
            compression_fractions=(.02,), translation_branch=1, max_vertex_edit_atoms=0,
            progress_callback=cls.events.append)

    def test_actual_au_n8_complete_shifted_triangle_and_full_cell_coverage(self):
        self.assertTrue(self.ensemble.accepted)
        c=self.ensemble.accepted[0]; m=c.metrics; d=self.ensemble.analysis['d_nn_A']
        self.assertEqual(len(c.structure),333)
        self.assertEqual(c.delta_n,0)
        self.assertEqual(m['total_edited_atoms'],0)
        self.assertEqual(len(m['inner_target_cart_A']),36)
        self.assertLess(m['inner_target_maximum_residual_A'],1e-6)
        self.assertGreater(np.linalg.norm(c.translation_cart_A),.5)
        self.assertLess(np.linalg.norm(c.translation_cart_A),d)
        self.assertGreaterEqual(m['minimum_top_top_A'],.75*d-1e-8)
        self.assertLessEqual(m['periodic_seam_topology']['boundary_max_void_radius_ratio'],.85)
        self.assertLessEqual(m['periodic_seam_topology']['boundary_delaunay_max_edge_ratio'],1.30)
        self.assertEqual(m['periodic_seam_topology']['undercoordinated_boundary_count'],0)
        self.assertEqual(m['symmetry_class'],'strict_C3')
        self.assertLess(m['final_C3_residual_A'],1e-6)
        self.assertTrue(all(s['count']>=5 for s in m['boundary_frame']['sides']))
        # Independently verify the complete 1..8 target rows in all directions.
        points=np.array(list(m['inner_target_cart_A'].values()))
        from scipy.spatial.distance import pdist
        lengths=pdist(points)
        self.assertAlmostEqual(min(lengths),.98*d,places=7)
        from scipy.spatial import ConvexHull
        hull=ConvexHull(points[:,:2])
        self.assertEqual(len(hull.vertices),3)
        np.testing.assert_allclose(pdist(points[hull.vertices]),7*.98*d,atol=1e-7)
        top=set(self.ensemble.analysis['top_indices_1based'])
        for i in range(len(self.source)):
            if i+1 not in top:
                np.testing.assert_array_equal(c.structure[i].frac_coords,self.source[i].frac_coords)
        np.testing.assert_array_equal(c.structure.lattice.matrix,self.source.lattice.matrix)

    def test_down_orientation_and_n9_are_not_blocked_by_outer_shell(self):
        e=redistributed_candidates(self.source,center_atom=111,edge_atom_count=8,orientation='down',
            compression_fractions=(.02,),translation_branch=2,max_vertex_edit_atoms=0)
        self.assertTrue(e.accepted)
        e9=redistributed_candidates(self.source,center_atom=111,edge_atom_count=9,
            compression_fractions=(.02,),translation_branch=1,boundary_width_rows=1,
            symmetry_policy='strict',max_vertex_edit_atoms=0)
        self.assertEqual(len(e9.parameters['inner_indices_1based']),45)
        self.assertIsNone(e9.parameters['outer_edge_atom_count'])

    def test_progress_and_preview_reuse_write_actual_accepted_geometry(self):
        from pymatgen.io.vasp import Poscar
        self.assertEqual(self.events[0]['stage'],'preflight')
        self.assertLess(self.events[0]['elapsed_seconds'],.1)
        counts=[e['completed'] for e in self.events]
        self.assertEqual(counts,sorted(counts))
        self.assertEqual(self.events[-1]['completed'],self.events[-1]['total_upper_bound'])
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig(encut_mode='fixed',encut=400))
            with patch('surface_workflow.workflows.surface_triangle_contraction.surface_c3_triangle_contraction_candidates',side_effect=AssertionError('repeat optimization')):
                preview=generate_surface_c3_triangle_contraction(p,self.fixture,prepared_ensemble=self.ensemble,preview_only=True)
                self.assertFalse(list(Path(tmp).rglob('POSCAR')))
                written=generate_surface_c3_triangle_contraction(p,self.fixture,prepared_ensemble=self.ensemble,prepare_potcar=False)
            directory=next(Path(written['output_dir']).glob('candidate_*'))
            self.assertTrue((directory/'INCAR').exists())
            self.assertTrue((directory/'KPOINTS').exists())
            self.assertFalse((directory/'vasp.lsf').exists())
            out=Poscar.from_file(directory/'POSCAR').structure
            np.testing.assert_allclose(out.frac_coords,self.ensemble.accepted[0].structure.frac_coords,atol=1e-12)
            with self.assertRaisesRegex(ValueError,'parameter conflict'):
                generate_surface_c3_triangle_contraction(p,self.fixture,prepared_ensemble=self.ensemble,compression_fractions=(.1,))

    def test_all_surface_audit_runs_after_contact_failure(self):
        from surface_workflow.workflows.surface_slip import _distance_matrix_2d_pbc
        c=self.ensemble.accepted[0]
        a=self.ensemble.analysis; top=[i-1 for i in a['top_indices_1based']]; second=[i-1 for i in a['second_indices_1based']]
        damaged=c.structure.copy()
        damaged.replace(top[0],damaged[top[0]].species,damaged[top[1]].frac_coords)
        core={int(i)-1:np.asarray(v) for i,v in c.metrics['inner_target_cart_A'].items()}
        m=_audit(self.source,damaged,top,second,set(core),set(top)-set(core),c.original_to_output_index_1based,
                 np.asarray(c.metrics['target_center_cart_A']),a['d_nn_A'],_top_neighbor_edges(self.source,top,a['d_nn_A']),
                 float(np.min(_distance_matrix_2d_pbc(self.source,self.source.cart_coords[top],self.source.cart_coords[second]))),.98,expected_core=core)
        self.assertFalse(m['valid'])
        self.assertTrue(any('top_short_contact' in x for x in m['validation_errors']))
        self.assertIn('boundary_max_void_radius_ratio',m['periodic_seam_topology'])

    def test_compression_limit_not_silently_clamped(self):
        e=redistributed_candidates(self.source,center_atom=111,edge_atom_count=8,
            compression_fractions=(.30,),translation_branch=1,max_vertex_edit_atoms=0)
        self.assertFalse(e.accepted)
        self.assertEqual(e.provisional[0].compression_fraction,.30)
        self.assertTrue(any('top_short_contact' in x for x in e.provisional[0].metrics['validation_errors']))

    def test_fcc_hcp_target_core_and_fixed_lower_layers(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface
        for stacking in ('fcc','hcp'):
            s=make_slab(stacking,lateral=6); a=analyze_close_packed_surface(s)
            e=redistributed_candidates(s,center_atom=center_index(s,a),edge_atom_count=3,
                compression_fractions=(.02,),translation_branch=1,boundary_width_rows=1,
                max_vertex_edit_atoms=0,symmetry_policy='strict')
            c=(e.accepted+e.provisional)[0]
            self.assertEqual(len(c.metrics['inner_target_cart_A']),6)
            self.assertLess(c.metrics['inner_target_maximum_residual_A'],1e-6)
            top=set(a['top_indices_1based'])
            for i in range(len(s)):
                if i+1 not in top: np.testing.assert_array_equal(c.structure[i].frac_coords,s[i].frac_coords)

    def test_bounded_composition_rescue_keeps_core_and_records_orbits(self):
        import surface_workflow.workflows.surface_triangle_contraction as module
        real=module._audit
        def force_rescue(*args,**kwargs):
            m=real(*args,**kwargs)
            if len(args[1])==len(args[0]):
                m['validation_errors'].append('test_request_composition_coverage')
                m['valid']=False
            return m
        with patch.object(module,'_audit',side_effect=force_rescue):
            e=redistributed_candidates(self.source,center_atom=111,edge_atom_count=8,
                compression_fractions=(.02,),translation_branch=1,boundary_width_rows=1,
                max_vertex_edit_atoms=3,max_composition_trials=2,symmetry_policy='strict')
        self.assertGreater(e.parameters['trial_counts']['composition'],0)
        self.assertLessEqual(e.parameters['trial_counts']['composition'],2)
        core=set(e.parameters['inner_indices_1based'])
        for trial in e.attempts:
            self.assertLessEqual(trial.get('total_edited_atoms',0),3)
            for orbit in trial.get('deleted_orbits_1based',[]):
                self.assertEqual(len(orbit),3)
                self.assertFalse(set(orbit)&core)
        edited=[c for c in e.accepted+e.provisional if c.delta_n]
        self.assertTrue(edited)
        for c in edited:
            self.assertLess(c.metrics['inner_target_maximum_residual_A'],1e-6)
            self.assertLess(c.metrics['final_C3_residual_A'],1e-6)

    def test_corner_symmetry_relaxation_does_not_relax_far_field(self):
        from surface_workflow.workflows.surface_slip import _distance_matrix_2d_pbc
        c=self.ensemble.accepted[0]; a=self.ensemble.analysis; d=a['d_nn_A']
        top=[i-1 for i in a['top_indices_1based']]; second=[i-1 for i in a['second_indices_1based']]
        core={int(i)-1:np.array(p) for i,p in c.metrics['inner_target_cart_A'].items()}
        corners={i-1 for i in c.metrics['corner_source_indices_1based']}
        def audit(moved):
            return _audit(self.source,moved,top,second,set(core),set(top)-set(core),c.original_to_output_index_1based,
                np.array(c.metrics['target_center_cart_A']),d,_top_neighbor_edges(self.source,top,d),
                float(np.min(_distance_matrix_2d_pbc(self.source,self.source.cart_coords[top],self.source.cart_coords[second]))),
                .98,expected_core=core,corner_source=corners,c3_tolerance=.10*d)
        moved=c.structure.copy(); moved.translate_sites([min(corners)],[.03*d,0,0],frac_coords=False)
        m=audit(moved)
        self.assertEqual(m['symmetry_class'],'approximate_corner_C3')
        self.assertLessEqual(m['final_C3_residual_A'],.10*d)
        self.assertNotIn('C3_relaxation_outside_corner_zone',m['validation_errors'])
        far=min(set(top)-set(core)-corners)
        moved=c.structure.copy(); moved.translate_sites([far],[.03*d,0,0],frac_coords=False)
        self.assertIn('C3_relaxation_outside_corner_zone',audit(moved)['validation_errors'])

    def test_cli_options_resolve_only_surface06(self):
        import subprocess,sys
        result=subprocess.run([sys.executable,'-B','-m','surface_workflow','surface',
            'triangle-contraction-slip','--help'],capture_output=True,text=True,check=True)
        for name in ('--construction-mode','--boundary-width-rows','--symmetry-policy','--corner-c3-tolerance-ratio'):
            self.assertIn(name,result.stdout)


if __name__ == "__main__":
    unittest.main()
