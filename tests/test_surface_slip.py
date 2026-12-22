from __future__ import annotations

import itertools
import io
import json
import math
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from surface_workflow.config import WorkflowConfig
from surface_workflow.interface.menu import MenuContext, choose_surface_slip_poscar, surface_menu
from surface_workflow.project import Project
from surface_workflow.workflows.surface import discover_generated_surface_slab_poscars
from surface_workflow.workflows.surface_slip import (
    _candidate_structure_fingerprint,
    _mic_vector,
    _distance_matrix_2d_pbc,
    _expand_boundary_seed_heights,
    _milp_wall_occupancies,
    _minimum_delete_cover,
    _periodic_boundary_topology_metrics,
    _select_exact_c3_triangle_sites,
    _validate_c3_compatible_centers,
    _wrap_cartesian_xy,
    analyze_close_packed_surface,
    analyze_transition_width_capacity,
    generate_surface_local_slip,
    generate_surface_registry_boundary_ensemble,
    prepare_surface_slip_full_release_validation,
    regular_slip_region_points,
    surface_registry_boundary_candidates,
    surface_c3_triangle_boundary_candidates,
    surface_slip,
)
from surface_workflow.workflows.surface_prerelax import (
    load_external_calculator_spec,
    pre_relax_boundary_candidate,
    registry_paths_for_slips,
    sample_registry_energy_surface,
    validate_external_calculator,
)
from surface_workflow.workflows.adsorption import (
    DomainAdsorptionRecipe,
    InfeasibleDomainAdsorptionError,
    _domain_recipe_suggestions,
    _domain_site_patterns,
    _exact_c3_orbit_subsets,
    _strict_domain_site_membership,
    _load_registry_boundary_source,
    _normalize_domain_recipe,
    _strict_height_variants,
    enumerate_boundary_aware_adsorption_sites,
    generate_boundary_aware_adsorption,
)


class SurfaceRegistrySlipTests(unittest.TestCase):
    def make_close_packed_slab(self, stacking: str = "fcc", lateral: int = 6):
        from pymatgen.core import Lattice, Structure

        lattice = Lattice.hexagonal(3.2, 30.0)
        heights = [0.15, 0.23, 0.31, 0.39, 0.47, 0.55]
        a_site = (0.0, 0.0)
        b_site = (2.0 / 3.0, 1.0 / 3.0)
        c_site = (1.0 / 3.0, 2.0 / 3.0)
        if stacking == "fcc":
            inplane = [a_site, b_site, c_site, a_site, b_site, c_site]
            element = "Cu"
        elif stacking == "hcp":
            inplane = [a_site, b_site, a_site, b_site, a_site, b_site]
            element = "Mg"
        else:
            raise ValueError(stacking)
        structure = Structure(
            lattice,
            [element] * 6,
            [[inplane[index][0], inplane[index][1], heights[index]] for index in range(6)],
        )
        structure.make_supercell([[lateral, 0, 0], [0, lateral, 0], [0, 0, 1]])
        return structure

    def center_top_atom(self, structure, analysis: dict[str, object]) -> int:
        top = [int(index) for index in analysis["top_indices_1based"]]
        return min(
            top,
            key=lambda index: (
                abs(float(structure[index - 1].frac_coords[0]) - 0.5)
                + abs(float(structure[index - 1].frac_coords[1]) - 0.5),
                index,
            ),
        )

    def test_fast_c3_triangle_is_exact_small_and_fast_for_fcc_and_hcp(self) -> None:
        for stacking in ("fcc", "hcp"):
            structure = self.make_close_packed_slab(stacking, lateral=6)
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            started = time.perf_counter()
            ensemble = surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                orientation="up",
                delta_n=(-3, 0, 3),
            )
            elapsed = time.perf_counter() - started
            self.assertLess(elapsed, 2.0)
            self.assertTrue({candidate.delta_n for candidate in ensemble.candidates}.issubset({-3, 0, 3}))
            self.assertIn(0, {candidate.delta_n for candidate in ensemble.candidates})
            self.assertLessEqual(len(ensemble.candidates), 18)
            self.assertEqual(ensemble.analysis["boundary_model"], "triangle_c3_fast")
            self.assertEqual(ensemble.analysis["c3_direction_star"], [1, 2, 3])
            for candidate in ensemble.candidates:
                metrics = candidate.geometry_metrics
                self.assertTrue(metrics["strict_c3_valid"])
                self.assertTrue(metrics["symmetry"]["single_candidate_has_c3"])
                self.assertLess(float(metrics["c3_mapping_residual_A"]), 1.0e-6)
                self.assertGreaterEqual(
                    float(metrics["minimum_distance_after_density_change_A"]),
                    0.75 * float(analysis["d_nn_A"]) - 1.0e-8,
                )
                self.assertEqual(metrics["c3_edge_fingerprints"], [metrics["candidate_family"]] * 3)

    def test_exact_c3_triangle_center_is_size_aware_for_n2_through_n10(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=12)
        analysis = analyze_close_packed_surface(structure)
        center_index = self.center_top_atom(structure, analysis) - 1
        top_indices = [int(index) - 1 for index in analysis["top_indices_1based"]]
        top_coordinates = [np.asarray(structure[index].coords, dtype=float) for index in top_indices]
        shift = np.asarray(analysis["slip_vectors_cart_A"][0], dtype=float)
        target_coordinates = [
            _wrap_cartesian_xy(structure, coordinate + shift)
            for coordinate in top_coordinates
        ]
        u = np.asarray(analysis["basis_u_cart_A"], dtype=float)
        v = np.asarray(analysis["basis_v_cart_A"], dtype=float)
        centers, _ = _validate_c3_compatible_centers(
            structure, analysis, center_index, "auto"
        )
        expected_types = {
            2: "atom",
            3: "hcp_hollow",
            4: "fcc_hollow",
            5: "atom",
            6: "hcp_hollow",
            7: "fcc_hollow",
            8: "atom",
            9: "hcp_hollow",
            10: "fcc_hollow",
        }
        for orientation in ("up", "down"):
            for size in range(2, 11):
                valid = []
                for center in centers:
                    try:
                        selection = _select_exact_c3_triangle_sites(
                            structure,
                            target_coordinates,
                            center["center_cart_A"],
                            u,
                            v,
                            orientation,
                            size,
                            float(center["mapping_tolerance_A"]),
                        )
                    except ValueError:
                        continue
                    valid.append((center, selection))
                self.assertEqual(len(valid), 1, msg=f"orientation={orientation}, size={size}")
                center, (selected, _, perimeter, rows, _, _) = valid[0]
                if orientation == "up":
                    self.assertEqual(center["center_type"], expected_types[size])
                self.assertEqual(len(selected), size * (size + 1) // 2)
                self.assertEqual(len(perimeter), 3 * (size - 1))
                self.assertEqual(rows, list(range(size, 0, -1)))

    def test_n6_exact_triangle_and_exchange_is_opt_in(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=10)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        default = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=6,
            delta_n=(-6, -3, 0, 3, 6),
            candidates_per_delta=6,
            height_mode="both",
        )
        self.assertEqual(default.analysis["triangle_row_counts"], [6, 5, 4, 3, 2, 1])
        self.assertEqual(default.analysis["actual_c3_domain_site_count"], 21)
        self.assertEqual(len(default.analysis["requested_domain_indices_1based"]), 21)
        self.assertEqual(len(default.analysis["shifted_perimeter_indices_1based"]), 15)
        self.assertFalse(default.analysis["include_exchange"])
        self.assertTrue(
            all("exchange" not in candidate.geometry_metrics["candidate_family"] for candidate in default.candidates)
        )
        self.assertTrue(
            all(candidate.geometry_metrics["exact_triangle_complete"] for candidate in default.candidates)
        )
        advanced = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=6,
            delta_n=(-6, -3, 0),
            candidates_per_delta=6,
            height_mode="both",
            include_exchange=True,
        )
        self.assertTrue(
            any("exchange" in candidate.geometry_metrics["candidate_family"] for candidate in advanced.candidates)
        )

    def test_fast_c3_asymmetric_delta_range_and_orbit_accounting(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=12)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        started = time.perf_counter()
        ensemble = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=6,
            delta_n_range=(-6, 18),
            candidates_per_delta=3,
        )
        self.assertLess(time.perf_counter() - started, 7.0)
        self.assertEqual(
            {candidate.delta_n for candidate in ensemble.candidates},
            {-3, 0, 3, 6, 9, 12, 15},
        )
        counts = ensemble.analysis["c3_candidate_counts_by_delta"]
        self.assertTrue(all(0 <= int(counts[value]) <= 3 for value in range(-6, 19, 3)))
        for candidate in ensemble.candidates:
            metrics = candidate.geometry_metrics
            self.assertEqual(
                int(ensemble.analysis["c3_fixed_composition_offset"])
                + 3 * int(metrics["occupied_seam_orbit_count"]),
                int(candidate.delta_n),
            )
            self.assertTrue(metrics["strict_c3_valid"])
            self.assertLess(float(metrics["core_max_lateral_error_A"]), 1.0e-8)
            self.assertTrue(metrics["connection_zone_valid"])
            for record in metrics.get("addition_seed_records", []):
                self.assertEqual(float(record["radial_offset_A"]), 0.0)
                self.assertTrue(record["cross_domain_support_valid"])
                self.assertLessEqual(
                    float(record["connection_zone_distance_A"]),
                    float(record["seam_half_width_A"]) + 1.0e-8,
                )
                for support in record["member_support"]:
                    self.assertIn("shifted_source_atom_1based", support)
                    self.assertIn("unshifted_source_atom_1based", support)
        self.assertEqual(int(counts[18]), 0)
        self.assertTrue(
            all("exchange" not in str(item.geometry_metrics["candidate_family"]) for item in ensemble.candidates)
        )

    def test_fast_c3_delta_range_validation_and_explicit_list(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        explicit = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=6,
            delta_n=(-3, 3),
            candidates_per_delta=2,
        )
        self.assertEqual({candidate.delta_n for candidate in explicit.candidates}, {-3, 3})
        with self.assertRaisesRegex(ValueError, "either delta_n or delta_n_range"):
            surface_c3_triangle_boundary_candidates(
                structure, center_atom=center, size=6, delta_n=(0,), delta_n_range=(-6, 18)
            )
        bounded = surface_c3_triangle_boundary_candidates(
            structure, center_atom=center, size=6, delta_n_range=(-5, 18)
        )
        self.assertEqual(bounded.analysis["c3_requested_delta_bounds"], [-5, 18])
        self.assertTrue(
            all(
                value % 3 == int(bounded.analysis["c3_composition_residue_mod3"])
                for value in bounded.analysis["c3_allowed_delta_n_values"]
            )
        )
        with self.assertRaisesRegex(ValueError, "exceeds"):
            surface_c3_triangle_boundary_candidates(
                structure, center_atom=center, size=6, delta_n_range=(6, -3)
            )
        with self.assertRaisesRegex(ValueError, "cross-domain seam"):
            surface_c3_triangle_boundary_candidates(
                structure, center_atom=center, size=6, delta_n=(18,), candidates_per_delta=2
            )

    def test_n6_up_and_down_accept_orientation_specific_total_delta_n(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=10)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensembles = {
            orientation: surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                orientation=orientation,
                delta_n_range=(-6, 9),
                candidates_per_delta=2,
            )
            for orientation in ("up", "down")
        }
        self.assertEqual(
            {ensemble.analysis["c3_composition_residue_mod3"] for ensemble in ensembles.values()},
            {0, 2},
        )
        shifted = next(
            ensemble
            for ensemble in ensembles.values()
            if int(ensemble.analysis["c3_composition_residue_mod3"]) == 2
        )
        ordinary = next(
            ensemble
            for ensemble in ensembles.values()
            if int(ensemble.analysis["c3_composition_residue_mod3"]) == 0
        )
        self.assertEqual(shifted.analysis["c3_reference_delta_n"], -1)
        self.assertEqual(shifted.analysis["c3_allowed_delta_n_values"], [-4, -1, 2, 5, 8])
        self.assertEqual(ordinary.analysis["c3_allowed_delta_n_values"], [-6, -3, 0, 3, 6, 9])
        self.assertEqual(len(shifted.analysis["c3_fixed_center_orbits"]), 1)
        for ensemble in ensembles.values():
            self.assertEqual(ensemble.analysis["triangle_row_counts"], [6, 5, 4, 3, 2, 1])
            self.assertEqual(ensemble.analysis["actual_c3_domain_site_count"], 21)
            self.assertEqual(len(ensemble.analysis["shifted_perimeter_indices_1based"]), 15)
            active = set(ensemble.analysis["active_seam_source_indices_1based"])
            replacement = set(
                ensemble.analysis["registry_replacement_removed_source_indices_1based"]
            )
            self.assertFalse(active & replacement)
            self.assertEqual(
                active | replacement,
                set(ensemble.analysis["removed_original_top_indices_1based"]),
            )
            for candidate in ensemble.candidates:
                self.assertEqual(len(candidate.structure) - len(structure), candidate.delta_n)
                self.assertTrue(candidate.geometry_metrics["strict_c3_valid"])
                self.assertTrue(candidate.geometry_metrics["exact_triangle_complete"])
                self.assertLess(candidate.geometry_metrics["core_max_lateral_error_A"], 1.0e-8)

        with self.assertRaisesRegex(ValueError, "fixed-center occupancy"):
            surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                orientation=shifted.analysis["requested_orientation"],
                delta_n=(-3, 0, 3),
            )

    def test_n7_up_down_use_the_same_strict_single_row_policy(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=1)
        structure.make_supercell([[10, -1, 0], [1, 11, 0], [0, 0, 1]])
        structure.remove_sites(
            [
                index
                for index, site in enumerate(structure)
                if float(site.frac_coords[2]) < 0.35
            ]
        )
        analysis = analyze_close_packed_surface(structure)
        self.assertEqual(len(analysis["top_indices_1based"]), 111)
        center = self.center_top_atom(structure, analysis)
        ensembles = {}
        started = time.perf_counter()
        for orientation in ("up", "down"):
            ensemble = surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=7,
                orientation=orientation,
                delta_n_range=(-30, 30),
                candidates_per_delta=1,
                height_mode="planar",
                boundary_shell_rows=1,
            )
            ensembles[orientation] = ensemble
            self.assertTrue(ensemble.candidates)
            self.assertEqual(ensemble.analysis["triangle_row_counts"], [7, 6, 5, 4, 3, 2, 1])
            self.assertEqual(ensemble.analysis["actual_c3_domain_site_count"], 28)
            self.assertEqual(len(ensemble.analysis["shifted_perimeter_indices_1based"]), 18)
            self.assertEqual(ensemble.analysis["boundary_shell_rows_requested"], 1)
            self.assertEqual(ensemble.analysis["boundary_shell_rows_actual"], 1)
            self.assertFalse(ensemble.analysis["boundary_width_expanded"])
            self.assertTrue(
                all(
                    int(item["graph_depth"]) == 1
                    for item in ensemble.analysis["c3_seam_graph_depth_by_source_orbit"]
                )
            )
            for candidate in ensemble.candidates:
                metrics = candidate.geometry_metrics
                self.assertTrue(metrics["strict_c3_valid"])
                self.assertTrue(metrics["ideal_shifted_triangle_unchanged"])
                self.assertTrue(metrics["ideal_unshifted_core_unchanged"])
                self.assertEqual(metrics["boundary_shell_rows"], 1)
                self.assertFalse(metrics["boundary_width_expanded"])
                self.assertGreaterEqual(
                    float(metrics["minimum_distance_after_density_change_A"]),
                    0.75 * float(analysis["d_nn_A"]) - 1.0e-8,
                )
                self.assertLessEqual(
                    float(metrics["patch_edge_max_connector_distance_ratio"]), 1.30 + 1.0e-8
                )
                self.assertLessEqual(
                    float(metrics["unshifted_edge_max_connector_distance_ratio"]), 1.30 + 1.0e-8
                )
        self.assertLess(time.perf_counter() - started, 6.0)

        # A wide range may report over-capacity compositions, but it must not
        # alter the geometry for a composition also requested on its own.
        broad = ensembles["down"]
        selected_delta = broad.candidates[0].delta_n
        narrow = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=7,
            orientation="down",
            delta_n=(selected_delta,),
            candidates_per_delta=1,
            height_mode="planar",
            boundary_shell_rows=1,
        )
        self.assertEqual(
            _candidate_structure_fingerprint(broad.candidates[0].structure),
            _candidate_structure_fingerprint(narrow.candidates[0].structure),
        )
        self.assertTrue(broad.analysis["c3_requested_values_outside_capacity"])

    def test_fast_c3_height_modes_use_only_mixed_support_seam_sites(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=10)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensembles = {
            "planar": surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                delta_n=(0,),
                candidates_per_delta=6,
                height_mode="planar",
            ),
            "outward": surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                delta_n=(3, 6),
                candidates_per_delta=6,
                height_mode="outward",
            ),
            "both": surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                delta_n=(0, 3, 6),
                candidates_per_delta=6,
                height_mode="both",
            ),
        }
        planar_families = {
            family
            for candidate in ensembles["planar"].candidates
            for family in candidate.geometry_metrics["height_families"]
        }
        outward_families = {
            family
            for candidate in ensembles["outward"].candidates
            for family in candidate.geometry_metrics["height_families"]
        }
        both_families = {
            family
            for candidate in ensembles["both"].candidates
            for family in candidate.geometry_metrics["height_families"]
        }
        self.assertTrue(planar_families.issubset({"planar", "no_added_atoms"}))
        self.assertTrue(planar_families)
        self.assertTrue(outward_families)
        self.assertNotIn("planar", outward_families)
        self.assertIn("planar", both_families)
        self.assertTrue(both_families & {"buckled_outward", "bridge_adatom"})
        for mode, ensemble in ensembles.items():
            self.assertEqual(ensemble.analysis["height_mode"], mode)
            self.assertEqual(ensemble.analysis["connection_zone_policy"], "cross_domain_seam")
            for candidate in ensemble.candidates:
                self.assertTrue(candidate.geometry_metrics["strict_c3_valid"])
                for record in candidate.geometry_metrics.get("addition_seed_records", []):
                    self.assertEqual(float(record["radial_offset_A"]), 0.0)
                    self.assertTrue(record["cross_domain_support_valid"])
                    self.assertLessEqual(
                        float(record["connection_zone_distance_A"]),
                        float(record["seam_half_width_A"]) + 1.0e-8,
                    )
                    offsets = {
                        round(float(record["normal_offset_A"]), 10)
                        for _ in record["member_support"]
                    }
                    self.assertEqual(len(offsets), 1)

    def test_fast_c3_triangle_down_orientation_and_large_slab_performance(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=10)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        started = time.perf_counter()
        ensemble = surface_c3_triangle_boundary_candidates(
            structure,
            center_atom=center,
            size=5,
            orientation="down",
        )
        self.assertLess(time.perf_counter() - started, 5.0)
        self.assertEqual(ensemble.analysis["requested_orientation"], "down")

    def test_fast_c3_rejects_non_c3_lateral_supercell(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=4)
        structure.make_supercell([[2, 0, 0], [0, 1, 0], [0, 0, 1]])
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        with self.assertRaisesRegex(ValueError, "not invariant under 120-degree rotation"):
            surface_c3_triangle_boundary_candidates(structure, center_atom=center, size=3)

    def test_fast_c3_does_not_call_exhaustive_search_components(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        with patch("surface_workflow.workflows.surface_slip._milp_wall_occupancies", side_effect=AssertionError("MILP called")), patch(
            "surface_workflow.workflows.surface_slip._periodic_boundary_topology_metrics",
            side_effect=AssertionError("Delaunay topology called"),
        ), patch(
            "surface_workflow.workflows.surface_slip._candidate_surface_symmetry_audit",
            side_effect=AssertionError("Hungarian symmetry audit called"),
        ), patch(
            "surface_workflow.workflows.surface_slip._addition_seeds",
            side_effect=AssertionError("Delaunay seed pool called"),
        ):
            ensemble = surface_c3_triangle_boundary_candidates(structure, center_atom=center, size=6)
        self.assertTrue(ensemble.candidates)

    def test_fast_c3_preview_ensemble_is_reused_for_vasp_write(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=6)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            preview = generate_surface_registry_boundary_ensemble(
                project,
                source,
                center_atom=center,
                size=6,
                search_engine="c3_fast",
                triangle_orientation="up",
                c3_delta_n=(-3, 0, 3),
                max_candidates=9,
                preview_only=True,
                return_ensemble_object=True,
            )
            prepared = preview["_ensemble_object"]
            with patch(
                "surface_workflow.workflows.surface_slip.surface_c3_triangle_boundary_candidates",
                side_effect=AssertionError("candidate ensemble was rebuilt"),
            ):
                payload = generate_surface_registry_boundary_ensemble(
                    project,
                    source,
                    center_atom=center,
                    size=6,
                    search_engine="c3_fast",
                    triangle_orientation="up",
                    c3_delta_n=(-3, 0, 3),
                    max_candidates=9,
                    prepared_ensemble=prepared,
                )
            self.assertEqual(payload["candidate_count"], len(prepared.candidates))
            self.assertEqual(payload["constrained_vasp_count"], len(prepared.candidates))
            self.assertEqual(payload["lightweight_seed_count"], 0)
            self.assertEqual(Path(payload["ensemble_dir"]).parent, root / "generated" / "surface_slip")
            for row in payload["rows"]:
                workdir = Path(row["workdir"])
                for name in ("POSCAR", "INCAR", "KPOINTS", "POTCAR", "boundary.cif", "boundary.xyz", "boundary_regions.xyz", "top_view.png", "periodic_top_view.png"):
                    self.assertTrue((workdir / name).is_file())
                self.assertFalse((workdir / "seed").exists())
                self.assertFalse((workdir / "boundary_relax_constrained").exists())
                self.assertFalse((workdir / "vasp.lsf").exists())
                mesh = [
                    line.strip()
                    for line in (workdir / "KPOINTS").read_text(encoding="utf-8").splitlines()
                    if line.strip()
                ]
                self.assertEqual(int(mesh[3].split()[2]), 1)
                metadata = json.loads((workdir / "surface_slip_info.json").read_text(encoding="utf-8"))
                self.assertEqual(metadata["output_layout"], "flat_constrained")
                self.assertFalse(metadata["geometry_relaxed"])
                poscar = Poscar.from_file(str(workdir / "POSCAR"))
                for index, label in enumerate(metadata["candidate"]["provenance"]):
                    if label in {"shifted_interior", "boundary_shifted_side", "unshifted_interior"}:
                        flags = poscar.selective_dynamics or [[True]*3 for _ in poscar.structure]
                        self.assertEqual(list(map(bool, flags[index])), [True, True, True])
                self.assertFalse(
                    metadata["boundary_constraint"]["shifted_triangle_perimeter_locked_in_plane"]
                )
            first_workdir = Path(payload["rows"][0]["workdir"])
            (first_workdir / "CONTCAR").write_text(
                (first_workdir / "POSCAR").read_text(encoding="utf-8"), encoding="utf-8"
            )
            (first_workdir / "OUTCAR").write_text("reached required accuracy\n", encoding="utf-8")
            audited = _load_registry_boundary_source(project, first_workdir)
            self.assertEqual(audited["source_relaxation"], "geometry_seed")
            loaded = _load_registry_boundary_source(
                project, first_workdir, source_structure_policy="auto_relaxed"
            )
            self.assertEqual(loaded["source_relaxation"], "vasp_flat_constrained")
            released = prepare_surface_slip_full_release_validation(project, first_workdir)
            self.assertTrue((Path(released["output_dir"]) / "POSCAR").is_file())

    def test_fcc_and_hcp_registry_and_three_physical_slip_vectors(self) -> None:
        for stacking, expected in (("fcc", "fcc-like"), ("hcp", "hcp-like")):
            structure = self.make_close_packed_slab(stacking)
            analysis = analyze_close_packed_surface(structure)
            self.assertEqual(analysis["registry"], expected)
            self.assertEqual(analysis["target_registry"], "hcp-like" if expected == "fcc-like" else "fcc-like")
            self.assertAlmostEqual(float(analysis["d_nn_A"]), 3.2, places=6)
            self.assertEqual(len(analysis["slip_vectors_cart_A"]), 3)
            for vector in analysis["slip_vectors_cart_A"]:
                self.assertAlmostEqual(float(np.linalg.norm(vector)), 3.2 / np.sqrt(3.0), places=6)

    def test_regular_region_atom_counts_and_orientations(self) -> None:
        u = np.array([1.0, 0.0, 0.0])
        v = np.array([0.5, np.sqrt(3.0) / 2.0, 0.0])
        for orientation in range(1, 7):
            self.assertEqual(len(regular_slip_region_points("triangle", 5, orientation, u, v)), 15)
        for orientation in range(1, 4):
            self.assertEqual(len(regular_slip_region_points("parallelogram", (4, 3), orientation, u, v)), 12)
        self.assertEqual(len(regular_slip_region_points("hexagon", 1, 1, u, v)), 1)
        self.assertEqual(len(regular_slip_region_points("hexagon", 5, 1, u, v)), 61)

    def test_all_directions_and_periodic_boundary_patch(self) -> None:
        structure = self.make_close_packed_slab("fcc")
        analysis = analyze_close_packed_surface(structure)
        top = [int(index) for index in analysis["top_indices_1based"]]
        boundary_center = min(
            top,
            key=lambda index: (
                float(structure[index - 1].frac_coords[0]) + float(structure[index - 1].frac_coords[1]),
                index,
            ),
        )
        for direction in (1, 2, 3):
            result = surface_slip(
                structure,
                shape="triangle",
                center_atom=boundary_center,
                size=3,
                orientation=direction,
                slip_direction=direction,
            )
            self.assertEqual(len(result.selected_indices_1based), 6)
            self.assertEqual(result.selected_direction, direction)
            chosen = result.candidates[direction - 1]
            self.assertTrue(chosen["valid"])
            self.assertEqual(chosen["target_registry"], "hcp-like")

    def test_all_shapes_select_the_defined_number_of_real_atoms(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=7)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        for shape, size, orientation, expected in (
            ("triangle", 4, 6, 10),
            ("parallelogram", (4, 3), 3, 12),
            ("hexagon", 3, 1, 19),
        ):
            result = surface_slip(
                structure,
                shape=shape,
                center_atom=center,
                size=size,
                orientation=orientation,
            )
            self.assertEqual(len(result.selected_indices_1based), expected)

    def test_preserve_shifted_and_minimum_delete(self) -> None:
        structure = self.make_close_packed_slab("fcc")
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        preserve = surface_slip(
            structure,
            shape="hexagon",
            center_atom=center,
            size=2,
            boundary_mode="preserve_shifted",
        )
        minimum = surface_slip(
            structure,
            shape="hexagon",
            center_atom=center,
            size=2,
            boundary_mode="minimum_delete",
        )
        self.assertFalse(set(preserve.selected_indices_1based) & set(preserve.deleted_indices_1based))
        preserve_candidate = preserve.candidates[preserve.selected_direction - 1]
        minimum_candidate = minimum.candidates[minimum.selected_direction - 1]
        self.assertLessEqual(int(minimum_candidate["deleted_total"]), int(preserve_candidate["deleted_total"]))
        self.assertEqual(minimum_candidate["validation_errors"], [])

    def test_minimum_delete_cover_matches_brute_force(self) -> None:
        edges = [(0, 2, 0.4), (0, 3, 0.5), (1, 3, 0.6)]
        cover = _minimum_delete_cover(edges, {0, 1}, 4)
        vertices = {0, 1, 2, 3}
        optimum = 5
        for size in range(5):
            if any(
                all(left in subset or right in subset for left, right, _ in edges)
                for subset in (set(values) for values in itertools.combinations(vertices, size))
            ):
                optimum = size
                break
        self.assertEqual(len(cover), optimum)
        self.assertTrue(all(left in cover or right in cover for left, right, _ in edges))

    def test_deeper_layers_and_lattice_are_unchanged(self) -> None:
        structure = self.make_close_packed_slab("hcp")
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        result = surface_slip(structure, shape="triangle", center_atom=center, size=3)
        top = set(int(index) for index in analysis["top_indices_1based"])
        self.assertTrue(np.allclose(structure.lattice.matrix, result.structure.lattice.matrix))
        for original_index, output_index in result.original_to_output_index_1based.items():
            if original_index in top or output_index is None:
                continue
            self.assertTrue(
                np.allclose(
                    structure[original_index - 1].frac_coords,
                    result.structure[output_index - 1].frac_coords,
                    atol=1e-10,
                )
            )

    def test_continuous_wall_has_no_short_or_long_original_nn_edges(self) -> None:
        for stacking in ("fcc", "hcp"):
            structure = self.make_close_packed_slab(stacking, lateral=6)
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            ensemble = surface_registry_boundary_candidates(
                structure,
                shape="triangle",
                center_atom=center,
                size=5,
                density_deltas=(0,),
                construction_mode="continuous_wall",
            )
            self.assertEqual(ensemble.selected_transition_width_rows, 1)
            selected = next(item for item in ensemble.direction_evaluations if item["direction"] == ensemble.selected_direction)
            self.assertTrue(selected["valid"])
            self.assertEqual(selected["evaluated_widths"], [1])
            self.assertEqual(selected["transition_capacity"]["feasible_widths"], [1])
            self.assertEqual(selected["short_edge_count"], 0)
            self.assertEqual(selected["long_edge_count"], 0)
            self.assertLessEqual(float(selected["boundary_nn_max_A"]), 1.30 * float(analysis["d_nn_A"]) + 1e-8)
            self.assertLessEqual(float(selected["boundary_delaunay_max_edge_ratio"]), 1.30 + 1e-8)
            self.assertLessEqual(float(selected["boundary_max_void_radius_ratio"]), 0.85 + 1e-8)
            self.assertEqual(int(selected["undercoordinated_boundary_count"]), 0)
            self.assertEqual(int(selected["insufficient_second_layer_support_count"]), 0)
            candidate = ensemble.candidates[0]
            self.assertIn("shifted_interior", candidate.provenance)
            self.assertIn("unshifted_interior", candidate.provenance)
            self.assertTrue(any(label.startswith("boundary_") for label in candidate.provenance))
            top = set(int(index) for index in analysis["top_indices_1based"])
            for index in range(1, len(structure) + 1):
                if index in top:
                    continue
                self.assertTrue(np.allclose(structure[index - 1].frac_coords, candidate.structure[index - 1].frac_coords))

    def test_continuous_density_ensemble_includes_minus_zero_plus_one(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            center_atom=center,
            size=5,
            density_deltas=(-1, 0, 1),
            construction_mode="continuous_wall",
        )
        self.assertEqual({candidate.delta_n for candidate in ensemble.candidates}, {0, 1})
        self.assertTrue(any(int(item["delta_n"]) == -1 for item in ensemble.rejected_density_candidates))
        for candidate in ensemble.candidates:
            self.assertEqual(len(candidate.structure), len(structure) + candidate.delta_n)
            self.assertGreaterEqual(
                float(candidate.geometry_metrics["minimum_distance_after_density_change_A"]),
                0.75 * float(analysis["d_nn_A"]) - 1e-8,
            )
            topology = candidate.geometry_metrics["strict_transformed_topology"]
            self.assertLessEqual(float(topology["boundary_delaunay_max_edge_ratio"]), 1.30 + 1e-8)
            self.assertLessEqual(float(topology["boundary_max_void_radius_ratio"]), 0.85 + 1e-8)
        added = next(candidate for candidate in ensemble.candidates if candidate.delta_n == 1)
        self.assertEqual(added.geometry_metrics["addition_seed_records"][0]["seed_type"], "periodic_row_densification")

    def test_transition_width_capacity_fails_before_direction_evaluation(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        capacity = analyze_transition_width_capacity(
            structure,
            analysis,
            center_atom=center,
            shape="triangle",
            size=5,
            orientation=1,
        )
        self.assertEqual(capacity["feasible_widths"], [1])
        with self.assertRaisesRegex(ValueError, "cannot retain both full-shift and unshifted cores") as caught:
            surface_registry_boundary_candidates(
                structure,
                center_atom=center,
                size=5,
                transition_width_rows=2,
                density_deltas=(0,),
                construction_mode="continuous_wall",
            )
        self.assertIn("selected/top atoms", str(caught.exception))
        self.assertIn("3*w+1", str(caught.exception))

    def test_compact_patch_keeps_both_ideal_cores_and_reconstructs_only_outer_shell(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            shape="triangle",
            center_atom=center,
            size=2,
            slip_direction=1,
            delta_n_per_wall=(0,),
            max_candidates=6,
        )
        self.assertEqual(len(ensemble.requested_patch_indices_1based), 3)
        self.assertEqual(ensemble.analysis["boundary_model"], "compact_patch_shell")
        self.assertFalse(ensemble.analysis["soliton_wall_used"])
        self.assertFalse(ensemble.analysis["shifted_band_used"])
        self.assertEqual(ensemble.analysis["boundary_shell_rows"], 1)
        self.assertGreaterEqual(len(ensemble.candidates), 2)
        shift = np.asarray(analysis["slip_vectors_cart_A"][0], dtype=float)
        candidate = ensemble.candidates[0]
        selected = {index - 1 for index in ensemble.requested_patch_indices_1based}
        for original_index in selected:
            output_index = candidate.original_to_output_index_1based[original_index + 1]
            self.assertIsNotNone(output_index)
            movement = _mic_vector(
                structure,
                structure[original_index].coords,
                candidate.structure[int(output_index) - 1].coords,
            )
            self.assertTrue(np.allclose(movement, shift, atol=1e-8))
        self.assertEqual(candidate.geometry_metrics["mutable_patch_atom_count"], 0)
        self.assertLessEqual(candidate.geometry_metrics["core_max_lateral_error_A"], 1e-8)
        self.assertLessEqual(candidate.geometry_metrics["patch_edge_max_connector_distance_ratio"], 1.30 + 1e-8)
        self.assertTrue(any("long_gap_midpoint" in item["seed_type"] for item in candidate.geometry_metrics["addition_seed_records"]))

    def test_compact_parallelogram_with_six_atoms_no_longer_requires_soliton_core_depth(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            shape="parallelogram",
            center_atom=center,
            size=(2, 3),
            orientation=1,
            slip_direction=1,
            delta_n_per_wall=(0,),
            max_candidates=4,
        )
        self.assertEqual(len(ensemble.requested_patch_indices_1based), 6)
        self.assertEqual(ensemble.analysis["boundary_shell_rows"], 1)
        self.assertTrue(ensemble.candidates)
        self.assertTrue(all(candidate.geometry_metrics["core_seed_valid"] for candidate in ensemble.candidates))

    def test_periodic_stripe_pair_has_two_sided_core_capacity(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=8)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        capacity = analyze_transition_width_capacity(
            structure,
            analysis,
            center_atom=center,
            shape="stripe",
            size=3,
            orientation=1,
            domain_topology="periodic_stripe_pair",
        )
        self.assertEqual(capacity["feasible_widths"], [1])
        ensemble = surface_registry_boundary_candidates(
            structure,
            shape="stripe",
            center_atom=center,
            size=3,
            orientation=1,
            domain_topology="periodic_stripe_pair",
            density_deltas=(0,),
        )
        self.assertEqual(ensemble.analysis["domain_topology"], "periodic_stripe_pair")
        provenance = ensemble.candidates[0].provenance
        self.assertIn("shifted_interior", provenance)
        self.assertIn("unshifted_interior", provenance)
        self.assertTrue(any(label.startswith("boundary_") for label in provenance))
        metrics = ensemble.candidates[0].geometry_metrics
        self.assertTrue(metrics["core_seed_valid"])
        self.assertLessEqual(float(metrics["core_max_lateral_error_A"]), 1.0e-8)
        self.assertEqual(int(metrics["active_wall_count"]), 2)
        families = {candidate.geometry_metrics["candidate_family"] for candidate in ensemble.candidates}
        families.update(
            str(item.get("candidate_family"))
            for item in ensemble.rejected_density_candidates
            if item.get("candidate_family")
        )
        self.assertTrue({"continuous_linear", "continuous_cosine", "fk_tanh", "bridge_disregistry"} <= families)

    def test_milp_boundary_occupancy_enforces_exact_count_and_short_contacts(self) -> None:
        from pymatgen.core import Lattice, Structure

        structure = Structure(
            Lattice.orthorhombic(20.0, 20.0, 20.0),
            ["Cu", "Cu", "Cu"],
            [[5.0, 5.0, 5.0], [8.0, 5.0, 5.0], [15.0, 15.0, 5.0]],
            coords_are_cartesian=True,
        )
        solutions = _milp_wall_occupancies(
            structure,
            [0, 1],
            [2],
            [{"cart_coord": [11.0, 5.0, 5.0], "frac_coord": [0.55, 0.25, 0.25], "geometry_score": 1.0}],
            3,
            2.0,
            max_solutions=2,
        )
        self.assertEqual(len(solutions), 1)
        self.assertEqual(len(solutions[0]["deleted_indices_0based"]), 0)
        self.assertEqual(len(solutions[0]["additions"]), 1)

    def test_external_calculator_factory_registry_surface_and_paths(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=2)
        analysis = analyze_close_packed_surface(structure)
        spec = load_external_calculator_spec("ase.calculators.emt:EMT")
        preflight = validate_external_calculator(structure, spec)
        self.assertIn("ase.calculators.emt.EMT", preflight["calculator_class"])
        surface = sample_registry_energy_surface(
            structure,
            analysis,
            spec,
            grid=5,
            relax_normal=False,
        )
        self.assertEqual(surface["energy_call_count"], 25)
        self.assertEqual(np.asarray(surface["energy_eV_per_top_atom"]).shape, (5, 5))
        paths = registry_paths_for_slips(surface, analysis)
        self.assertEqual(set(paths), {1, 2, 3})
        for direction, path in paths.items():
            self.assertTrue(np.allclose(path[0], [0.0, 0.0, 0.0]))
            self.assertTrue(np.allclose(path[-1], analysis["slip_vectors_cart_A"][direction - 1]))

    def test_constrained_pre_relax_keeps_core_lateral_positions(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            center_atom=center,
            size=5,
            delta_n_per_wall=(0,),
            max_candidates=1,
        )
        candidate = ensemble.candidates[0]
        with tempfile.TemporaryDirectory() as tmp:
            result = pre_relax_boundary_candidate(
                candidate.structure,
                candidate.provenance,
                ensemble.analysis,
                candidate.direction,
                load_external_calculator_spec("ase.calculators.emt:EMT"),
                tmp,
                max_steps=1,
                fmax=0.5,
            )
        constrained = result["constrained_structure"]
        normal = np.cross(
            np.asarray(candidate.structure.lattice.matrix[0]),
            np.asarray(candidate.structure.lattice.matrix[1]),
        )
        normal /= np.linalg.norm(normal)
        for index in result["core_indices_1based"]:
            displacement = constrained[index - 1].coords - candidate.structure[index - 1].coords
            lateral = displacement - np.dot(displacement, normal) * normal
            self.assertLessEqual(float(np.linalg.norm(lateral)), 1.0e-8)
        self.assertIn("core_distorted", result)
        self.assertIn("registry_preserved", result)

    def test_strict_topology_flags_an_au_like_4_49_angstrom_boundary_gap(self) -> None:
        from pymatgen.core import Lattice, Structure

        structure = self.make_close_packed_slab("fcc", lateral=6)
        matrix = np.asarray(structure.lattice.matrix, dtype=float).copy()
        matrix[0] *= 2.939 / 3.2
        matrix[1] *= 2.939 / 3.2
        structure = Structure(Lattice(matrix), structure.species, structure.frac_coords)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            center_atom=center,
            size=5,
            density_deltas=(0,),
        )
        candidate = ensemble.candidates[0]
        malformed = candidate.structure.copy()
        boundary = [index for index, label in enumerate(candidate.provenance) if "boundary" in label]
        top = [index for index, label in enumerate(candidate.provenance) if label != "deeper_layer"]
        moved = boundary[0]
        neighbor = min(
            (index for index in top if index != moved),
            key=lambda index: malformed.get_distance(moved, index),
        )
        _, image = malformed[moved].distance_and_image(malformed[neighbor])
        neighbor_cart = malformed[neighbor].coords + malformed.lattice.get_cartesian_coords(image)
        vector = neighbor_cart - malformed[moved].coords
        vector /= np.linalg.norm(vector)
        malformed.translate_sites([moved], -vector * (4.490 - 2.939), frac_coords=False, to_unit_cell=True)
        metrics = _periodic_boundary_topology_metrics(
            malformed,
            top,
            set(boundary),
            [int(index) - 1 for index in analysis["second_indices_1based"]],
            float(analysis["d_nn_A"]),
            0.75,
            1.30,
        )
        self.assertTrue(
            float(metrics["boundary_delaunay_max_edge_ratio"]) > 1.30
            or int(metrics["undercoordinated_boundary_count"]) > 0
        )

    def test_project_generation_writes_vasp_package_and_preserves_sd(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=4)
            source = root / "POSCAR"
            selective = [[False, False, False] if site.frac_coords[2] < 0.3 else [True, True, True] for site in structure]
            Poscar(structure, comment="fcc slip source", selective_dynamics=selective).write_file(str(source))
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)

            preview = generate_surface_local_slip(
                project,
                source,
                shape="triangle",
                center_atom=center,
                size=2,
                preview_only=True,
            )
            self.assertEqual(preview["status"], "preview")
            self.assertFalse((root / "generated" / "surface_slip").exists())

            payload = generate_surface_local_slip(
                project,
                source,
                shape="triangle",
                center_atom=center,
                size=2,
                kspacing=0.25,
            )
            workdir = Path(payload["workdir"])
            self.assertEqual(workdir.parent, root / "generated" / "surface_slip")
            self.assertNotEqual(workdir.parent.name, "POSCAR")
            for name in (
                "POSCAR",
                "INCAR",
                "KPOINTS",
                "POTCAR",
                "slip.cif",
                "slip.xyz",
                "surface_slip_preview.xyz",
                "surface_slip_report.txt",
                "surface_slip_info.json",
            ):
                self.assertTrue((workdir / name).is_file(), name)
            kpoints = [line.strip() for line in (workdir / "KPOINTS").read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(int(kpoints[3].split()[2]), 1)
            self.assertIn("kspacing=0.250 A^-1", kpoints[0])
            output_poscar = Poscar.from_file(str(workdir / "POSCAR"), check_for_potcar=False)
            self.assertIsNotNone(output_poscar.selective_dynamics)
            self.assertEqual(output_poscar.comment, "fcc slip source")
            reused = generate_surface_local_slip(
                project,
                source,
                shape="triangle",
                center_atom=center,
                size=2,
                kspacing=0.25,
            )
            self.assertEqual(reused["status"], "reused_existing")
            other_source = root / "POSCAR_other"
            Poscar(structure, comment="different source bytes").write_file(str(other_source))
            with self.assertRaisesRegex(FileExistsError, "different or incomplete metadata"):
                generate_surface_local_slip(
                    project,
                    other_source,
                    shape="triangle",
                    center_atom=center,
                    size=2,
                    kspacing=0.25,
                )

    def test_boundary_ensemble_writes_light_seed_and_shortlisted_constrained_variant(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=6)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(
                root,
                WorkflowConfig(
                    potcar_root=root / "pots",
                    dry_run=True,
                    surface_slip_calculator_factory="ase.calculators.emt:EMT",
                    surface_slip_registry_grid=5,
                    surface_slip_max_steps=1,
                ),
            )
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)

            def fake_relax(candidate_structure, provenance, analysis_record, direction, spec, workdir, **kwargs):
                path = Path(workdir)
                path.mkdir(parents=True, exist_ok=True)
                (path / "constrained.traj").write_text("test", encoding="utf-8")
                (path / "released.traj").write_text("test", encoding="utf-8")
                return {
                    "constrained_structure": candidate_structure.copy(),
                    "released_structure": candidate_structure.copy(),
                    "constrained_converged": True,
                    "released_converged": True,
                    "constrained_energy_eV": -10.0,
                    "released_energy_eV": -10.5,
                    "domain_collapsed": False,
                    "domain_remaining_disregistry_ratio": 1.0,
                    "calculator": spec.identity,
                }

            fake_surface = {
                "cache_key": {},
                "grid": 5,
                "coordinates_uv": np.linspace(-0.5, 0.5, 5).tolist(),
                "energy_relative_eV_per_top_atom": np.zeros((5, 5)).tolist(),
                "energy_eV_per_top_atom": np.zeros((5, 5)).tolist(),
                "energy_call_count": 25,
            }
            with patch(
                "surface_workflow.workflows.surface_slip.sample_registry_energy_surface",
                return_value=fake_surface,
            ), patch(
                "surface_workflow.workflows.surface_slip.pre_relax_boundary_candidate",
                side_effect=fake_relax,
            ):
                payload = generate_surface_registry_boundary_ensemble(
                    project,
                    source,
                    center_atom=center,
                    size=5,
                    density_deltas=(0,),
                    max_candidates=1,
                    pre_relax=True,
                    registry_grid=5,
                    kspacing=0.25,
                )
            workdir = Path(payload["rows"][0]["workdir"])
            self.assertTrue((workdir / "seed" / "POSCAR").is_file())
            for stage in ("seed", "boundary_relax_constrained"):
                for image in ("top_view.png", "periodic_top_view.png"):
                    self.assertTrue((workdir / stage / image).is_file())
            self.assertFalse((workdir / "seed" / "INCAR").exists())
            self.assertFalse((workdir / "POSCAR").exists())
            for name in ("POSCAR", "INCAR", "KPOINTS", "POTCAR"):
                self.assertTrue((workdir / "boundary_relax_constrained" / name).is_file())
            region_xyz = workdir / "boundary_relax_constrained" / "boundary_regions.xyz"
            self.assertTrue(region_xyz.is_file())
            self.assertIn("surface_region", region_xyz.read_text(encoding="utf-8"))
            self.assertFalse((workdir / "full_release_validation").exists())
            self.assertFalse((workdir / "boundary_relax_constrained" / "vasp.lsf").exists())
            metadata = json.loads((workdir / "surface_slip_info.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["pre_relax"]["recommended_variant"], "boundary_relax_constrained")
            self.assertFalse(metadata["pre_relax"]["domain_collapsed"])
            constrained_poscar = Poscar.from_file(str(workdir / "boundary_relax_constrained" / "POSCAR"))
            for index, label in enumerate(metadata["candidate"]["provenance"]):
                if label in {"shifted_interior", "unshifted_interior"}:
                    flags = constrained_poscar.selective_dynamics or [[True]*3 for _ in constrained_poscar.structure]
                    self.assertEqual(list(map(bool, flags[index])), [True, True, True])
            self.assertTrue(metadata["boundary_constraint"]["core_normal_motion_representable"])
            self.assertEqual(payload["rows"][0]["energy_rank_within_delta_n"], 1)
            self.assertEqual(payload["lightweight_seed_count"], 1)
            self.assertEqual(payload["constrained_vasp_count"], 1)
            self.assertEqual(payload["full_release_validation_count"], 0)
            audited = _load_registry_boundary_source(project, workdir)
            self.assertEqual(audited["source_relaxation"], "geometry_seed")
            loaded = _load_registry_boundary_source(project, workdir, source_structure_policy="auto_relaxed")
            self.assertEqual(loaded["source_relaxation"], "external_potential_boundary_constrained")
            self.assertEqual(Path(loaded["structure_path"]), workdir / "boundary_relax_constrained" / "POSCAR")

    def test_failed_vasp_preflight_leaves_no_partial_output(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=4)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            project = Project(root, WorkflowConfig(potcar_root=root / "missing-pots", dry_run=True))
            output = root / "generated" / "surface_slip"
            with self.assertRaisesRegex(RuntimeError, "VASP package preflight failed"):
                generate_surface_local_slip(
                    project,
                    source,
                    shape="triangle",
                    center_atom=center,
                    size=2,
                )
            self.assertFalse(output.exists())

    def test_batched_slab_distances_match_scalar_mic_for_skew_cell(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=4)
        coordinates = [structure[index].coords for index in range(12)]
        matrix = _distance_matrix_2d_pbc(structure, coordinates)
        for left in range(len(coordinates)):
            for right in range(len(coordinates)):
                self.assertAlmostEqual(
                    float(matrix[left, right]),
                    float(np.linalg.norm(_mic_vector(structure, coordinates[left], coordinates[right]))),
                    places=10,
                )

    def test_long_gap_midpoint_gets_buckling_and_bridge_adatom_height_families(self) -> None:
        from pymatgen.core import Lattice, Structure

        d_nn = 2.939
        gap = 4.490
        structure = Structure(
            Lattice.orthorhombic(20.0, 20.0, 20.0),
            ["Au", "Au"],
            [[2.0, 5.0, 8.0], [2.0 + gap, 5.0, 8.0]],
            coords_are_cartesian=True,
        )
        seed = {
            "seed_type": "long_gap_midpoint",
            "provenance": "added_cross_boundary",
            "cart_coord": [2.0 + 0.5 * gap, 5.0, 8.0],
            "frac_coord": structure.lattice.get_fractional_coords([2.0 + 0.5 * gap, 5.0, 8.0]).tolist(),
            "support_indices_1based": [1, 2],
            "geometry_score": 1.0,
        }
        variants = _expand_boundary_seed_heights(
            structure,
            [seed],
            d_nn,
            height_policy="planar_and_outward",
            buckling_max_ratio=0.30,
            bridge_adatom_max_ratio=0.75,
        )
        by_family = {item["height_family"]: item for item in variants}
        self.assertEqual(set(by_family), {"planar", "buckled_outward", "bridge_adatom"})
        expected = float(np.sqrt(d_nn**2 - (0.5 * gap) ** 2))
        bridge = by_family["bridge_adatom"]
        self.assertAlmostEqual(float(bridge["normal_offset_A"]), expected, delta=0.02)
        for distance in bridge["initial_support_bond_lengths_A"]:
            self.assertAlmostEqual(float(distance), d_nn, delta=0.02)

    def test_single_slip_candidate_reports_c3_direction_star_not_false_c3(self) -> None:
        structure = self.make_close_packed_slab("fcc", lateral=6)
        analysis = analyze_close_packed_surface(structure)
        center = self.center_top_atom(structure, analysis)
        ensemble = surface_registry_boundary_candidates(
            structure,
            center_atom=center,
            size=3,
            max_candidates=2,
        )
        symmetry = ensemble.candidates[0].geometry_metrics["symmetry"]
        self.assertTrue(symmetry["c3_relates_directions"])
        self.assertEqual(set(symmetry["direction_star"]), {1, 2, 3})
        self.assertFalse(symmetry["single_candidate_has_c3"])

    def test_full_release_package_requires_converged_constrained_result(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=6)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            generated = generate_surface_registry_boundary_ensemble(
                project,
                source,
                center_atom=center,
                size=3,
                density_deltas=(0,),
                delta_n_per_wall=(0,),
                max_candidates=1,
                kspacing=0.25,
            )
            candidate_dir = Path(generated["rows"][0]["workdir"])
            with self.assertRaises(FileNotFoundError):
                prepare_surface_slip_full_release_validation(project, candidate_dir, kspacing=0.25)
            constrained = candidate_dir / "boundary_relax_constrained"
            (constrained / "CONTCAR").write_text(
                (constrained / "POSCAR").read_text(encoding="utf-8"), encoding="utf-8"
            )
            (constrained / "OUTCAR").write_text("reached required accuracy\n", encoding="utf-8")
            payload = prepare_surface_slip_full_release_validation(project, candidate_dir, kspacing=0.25)
            target = Path(payload["output_dir"])
            self.assertTrue((target / "POSCAR").is_file())
            self.assertTrue((target / "INCAR").is_file())
            self.assertFalse((target / "vasp.lsf").exists())
            full_poscar = Poscar.from_file(str(target / "POSCAR"))
            metadata = json.loads((candidate_dir / "surface_slip_info.json").read_text(encoding="utf-8"))
            for index, label in enumerate(metadata["candidate"]["provenance"]):
                if label in {"shifted_interior", "unshifted_interior"}:
                    self.assertEqual(list(map(bool, full_poscar.selective_dynamics[index])), [True, True, True])

    def test_interactive_menu_requires_confirmation_before_writing(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=4)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            project = Project(root, WorkflowConfig(dry_run=True))
            output = root / "generated" / "surface_slip"
            answers = [
                "04",
                "2",
                "1",
                "",
                str(center),
                "patch",
                "triangle",
                "3",
                "1",
                "-3",
                "3",
                "1",
                "3",
                "no",
                "0.25",
                str(output),
                "",
                "all",
                "no",
                "",
                "0",
            ]
            with patch("builtins.input", side_effect=answers), patch("sys.stdout", new_callable=io.StringIO) as stdout:
                surface_menu(project, MenuContext(root=root, cwd=root))
            text = stdout.getvalue()
            self.assertIn("Surface local registry slip preview", text)
            self.assertNotIn("Change advanced geometry tolerances?", text)
            self.assertIn("no VASP job will be submitted", text)
            self.assertIn("Cancelled after preview", text)
            self.assertFalse(output.exists())

    def test_boundary_aware_adsorption_uses_provenance_and_writes_vasp_package(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=6)
            source = root / "POSCAR"
            Poscar(structure).write_file(str(source))
            for element, enmax in (("Cu", 337.0), ("H", 250.0)):
                potcar = root / "pots" / element / "POTCAR"
                potcar.parent.mkdir(parents=True, exist_ok=True)
                potcar.write_text(f"{element} POTCAR\nENMAX = {enmax:.3f}; ENMIN = 200.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            slip = generate_surface_registry_boundary_ensemble(
                project,
                source,
                center_atom=center,
                size=5,
                density_deltas=(0,),
                max_candidates=1,
                kspacing=0.25,
            )
            candidate_dir = Path(slip["rows"][0]["workdir"])
            stitch_preview = generate_boundary_aware_adsorption(
                project,
                candidate_dir,
                adsorbate_element="H",
                max_output_structures=2,
                preview_only=True,
            )
            self.assertEqual(
                stitch_preview["counts"],
                {"unshifted_interior": 0, "shifted_interior": 0, "boundary": 1},
            )
            self.assertEqual(stitch_preview["site_scope"], "cross_boundary")
            self.assertTrue(stitch_preview["sites"])
            self.assertTrue(all(site["region"] == "cross_boundary" for site in stitch_preview["sites"]))
            self.assertTrue(all(site["connects_both_domains"] for site in stitch_preview["sites"]))
            self.assertTrue(
                all(len(site["initial_support_bond_lengths_A"]) in {2, 3} for site in stitch_preview["sites"])
            )
            self.assertTrue(any(site["site_label"] == "local_threefold" for site in stitch_preview["sites"]))
            self.assertTrue(any("radius_scan" in site["height_source"] for site in stitch_preview["sites"]))
            manual_sites = enumerate_boundary_aware_adsorption_sites(
                Poscar.from_file(
                    str(Path(slip["rows"][0]["recommended_workdir"]) / "POSCAR"),
                    check_for_potcar=False,
                ).structure,
                slip["ensemble"]["candidates"][0]["provenance"],
                2.1,
                adsorbate_element="H",
                site_scope="cross_boundary",
                height_mode="manual",
            )
            self.assertTrue(manual_sites)
            self.assertTrue(all(site["height_source"] == "manual" for site in manual_sites))

            reference = structure.copy()
            top_index = int(analysis["top_indices_1based"][0]) - 1
            reference.append("H", np.asarray(reference[top_index].coords) + np.array([0.0, 0.0, 1.8]), coords_are_cartesian=True)
            reference_path = root / "POSCAR_reference_CuH"
            Poscar(reference).write_file(str(reference_path))
            reference_preview = generate_boundary_aware_adsorption(
                project,
                candidate_dir,
                adsorbate_element="H",
                height_mode="reference_bond",
                reference_poscars=[reference_path],
                max_output_structures=1,
                preview_only=True,
            )
            self.assertTrue(reference_preview["reference_bond_info"]["valid"])
            self.assertTrue(any("reference_bond" in site["height_source"] for site in reference_preview["sites"]))
            preview = generate_boundary_aware_adsorption(
                project,
                candidate_dir,
                adsorbate_element="H",
                unshifted_count=1,
                shifted_count=1,
                boundary_count=1,
                max_output_structures=2,
                preview_only=True,
            )
            regions = {site["region"] for site in preview["sites"]}
            self.assertTrue({"shifted_interior", "unshifted_interior", "boundary", "cross_boundary"} <= regions)
            self.assertTrue(any(site["connects_both_domains"] for site in preview["sites"]))
            self.assertEqual(preview["site_scope"], "regional")
            payload = generate_boundary_aware_adsorption(
                project,
                candidate_dir,
                adsorbate_element="H",
                unshifted_count=1,
                shifted_count=1,
                boundary_count=1,
                max_output_structures=1,
                kspacing=0.25,
            )
            self.assertEqual(len(payload["rows"]), 1)
            self.assertFalse(payload["job_submitted"])
            self.assertFalse(payload["lsf_created"])
            workdir = Path(payload["rows"][0]["workdir"])
            for name in ("POSCAR", "INCAR", "KPOINTS", "POTCAR", "case_info.json"):
                self.assertTrue((workdir / name).is_file(), name)
            self.assertFalse((workdir / "vasp.lsf").exists())
            mesh = [line.strip() for line in (workdir / "KPOINTS").read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(int(mesh[3].split()[2]), 1)

    def test_strict_c3_domain_adsorption_preserves_audited_slab_and_writes_vasp(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=8)
            analysis = analyze_close_packed_surface(structure)
            center = self.center_top_atom(structure, analysis)
            ensemble = surface_c3_triangle_boundary_candidates(
                structure,
                center_atom=center,
                size=6,
                orientation="up",
                delta_n=(0,),
                height_mode="planar",
            )
            candidate = ensemble.candidates[0]
            source_dir = root / "candidate"
            source_dir.mkdir()
            selective = [[True, True, False] for _ in candidate.structure]
            Poscar(candidate.structure, selective_dynamics=selective, sort_structure=False).write_file(
                str(source_dir / "POSCAR")
            )
            metadata = {
                "candidate": candidate.as_dict(),
                "output_layout": "flat_constrained",
                "registry_domain_analysis": {
                    "strict_c3": True,
                    "c3_center": ensemble.analysis["c3_center"],
                    "basis_u_cart_A": ensemble.analysis["basis_u_cart_A"],
                    "basis_v_cart_A": ensemble.analysis["basis_v_cart_A"],
                    "d_nn_A": ensemble.analysis["d_nn_A"],
                },
            }
            (source_dir / "surface_slip_info.json").write_text(json.dumps(metadata), encoding="utf-8")
            for element, enmax in (("Cu", 337.0), ("H", 250.0)):
                potcar = root / "pots" / element / "POTCAR"
                potcar.parent.mkdir(parents=True, exist_ok=True)
                potcar.write_text(f"{element} POTCAR\nENMAX = {enmax:.3f}; ENMIN = 200.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))
            preview = generate_boundary_aware_adsorption(
                project,
                source_dir,
                adsorbate_element="H",
                shifted_recipe=DomainAdsorptionRecipe("top", "one_c3_orbit"),
                unshifted_recipe=DomainAdsorptionRecipe("top", "off"),
                boundary_orbit_count=0,
                max_output_structures=1,
                preview_only=True,
            )
            self.assertEqual(preview["symmetry_policy"], "strict_c3")
            self.assertEqual(preview["combination_count"], 1)
            payload = generate_boundary_aware_adsorption(
                project,
                source_dir,
                adsorbate_element="H",
                shifted_recipe=DomainAdsorptionRecipe("top", "one_c3_orbit"),
                unshifted_recipe=DomainAdsorptionRecipe("top", "off"),
                boundary_orbit_count=0,
                max_output_structures=1,
                kspacing=0.25,
            )
            row = payload["rows"][0]
            self.assertTrue(row["slab_coordinates_unchanged"])
            self.assertLessEqual(float(row["slab_coordinate_max_deviation_A"]), 1.0e-12)
            workdir = Path(row["workdir"])
            written = Poscar.from_file(str(workdir / "POSCAR"), check_for_potcar=False)
            self.assertTrue(np.allclose(
                [site.coords for site in written.structure[: len(candidate.structure)]],
                [site.coords for site in candidate.structure],
                atol=1.0e-8,
            ))
            incar = (workdir / "INCAR").read_text(encoding="utf-8")
            self.assertIn("ISYM = 2", incar)
            self.assertIn("LDIPOL = .TRUE.", incar)
            self.assertIn("IDIPOL = 3", incar)
            self.assertTrue((workdir / "adsorption_regions.xyz").is_file())
            self.assertFalse((workdir / "vasp.lsf").exists())

            boundary_preview = generate_boundary_aware_adsorption(
                project,
                source_dir,
                adsorbate_element="H",
                shifted_recipe=DomainAdsorptionRecipe("top", "off", 0),
                unshifted_recipe=DomainAdsorptionRecipe("top", "off", 0),
                boundary_adsorbate_count=3,
                max_output_structures=2,
                preview_only=True,
                return_prepared_plan=True,
            )
            self.assertEqual(boundary_preview["counts"]["boundary"], 3)
            self.assertTrue(all(
                sum(site["region"] == "boundary" for site in combo)
                == 3
                for combo in boundary_preview["_prepared_plan"]["combos"]
            ))

            # The old height/index layer grouping mislabeled these as fcc.
            # Actual post-slip second-layer projections identify them as hcp;
            # the fcc sublattice has no C3-compatible r3 phase for this center.
            with self.assertRaises(InfeasibleDomainAdsorptionError):
                generate_boundary_aware_adsorption(
                    project, source_dir, adsorbate_element="H",
                    shifted_recipe=DomainAdsorptionRecipe("fcc_hollow", "sqrt3xsqrt3_R30", 3),
                    boundary_adsorbate_count=0, preview_only=True,
                )
            sqrt_preview = generate_boundary_aware_adsorption(
                project,
                source_dir,
                adsorbate_element="H",
                shifted_recipe=DomainAdsorptionRecipe("hcp_hollow", "sqrt3xsqrt3_R30", 3),
                unshifted_recipe=DomainAdsorptionRecipe("top", "off", 0),
                boundary_adsorbate_count=0,
                max_output_structures=3,
                preview_only=True,
                return_prepared_plan=True,
            )
            self.assertEqual(sqrt_preview["counts"]["shifted_interior"], 3)
            self.assertTrue(all(len(combo) == 3 for combo in sqrt_preview["_prepared_plan"]["combos"]))
            second = [site for site, label in zip(candidate.structure, candidate.provenance)
                      if label == "deeper_layer" and abs(site.coords[2] - 14.1) < 1e-6]
            self.assertTrue(second)
            for combo in sqrt_preview["_prepared_plan"]["combos"]:
                for target in combo:
                    point = np.asarray(target["cart_coord"])
                    # Check the actual 2D periodic projection, independent of
                    # the classifier's label and the adsorption height.
                    fractions = candidate.structure.lattice.get_fractional_coords(point)
                    distances = []
                    for site in second:
                        projected = np.asarray(site.frac_coords).copy()
                        projected[2] = fractions[2]
                        distances.append(candidate.structure.lattice.get_distance_and_image(fractions, projected)[0])
                    self.assertLess(min(distances), 1e-6)

    def test_exact_c3_orbit_subsets_preserve_whole_orbits(self) -> None:
        orbits = [
            [{"cart_coord": [float(index), float(member), 0.0]} for member in range(3)]
            for index in range(4)
        ]
        subsets = _exact_c3_orbit_subsets(orbits, 9)
        self.assertEqual(len(subsets), 4)
        self.assertTrue(all(len(subset) == 3 for subset in subsets))
        self.assertTrue(all(sum(len(orbit) for orbit in subset) == 9 for subset in subsets))

    def test_exact_c3_orbit_recipe_selects_three_triplets_without_fixed_center(self) -> None:
        from pymatgen.core import Lattice, Structure

        slab = Structure(
            Lattice.hexagonal(20.0, 20.0),
            ["Au"] * 10,
            [[0.05 * index, 0.02 * index, 0.4] for index in range(10)],
        )
        provenance = ["shifted_interior"] * 10
        lateral_sites = [
            {
                "cart_coord": list(map(float, slab[index].coords)),
                "frac_coord": list(map(float, slab[index].frac_coords)),
                "region": "shifted_interior",
                "raw_site_type": "ontop",
                "site_label": "top",
                "support_indices_1based": [index + 1],
                "height_variant": "radius_scan_1.00",
            }
            for index in range(10)
        ]
        orbits = [
            [dict(lateral_sites[index]) for index in group]
            for group in ((0, 1, 2), (3, 4, 5), (6, 7, 8), (9,))
        ]
        context = {"d_nn_A": 2.9}
        with patch(
            "surface_workflow.workflows.adsorption._strict_height_variants",
            return_value=lateral_sites,
        ), patch(
            "surface_workflow.workflows.adsorption._c3_site_orbits",
            return_value=orbits,
        ):
            patterns = _domain_site_patterns(
                slab,
                provenance,
                "shifted_interior",
                DomainAdsorptionRecipe("top", "c3_orbit_subset", 9),
                context,
                "Te",
                "radius_scan",
                None,
                None,
                2.0,
                raw_sites=lateral_sites,
            )
        self.assertEqual(len(patterns), 1)
        self.assertEqual(patterns[0]["c3_orbit_sizes"], [3, 3, 3])
        self.assertFalse(patterns[0]["contains_c3_fixed_site"])
        self.assertEqual(len(patterns[0]["targets"]), 9)
        self.assertNotIn(lateral_sites[9]["cart_coord"], [item["cart_coord"] for item in patterns[0]["targets"]])

    def test_exact_c3_orbit_recipe_reports_structured_feasible_counts(self) -> None:
        from pymatgen.core import Lattice, Structure

        slab = Structure(Lattice.cubic(20.0), ["Au"] * 3, [[0, 0, 0.4], [0.2, 0, 0.4], [0, 0.2, 0.4]])
        provenance = ["shifted_interior"] * 3
        lateral_sites = [
            {
                "cart_coord": list(map(float, site.coords)),
                "frac_coord": list(map(float, site.frac_coords)),
                "region": "shifted_interior",
                "raw_site_type": "ontop",
                "site_label": "top",
                "support_indices_1based": [index + 1],
                "height_variant": "radius_scan_1.00",
            }
            for index, site in enumerate(slab)
        ]
        with patch(
            "surface_workflow.workflows.adsorption._strict_height_variants",
            return_value=lateral_sites,
        ), patch(
            "surface_workflow.workflows.adsorption._c3_site_orbits",
            return_value=[[dict(item) for item in lateral_sites]],
        ):
            with self.assertRaises(InfeasibleDomainAdsorptionError) as caught:
                _domain_site_patterns(
                    slab,
                    provenance,
                    "shifted_interior",
                    DomainAdsorptionRecipe("top", "c3_orbit_subset", 9),
                    {"d_nn_A": 2.9},
                    "Te",
                    "radius_scan",
                    None,
                    None,
                    2.0,
                    raw_sites=lateral_sites,
                )
        self.assertEqual(caught.exception.feasible_counts, [3])
        self.assertEqual(caught.exception.region, "shifted_interior")

    def test_c3_orbit_subset_is_a_normalized_public_recipe(self) -> None:
        recipe = _normalize_domain_recipe(DomainAdsorptionRecipe("fcc_hollow", "c3_orbit_subset", 9))
        self.assertEqual(recipe, DomainAdsorptionRecipe("fcc_hollow", "c3_orbit_subset", 9))

    def test_radius_scan_defaults_to_one_height_and_explicit_scan_keeps_three(self) -> None:
        from pymatgen.core import Lattice, Structure

        slab = Structure(Lattice.cubic(20.0), ["Au"], [[0.5, 0.5, 0.4]])
        lateral = {
            "cart_coord": list(map(float, slab[0].coords)),
            "frac_coord": list(map(float, slab[0].frac_coords)),
            "support_indices_1based": [1],
            "region": "shifted_interior",
            "raw_site_type": "ontop",
            "site_label": "top",
        }
        recommended = _strict_height_variants(
            slab, [lateral], "Te", "radius_scan", None, None, 2.0,
            height_sampling_policy="recommended",
        )
        scan = _strict_height_variants(
            slab, [lateral], "Te", "radius_scan", None, None, 2.0,
            height_sampling_policy="scan",
        )
        self.assertEqual([item["height_variant"] for item in recommended], ["radius_scan_1.00"])
        self.assertEqual(
            [item["height_variant"] for item in scan],
            ["radius_scan_0.95", "radius_scan_1.00", "radius_scan_1.05"],
        )

    def test_infeasible_template_does_not_recommend_non_template_c3_fallback(self) -> None:
        from pymatgen.core import Lattice, Structure

        slab = Structure(Lattice.cubic(20.0), ["Au"], [[0.5, 0.5, 0.4]])
        target = {
            "cart_coord": [10.0, 10.0, 10.0],
            "region": "shifted_interior",
            "site_label": "fcc_hollow",
        }

        def fake_patterns(*args, **kwargs):
            candidate_recipe = args[3]
            if candidate_recipe.site_type == "fcc_hollow" and candidate_recipe.coverage == "c3_orbit_subset":
                return [{
                    "targets": [dict(target) for _ in range(9)],
                    "c3_orbit_sizes": [3, 3, 3],
                    "contains_c3_fixed_site": False,
                    "geometry_score": {"minimum_pair_distance_A": 2.9},
                }]
            raise InfeasibleDomainAdsorptionError(
                "unavailable", region="shifted_interior", recipe=candidate_recipe,
            )

        with patch("surface_workflow.workflows.adsorption._domain_site_patterns", side_effect=fake_patterns):
            suggestions = _domain_recipe_suggestions(
                slab,
                ["shifted_interior"],
                "shifted_interior",
                DomainAdsorptionRecipe("fcc_hollow", "sqrt3xsqrt3_r30", 9),
                {},
                "Te",
                "radius_scan",
                None,
                None,
                2.0,
                height_sampling_policy="recommended",
                raw_sites=[],
            )
        self.assertFalse(any(item["coverage"] == "c3_orbit_subset" for item in suggestions))

    def test_strict_template_all_emits_every_exact_c3_vacancy_subset(self) -> None:
        from pymatgen.core import Lattice, Structure

        slab = Structure(Lattice.hexagonal(60.0, 20.0), ["Au"], [[0.5, 0.5, 0.4]])
        center = np.asarray(slab[0].coords, dtype=float)
        u = np.array([3.0, 0.0, 0.0])
        v = np.array([1.5, 3.0 * math.sqrt(3.0) / 2.0, 0.0])
        integer_orbits = [
            ((3, 0), (-3, 3), (0, -3)),
            ((3, 3), (-6, 3), (3, -6)),
            ((6, 0), (-6, 6), (0, -6)),
            ((6, 3), (-9, 6), (3, -9)),
        ]
        lateral_sites = []
        orbits = []
        for orbit_index, integer_orbit in enumerate(integer_orbits):
            orbit = []
            for first, second in integer_orbit:
                cart = center + first * u + second * v
                target = {
                    "cart_coord": cart.tolist(),
                    "frac_coord": slab.lattice.get_fractional_coords(cart).tolist(),
                    "region": "shifted_interior",
                    "raw_site_type": "ontop",
                    "site_label": "top",
                    "support_indices_1based": [1],
                    "height_variant": "radius_scan_1.00",
                    "orbit_index": orbit_index,
                }
                lateral_sites.append(target)
                orbit.append(dict(target))
            orbits.append(orbit)
        context = {
            "center_cart_A": center,
            "basis_u_cart_A": u,
            "basis_v_cart_A": v,
            "d_nn_A": 3.0,
            "mapping_tolerance_A": 0.09,
        }
        with patch(
            "surface_workflow.workflows.adsorption._strict_height_variants",
            return_value=lateral_sites,
        ), patch(
            "surface_workflow.workflows.adsorption._c3_site_orbits",
            return_value=orbits,
        ):
            all_patterns = _domain_site_patterns(
                slab,
                ["shifted_interior"],
                "shifted_interior",
                DomainAdsorptionRecipe("top", "sqrt3xsqrt3_R30", 9),
                context,
                "Te",
                "radius_scan",
                None,
                None,
                2.0,
                max_patterns=1,
                template_subset_policy="all",
                raw_sites=lateral_sites,
            )
            best_patterns = _domain_site_patterns(
                slab,
                ["shifted_interior"],
                "shifted_interior",
                DomainAdsorptionRecipe("top", "sqrt3xsqrt3_R30", 9),
                context,
                "Te",
                "radius_scan",
                None,
                None,
                2.0,
                template_subset_policy="best_per_phase",
                raw_sites=lateral_sites,
            )
        self.assertEqual(len(all_patterns), 4)
        self.assertEqual(len(best_patterns), 1)
        self.assertTrue(all(pattern["c3_orbit_sizes"] == [3, 3, 3] for pattern in all_patterns))
        self.assertTrue(all(pattern["template_vacant_site_count"] == 3 for pattern in all_patterns))
        self.assertTrue(all(
            float(pattern["geometry_score"]["minimum_pair_distance_A"])
            >= math.sqrt(3.0) * 3.0 - 1.0e-8
            for pattern in all_patterns
        ))

    def test_strict_domain_accepts_inward_perimeter_support_but_not_frame_only(self) -> None:
        provenance = ["shifted_interior", "boundary_shifted_side", "added_cross_boundary"]
        inward_hollow = {"raw_site_type": "hollow", "support_indices_1based": [1, 2]}
        frame_bridge = {"raw_site_type": "bridge", "support_indices_1based": [2]}
        seam_hollow = {"raw_site_type": "hollow", "support_indices_1based": [1, 3]}
        self.assertTrue(_strict_domain_site_membership(inward_hollow, provenance, "shifted_interior")[0])
        self.assertFalse(_strict_domain_site_membership(frame_bridge, provenance, "shifted_interior")[0])
        self.assertFalse(_strict_domain_site_membership(seam_hollow, provenance, "shifted_interior")[0])

    def test_exact_template_large_output_requires_explicit_write_authorization(self) -> None:
        from pymatgen.core import Lattice, Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            slab = Structure(Lattice.hexagonal(3.0, 20.0), ["Au"], [[0.0, 0.0, 0.4]])
            loaded = {
                "structure": slab,
                "warnings": [],
                "provenance": ["shifted_interior"],
                "metadata": {},
                "workdir": root,
                "structure_path": root / "POSCAR",
                "relaxed_source": False,
                "source_relaxation": "geometry_seed",
                "candidate": {"candidate_id": "large-template"},
            }
            combinations = [tuple() for _ in range(101)]
            audit = {
                "boundary_adsorbate_count_requested": 0,
                "unique_lateral_configuration_count": 101,
            }
            project = Project(root, WorkflowConfig(dry_run=True))
            kwargs = {
                "source": root,
                "adsorbate_element": "Te",
                "shifted_recipe": DomainAdsorptionRecipe("top", "sqrt3xsqrt3_R30", 9),
                "unshifted_recipe": DomainAdsorptionRecipe("top", "off", 0),
                "boundary_adsorbate_count": 0,
                "large_output_threshold": 100,
            }
            with patch(
                "surface_workflow.workflows.adsorption._load_registry_boundary_source",
                return_value=loaded,
            ), patch(
                "surface_workflow.workflows.adsorption._strict_c3_adsorption_combinations",
                return_value=(combinations, audit),
            ):
                preview = generate_boundary_aware_adsorption(project, preview_only=True, **kwargs)
                self.assertEqual(preview["combination_count"], 101)
                self.assertTrue(preview["large_output_confirmation_required"])
                with self.assertRaisesRegex(ValueError, "allow_large_output=True"):
                    generate_boundary_aware_adsorption(project, preview_only=False, **kwargs)

    def test_generated_surface_discovery_is_strict_and_uses_metadata_fallback(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=4)
            first = root / "generated" / "surface" / "surface_111" / "termination_1" / "6_layers" / "4x4"
            second = root / "generated" / "surface" / "Mg_0001_P63-mmc194" / "termination_2" / "8_layers" / "5x5"
            first.mkdir(parents=True)
            second.mkdir(parents=True)
            Poscar(structure).write_file(str(first / "POSCAR"))
            Poscar(structure).write_file(str(second / "POSCAR"))
            (first / "workflow.json").write_text(
                '{"surface_hkl":"111","termination_index":1,"requested_layers":6,"supercell_label":"4x4","n_atoms":96}',
                encoding="utf-8",
            )
            (second / "workflow.json").write_text("{not valid json", encoding="utf-8")
            (second.parents[2] / "surface_family.json").write_text(
                '{"material_formula":"Mg","surface_hkl":"0001","bulk_space_group_symbol":"P63/mmc","bulk_space_group_number":194}',
                encoding="utf-8",
            )
            bulk = root / "generated" / "surface" / "bulk_standardized"
            bulk.mkdir(parents=True)
            Poscar(structure).write_file(str(bulk / "POSCAR_primitive"))
            unrelated = root / "generated" / "surface" / "misc"
            unrelated.mkdir(parents=True)
            Poscar(structure).write_file(str(unrelated / "POSCAR"))

            records = discover_generated_surface_slab_poscars(Project(root, WorkflowConfig(dry_run=True)))
            self.assertEqual(len(records), 2)
            self.assertEqual(records[0]["metadata_source"], "surface_family.json")
            self.assertEqual(records[0]["surface_hkl"], "0001")
            self.assertEqual(records[1]["metadata_source"], "workflow.json")
            self.assertEqual(records[1]["n_atoms"], 96)
            self.assertNotIn("bulk_standardized", " ".join(record["poscar"] for record in records))

    def test_surface_slip_picker_supports_all_four_single_source_modes(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            structure = self.make_close_packed_slab("fcc", lateral=4)
            project = Project(root, WorkflowConfig(dry_run=True))

            generated = root / "generated" / "surface" / "surface_111" / "termination_1" / "6_layers" / "4x4"
            generated.mkdir(parents=True)
            Poscar(structure).write_file(str(generated / "POSCAR"))
            with patch("builtins.input", side_effect=["1", "1"]):
                self.assertEqual(choose_surface_slip_poscar(project, MenuContext(root=root, cwd=root)), generated / "POSCAR")

            current = root / "current"
            current.mkdir()
            Poscar(structure).write_file(str(current / "POSCAR_A"))
            Poscar(structure).write_file(str(current / "POSCAR_B"))
            with patch("builtins.input", side_effect=["2", "all", "2"]), patch("sys.stdout", new_callable=io.StringIO) as stdout:
                selected = choose_surface_slip_poscar(project, MenuContext(root=root, cwd=current))
            self.assertEqual(selected, current / "POSCAR_B")
            self.assertIn("Please enter one valid POSCAR number", stdout.getvalue())

            recursive_current = root / "recursive-current"
            nested_current = recursive_current / "nested" / "slab"
            nested_current.mkdir(parents=True)
            Poscar(structure).write_file(str(nested_current / "POSCAR_A"))
            Poscar(structure).write_file(str(nested_current / "POSCAR_B"))
            with patch("builtins.input", side_effect=["2", "1", "all", "2"]), patch(
                "sys.stdout", new_callable=io.StringIO
            ) as stdout:
                selected = choose_surface_slip_poscar(
                    project,
                    MenuContext(root=root, cwd=recursive_current),
                    recursive_current=True,
                )
            self.assertEqual(selected, nested_current / "POSCAR_B")
            self.assertIn("Current directory recursive search", stdout.getvalue())
            self.assertIn("Directories containing POSCAR files", stdout.getvalue())
            self.assertIn("Please enter one valid POSCAR number", stdout.getvalue())

            inputs = root / "inputs" / "library"
            inputs.mkdir(parents=True)
            Poscar(structure).write_file(str(inputs / "POSCAR_input"))
            with patch("builtins.input", side_effect=["3", "1", "1"]):
                self.assertEqual(choose_surface_slip_poscar(project, MenuContext(root=root, cwd=root)), inputs / "POSCAR_input")

            manual = root / "external" / "nested"
            manual.mkdir(parents=True)
            Poscar(structure).write_file(str(manual / "POSCAR_manual"))
            with patch("builtins.input", side_effect=["4", str(root / "external"), "1", "1"]):
                self.assertEqual(choose_surface_slip_poscar(project, MenuContext(root=root, cwd=root)), manual / "POSCAR_manual")

    def test_strict_failure_paths(self) -> None:
        from pymatgen.core import Lattice, Structure

        structure = self.make_close_packed_slab("fcc", lateral=4)
        analysis = analyze_close_packed_surface(structure)
        with self.assertRaisesRegex(ValueError, "not in the detected top layer"):
            surface_slip(structure, center_atom=int(analysis["third_indices_1based"][0]))
        center = self.center_top_atom(structure, analysis)
        with self.assertRaisesRegex(ValueError, "multiple lattice sites"):
            surface_slip(structure, shape="hexagon", center_atom=center, size=5)

        square = Structure(
            Lattice.from_parameters(8.0, 8.0, 25.0, 90, 90, 90),
            ["Cu"] * 12,
            [[(index % 2) / 2, ((index // 2) % 2) / 2, 0.2 + 0.08 * (index // 4)] for index in range(12)],
        )
        with self.assertRaises(ValueError):
            analyze_close_packed_surface(square)

        two_layer = Structure(
            Lattice.hexagonal(3.2, 25.0),
            ["Cu", "Cu"],
            [[0.0, 0.0, 0.3], [2.0 / 3.0, 1.0 / 3.0, 0.4]],
        )
        two_layer.make_supercell([[4, 0, 0], [0, 4, 0], [0, 0, 1]])
        with self.assertRaisesRegex(ValueError, "At least three"):
            analyze_close_packed_surface(two_layer)

        adsorbate = structure.copy()
        adsorbate.append("H", [0.25, 0.25, 0.72], coords_are_cartesian=False)
        with self.assertRaisesRegex(ValueError, "fewer than four atoms"):
            analyze_close_packed_surface(adsorbate)

        matrix = np.asarray(structure.lattice.matrix)
        non_c = Structure(
            Lattice(np.asarray([matrix[2], matrix[0], matrix[1]])),
            [site.species for site in structure],
            [[site.frac_coords[2], site.frac_coords[0], site.frac_coords[1]] for site in structure],
        )
        with self.assertRaisesRegex(ValueError, "Expected vacuum along c"):
            analyze_close_packed_surface(non_c)


if __name__ == "__main__":
    unittest.main()
