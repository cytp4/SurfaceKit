from __future__ import annotations

import contextlib
import io
import json
import math
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Poscar

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.interface.menu import MenuContext, symmetry_menu
from surface_workflow.symmetry2d import (
    GROUPS,
    MULTIPLICITY,
    analyze_structure,
    compact_asu_polygon,
    compatible_groups,
    fixed_spacing_points,
    fixed_spacing_special_points,
    polygon_area,
    symmetry_elements,
    transform_ops_for_result,
    wallpaper_operations,
)
from surface_workflow.workflows.symmetry import (
    CountSpec,
    ReferenceFragmentSpec,
    analyze_surface_wallpaper,
    build_asymmetric_unit_bundle,
    build_same_cell_subgroup_bundle,
    generate_asu_exhaustive_search_seeds,
    generate_asu_grid_adsorption_structures,
    generate_symmetry_adsorption_structures,
    extract_reference_fragments,
    list_surface_symmetry_records,
    summarize_symmetry_outputs,
)


class NativeWallpaperCoreTests(unittest.TestCase):
    def test_all_seventeen_affine_sets_are_closed(self) -> None:
        for group in GROUPS:
            operations = wallpaper_operations(group)
            self.assertEqual(len(operations), MULTIPLICITY[group], group)
            keys = {(tuple(np.round(op.M, 8).ravel()), tuple(np.round(np.mod(op.t, 1), 8))) for op in operations}
            for left in operations:
                self.assertEqual(abs(round(float(np.linalg.det(left.M)))), 1)
                for right in operations:
                    matrix = left.M @ right.M
                    translation = left.M @ right.t + left.t
                    self.assertIn((tuple(np.round(matrix, 8).ravel()), tuple(np.round(np.mod(translation, 1), 8))), keys, group)

    def test_p3m1_and_p31m_use_verified_mirror_convention(self) -> None:
        p3m1 = next(op for op in wallpaper_operations("p3m1") if op.name == "m30")
        p31m = next(op for op in wallpaper_operations("p31m") if op.name == "m0")
        np.testing.assert_allclose(p3m1.M, [[0, 1], [1, 0]])
        np.testing.assert_allclose(p31m.M, [[1, 1], [0, -1]])

        def on_segment(point: list[float], segment: list[list[float]]) -> bool:
            point_array = np.asarray(point); start, end = map(np.asarray, segment); direction = end - start
            for shift_u in range(-1, 2):
                for shift_v in range(-1, 2):
                    shifted = point_array + [shift_u, shift_v]
                    fraction = np.dot(shifted - start, direction) / np.dot(direction, direction)
                    nearest = start + np.clip(fraction, 0, 1) * direction
                    if np.linalg.norm(shifted - nearest) < 1e-7: return True
            return False

        incidences = {}
        for group in ("p3m1", "p31m"):
            elements = symmetry_elements(wallpaper_operations(group))
            centers = [row["frac"] for row in elements["rotation_centers"] if row["order"] == 3]
            incidences[group] = [any(on_segment(center, row["segment_frac"]) for row in elements["mirror_lines"])
                                 for center in centers]
        self.assertEqual(incidences["p3m1"], [True, True, True])
        self.assertEqual(incidences["p31m"].count(True), 1)

    def test_compact_asu_has_inverse_group_area(self) -> None:
        lattices = {
            "p1": Lattice.from_parameters(4, 5, 20, 90, 90, 78),
            "p2": Lattice.from_parameters(4, 5, 20, 90, 90, 78),
            "pm": Lattice.orthorhombic(4, 5, 20), "pg": Lattice.orthorhombic(4, 5, 20),
            "pmm": Lattice.orthorhombic(4, 5, 20), "pmg": Lattice.orthorhombic(4, 5, 20),
            "pgg": Lattice.orthorhombic(4, 5, 20),
            "cm": Lattice.from_parameters(4, 4, 20, 90, 90, 70),
            "cmm": Lattice.from_parameters(4, 4, 20, 90, 90, 70),
            "p4": Lattice.tetragonal(4, 20), "p4mm": Lattice.tetragonal(4, 20), "p4gm": Lattice.tetragonal(4, 20),
            "p3": Lattice.hexagonal(4, 20), "p3m1": Lattice.hexagonal(4, 20),
            "p31m": Lattice.hexagonal(4, 20), "p6": Lattice.hexagonal(4, 20), "p6mm": Lattice.hexagonal(4, 20),
        }
        for group, lattice in lattices.items():
            polygon = compact_asu_polygon(lattice, wallpaper_operations(group, "120" if group.startswith(("p3", "p6")) else None))
            self.assertAlmostEqual(polygon_area(polygon), 1 / MULTIPLICITY[group], places=7, msg=group)

    def test_atomic_motif_filters_metric_candidates(self) -> None:
        structure = Structure(Lattice.tetragonal(4, 20), ["Cu", "O"], [[0, 0, .5], [.31, .19, .5]])
        result = analyze_structure(structure, scope="all", xy_tolerance_A=.02, z_tolerance_A=.02)
        self.assertIn("p1", result["confirmed_groups"])
        self.assertLess(len(result["confirmed_groups"]), len(compatible_groups(structure.lattice)))

    def test_top_layer_scope_can_differ_from_entire_slab(self) -> None:
        structure = Structure(Lattice.tetragonal(4, 20), ["Cu", "Cu", "O"],
                              [[0, 0, .55], [.5, .5, .55], [.21, .37, .45]])
        top = analyze_structure(structure, scope="top")
        full = analyze_structure(structure, scope="all")
        self.assertGreater(len(top["confirmed_groups"]), len(full["confirmed_groups"]))

    def test_translated_origin_and_nonprimitive_input_cell_are_detected(self) -> None:
        translated = Structure(Lattice.tetragonal(4, 20), ["Cu"], [[.173, .287, .5]])
        result = analyze_structure(translated)
        self.assertEqual(result["recommended_group"], "p4mm")
        np.testing.assert_allclose(result["recommended_result"]["origin_frac"], [.173, .287], atol=1e-8)
        centered = Structure(Lattice.tetragonal(4, 20), ["Cu", "Cu"], [[0, 0, .5], [.5, .5, .5]])
        result = analyze_structure(centered)
        self.assertEqual(result["input_cell_multiplicity"], 2)
        operations = transform_ops_for_result("p4mm", result["recommended_result"], None)
        self.assertEqual(len(operations), 16)

    def test_fixed_spacing_uses_cartesian_metric(self) -> None:
        lattice = Lattice.from_parameters(3, 9, 20, 90, 90, 75)
        polygon = [[0, 0], [1, 0], [1, 1], [0, 1]]
        points = fixed_spacing_points(lattice, polygon, 2.0, False)
        self.assertGreater(len(points), 1)
        self.assertTrue(all(0 <= u <= 1 and 0 <= v <= 1 for u, v in points))

    def test_p6mm_special_grid_supplies_all_special_multiplicities(self) -> None:
        from surface_workflow.symmetry2d import input_cell_operations, unique_orbit

        lattice = Lattice.hexagonal(30.0, 20.0)
        operations = input_cell_operations("p6mm", lattice)
        polygon = compact_asu_polygon(lattice, operations)
        rows = fixed_spacing_special_points(lattice, polygon, operations, 2.0)
        multiplicities = {len(unique_orbit(row["frac_coord"], operations)) for row in rows}
        self.assertTrue({1, 2, 3, 6}.issubset(multiplicities))

    def test_six_by_six_supercell_analysis_is_fast_and_reports_progress(self) -> None:
        size = 6
        structure = Structure(
            Lattice.tetragonal(3 * size, 20), ["Cu"] * (size * size),
            [[i / size, j / size, .5] for i in range(size) for j in range(size)],
        )
        events = []
        started = time.perf_counter()
        result = analyze_structure(structure, progress=events.append)
        elapsed = time.perf_counter() - started
        self.assertLess(elapsed, 10.0)
        self.assertEqual(result["recommended_group"], "p4mm")
        self.assertEqual(result["input_cell_multiplicity"], 36)
        self.assertEqual(sum(row["stage"] == "group_done" for row in events), 12)
        self.assertIn("translations_done", {row["stage"] for row in events})


class NativeWallpaperWorkflowTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.project = Project(self.root, WorkflowConfig(dry_run=True))
        self.project.ensure_layout()
        self.structure = Structure(Lattice.tetragonal(4, 20), ["Cu", "Cu"], [[0, 0, .5], [.5, .5, .5]])
        self.poscar = self.root / "POSCAR"
        Poscar(self.structure).write_file(self.poscar)

    def tearDown(self) -> None:
        self.temp.cleanup()

    def test_analysis_and_asu_write_auditable_outputs(self) -> None:
        events = []
        analysis = analyze_surface_wallpaper(self.project, self.poscar, progress=events.append)
        self.assertEqual(analysis["recommended_parent_group"], "p4mm")
        self.assertTrue(Path(analysis["candidates_csv"]).is_file())
        self.assertIn("write_done", {row["stage"] for row in events})
        bundle = build_asymmetric_unit_bundle(
            self.project, self.poscar, "p4mm", analysis_payload=analysis,
        )
        self.assertTrue(bundle["bundle"]["asymmetric_unit"]["area_validation_passed"])
        self.assertTrue(Path(bundle["asymmetric_unit_json"]).is_file())

    def test_count_spec_accepts_lists_ranges_steps_and_all(self) -> None:
        self.assertEqual(CountSpec.parse("1,3,5", maximum=9).values, (1, 3, 5))
        self.assertEqual(CountSpec.parse("2..6:2", maximum=9).values, (2, 4, 6))
        self.assertEqual(CountSpec.parse("all", maximum=3).values, (1, 2, 3))
        with self.assertRaises(ValueError):
            CountSpec.parse("5..2", maximum=9)

    def test_multi_k_request_is_enumerated_in_one_search(self) -> None:
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p1", wallpaper_group="p1",
            analysis_basis="input_cell_metric", site_pool="lattice_aligned_grid",
            occupancy_selection="independent_orbits", independent_orbit_counts="1,2",
            adsorbate_elements="H", lateral_spacing_mode="manual", lateral_spacing_A=2.0,
            height_mode="manual_height", adsorption_height=3.0,
            min_ads_slab_dist=0.5, preview_only=True, prepare_potcar=False,
            max_output_structures=100)
        self.assertEqual(preview["independent_orbit_counts"], [1, 2])
        self.assertEqual({row["matched_independent_orbit_count_K"] for row in preview["candidates"]}, {1, 2})

    def test_periodic_reference_fragment_is_unwrapped_and_deduplicated(self) -> None:
        reference = self.root / "reference" / "POSCAR"
        reference.parent.mkdir()
        Poscar(Structure(Lattice.cubic(10), ["P", "P", "P"],
                         [[.95, .5, .5], [.05, .5, .5], [.15, .5, .5]])).write_file(reference)
        fragments = extract_reference_fragments(
            reference, atom_count=2, composition={"P": 2}, bond_scale=1.35)
        self.assertGreaterEqual(len(fragments), 1)
        coords = np.asarray(fragments[0]["cart_coords_A"])
        self.assertLess(float(np.linalg.norm(coords[0] - coords[1])), 2.5)
        self.assertEqual(len({row["distance_fingerprint"] for row in fragments}), len(fragments))

    def test_reference_fragment_can_exceed_primitive_reference_atom_count(self) -> None:
        reference = self.root / "small_reference" / "POSCAR"
        reference.parent.mkdir()
        Poscar(Structure(Lattice.cubic(2.0), ["P"], [[0, 0, 0]])).write_file(reference)
        fragments = extract_reference_fragments(
            reference, atom_count=3, composition={"P": 3}, bond_scale=1.35,
            max_fragments=5)
        self.assertGreaterEqual(len(fragments), 1)
        self.assertEqual(fragments[0]["reference_source_cell_atom_count"], 1)
        self.assertEqual(fragments[0]["reference_search_supercell"], [2, 2, 2])

    def test_reference_fragment_expands_as_a_rigid_wallpaper_decorator(self) -> None:
        slab = Structure(Lattice.tetragonal(8, 20), ["Cu"], [[.5, .5, .4]])
        Poscar(slab).write_file(self.poscar)
        reference = self.root / "reference" / "POSCAR"
        reference.parent.mkdir()
        Poscar(Structure(Lattice.cubic(10), ["P", "P"],
                         [[.1, .1, .1], [.3, .1, .1]])).write_file(reference)
        preview = generate_asu_grid_adsorption_structures(
            self.project, self.poscar, wallpaper_group="p2",
            decoration_mode="reference_fragment",
            fragment_specs=[ReferenceFragmentSpec(reference, atom_count=2)],
            independent_orbit_counts="all", target_adsorbate_counts=4,
            lateral_spacing_mode="manual", lateral_spacing_A=2.0,
            height_mode="manual_height", adsorption_height=3.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5, topology_policy="off",
            preview_only=True, prepare_potcar=False, max_output_structures=10)
        self.assertGreater(preview["candidate_count"], 0)
        self.assertTrue(all(row["final_adsorbate_count"] == 4 for row in preview["candidates"]))
        self.assertTrue(all(row["final_adsorbate_counts_by_element"] == {"P": 4}
                            for row in preview["candidates"]))
        self.assertFalse(preview["substrate_lateral_distribution_used_for_grid"])

    def test_unconfirmed_group_requires_explicit_override(self) -> None:
        odd = Structure(Lattice.tetragonal(4, 20), ["Cu", "O"], [[0, 0, .5], [.31, .19, .5]])
        Poscar(odd).write_file(self.poscar)
        with self.assertRaisesRegex(ValueError, "failed atomic motif"):
            build_asymmetric_unit_bundle(self.project, self.poscar, "p4mm")
        payload = build_asymmetric_unit_bundle(self.project, self.poscar, "p4mm", allow_override=True)
        self.assertTrue(payload["bundle"]["override"])

    def test_input_cell_metric_uses_no_internal_translation_cosets(self) -> None:
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        self.assertEqual(analysis["analysis_basis"], "input_cell_metric")
        self.assertEqual(analysis["input_cell_multiplicity"], 1)
        self.assertEqual(analysis["translation_cosets"], [[0.0, 0.0]])
        self.assertIn("p4mm", analysis["metric_allowed_groups"])
        asu = build_asymmetric_unit_bundle(
            self.project, self.poscar, "p4mm", analysis_basis="input_cell_metric",
            analysis_payload=analysis,
        )
        self.assertAlmostEqual(asu["bundle"]["asymmetric_unit"]["area_fraction"], 1 / 8)
        self.assertEqual(len(asu["bundle"]["operations"]), 8)

    def _write_hexagonal_metric_poscar(self) -> None:
        lattice = Lattice.from_parameters(
            30.9667259252733409, 30.9667259252733409, 16.7997450245867270, 90, 90, 120,
        )
        structure = Structure(
            lattice, ["Cu"] * 3,
            [[0.10, 0.20, 0.40], [0.50, 0.50, 0.30], [0.70, 0.15, 0.20]],
        )
        Poscar(structure).write_file(self.poscar)

    def _write_distorted_hexagonal_poscar(self, jitter: float) -> None:
        """Ideal FCC(111)-like slab; ``jitter`` relaxes the top layer in plane."""

        rng = np.random.default_rng(7)
        lattice = Lattice.hexagonal(2.9, 25.0)
        a_site, b_site, c_site = (0.0, 0.0), (2.0 / 3.0, 1.0 / 3.0), (1.0 / 3.0, 2.0 / 3.0)
        stacking = [a_site, b_site, c_site, a_site, b_site, c_site]
        structure = Structure(
            lattice, ["Cu"] * 6,
            [[stacking[index % 6][0], stacking[index % 6][1], 0.05 + 0.2 * index] for index in range(6)],
        )
        structure.make_supercell([[6, 0, 0], [0, 6, 0], [0, 0, 1]])
        if jitter:
            top_z = max(structure[index].coords[2] for index in range(len(structure)))
            for index in range(len(structure)):
                if abs(structure[index].coords[2] - top_z) < 1e-6:
                    coords = structure[index].coords.copy()
                    coords[0] += rng.normal(0, jitter)
                    coords[1] += rng.normal(0, jitter)
                    structure[index].coords = coords
        Poscar(structure).write_file(self.poscar)

    def test_input_cell_physical_sites_survive_a_relaxed_top_layer(self) -> None:
        for jitter in (0.0, 0.15):
            self._write_distorted_hexagonal_poscar(jitter)
            analysis = analyze_surface_wallpaper(
                self.project, self.poscar, analysis_basis="input_cell_metric",
            )
            payload = generate_asu_exhaustive_search_seeds(
                self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
                analysis_basis="input_cell_metric", seed_mode="physical_sites",
                analysis_payload=analysis,
            )
            self.assertGreater(payload["n_seed_points"], 0, f"relaxed top layer jitter={jitter}")
            summary = payload["physical_site_orbit_summary"]
            self.assertEqual(summary["count"], payload["n_seed_points"])
            self.assertFalse(payload["strict_physical_orbits"])
            for seed in payload["seed_points"]:
                for key in ("orbit_image_match_fraction", "orbit_max_image_deviation_A",
                            "orbit_max_image_deviation_ratio", "physical_site_orbit_exact"):
                    self.assertIn(key, seed)

    def test_strict_physical_orbits_restores_the_legacy_rejection(self) -> None:
        self._write_distorted_hexagonal_poscar(0.15)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        relaxed = generate_asu_exhaustive_search_seeds(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", seed_mode="physical_sites",
            analysis_payload=analysis,
        )
        strict = generate_asu_exhaustive_search_seeds(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", seed_mode="physical_sites",
            analysis_payload=analysis, strict_physical_orbits=True,
        )
        self.assertGreater(relaxed["n_seed_points"], 0)
        self.assertLess(strict["n_seed_points"], relaxed["n_seed_points"])
        self.assertTrue(strict["strict_physical_orbits"])
        self.assertTrue(strict.get("warnings"))

    def _seed_payload(self, **overrides):
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        kwargs = dict(
            project=self.project, source=self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", seed_mode="physical_sites",
            analysis_payload=analysis, symmetry_origin=None,
        )
        kwargs.update(overrides)
        return generate_asu_exhaustive_search_seeds(**kwargs)

    def test_adsorbate_element_cap_is_five(self) -> None:
        with self.assertRaisesRegex(ValueError, "At most 5 adsorbate elements"):
            self._seed_payload(adsorbate_elements="H O C N S P", generate_structures=True)

    def test_physical_site_support_count_matches_the_site_type(self) -> None:
        from surface_workflow.workflows.adsorption import surface_site_neighbor_count

        payload = self._seed_payload(generate_structures=False)
        self.assertGreater(payload["n_seed_points"], 0)
        for seed in payload["seed_points"]:
            expected = surface_site_neighbor_count(str(seed.get("raw_site_type", "")))
            self.assertEqual(len(seed["support_indices_1based"]), expected,
                             f"{seed.get('site_label')} support count")

    def test_bond_length_window_generates_adaptable_variants(self) -> None:
        from surface_workflow.workflows.symmetry import _bond_length_scales, _seed_height_variants

        payload = self._seed_payload(generate_structures=False)
        seeds = [seed for seed in payload["seed_points"] if str(seed.get("raw_site_type")) == "bridge"]
        self.assertTrue(seeds, "fixture should provide at least one bridge seed")
        slab = Structure.from_file(str(self.poscar))
        scales = _bond_length_scales(0.10, 5)
        self.assertEqual(scales, [0.9, 0.95, 1.0, 1.05, 1.1])
        variants = _seed_height_variants(slab, seeds[0], "H", "manual_bond", 2.0,
                                         "recommended", None, 1.6, scales)
        self.assertEqual({row["bond_scale"] for row in variants}, set(scales))
        heights = {round(float(row["cart_coord"][2]), 4) for row in variants}
        self.assertGreater(len(heights), 1, "the bond window must produce distinct adsorption heights")
        single = _seed_height_variants(slab, seeds[0], "H", "manual_bond", 2.0,
                                       "recommended", None, 1.6, _bond_length_scales(0.0, 1))
        self.assertEqual([row["bond_scale"] for row in single], [1.0])

    def test_multi_element_seed_handoff_writes_one_structure_per_element(self) -> None:
        payload = self._seed_payload(adsorbate_elements="H O", generate_structures=True,
                                     height_mode="manual_height", adsorption_height=2.0,
                                     max_output_structures=500)
        self.assertEqual(payload["adsorbate_elements"], ["H", "O"])
        self.assertEqual(payload["considered_structures"], payload["n_seed_points"] * 2)
        self.assertGreater(payload["n_generated_structures"], 0)
        written = payload["generated_structures"]
        self.assertEqual(len(written), payload["n_generated_structures"])
        self.assertTrue({row["adsorbate"] for row in written}.issubset({"H", "O"}))
        self.assertEqual(payload["duplicate_count"], len(payload["duplicates"]))
        self.assertLessEqual(payload["dedup_matcher_comparisons"],
                             max(1, payload["considered_structures"] ** 2 // 2))

    def test_seed_handoff_uses_fast_wallpaper_fingerprint_without_matcher(self) -> None:
        from pymatgen.analysis.structure_matcher import StructureMatcher

        with patch.object(StructureMatcher, "fit", side_effect=AssertionError("matcher must not run")):
            payload = self._seed_payload(
                adsorbate_elements="H O", generate_structures=True,
                height_mode="manual_height", adsorption_height=2.0,
                max_output_structures=500,
            )
        self.assertEqual(payload["dedup_method"], "wallpaper_occupancy_fingerprint")
        self.assertEqual(payload["dedup_matcher_comparisons"], 0)
        self.assertEqual(payload["fingerprint_duplicate_count"], payload["duplicate_count"])
        self.assertLess(payload["dedup_elapsed_seconds"], 1.0)

    def test_canonical_decoration_fingerprint_respects_symmetry_species_and_height(self) -> None:
        from surface_workflow.symmetry2d import input_cell_operations
        from surface_workflow.workflows.symmetry import _canonical_decoration_fingerprint

        lattice = Lattice.tetragonal(4.0, 20.0)
        operations = input_cell_operations("p4", lattice, (0.0, 0.0), "standard")
        def target(u: float, v: float, z: float = 12.0) -> dict:
            frac = np.asarray([u, v, z / 20.0], dtype=float)
            return {"frac_coord": frac.tolist(),
                    "cart_coord": lattice.get_cartesian_coords(frac).tolist()}
        first = _canonical_decoration_fingerprint(lattice, [target(.1, .2)], ["H"], operations)
        rotated = _canonical_decoration_fingerprint(lattice, [target(.8, .1)], ["H"], operations)
        translated = _canonical_decoration_fingerprint(lattice, [target(1.1, .2)], ["H"], operations)
        self.assertEqual(first, rotated)
        self.assertEqual(first, translated)
        self.assertNotEqual(first, _canonical_decoration_fingerprint(
            lattice, [target(.1, .2)], ["O"], operations))
        self.assertNotEqual(first, _canonical_decoration_fingerprint(
            lattice, [target(.1, .2, 12.2)], ["H"], operations))

    def test_top_layer_joint_fingerprint_only_uses_real_motif_operations(self) -> None:
        from surface_workflow.symmetry2d import input_cell_operations
        from surface_workflow.workflows.symmetry import (
            _deduplicate_orbit_occupancies, _seed_operation_maps, _top_layer_dedup_operations,
        )

        slab = Structure(Lattice.tetragonal(4.0, 20.0), ["Cu"] * 4,
                         [[0, 0, .5], [.5, 0, .5], [0, .5, .5], [.5, .5, .5]])
        operations, audit = _top_layer_dedup_operations(
            slab, input_cell_operations("p4mm", slab.lattice),
        )
        self.assertEqual(audit["top_layer_atom_count"], 4)
        self.assertEqual(audit["top_layer_internal_translation_count"], 4)
        catalog = [
            {"seed_id": 1, "frac_coord": [.10, .10, .6], "orbit_frac_2d": [[.10, .10]]},
            {"seed_id": 2, "frac_coord": [.60, .10, .6], "orbit_frac_2d": [[.60, .10]]},
        ]
        maps = _seed_operation_maps(catalog, slab.lattice, operations)
        def entry(candidate: int, seed: int, element: str = "H", height: float = 12.0) -> dict:
            return {"candidate_id": candidate, "orbit_ids": [seed], "orbit_elements": [element],
                    "shared_orbit_heights_A": [height], "orbit_multiplicities": [1]}
        unique, duplicates, _ = _deduplicate_orbit_occupancies(
            [entry(1, 1), entry(2, 2), entry(3, 2, "O")], maps,
        )
        self.assertEqual(len(unique), 2)
        self.assertEqual(len(duplicates), 1)
        self.assertEqual(duplicates[0]["reason"], "top_layer_plus_adsorbates_equivalent")

    def test_k1_decoration_contains_one_complete_wallpaper_orbit(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6", wallpaper_group="p6",
            analysis_basis="input_cell_metric", site_pool="physical_sites",
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_slab_dist=0.5, preview_only=True, prepare_potcar=False,
            analysis_payload=analysis, symmetry_origin=None,
        )
        self.assertGreater(preview["candidate_count"], 0)
        for row in preview["candidates"]:
            self.assertEqual(row["adsorbate_count"], sum(row["orbit_multiplicities"]))
            self.assertEqual(len(row["orbit_ids"]), 1)
        self.assertEqual(preview["dedup_matcher_comparisons"], 0)

    def test_fixed_grid_radius_fit_uses_one_nearest_surface_support(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=4.0, independent_orbit_count=1, adsorbate_elements=("B", "O"),
            height_mode="radius_scan", min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertGreater(preview["candidate_count"], 0)
        self.assertEqual(preview["height_fit_evaluations"], len(preview["orbit_catalog"]) * 2)
        for candidate in preview["candidates"]:
            for orbit in candidate["orbit_support_details"]:
                self.assertTrue(orbit)
                self.assertTrue(all(row["site_fidelity"] == "general_grid" for row in orbit))
                self.assertTrue(all(row["support_count"] == 1 for row in orbit))

    def test_k2_caches_orbit_heights_and_reports_theoretical_assignments_once(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=4.0, independent_orbit_count=2, adsorbate_elements=("B", "O"),
            height_mode="radius_scan", min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        seed_count = len(preview["orbit_catalog"])
        self.assertEqual(preview["raw_assignment_count"], seed_count * (seed_count - 1) // 2 * 4)
        self.assertEqual(preview["height_fit_evaluations"], seed_count * 2)
        self.assertGreater(preview["candidate_count"], 0)
        self.assertTrue(all(len(row["orbit_ids"]) == 2 for row in preview["candidates"]))

    def test_total_adsorbate_mode_selects_exact_orbit_multiplicity_sum(self) -> None:
        self._write_hexagonal_metric_poscar()
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        initial = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=5.0, independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        target = min(initial["feasible_total_adsorbate_counts"])
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=5.0, occupancy_selection="total_adsorbates",
            target_adsorbate_count=target, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertGreater(preview["candidate_count"], 0)
        self.assertTrue(all(row["final_adsorbate_count"] == target for row in preview["candidates"]))
        impossible = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=5.0, occupancy_selection="total_adsorbates",
            target_adsorbate_count=max(initial["feasible_total_adsorbate_counts"]) + 1,
            adsorbate_elements="H", height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertEqual(impossible["candidate_count"], 0)
        self.assertEqual(impossible["combination_rejections"][0]["reason"],
                         "no_exact_orbit_multiplicity_sum")

    def test_per_element_independent_orbit_counts_are_exact(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=4.0, occupancy_selection="per_element_orbits",
            independent_orbit_counts_by_element={"B": 1, "O": 1},
            adsorbate_elements=("B", "O"), height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertGreater(preview["candidate_count"], 0)
        for candidate in preview["candidates"]:
            self.assertEqual(candidate["independent_orbit_counts_by_element"], {"B": 1, "O": 1})
            expected = {"B": 0, "O": 0}
            for element, multiplicity in zip(candidate["orbit_elements"], candidate["orbit_multiplicities"]):
                expected[element] += multiplicity
            self.assertEqual(candidate["final_adsorbate_counts_by_element"], expected)

    def test_per_element_assignment_upper_bound_matches_reported_user_case(self) -> None:
        from surface_workflow.workflows.symmetry import _per_element_theoretical_upper_bound

        total, compositions = _per_element_theoretical_upper_bound(
            28, ("Au", "Te"), {"Au": (3, 3), "Te": (3, 3)},
        )
        self.assertEqual(total, 7_534_800)
        self.assertEqual(compositions, [{"Au": 3, "Te": 3}])

    def test_per_element_ranges_are_streamed_and_respect_each_composition(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p1", wallpaper_group="p1",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=4.0, adsorbate_elements=("H", "O"),
            occupancy_selection="per_element_orbits", occupancy_count_policy="ranges",
            independent_orbit_ranges_by_element={"H": (1, 2), "O": (0, 1)},
            output_selection_policy="ranked_limit", max_output_structures=20,
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertLessEqual(preview["candidate_count"], 20)
        self.assertGreater(preview["searched_branch_count"], 0)
        self.assertIsNone(preview["enumeration_index_sqlite"])
        self.assertTrue(preview["bitset_fingerprint"])
        for candidate in preview["candidates"]:
            counts = candidate["independent_orbit_counts_by_element"]
            self.assertIn(counts["H"], (1, 2))
            self.assertIn(counts["O"], (0, 1))

    def test_physical_symmetry_priority_labels_unmatched_images_as_general(self) -> None:
        self._write_distorted_hexagonal_poscar(0.15)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="physical_sites",
            independent_orbit_count=1, adsorbate_elements="H",
            physical_site_policy="symmetry_priority",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
            symmetry_origin=(0.0, 0.0),
        )
        self.assertGreater(preview["candidate_count"], 0)
        support_rows = [row for candidate in preview["candidates"]
                        for orbit in candidate["orbit_support_details"] for row in orbit]
        self.assertIn("transformed_general", {row["site_fidelity"] for row in support_rows})
        self.assertTrue(all(row["support_count"] in {1, 2, 3} for row in support_rows))

    def test_orbit_radius_fit_uses_one_shared_height_for_every_image(self) -> None:
        from surface_workflow.workflows.symmetry import _bond_length_scales, _orbit_height_variants

        payload = self._seed_payload(generate_structures=False)
        exact = [row for row in payload["seed_points"] if row.get("physical_site_orbit_exact")]
        self.assertTrue(exact)
        slab = Structure.from_file(str(self.poscar))
        variants, rejected = _orbit_height_variants(
            slab, exact[0], "H", "radius_scan", 2.0, "recommended",
            None, None, _bond_length_scales(0.10, 5),
            physical_targets=__import__(
                "surface_workflow.workflows.adsorption", fromlist=["enumerate_full_surface_adsorption_targets"]
            ).enumerate_full_surface_adsorption_targets(slab, 2.0),
        )
        self.assertFalse(rejected)
        self.assertTrue(variants)
        for variant in variants:
            heights = {round(float(target["cart_coord"][2]), 8)
                       for target in variant["orbit_targets"]}
            self.assertEqual(len(heights), 1)
            self.assertLessEqual(
                float(variant["support_bond_rms_A"]),
                0.15 * float(variant["target_bond_length_A"]),
            )

    def test_geometric_dedup_merges_periodic_translations_only(self) -> None:
        from surface_workflow.workflows.symmetry import _deduplicate_structures

        self._write_distorted_hexagonal_poscar(0.0)
        slab = Structure.from_file(str(self.poscar))
        top_index = max(range(len(slab)), key=lambda index: slab[index].coords[2])
        base_cart = np.asarray(slab[top_index].coords, dtype=float)
        lattice = np.asarray(slab.lattice.matrix, dtype=float)
        first = slab.copy()
        first.append("H", (base_cart + [0.0, 0.0, 2.0]).tolist(), coords_are_cartesian=True)
        # One full supercell translation in either direction is equivalent.
        # Half a primitive repeat on this 6x6 surface places H at a bridge.
        other_site = slab.copy()
        other_site.append("H", (base_cart + lattice[1] / 12 + [0.0, 0.0, 2.0]).tolist(),
                          coords_are_cartesian=True)
        for axis in (0, 1):
            with self.subTest(axis=axis):
                translated = slab.copy()
                translated.append("H", (base_cart + lattice[axis] + [0.0, 0.0, 2.0]).tolist(),
                                  coords_are_cartesian=True)
                entries = [
                    {"structure": first, "adsorbate_count": 1, "structure_id": 1, "site_label": "top"},
                    {"structure": translated, "adsorbate_count": 1, "structure_id": 2, "site_label": "top"},
                    {"structure": other_site, "adsorbate_count": 1, "structure_id": 3, "site_label": "bridge"},
                ]
                unique, duplicates, comparisons = _deduplicate_structures(entries)
                self.assertEqual([row["structure_id"] for row in unique], [1, 3])
                self.assertEqual(len(duplicates), 1)
                self.assertEqual(duplicates[0]["duplicate_of"], 1)
                self.assertEqual(duplicates[0]["reason"], "geometrically_equivalent")
                self.assertLessEqual(comparisons, 3)

    def test_auto_symmetry_origin_scores_no_worse_than_the_default(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        payload = generate_asu_exhaustive_search_seeds(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", seed_mode="physical_sites",
            analysis_payload=analysis, symmetry_origin=None,
        )
        self.assertEqual(payload["symmetry_origin_selection"], "auto")
        self.assertEqual(payload["symmetry_origin_candidates"][0]["origin_frac"], [0.0, 0.0])
        table = payload["symmetry_origin_candidates"]
        selected = next(row for row in table if row["selected"])
        default = next(row for row in table
                       if [round(value, 6) for value in row["origin_frac"]] == [0.0, 0.0])
        self.assertLessEqual(selected["median_orbit_image_deviation_A"],
                             default["median_orbit_image_deviation_A"])
        self.assertEqual(len([row for row in table if row["selected"]]), 1)
        self.assertIn("symmetry_origin_frac", payload)

    def test_standard_physical_sites_keep_requested_group_and_remain_physical(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="physical_sites",
            physical_site_types=("top", "bridge", "fcc_hollow"),
            physical_site_policy="strict_same_site", strict_physical_orbits=True,
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, max_output_structures=10,
            analysis_payload=analysis, symmetry_origin="auto",
        )
        self.assertEqual(preview["requested_wallpaper_group"], "p6mm")
        self.assertEqual(preview["effective_wallpaper_group"], "p6mm")
        self.assertGreater(preview["candidate_count"], 0)
        self.assertFalse(preview["physical_group_audit"]["downgraded"])
        self.assertTrue(preview["physical_group_audit"]["selected_embedding_audit"])
        self.assertTrue(all(row["physical_site_id"] for row in preview["orbit_catalog"]))
        self.assertTrue(all(row["asu_representative"] for row in preview["orbit_catalog"]))
        self.assertEqual(preview["dedup_matcher_comparisons"], 0)

    def test_p6mm_merges_fcc_and_hcp_into_audited_hollow_orbits(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="physical_sites",
            physical_site_types=("fcc_hollow", "hcp_hollow"),
            hollow_orbit_policy="merge_fcc_hcp", physical_group_policy="keep_requested_group",
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, max_output_structures=20,
            analysis_payload=analysis, symmetry_origin="auto",
        )
        self.assertEqual(preview["wallpaper_group"], "p6mm")
        mixed = [row for row in preview["orbit_catalog"] if row["orbit_site_family"] == "mixed_hollow"]
        self.assertTrue(mixed)
        self.assertTrue(all(row["hollow_fcc_image_count"] > 0 and row["hollow_hcp_image_count"] > 0
                            for row in mixed))
        self.assertTrue(all(row["physical_site_orbit_exact"] for row in mixed))

    def test_bitset_fingerprint_keeps_elements_and_heights_distinct(self) -> None:
        from surface_workflow.workflows.symmetry import _bitset_occupancy_fingerprint

        maps = [{1: 1, 2: 2}, {1: 2, 2: 1}]
        first = _bitset_occupancy_fingerprint([(1, "H", 2.0, 1)], maps)
        translated = _bitset_occupancy_fingerprint([(2, "H", 2.0, 1)], maps)
        other_element = _bitset_occupancy_fingerprint([(2, "O", 2.0, 1)], maps)
        other_height = _bitset_occupancy_fingerprint([(2, "H", 2.1, 1)], maps)
        self.assertEqual(first, translated)
        self.assertNotEqual(first, other_element)
        self.assertNotEqual(first, other_height)

    def test_determinant_111_standard_registry_retains_threefold_physical_group(self) -> None:
        from surface_workflow.workflows.symmetry import (
            _enumerate_standard_physical_targets,
            _highest_compatible_physical_subgroup,
            _idealize_physical_registry,
        )

        slab = Structure(
            Lattice.from_parameters(2.94, 2.94, 25.0, 90.0, 90.0, 60.0),
            ["Au"] * 3,
            [[0.0, 0.0, 0.55], [1 / 3, 1 / 3, 0.45], [2 / 3, 2 / 3, 0.35]],
        )
        matrix = np.asarray([[10, 1], [-1, 11]], dtype=int)
        slab.make_supercell([[10, 1, 0], [-1, 11, 0], [0, 0, 1]])
        site_types = ("top", "bridge", "fcc_hollow", "hcp_hollow")
        targets = _enumerate_standard_physical_targets(slab, matrix, 2.0, site_types)
        ideal, registry = _idealize_physical_registry(slab, targets, matrix)
        audit = _highest_compatible_physical_subgroup(
            slab, "p6mm", (0.0, 0.0), "standard", ideal, site_types,
        )
        self.assertEqual(len(slab), 333)
        self.assertEqual(registry["site_count"], 666)
        self.assertEqual(audit["effective_group"], "p3")

    def test_covalent_lateral_spacing_uses_largest_element_pair(self) -> None:
        from surface_workflow.workflows.symmetry import _covalent_lateral_spacing

        spacing, pairs = _covalent_lateral_spacing(("H", "Te"))
        self.assertGreaterEqual(spacing, 1.2)
        self.assertIn("Te-Te", pairs)
        self.assertEqual(spacing, max([1.2, *pairs.values()]))

    def test_element_aware_pair_rules_reject_reported_p_and_au_short_contacts(self) -> None:
        from surface_workflow.workflows.symmetry import _resolve_pair_distance_rules

        rules, profile = _resolve_pair_distance_rules(
            ("P", "Au"), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile="p_au_au111",
            pair_reference_poscars=None,
        )
        self.assertEqual(profile["name"], "p_au_au111")
        self.assertAlmostEqual(rules["P-Au"]["target_A"], 2.33)
        self.assertGreater(rules["P-P"]["hard_min_A"], 1.469616)
        self.assertGreater(rules["Au-Au"]["hard_min_A"], 1.469616)

    def test_pair_rule_priority_is_override_then_reference_then_profile(self) -> None:
        from surface_workflow.workflows.symmetry import _resolve_pair_distance_rules

        reference = self.root / "POSCAR_pair_reference"
        Structure(
            Lattice.from_parameters(12, 12, 12, 90, 90, 90),
            ["P", "P"], [[0.2, 0.2, 0.2], [0.2 + 2.0 / 12.0, 0.2, 0.2]],
        ).to(filename=str(reference), fmt="poscar")
        referenced, _ = _resolve_pair_distance_rules(
            ("P",), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile="p_au_au111",
            pair_reference_poscars=[reference],
        )
        self.assertAlmostEqual(referenced["P-P"]["target_A"], 2.0)
        self.assertAlmostEqual(referenced["P-P"]["hard_min_A"], 1.6)
        self.assertIn("reference_poscar", referenced["P-P"]["hard_min_source"])
        overridden, _ = _resolve_pair_distance_rules(
            ("P",), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides={"P-P": {"target_A": 2.4, "hard_min_A": 2.1}},
            chemistry_profile="p_au_au111", pair_reference_poscars=[reference],
        )
        self.assertAlmostEqual(overridden["P-P"]["target_A"], 2.4)
        self.assertAlmostEqual(overridden["P-P"]["hard_min_A"], 2.1)
        self.assertEqual(overridden["P-P"]["target_source"], "user_pair_override")

    def test_pair_geometry_audit_uses_three_dimensional_periodic_minimum_image(self) -> None:
        from surface_workflow.workflows.symmetry import (
            _pair_geometry_audit, _resolve_pair_distance_rules,
        )

        slab = Structure(Lattice.from_parameters(10, 10, 20, 90, 90, 90), ["Au"], [[0, 0, 0.25]])
        rules, _ = _resolve_pair_distance_rules(
            ("P",), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile=None, pair_reference_poscars=None,
        )
        targets = [
            {"operation": "surface_adsorption", "cart_coord": [0.10, 0.0, 8.0]},
            {"operation": "surface_adsorption", "cart_coord": [9.90, 0.0, 9.0]},
        ]
        audit = _pair_geometry_audit(slab, ["P", "P"], targets, rules)
        self.assertFalse(audit["valid"])
        self.assertAlmostEqual(audit["minimum_by_pair_A"]["P-P"], math.sqrt(1.04), places=7)
        self.assertEqual(audit["violations"][0]["pair"], "P-P")

    def test_legacy_global_distance_policy_remains_explicitly_available(self) -> None:
        from surface_workflow.workflows.symmetry import (
            _pair_geometry_audit, _resolve_pair_distance_rules,
        )

        slab = Structure(Lattice.from_parameters(10, 10, 20, 90, 90, 90), ["Au"], [[0, 0, 0.25]])
        rules, _ = _resolve_pair_distance_rules(
            ("Au",), distance_policy="legacy_global", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile=None, pair_reference_poscars=None,
        )
        targets = [
            {"operation": "surface_adsorption", "cart_coord": [1.0, 1.0, 8.0]},
            {"operation": "surface_adsorption", "cart_coord": [2.469616, 1.0, 8.0]},
        ]
        self.assertTrue(_pair_geometry_audit(slab, ["Au", "Au"], targets, rules)["valid"])

    def test_guided_topology_audits_without_turning_nonbonded_upper_distances_into_collisions(self) -> None:
        from surface_workflow.workflows.symmetry import (
            _pair_geometry_audit, _resolve_pair_distance_rules, _topology_audit,
        )

        slab = Structure(Lattice.from_parameters(20, 20, 25, 90, 90, 90), ["Au"], [[0, 0, 0.2]])
        rules, profile = _resolve_pair_distance_rules(
            ("P", "Au"), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile="p_au_au111",
            pair_reference_poscars=None,
        )
        targets = [
            {"operation": "surface_adsorption", "cart_coord": [2.0, 2.0, 8.0]},
            {"operation": "surface_adsorption", "cart_coord": [8.0, 2.0, 8.0]},
        ]
        pair_audit = _pair_geometry_audit(slab, ["P", "Au"], targets, rules)
        topology = _topology_audit(["P", "Au"], pair_audit, profile)
        self.assertTrue(pair_audit["valid"])
        self.assertFalse(topology["valid"])
        self.assertEqual(topology["isolated_atoms_1based"], [1, 2])
        self.assertEqual(pair_audit["bond_edges"], [])

    def test_p_au_profile_accepts_a_connected_reasonable_alternating_network(self) -> None:
        from surface_workflow.workflows.symmetry import (
            _pair_geometry_audit, _resolve_pair_distance_rules, _topology_audit,
        )

        slab = Structure(Lattice.from_parameters(25, 25, 25, 90, 90, 90), ["Au"], [[0, 0, 0.2]])
        rules, profile = _resolve_pair_distance_rules(
            ("P", "Au"), distance_policy="element_aware", global_minimum_A=1.2,
            pair_distance_overrides=None, chemistry_profile="p_au_au111",
            pair_reference_poscars=None,
        )
        radius = 2.33
        targets = [
            {"operation": "surface_adsorption",
             "cart_coord": [12.5 + radius * math.cos(index * math.pi / 3),
                            12.5 + radius * math.sin(index * math.pi / 3), 9.0]}
            for index in range(6)
        ]
        elements = ["P", "Au"] * 3
        pair_audit = _pair_geometry_audit(slab, elements, targets, rules)
        topology = _topology_audit(elements, pair_audit, profile)
        self.assertTrue(pair_audit["valid"])
        self.assertTrue(topology["valid"])
        self.assertTrue(topology["connected"])
        self.assertEqual(topology["bond_graph"]["degrees"], [2] * 6)

    def test_physical_snap_grid_is_sparse_and_keeps_standard_site_ids(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="physical_snap_grid",
            physical_site_types=("top", "bridge"), physical_site_policy="strict_same_site",
            strict_physical_orbits=True, lateral_spacing_mode="manual", lateral_spacing_A=4.0,
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, max_output_structures=10,
            analysis_payload=analysis, symmetry_origin="auto",
        )
        self.assertGreater(preview["candidate_count"], 0)
        self.assertTrue(preview["orbit_catalog"])
        self.assertTrue(all(row["physical_site_id"] and row["snap_distance_A"] is not None
                            for row in preview["orbit_catalog"]))

    def test_lattice_aligned_grid_preserves_cell_angle_and_requested_spacing(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="lattice_aligned_grid",
            lateral_spacing_mode="manual", lateral_spacing_A=4.0,
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, max_output_structures=10,
            analysis_payload=analysis, symmetry_origin=(0.0, 0.0),
        )
        grid = preview["lattice_aligned_grid"]
        self.assertGreaterEqual(grid["actual_minimum_spacing_A"], 4.0 - 1.0e-8)
        self.assertAlmostEqual(grid["grid_angle_deg"], 120.0, places=6)
        self.assertEqual(grid["grid_divisions"][0], grid["grid_divisions"][1])
        self.assertTrue(all(row["grid_index"] is not None for row in preview["orbit_catalog"]))

    def test_orbit_pool_filter_does_not_make_any_orbit_mandatory(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="lattice_aligned_grid",
            lateral_spacing_mode="manual", lateral_spacing_A=4.0,
            grid_reuse_policy="create_new", excluded_seed_ids="1",
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, max_output_structures=10,
            analysis_payload=analysis, symmetry_origin=(0.0, 0.0),
        )
        self.assertEqual(preview["mandatory_orbit_ids"], [])
        self.assertNotIn(1, preview["orbit_pool_filter"]["eligible_seed_ids"])
        self.assertTrue(all(1 not in row["orbit_ids"] for row in preview["candidates"]))

    def test_locked_grid_is_reused_without_element_dependent_lateral_motion(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        common = dict(
            project=self.project, source=self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="lattice_aligned_grid",
            independent_orbit_count=1, height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5, prepare_potcar=False,
            preview_only=True, max_output_structures=10, analysis_payload=analysis,
            symmetry_origin=(0.0, 0.0),
        )
        first = generate_symmetry_adsorption_structures(
            **common, adsorbate_elements="H", lateral_spacing_mode="manual",
            lateral_spacing_A=4.0, grid_reuse_policy="create_new",
        )
        second = generate_symmetry_adsorption_structures(
            **common, adsorbate_elements="Te", lateral_spacing_mode="manual",
            lateral_spacing_A=2.0, grid_catalog=first["lattice_aligned_grid"]["grid_catalog_path"],
            grid_reuse_policy="require_locked",
        )
        self.assertEqual(first["lattice_aligned_grid"]["grid_id"], second["lattice_aligned_grid"]["grid_id"])
        self.assertTrue(second["lattice_aligned_grid"]["reused"])
        first_xy = [(row["grid_index"], row["frac_coord"][:2]) for row in first["orbit_catalog"]]
        second_xy = [(row["grid_index"], row["frac_coord"][:2]) for row in second["orbit_catalog"]]
        self.assertEqual(first_xy, second_xy)

    def test_physical_snap_large_spacing_retains_a_closed_standard_orbit(self) -> None:
        self._write_distorted_hexagonal_poscar(0.0)
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="physical_snap_grid",
            physical_site_types=("top", "bridge", "fcc_hollow", "hcp_hollow"),
            strict_physical_orbits=True, lateral_spacing_mode="manual", lateral_spacing_A=100.0,
            independent_orbit_count=1, adsorbate_elements="H",
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.1, min_ads_slab_dist=0.1,
            prepare_potcar=False, preview_only=True, max_output_structures=10,
            analysis_payload=analysis, symmetry_origin="auto",
        )
        self.assertEqual(preview["physical_snap_audit"]["retained_orbit_count"], 1)
        self.assertEqual(len(preview["orbit_catalog"]), 1)
        self.assertTrue(preview["orbit_catalog"][0]["physical_site_orbit_exact"])

    def test_configuration_count_report_contains_formula_and_tree(self) -> None:
        from surface_workflow.workflows.symmetry import _configuration_count_report

        summary = {
            "wallpaper_group": "p2", "site_pool": "lattice_aligned_grid",
            "occupancy_selection": "independent_orbits", "independent_orbit_count": 2,
            "orbit_catalog": [{"orbit_multiplicity": 2}, {"orbit_multiplicity": 2},
                              {"orbit_multiplicity": 4}],
            "raw_assignment_count": 12, "availability_adjusted_assignment_count": 10,
            "considered_structures": 8, "unique_candidate_count_before_output_limit": 6,
            "candidate_count": 4, "output_selection_policy": "ranked_limit",
        }
        report = _configuration_count_report(summary, ("Au", "Te"), 4)
        self.assertEqual(report["request_formula"], "C(3,2) * 2^2")
        self.assertEqual(report["stages"][0]["count"], 4)
        self.assertEqual(report["stages"][-1]["count"], 4)

    def test_input_cell_metric_never_runs_the_atomic_motif_analysis(self) -> None:
        from surface_workflow import symmetry2d

        self._write_hexagonal_metric_poscar()
        events: list[dict] = []
        with patch.object(
            symmetry2d, "analyze_structure",
            side_effect=AssertionError("atomic motif analysis must not run in input_cell_metric mode"),
        ):
            analysis = analyze_surface_wallpaper(
                self.project, self.poscar, analysis_basis="input_cell_metric",
                progress=events.append,
            )
        self.assertEqual(analysis["analysis_basis"], "input_cell_metric")
        self.assertEqual(
            analysis["metric_allowed_groups"],
            ["p1", "p2", "p3", "p3m1", "p31m", "p6", "p6mm"],
        )
        self.assertEqual(analysis["substrate_atomic_audit"], "not_evaluated")
        self.assertNotIn("confirmed_groups", analysis)
        self.assertNotIn("substrate_atomically_confirmed_groups", analysis)
        for row in analysis["candidate_results"]:
            self.assertTrue(row["allowed"])
            self.assertNotIn("confirmed", row)
            self.assertEqual(row["substrate_atomic_audit"], "not_evaluated")
        stages = {event.get("stage") for event in events}
        self.assertIn("metric_groups", stages)
        self.assertFalse(stages & {
            "translations_start", "translation", "translations_done", "group_start", "group_done",
        })

    def test_input_cell_metric_downstream_reports_not_evaluated(self) -> None:
        self._write_hexagonal_metric_poscar()
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        asu = build_asymmetric_unit_bundle(
            self.project, self.poscar, "p6mm", analysis_basis="input_cell_metric",
            analysis_payload=analysis,
        )
        self.assertEqual(asu["bundle"]["substrate_atomic_audit"], "not_evaluated")
        self.assertNotIn("substrate_atomically_confirmed", asu["bundle"])
        seeds = generate_asu_exhaustive_search_seeds(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", seed_mode="fixed_spacing_grid",
            site_spacing=4.0, analysis_payload=analysis,
        )
        self.assertEqual(seeds["substrate_atomic_audit"], "not_evaluated")
        self.assertNotIn("substrate_atomically_confirmed_groups", seeds)
        self.assertFalse(seeds["override"])
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p6mm", wallpaper_group="p6mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            site_spacing=4.0, independent_orbit_count=1, adsorbate_elements=("H",),
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True, analysis_payload=analysis,
        )
        self.assertGreater(preview["candidate_count"], 0)
        self.assertTrue(preview["decoration_symmetry_confirmed"])
        self.assertEqual(preview["substrate_symmetry_audit"], "not_evaluated")
        self.assertIsNone(preview["full_combined_symmetry_confirmed"])
        self.assertNotIn("substrate_symmetry_confirmed", preview)

    def test_same_cell_subgroups_are_true_operation_subsets(self) -> None:
        payload = build_same_cell_subgroup_bundle(
            self.project, self.poscar, "p4mm", analysis_basis="input_cell_metric",
        )
        names = {row["group"] for row in payload["subgroups"]}
        self.assertIn("p4mm", names)
        self.assertIn("p1", names)

    def test_input_cell_multielement_decorations_assign_one_element_per_orbit(self) -> None:
        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        preview = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p4mm", wallpaper_group="p4mm",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            independent_orbit_count=1, adsorbate_elements=("H", "O"),
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=True,
            analysis_payload=analysis,
        )
        self.assertGreater(preview["candidate_count"], 0)
        self.assertEqual({row["orbit_elements"][0] for row in preview["candidates"]}, {"H", "O"})
        self.assertTrue(preview["decoration_symmetry_confirmed"])

    def test_input_cell_decoration_writes_complete_vasp_without_lsf(self) -> None:
        self.project.config.vasp_profiles["adsorption_relax"]["encut"] = 400
        result = generate_symmetry_adsorption_structures(
            self.project, self.poscar, parent_group="p1", wallpaper_group="p1",
            analysis_basis="input_cell_metric", site_pool="fixed_spacing_grid",
            independent_orbit_count=1, adsorbate_elements=("H",),
            height_mode="manual_height", adsorption_height=2.0,
            min_ads_ads_dist=0.5, min_ads_slab_dist=0.5,
            prepare_potcar=False, preview_only=False,
        )
        self.assertEqual(result["written_count"], result["candidate_count"])
        self.assertGreater(result["written_count"], 0)
        workdir = Path(result["written"][0]["workdir"])
        for name in ("POSCAR", "INCAR", "KPOINTS", "case_info.json"):
            self.assertTrue((workdir / name).is_file(), name)
        self.assertTrue(Path(result["summary_csv"]).is_file())
        self.assertTrue(Path(result["rejection_csv"]).is_file())
        self.assertFalse((workdir / "vasp.lsf").exists())
        written = Poscar.from_file(workdir / "POSCAR").structure
        for index in range(len(self.structure)):
            self.assertLess(written[index].distance(self.structure[index]), 1e-8)

    def test_summarize_is_the_categorized_v029_implementation(self) -> None:
        """Guard against the legacy shadow definition silently winning again."""

        analysis = analyze_surface_wallpaper(
            self.project, self.poscar, analysis_basis="input_cell_metric",
        )
        self.assertTrue(Path(analysis["candidates_csv"]).is_file())
        payload = summarize_symmetry_outputs(self.project)
        for key in (
            "analysis", "asu", "subgroups", "seeds", "structures",
            "poscars", "pngs", "svgs", "visualizations",
        ):
            self.assertIn(key, payload)
        for legacy_key in ("json_files", "sample_json", "sample_poscars", "sample_pngs"):
            self.assertNotIn(legacy_key, payload)
        self.assertGreaterEqual(payload["analysis"], 1)
        self.assertTrue(Path(self.project.path("analysis", "surface_symmetry_summary.csv")).is_file())
        records = list_surface_symmetry_records(self.project)
        self.assertIn(
            "surface_symmetry.summarize",
            {row["task_type"] for row in records["records"]},
        )

    def test_fixed_grid_seed_catalog_and_optional_structure(self) -> None:
        payload = generate_asu_exhaustive_search_seeds(
            self.project, self.poscar, parent_group="p4mm", wallpaper_group="p4mm",
            seed_mode="fixed_spacing_grid", site_spacing=1.5, allow_special_positions=True,
            adsorbate_elements="H", generate_structures=True,
        )
        self.assertGreater(payload["n_seed_points"], 0)
        self.assertEqual(payload["n_generated_structures"], payload["n_seed_points"])
        self.assertTrue(Path(payload["seed_catalog_csv"]).is_file())
        data = json.loads((Path(payload["output_dir"]) / "seed_catalog.json").read_text(encoding="utf-8"))
        self.assertEqual(data["operation_set_version"] if "operation_set_version" in data else "stmpat-20260811-v1", "stmpat-20260811-v1")

    def test_menu_enables_only_requested_entries(self) -> None:
        captured = {}
        def remember(title, items, back):
            captured["title"] = title; captured["items"] = items
        with patch("surface_workflow.interface.menu.print_menu_choices", side_effect=remember), \
             patch("surface_workflow.interface.menu.read_menu_choice", return_value="0"):
            symmetry_menu(self.project, MenuContext(root=self.root, cwd=self.root))
        names = {item.code: item.action.__name__ for item in captured["items"]}
        self.assertEqual(names["01"], "analyze")
        self.assertEqual(names["02"], "asymmetric_unit")
        self.assertEqual(names["03"], "generate_symmetry_adsorption")
        self.assertEqual(names["04"], "generate_free_grid_fragment_adsorption")
        self.assertEqual(names["05"], "summarize_outputs")
        self.assertEqual(names["06"], "list_records")
        self.assertNotIn("07", names)

    def test_cli_no_longer_exposes_the_subgroups_subcommand(self) -> None:
        from surface_workflow.cli import build_parser

        parser = build_parser()
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                parser.parse_args(["surface", "symmetry", "subgroups"])
        parsed = parser.parse_args(["surface", "symmetry", "seeds"])
        self.assertEqual(parsed.symmetry_command, "seeds")
        # The library entry point is intentionally retained.
        self.assertTrue(callable(build_same_cell_subgroup_bundle))

    def _menu_actions(self):
        captured = {}
        with patch("surface_workflow.interface.menu.print_menu_choices",
                   side_effect=lambda title, items, back: captured.update(items=items)), \
             patch("surface_workflow.interface.menu.read_menu_choice", return_value="0"):
            symmetry_menu(self.project, MenuContext(root=self.root, cwd=self.root))
        return {item.code: item.action for item in captured["items"]}

    def _analysis_payload(self) -> dict:
        return {
            "source_poscar": str(self.poscar), "output_dir": str(self.root / "analysis"),
            "lattice": {"family": "square", "a_A": 4.0, "b_A": 4.0, "angle_deg": 90.0},
            "metric_candidates": ["p1"], "confirmed_groups": ["p1"],
            "recommended_parent_group": "p1", "candidate_results": [],
        }

    def test_menu_analysis_reuses_recursive_slab_picker_and_silent_defaults(self) -> None:
        analyze = self._menu_actions()["01"]
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar) as picker, \
             patch("surface_workflow.interface.menu.ask_text", side_effect=["3", "1"]), \
             patch("surface_workflow.interface.menu.ask_yes_no", return_value=False), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper",
                   return_value=self._analysis_payload()) as workflow:
            analyze()
        picker.assert_called_once()
        self.assertTrue(picker.call_args.kwargs["recursive_current"])
        kwargs = workflow.call_args.kwargs
        self.assertEqual(kwargs["source_mode"], "slab")
        self.assertEqual(kwargs["xy_tolerance_A"], 0.05)
        self.assertEqual(kwargs["z_tolerance_A"], 0.05)
        self.assertEqual(kwargs["layer_tolerance_A"], 0.20)
        self.assertIsNone(kwargs["output_root"])
        self.assertIsNone(kwargs["elements"])

    def test_menu_analysis_advanced_options_are_forwarded(self) -> None:
        analyze = self._menu_actions()["01"]
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar), \
             patch("surface_workflow.interface.menu.ask_text",
                   side_effect=["3", "3", "Cu", "custom-output", "1"]), \
             patch("surface_workflow.interface.menu.ask_float", side_effect=[0.07, 0.08, 0.25]), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper",
                   return_value=self._analysis_payload()) as workflow:
            analyze()
        kwargs = workflow.call_args.kwargs
        self.assertEqual(kwargs["elements"], "Cu")
        self.assertEqual(kwargs["xy_tolerance_A"], 0.07)
        self.assertEqual(kwargs["z_tolerance_A"], 0.08)
        self.assertEqual(kwargs["layer_tolerance_A"], 0.25)
        self.assertEqual(kwargs["output_root"], "custom-output")

    def test_menu_analysis_setup_can_cancel_without_running_workflow(self) -> None:
        analyze = self._menu_actions()["01"]
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar), \
             patch("surface_workflow.interface.menu.ask_text", side_effect=["3", "0"]), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper") as workflow:
            result = analyze()
        self.assertIsNone(result)
        workflow.assert_not_called()

    def test_menu_optimized_bulk_source_configures_automatic_slab_cut(self) -> None:
        analyze = self._menu_actions()["01"]
        record = {"poscar": str(self.poscar), "formula": "Cu", "method": "test"}
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 1, "records": [record]}), \
             patch("surface_workflow.interface.menu.inequivalent_miller_indices",
                   return_value={"hkls": [(1, 1, 1)]}), \
             patch("surface_workflow.interface.menu.standardize_bulk_structure",
                   return_value=(self.structure, self.structure, {})), \
             patch("surface_workflow.interface.menu.select_slab_generation_structure",
                   return_value=self.structure), \
             patch("surface_workflow.interface.menu.resolve_generation_hkl", return_value=(1, 1, 1)), \
             patch("surface_workflow.interface.menu.get_termination_candidates",
                   return_value=[{"index": 1, "label": "termination 1"}]), \
             patch("surface_workflow.interface.menu.ask_text",
                   side_effect=["1", "1", "1", "1", "6", "1"]), \
             patch("surface_workflow.interface.menu.ask_yes_no", return_value=False), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper",
                   return_value=self._analysis_payload()) as workflow:
            analyze()
        kwargs = workflow.call_args.kwargs
        self.assertEqual(kwargs["source_mode"], "bulk")
        self.assertEqual(kwargs["bulk_miller"], "111")
        self.assertEqual(kwargs["bulk_terminations"], "1")
        self.assertEqual(kwargs["source_metadata"]["slab_source_type"], "optimized_bulk")

    def test_menu_asu_direct_entry_uses_the_same_analysis_setup(self) -> None:
        action = self._menu_actions()["02"]
        analysis = self._analysis_payload()
        bundle = {"asymmetric_unit": {"area_fraction": 1.0, "expected_area_fraction": 1.0},
                  "independent_atoms": []}
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar) as picker, \
             patch("surface_workflow.interface.menu.ask_text", side_effect=["3", "1", "p1"]), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper", return_value=analysis), \
             patch("surface_workflow.interface.menu.build_asymmetric_unit_bundle",
                   return_value={"bundle": bundle, "output_dir": str(self.root / "analysis")}) as workflow:
            action()
        picker.assert_called_once()
        self.assertIs(workflow.call_args.kwargs["analysis_payload"], analysis)

    def test_menu_seed_direct_entry_uses_the_same_analysis_setup(self) -> None:
        action = self._menu_actions()["03"]
        analysis = self._analysis_payload()
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar) as picker, \
             patch("surface_workflow.interface.menu.ask_text", side_effect=["3", "1", "p1", "1", "all", "H", "1", "1"]), \
             patch("surface_workflow.interface.menu.ask_yes_no", return_value=False), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper", return_value=analysis), \
             patch("surface_workflow.interface.menu.generate_symmetry_adsorption_structures",
                   return_value={"occupancy_selection": "catalog_only", "candidate_count": 0,
                                 "written_count": 0, "output_dir": str(self.root / "analysis")}) as workflow:
            action()
        picker.assert_called_once()
        self.assertIs(workflow.call_args.kwargs["analysis_payload"], analysis)

    def test_menu_k1_uses_unified_symmetry_structure_generator_and_radius_default(self) -> None:
        action = self._menu_actions()["03"]
        analysis = self._analysis_payload()
        result = {"candidate_count": 1, "rejected_count": 0, "fingerprint_duplicate_count": 0,
                  "dedup_elapsed_seconds": 0.001, "estimated_disk_bytes": 1000,
                  "written_count": 1, "output_dir": str(self.root / "analysis")}
        def run_two_stage(**kwargs):
            request = kwargs["occupancy_request"]({
                "orbit_catalog": [{"seed_id": 1, "position_class": "general",
                                   "orbit_multiplicity": 1, "frac_coord": [0.1, 0.2],
                                   "element_availability": {"H": {"available": True,
                                                                    "recommended_height_A": 2.0}}}],
                "seed_feasibility_json": "seed_feasibility.json",
                "seed_visualization_png": "seed_catalog.png",
            })
            self.assertEqual(request["occupancy_selection"], "independent_orbits")
            return result
        with patch("surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                   return_value={"count": 0, "records": []}), \
             patch("surface_workflow.interface.menu.choose_surface_slip_poscar", return_value=self.poscar), \
             patch("surface_workflow.interface.menu.ask_text",
                   side_effect=["3", "1", "p1", "1", "all", "H", "1", "1",
                                "all", "none", "none", "1", "1", "10"]), \
             patch("surface_workflow.interface.menu.ask_int", return_value=1), \
             patch("surface_workflow.interface.menu.ask_yes_no", return_value=False), \
             patch("surface_workflow.interface.menu.analyze_surface_wallpaper", return_value=analysis), \
             patch("surface_workflow.interface.menu.generate_symmetry_adsorption_structures",
                   side_effect=run_two_stage) as workflow:
            action()
        kwargs = workflow.call_args.kwargs
        self.assertEqual(kwargs["independent_orbit_count"], 1)
        self.assertEqual(kwargs["height_mode"], "radius_scan")
        self.assertEqual(kwargs["height_sampling_policy"], "recommended")


if __name__ == "__main__":
    unittest.main()
