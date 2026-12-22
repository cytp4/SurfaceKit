"""Actual post-slip hollow stacking and immutable substrate SD regressions."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from ase.build import fcc111
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Poscar

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows import adsorption as ads


class RegistrySDTests(unittest.TestCase):
    def slab(self):
        return AseAtomsAdaptor.get_structure(fcc111('Au', size=(1, 1, 3), a=4.1567, vacuum=10))

    def test_actual_fcc_and_hcp_before_and_after_slip(self):
        slab = self.slab()
        layers = ads.get_layer_info(slab)
        a, b = slab.lattice.matrix[:2]
        for slip, expected in ((0, ['fcc_hollow', 'hcp_hollow']), (1, ['hcp_hollow', 'fcc_hollow'])):
            with self.subTest(slip=slip):
                s = slab.copy()
                s.translate_sites(layers['top_indices'], slip * (a+b)/3, frac_coords=False)
                top = s[layers['top_indices'][0]].coords
                for i, label in enumerate(expected, 1):
                    point = top + i*(a+b)/3
                    self.assertEqual(ads.classify_hollow_site(s, point, layers), label)
                    self.assertEqual(ads.classify_hollow_site(s, point+3*a-2*b, layers), label)

    def test_two_layers_and_missing_second_layer(self):
        slab = self.slab()
        slab.remove_sites([0])
        layers = ads.get_layer_info(slab)
        a, b = slab.lattice.matrix[:2]
        top = slab[layers['top_indices'][0]].coords
        self.assertEqual(ads.classify_hollow_site(slab, top+(a+b)/3, layers), 'fcc_hollow')
        self.assertEqual(ads.classify_hollow_site(slab, top+2*(a+b)/3, layers), 'hcp_hollow')
        layers['second_indices'] = []
        self.assertEqual(ads.classify_hollow_site(slab, top+(a+b)/3, layers), 'hollow')

    def test_no_nearest_layer_guess_at_ambiguous_registry(self):
        slab = self.slab()
        layers = ads.get_layer_info(slab)
        a, b = slab.lattice.matrix[:2]
        # A true top-layer hollow, but shifted onto a second-layer bridge.
        slab.translate_sites(layers['top_indices'], [0, -0.848482834, 0], frac_coords=False)
        point = slab[layers['top_indices'][0]].coords+(a+b)/3
        self.assertEqual(ads.classify_hollow_site(slab, point, layers), 'hollow')

    def test_skew_cell_and_120_degree_basis_invariance(self):
        slab = self.slab()
        a, b = slab.lattice.matrix[:2]
        point = slab[2].coords+(a+b)/3
        for matrix in ([[1, 0, 0], [-1, 1, 0], [0, 0, 1]],
                       [[1, 4, 0], [0, 1, 0], [0, 0, 1]],
                       [[3, 1, 0], [-1, 4, 0], [0, 0, 1]]):
            s = slab.copy(); s.make_supercell(matrix)
            self.assertEqual(ads.classify_hollow_site(s, point, ads.get_layer_info(s)), 'fcc_hollow')

    def test_full_site_pool_reclassifies_slipped_surface(self):
        slab = self.slab()
        layers = ads.get_layer_info(slab)
        a, b = slab.lattice.matrix[:2]
        slab.translate_sites(layers['top_indices'], (a+b)/3, frac_coords=False)
        targets = ads.enumerate_full_surface_adsorption_targets(slab)
        labels = {t['site_label'] for t in targets if t['raw_site_type']=='hollow'}
        self.assertEqual(labels, {'fcc_hollow', 'hcp_hollow'})

    def test_layers_are_height_ordered_not_poscar_ordered(self):
        slab = self.slab()
        slab.make_supercell([2, 2, 1])
        order = list(range(len(slab)))[::2] + list(range(len(slab)))[1::2]
        shuffled = slab.from_sites([slab[i] for i in order])
        layers = ads.get_layer_info(shuffled)
        self.assertEqual(layers['n_layers'], 3)
        self.assertEqual(len(layers['second_indices']), 4)
        self.assertTrue(all(abs(shuffled[i].coords[2]-max(slab.cart_coords[:, 2]))<1e-8
                            for i in layers['top_indices']))

    def test_raised_seam_does_not_replace_actual_second_layer(self):
        slab = self.slab()
        a, b = slab.lattice.matrix[:2]
        point = slab[2].coords+(a+b)/3
        slab.append('Au', slab[2].coords+0.5*a+[0, 0, 0.8], coords_are_cartesian=True)
        layers = ads._registry_hollow_layers(slab, ['deeper_layer', 'deeper_layer',
                                                   'shifted_interior', 'added_cross_boundary'])
        self.assertEqual(layers['second_indices'], [1])
        self.assertEqual(layers['third_indices'], [0])
        self.assertEqual(set(layers['top_indices']), {2, 3})

    def test_bottom_layer_selection_ignores_order_and_new_embedded_height(self):
        with tempfile.TemporaryDirectory() as tmp:
            slab = self.slab()
            slab = slab.from_sites([slab[2], slab[0], slab[1]])
            structure = slab.copy()
            structure.append('Te', [0.2, 0.2, 10.5], coords_are_cartesian=True)
            project = Project(Path(tmp), WorkflowConfig(dry_run=True))
            with patch.object(ads, 'prepare_vasp_package'):
                row = ads.prepare_adsorption_output_package(
                    project, Path(tmp)/'out', structure, ['Au', 'Te'], fixed_bottom_layers=2,
                    prepare_potcar=False, prepare_lsf=False, preserve_atom_order=True,
                    validation_slab=slab, validation_kind='interlayer_embedding')
            out = Poscar.from_file(row['poscar'], check_for_potcar=False)
            np.testing.assert_equal(out.selective_dynamics, [[True]*3, [False]*3, [False]*3, [True]*3])

    def test_package_preserves_all_source_flag_types_and_frees_inserted_atom(self):
        for policy in ('preserve_source', 'bottom_layers'):
            with self.subTest(policy=policy), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                slab = self.slab()
                structure = slab.copy()
                structure.append('Te', [0.4, 0.4, 11.0], coords_are_cartesian=True)
                flags = [[False, False, False], [False, False, True], [True, False, True]]
                project = Project(root, WorkflowConfig(dry_run=True))
                with patch.object(ads, 'prepare_vasp_package'):
                    row = ads.prepare_adsorption_output_package(
                        project, root/'out', structure, ['Au', 'Te'],
                        fixed_bottom_layers=3, prepare_potcar=False, prepare_lsf=False,
                        selective_dynamics_override=flags+[[False, False, True]],
                        selective_dynamics_policy=policy, preserve_atom_order=True,
                        validation_slab=slab, validation_kind='interlayer_embedding')
                written = Poscar.from_file(row['poscar'], check_for_potcar=False)
                np.testing.assert_equal(written.selective_dynamics[:3], flags)
                np.testing.assert_equal(written.selective_dynamics[3], [True]*3)
                np.testing.assert_allclose(written.structure.cart_coords[:3], slab.cart_coords, atol=1e-10)

    def test_legacy_boundary_and_pre_relax_exports_preserve_source_sd(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            slab = self.slab()
            flags = [[False, False, False], [False, False, True], [True, False, True]]
            source = Poscar(slab, selective_dynamics=flags)
            source.write_file(root/'POSCAR')
            target = dict(cart_coord=(slab[2].coords+[0, 0, 2]).tolist(),
                          region='boundary', site_label='local_top')
            loaded = dict(structure=source.structure, source_poscar=source,
                          structure_path=root/'POSCAR', workdir=root, metadata_path=root/'info.json',
                          relaxed_source=False, warnings=[], candidate={},
                          provenance=['deeper_layer', 'deeper_layer', 'boundary'])
            def relax(structure, *args, **kwargs):
                return dict(constrained_structure=structure.copy(), released_structure=structure.copy(), status='ok')
            project = Project(root, WorkflowConfig(dry_run=True))
            with patch.object(ads, 'enumerate_boundary_aware_adsorption_sites', return_value=[target]), \
                 patch.object(ads, 'choose_boundary_adsorption_combinations', return_value=[(target,)]), \
                 patch.object(ads, 'load_external_calculator_spec', return_value=object()), \
                 patch.object(ads, 'pre_relax_boundary_candidate', side_effect=relax), \
                 patch.object(ads, 'prepare_vasp_package', return_value={}), \
                 patch('surface_workflow.workflows.adsorption_boundary_batch.write_adsorption_top_view', return_value={}):
                result = ads.generate_boundary_aware_adsorption(
                    project, root, adsorbate_element='Te', output_root=root/'out',
                    fixed_bottom_layers=3, pre_relax=True, calculator_factory='fake',
                    _source_adapter=lambda *a, **k: loaded)
            directory = Path(result['rows'][0]['workdir'])
            for variant in ('', 'pre_relax_constrained', 'pre_relax_released'):
                out = Poscar.from_file(directory/variant/'POSCAR', check_for_potcar=False)
                for i, site in enumerate(out.structure):
                    if site.specie.symbol == 'Te':
                        np.testing.assert_equal(out.selective_dynamics[i], [True]*3)
                    else:
                        nearest = int(np.argmin(np.linalg.norm(slab.cart_coords-site.coords, axis=1)))
                        np.testing.assert_allclose(site.coords, slab[nearest].coords, atol=1e-10)
                        np.testing.assert_equal(out.selective_dynamics[i], flags[nearest])

    def test_two_atom_preserve_source_policy_reaches_final_outputs(self):
        for form in ('dimer', 'separate'):
            with self.subTest(form=form), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                slab = self.slab()
                flags = [[False, False, False], [False, False, True], [True, False, True]]
                Poscar(slab, selective_dynamics=flags).write_file(root/'POSCAR')
                project = Project(root, WorkflowConfig(dry_run=True))
                with patch.object(ads, 'prepare_vasp_package'):
                    result = ads.generate_two_atom_adsorption(
                        project, source=root/'POSCAR', adsorbate_elements='H', adsorption_form=form,
                        selective_dynamics_policy='preserve_source', prepare_potcar=False,
                        prepare_lsf=False, min_distance=0.5)
                self.assertGreater(result['created'], 0)
                for row in result['rows']:
                    out = Poscar.from_file(row['poscar'], check_for_potcar=False)
                    # Existing slab preparation sets vacuum/bottom z before
                    # adsorption; compare after removing that common translation.
                    shift = min(s.coords[2] for s in out.structure if s.specie.symbol=='Au')-min(slab.cart_coords[:, 2])
                    for i, site in enumerate(out.structure):
                        if site.specie.symbol == 'H':
                            np.testing.assert_equal(out.selective_dynamics[i], [True]*3)
                        else:
                            point = site.coords - [0, 0, shift]
                            distances = slab.lattice.get_all_distances(
                                [slab.lattice.get_fractional_coords(point)], slab.frac_coords)[0]
                            nearest = int(np.argmin(distances))
                            self.assertLess(distances[nearest], 1e-10)
                            np.testing.assert_equal(out.selective_dynamics[i], flags[nearest])


if __name__ == '__main__':
    unittest.main()
