"""04 source constraints: changed/new atoms free, untouched atoms inherited."""
import unittest
import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Poscar
from surface_workflow.workflows.surface_slip import (
    _mapped_source_selective_dynamics, _boundary_relax_selective_dynamics,
)


class ModifiedSurfaceSDTests(unittest.TestCase):
    def test_reordered_deleted_added_moved_replaced_and_wrapped_atoms(self):
        original = Structure(Lattice.cubic(20), ['Au']*5,
                             [[.1, .1, .1], [.2, .2, .2], [.3, .3, .3], [.4, .4, .4], [.5, .5, .5]])
        flags = [[False, False, True], [False]*3, [True, False, True], [False]*3, [False]*3]
        out = Structure.from_sites([original[2], original[0], original[1], original[3]])
        out.translate_sites([1], [1, 0, 0], frac_coords=True, to_unit_cell=False)
        out.translate_sites([2], [.1, 0, 0], frac_coords=False)
        out.replace(3, 'Te')
        out.append('Au', [.8, .8, .8])
        result = _mapped_source_selective_dynamics(Poscar(original, selective_dynamics=flags), out,
                                                   {'1': 2, '2': 3, '3': 1, '4': 4, '5': None})
        self.assertEqual(result, [flags[2], flags[0], [True]*3, [True]*3, [True]*3])

    def test_no_sd_source_does_not_gain_fixed_lower_layers(self):
        original = Structure(Lattice.cubic(20), ['Au']*2, [[.1]*3, [.3]*3])
        out = original.copy(); out.append('Au', [.4]*3)
        self.assertEqual(_mapped_source_selective_dynamics(Poscar(original), out, {1: 1, 2: 2}), [[True]*3]*3)

    def test_boundary_mask_no_longer_creates_partial_constraints(self):
        slab = Structure(Lattice.cubic(20), ['Au']*3, [[.1]*3, [.2]*3, [.3]*3])
        flags, audit = _boundary_relax_selective_dynamics(slab,
            ['shifted_interior', 'boundary_shifted_side', 'deeper_layer'], 3.0,
            lock_shifted_perimeter=True, source_flags=[[True]*3, [True]*3, [False]*3])
        np.testing.assert_equal(flags, [[True]*3, [True]*3, [False]*3])
        self.assertFalse(audit['generated_partial_constraints'])
        self.assertFalse(audit['shifted_triangle_perimeter_locked_in_plane'])


if __name__ == '__main__':
    unittest.main()
