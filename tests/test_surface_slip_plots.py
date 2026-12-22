"""Only the new output renderer and removed Surface menu entry are exercised."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure

from surface_workflow.workflows.surface_slip_plots import write_registry_top_views


class RegistryPlotTests(unittest.TestCase):
    def test_periodic_tilted_plot_preserves_geometry_properties_and_labels(self):
        from PIL import Image
        # Non-XY slab; a triangle straddles the input a/b boundary.
        slab = Structure(Lattice([[10, 0, 0], [5, 8, 2], [0, -5, 20]]),
                         ["Au"] * 6,
                         [[.95, .1, .3], [.05, .1, .3], [.95, .2, .3],
                          [.5, .5, .3], [.6, .6, .3], [.5, .5, .1]],
                         site_properties={"selective_dynamics": [[False, True, False]] * 6})
        labels = ["shifted_interior", "boundary_shifted_side", "boundary_shifted_side",
                  "unshifted_interior", "added_cross_boundary", "deeper_layer"]
        before = slab.as_dict()
        original_labels = list(labels)
        with tempfile.TemporaryDirectory() as tmp:
            files = write_registry_top_views(slab, labels, tmp, delta_n=3, outline_triangle=True)
            self.assertEqual(set(files), {"top_view_PNG", "periodic_top_view_PNG"})
            for path in files.values():
                with Image.open(path) as image:
                    self.assertEqual(image.size, (1200, 1200))
                    self.assertGreater(np.asarray(image).std(), 1)
        self.assertEqual(slab.as_dict(), before)
        self.assertEqual(labels, original_labels)

    def test_removed_cli_command_not_available(self):
        from surface_workflow.cli import main
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            main(["surface", "strain-slip"])
        self.assertEqual(error.exception.code, 2)
        self.assertFalse((Path(__file__).resolve().parents[1] / "surface_workflow/workflows/surface_strain_slip.py").exists())


if __name__ == "__main__":
    unittest.main()
