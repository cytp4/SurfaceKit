from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.results import inspect_vasp_result, SurfaceReferencePolicy
from surface_workflow.workflows.binary_surface_thermodynamics import (
    analyze_element_guided_surface, binary_limits, common_encuts, discover_energy_references,
    element_symbols, encut_audit,
)
from surface_workflow.interface import surface_thermodynamics_menu as menu


class BinarySurfaceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.project = Project(self.root, WorkflowConfig())
        self.a = self.write("library/Cu/ENCUT_500", {"Cu": 2}, -8)
        self.b = self.write("library/Te/ENCUT_500", {"Te": 3}, -9)
        # Cu2Te, TWO formula units: g=-12, formation=-1 eV/formula; NOT -1/3.
        self.compound = self.write("library/Cu2Te/ENCUT_500", {"Cu": 4, "Te": 2}, -24)
        self.clean = self.write("generated/surface/clean", {"Cu": 4}, -14)
        self.ads = self.write("generated/adsorption/ads", {"Cu": 4, "Te": 1}, -17.5)

    def write(self, name, comp, energy, encut=500, converged=True):
        folder = self.root / name
        folder.mkdir(parents=True, exist_ok=True)
        total = sum(comp.values())
        (folder / "POSCAR").write_text("\n".join([
            "test", "1", "4 0 0", "0 5 0", "0 0 20", " ".join(comp),
            " ".join(str(n) for n in comp.values()), "Direct",
            *[f"{(i+1)/(total+1)} 0.25 0.5" for i in range(total)], ""]), encoding="utf-8")
        (folder / "OSZICAR").write_text(f" 1 F= {energy} E0= {energy} d E =0\n", encoding="utf-8")
        (folder / "OUTCAR").write_text((f" ENCUT = {encut}\n" if encut else "") + ("reached required accuracy\n" if converged else "unfinished\n"), encoding="utf-8")
        return folder

    def run_analysis(self, **kwargs):
        params = dict(elemental_a=self.a, elemental_b=self.b, adsorbate_element="Te",
                      clean_surface=self.clean, candidate_workdirs=[self.ads],
                      surface_policy=SurfaceReferencePolicy("equivalent_symmetric", 2, 1))
        params.update(kwargs)
        return analyze_element_guided_surface(self.project, **params)

    def test_binary_normalization_and_endpoints(self):
        refs = [inspect_vasp_result(p, "ref") for p in (self.a,self.b,self.compound)]
        bounds = binary_limits(*refs, "Te")
        self.assertEqual(bounds["formula_units_in_cell"], 2)
        self.assertEqual(bounds["formula"], {"Cu":2,"Te":1})
        self.assertAlmostEqual(bounds["formation_energy_ev_per_formula"], -1)
        self.assertAlmostEqual(bounds["delta_mu_b_poor_ev"], -1)
        # Non-unit adsorbate stoichiometry must divide by y.
        refs[2].update(composition={"Cu":2,"Te":4}, energy=-24)
        self.assertAlmostEqual(binary_limits(*refs,"Te")["delta_mu_b_poor_ev"], -1)

    def test_scan_and_rich_poor_tables_plots(self):
        result = self.run_analysis(compound=self.compound, mode="scan_1d", points=11)
        poor,rich = (result["endpoints"][key] for key in ("poor","rich"))
        p = next(r for r in poor["results"] if r["label"] == "ads")
        r = next(r for r in rich["results"] if r["label"] == "ads")
        self.assertAlmostEqual(p["delta_omega_ev"], .5)
        self.assertAlmostEqual(r["delta_omega_ev"], -.5)
        self.assertAlmostEqual(p["mu_a_ev_per_atom"], -4)
        self.assertAlmostEqual(r["mu_a_ev_per_atom"], -4.5)
        self.assertEqual(poor["stable_candidates"], ["clean"])
        self.assertEqual(rich["stable_candidates"], ["ads"])
        for row in (p,r):
            self.assertAlmostEqual(2*row["mu_a_ev_per_atom"] + row["mu_b_ev_per_atom"], -12)
        self.assertTrue(any("surface_phase_diagram_1d.png" in p for p in result["files"]["plots"]))
        for path in result["files"]["plots"]:
            self.assertGreater(Path(path).stat().st_size, 100)
        model = json.loads(Path(result["files"]["chemical_potential_model"]).read_text())
        self.assertEqual(model["binary_reference_model"]["delta_mu_b_poor_ev"], -1)
        self.assertTrue(model["encut_audit"]["consistent"])

    def test_rich_elemental_default_and_poor_fixed(self):
        result = self.run_analysis()
        r = next(r for r in result["results"] if r["label"] == "ads")
        self.assertAlmostEqual(r["delta_omega_ev"], -.5)
        self.assertEqual(set(result["endpoints"]), {"rich"})
        poor = self.run_analysis(compound=self.compound, mode="poor")
        self.assertAlmostEqual(next(r for r in poor["results"] if r["label"]=="ads")["delta_omega_ev"], .5)

    def test_encut_missing_mismatch_requires_explicit_override(self):
        (self.ads/"OUTCAR").write_text("ENCUT = 400\nreached required accuracy\n")
        with self.assertRaisesRegex(ValueError,"ENCUT"):
            self.run_analysis()
        self.assertFalse((self.root/"analysis").exists())
        result = self.run_analysis(allow_encut_mismatch=True)
        self.assertTrue(result["encut_audit"]["mismatch_explicitly_accepted"])
        (self.ads/"OUTCAR").write_text("reached required accuracy\n")
        self.assertFalse(encut_audit([self.a,self.ads])["consistent"])
        with self.assertRaisesRegex(ValueError,"ENCUT"):
            self.run_analysis()

    def test_recursive_composition_discovery_and_common_encut(self):
        high_a = self.write("library/Cu/ENCUT_600", {"Cu":1}, -4.1, 600)
        self.write("library/Te/ENCUT_600", {"Te":1}, -3.1, 600)
        a = discover_energy_references(self.root/"library", ["Cu"])
        b = discover_energy_references(self.root/"library", ["Te"])
        c = discover_energy_references(self.root/"library", ["Cu","Te"])
        self.assertEqual(common_encuts([a,b,c]), [500])
        self.assertEqual(common_encuts([a,b]), [500,600])
        self.assertEqual(len(discover_energy_references(high_a/"POSCAR", ["Cu"])),1)
        self.assertEqual(discover_energy_references(self.root/"missing", ["Cu"]), [])
        (high_a/"POSCAR").rename(high_a/"CONTCAR")
        self.assertEqual(len(discover_energy_references(high_a, ["Cu"])),1)

    def test_invalid_chemistry_and_unstable_compound(self):
        self.assertEqual(element_symbols("Cu2Te"), ("Cu","Te"))
        self.assertEqual(element_symbols("Cu, Te"), ("Cu","Te"))
        for text in ("", "Qq"):
            with self.assertRaises(ValueError): element_symbols(text)
        bad = self.write("unstable", {"Cu":2,"Te":1}, -10)
        with self.assertRaisesRegex(ValueError,"unstable"):
            self.run_analysis(compound=bad,mode="scan_1d")
        with self.assertRaisesRegex(ValueError,"required"):
            self.run_analysis(mode="poor")
        ternary = self.write("ternary", {"Cu":4,"Te":1,"O":1}, -20)
        with self.assertRaisesRegex(ValueError,"two elements"):
            self.run_analysis(candidate_workdirs=[ternary])

    def test_compound_vacancy_endpoint_energy(self):
        vacancy = self.write("vacancy", {"Cu":3}, -10)
        result = self.run_analysis(compound=self.compound, candidate_workdirs=[vacancy])
        p = next(r for r in result["endpoints"]["poor"]["results"] if r["label"] == "vacancy")
        r = next(r for r in result["endpoints"]["rich"]["results"] if r["label"] == "vacancy")
        self.assertAlmostEqual(p["delta_omega_ev"], 0)
        self.assertAlmostEqual(r["delta_omega_ev"], -.5)
        self.assertEqual(r["exchange_kind"], "vacancy")
        self.assertEqual(r["exchange_unit_count"],1)

    def test_unconverged_reference_is_not_silently_used(self):
        (self.a/"OUTCAR").write_text("ENCUT = 500\n")
        with self.assertRaisesRegex(ValueError,"converged"):
            self.run_analysis()

    def test_menu_selection_and_encut_abort(self):
        self.assertEqual(menu.selection_indices("1,3-5 3",5),[0,2,3,4])
        self.assertEqual(menu.selection_indices("all",3),[0,1,2])
        for text in ("0","2-1","6","1 2"):
            with self.assertRaises(ValueError): menu.selection_indices(text,5,False)
        (self.ads/"OUTCAR").write_text("ENCUT=400\nreached required accuracy\n")
        with patch.object(menu,"ask_yes_no",return_value=False) as ask, contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(menu.confirm_encut([{"workdir":self.a},{"workdir":self.ads}]))
            self.assertFalse(ask.call_args.args[1])

    def test_guided_menu_end_to_end_rich(self):
        from surface_workflow.interface.menu import MenuContext
        values = iter(["Cu","Te", str(self.root/"library"), str(self.root/"library"),
                       "1","1",str(self.clean),"1",str(self.ads),"all"])
        with patch.object(menu,"ask_text",side_effect=lambda *args:next(values)), \
             patch.object(menu,"ask_choice",side_effect=["1","500","1"]), \
             patch.object(menu,"ask_yes_no",side_effect=[False,False,True]), \
             patch.object(menu,"ask_int",side_effect=[2,1]), \
             contextlib.redirect_stdout(io.StringIO()) as output:
            menu.run_surface_thermodynamics_menu(self.project, MenuContext(self.root, self.root))
        self.assertIn("Output:",output.getvalue())
        latest = json.loads((self.root/"analysis/adsorption_surface_energies/latest.json").read_text())
        payload = json.loads(Path(latest["results_json"]).read_text())
        self.assertEqual(payload["binary_reference_model"]["adsorbate_element"],"Te")
        self.assertFalse(payload["encut_audit"]["mismatch_explicitly_accepted"])

    def test_guided_menu_scan_uses_derived_bounds(self):
        from surface_workflow.interface.menu import MenuContext
        values = iter(["Cu","Te", *([str(self.root/"library")]*3),
                       "1","1","1",str(self.clean),"1",str(self.ads),"all"])
        with patch.object(menu,"ask_text",side_effect=lambda *args:next(values)), \
             patch.object(menu,"ask_choice",side_effect=["2","500","2"]), \
             patch.object(menu,"ask_yes_no",side_effect=[False,True]), \
             patch.object(menu,"ask_int",side_effect=[2,1,11]), \
             contextlib.redirect_stdout(io.StringIO()) as output:
            menu.run_surface_thermodynamics_menu(self.project, MenuContext(self.root,self.root))
        self.assertIn("Allowed Delta mu(Te): -1 (poor) ... 0 (rich)",output.getvalue())
        latest = json.loads((self.root/"analysis/adsorption_surface_energies/latest.json").read_text())
        payload = json.loads(Path(latest["results_json"]).read_text())
        self.assertEqual(payload["chemical_potential_mode"],"scan_1d")
        self.assertIsNone(payload["endpoints"]["rich"]["results"][0]["gamma_target_ev_per_a2"])

    def test_guided_menu_no_common_encut_default_abort(self):
        from surface_workflow.interface.menu import MenuContext
        (self.b/"OUTCAR").write_text("ENCUT=400\nreached required accuracy\n")
        values = iter(["Cu","Te",str(self.root/"library"),str(self.root/"library")])
        with patch.object(menu,"ask_text",side_effect=lambda *args:next(values)), \
             patch.object(menu,"ask_choice",return_value="1"), \
             patch.object(menu,"ask_yes_no",side_effect=[False,False]), \
             contextlib.redirect_stdout(io.StringIO()) as output:
            menu.run_surface_thermodynamics_menu(self.project, MenuContext(self.root,self.root))
        self.assertIn("No common known ENCUT",output.getvalue())
        self.assertFalse((self.root/"analysis").exists())

    def test_guided_menu_slab_encut_abort(self):
        from surface_workflow.interface.menu import MenuContext
        (self.clean/"OUTCAR").write_text("ENCUT=450\nreached required accuracy\n")
        values = iter(["Cu","Te",str(self.root/"library"),str(self.root/"library"),
                       "1","1",str(self.clean),"1"])
        with patch.object(menu,"ask_text",side_effect=lambda *args:next(values)), \
             patch.object(menu,"ask_choice",side_effect=["1","500"]), \
             patch.object(menu,"ask_yes_no",side_effect=[False,False]), \
             contextlib.redirect_stdout(io.StringIO()) as output:
            menu.run_surface_thermodynamics_menu(self.project, MenuContext(self.root,self.root))
        self.assertIn("ENCUT values differ",output.getvalue())
        self.assertFalse((self.root/"analysis").exists())


if __name__ == "__main__":
    unittest.main()
