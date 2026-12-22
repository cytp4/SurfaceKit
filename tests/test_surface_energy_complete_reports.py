import contextlib
import io
import json
import unittest
from unittest.mock import patch

import numpy as np
import test_binary_surface_thermodynamics as fixtures
from surface_workflow.interface.menu import MenuContext
from surface_workflow.interface import surface_thermodynamics_menu as menu
from surface_workflow.workflows.surface_energy_reporting import minimum_regions


class CompleteReportsTests(unittest.TestCase):
    setUp=fixtures.BinarySurfaceTests.setUp
    write=fixtures.BinarySurfaceTests.write
    run_analysis=fixtures.BinarySurfaceTests.run_analysis

    def test_missing_and_extra_substrate_bulk_compensation(self):
        vacancy=self.write("vacancy_ads",{"Cu":3,"Te":2},-18)
        extra=self.write("extra_ads",{"Cu":5,"Te":2},-26)
        result=self.run_analysis(compound=self.compound,mode="scan_1d",points=3,candidate_workdirs=[vacancy,extra])
        rows={r["label"]:r for r in result["results"]}
        self.assertEqual(rows["vacancy_ads"]["substrate_bulk_correction_ev"],-4)
        self.assertEqual(rows["extra_ads"]["substrate_bulk_correction_ev"],4)
        for key in ("vacancy_ads","extra_ads"):
            self.assertAlmostEqual(rows[key]["adsorption_energy_ev_per_adsorbate"],-1)
            poor=next(r for r in result["endpoints"]["poor"]["results"] if r["label"]==key)
            self.assertAlmostEqual(poor["adsorption_energy_ev_per_adsorbate"],0)
        # Compound-equilibrium surface potentials stay separate from elemental compensation.
        self.assertNotAlmostEqual(rows["vacancy_ads"]["delta_omega_ev_at_reference"],rows["vacancy_ads"]["bulk_compensated_adsorption_energy_ev"])
        self.assertTrue(any("adsorption_energy_per_atom_vs_mu.png" in p for p in result["files"]["plots"]))
        self.assertIn("minimum_envelope_regions",result)

    def test_unconverged_candidates_skipped_before_encut_check(self):
        bad=self.write("bad",{"Cu":4,"Te":1},-999,encut=300,converged=False)
        result=self.run_analysis(candidate_workdirs=[self.ads,bad],accepted_unconverged=[bad])
        self.assertEqual(len(result["results"]),2)
        self.assertIn(str(bad),[r["workdir"] for r in result["skipped"]])
        self.assertTrue(result["encut_audit"]["consistent"])

    def test_unconverged_reference_filtered_before_user_selection(self):
        self.write("library/Cu/unconverged_600",{"Cu":1},-999,600,False)
        context=MenuContext(self.root,self.root)
        with patch.object(menu,"ask_text",return_value=str(self.root/"library")),contextlib.redirect_stdout(io.StringIO()) as out:
            records=menu.discover_reference_records(context,"Cu",self.root,["Cu"],material_library=True)
        self.assertEqual(len(records),1)
        self.assertTrue(records[0]["converged"])
        self.assertIn("ignored",out.getvalue())

    def test_no_converged_reference_can_reselect(self):
        bad=self.write("only_bad",{"Cu":1},-999,500,False)
        with patch.object(menu,"ask_text",side_effect=[str(bad),str(self.a)]),contextlib.redirect_stdout(io.StringIO()) as out:
            records=menu.discover_reference_records(MenuContext(self.root,self.root),"Cu",self.root,["Cu"])
        self.assertEqual(records[0]["workdir"],str(self.a))
        self.assertNotIn("[ERROR]",out.getvalue())

    def test_exact_envelope_crossing_and_tied_structures(self):
        rows=[{"structure_id":i,"workdir":f"case_{i}"} for i in (1,2,3)]
        regions=minimum_regions(np.array([-1.,0.]),np.array([[0.,1.,1.],[1.,0.,0.]]),np.array([True,True]),rows)
        self.assertEqual(len(regions),2)
        self.assertEqual(regions[0]["structure_ids"],[1])
        self.assertAlmostEqual(regions[0]["delta_mu_max_ev"],-.5)
        self.assertEqual(regions[1]["structure_ids"],[2,3])
        # Many curves crossing at one floating-point coordinate must not create
        # a spurious finite interval with every structure tied.
        x=np.linspace(-.12,0,50)
        e=np.array([.0009*np.arange(35)+v*(np.arange(35)+1)/20 for v in x])
        rows=[{"structure_id":i+1,"workdir":str(i)} for i in range(35)]
        regions=minimum_regions(x,e,np.ones(len(x),dtype=bool),rows)
        self.assertEqual([r["structure_ids"] for r in regions],[[35],[1]])


if __name__=="__main__": unittest.main()
