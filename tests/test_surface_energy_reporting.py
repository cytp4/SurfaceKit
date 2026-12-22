import contextlib
import csv
import io
import json
import tempfile
import unittest
import warnings
from types import SimpleNamespace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import test_binary_surface_thermodynamics as fixtures
from surface_workflow.interface.menu import MenuContext
from surface_workflow.interface import surface_thermodynamics_menu as menu
from surface_workflow.workflows import surface_energy_reporting as report


class SurfaceEnergyReportingTests(unittest.TestCase):
    setUp = fixtures.BinarySurfaceTests.setUp
    write = fixtures.BinarySurfaceTests.write
    run_analysis = fixtures.BinarySurfaceTests.run_analysis

    def test_warning_capture_retains_audit_and_requires_xml_review(self):
        from pymatgen.io.vasp.inputs import UnknownPotcarWarning
        def raw(*args):
            warnings.warn("POTCAR data with symbol Au is not known",UnknownPotcarWarning)
            warnings.warn("Float overflow (*******) encountered in vasprun",UserWarning)
            warnings.warn("XML is malformed. Parsing has stopped but partial data is available.",UserWarning)
            return {"energy":-4.,"converged":True,"warnings":[],"usable":True}
        with patch("surface_workflow.workflows.results.inspect_vasp_result",side_effect=raw), warnings.catch_warnings(record=True) as leaked:
            result=report.inspect_analysis_result(self.a)
        self.assertEqual(leaked,[])
        self.assertEqual(len(result["parser_diagnostics"]),3)
        self.assertFalse(result["converged"])
        self.assertTrue(result["usable"])

    def test_unknown_potcar_alone_does_not_change_energy_or_convergence(self):
        from pymatgen.io.vasp.inputs import UnknownPotcarWarning
        def raw(*args):
            warnings.warn("Unknown POTCAR",UnknownPotcarWarning)
            return {"energy":-4.,"converged":True,"warnings":[],"usable":True}
        with patch("surface_workflow.workflows.results.inspect_vasp_result",side_effect=raw):
            result=report.inspect_analysis_result(self.a)
        self.assertEqual(result["energy"],-4.)
        self.assertTrue(result["converged"])

    def test_xml_warning_candidate_is_skipped_even_if_accepted_and_is_audited(self):
        (self.ads/"vasprun.xml").write_text("<modeling>",encoding="utf-8")
        def parse(*args,**kwargs):
            warnings.warn("XML is malformed. Parsing has stopped but partial data is available.",UserWarning)
            return SimpleNamespace(converged=True)
        with patch("pymatgen.io.vasp.outputs.Vasprun",side_effect=parse),warnings.catch_warnings(record=True) as emitted:
            result=self.run_analysis(accepted_unconverged=[self.ads])
        self.assertEqual(emitted,[])
        self.assertEqual(result["parser_diagnostics"][0]["diagnostics"][0]["kind"],"xml_integrity")
        audit=json.loads(Path(result["files"]["input_audit"]).read_text())
        self.assertTrue(audit["parser_diagnostics"])
        self.assertEqual(len(result["results"]),1)  # bare clean reference only
        self.assertIn(str(self.ads),[r["workdir"] for r in result["skipped"]])

    def test_unrelated_warning_not_hidden_and_nonfinite_energy_unusable(self):
        def raw(*args):
            warnings.warn("Unrelated problem",UserWarning)
            return {"energy":float("nan"),"converged":True,"warnings":[],"usable":True}
        with patch("surface_workflow.workflows.results.inspect_vasp_result",side_effect=raw), warnings.catch_warnings(record=True) as emitted:
            warnings.simplefilter("always")
            result=report.inspect_analysis_result(self.a)
        self.assertEqual(str(emitted[0].message),"Unrelated problem")
        self.assertFalse(result["usable"])

    def test_browse_descends_before_recursing_and_adds_more(self):
        context=MenuContext(self.root,self.root)
        # generated has adsorption/ and surface/; first choose adsorption then all.
        choices=[str(self.root/"generated"),"1","all","u","2","c"]
        # surface/ has child clean: explicitly use all there.
        choices[-1]="all"
        with patch.object(menu,"ask_text",side_effect=choices), \
             patch.object(menu,"ask_yes_no",side_effect=[True,False]),contextlib.redirect_stdout(io.StringIO()) as out:
            rows=menu.browse_candidate_records(context,self.root,("Cu","Te"))
        self.assertEqual({r["workdir"] for r in rows},{str(self.ads),str(self.clean)})
        self.assertIn("adsorption/",out.getvalue())
        self.assertNotIn("E0=",out.getvalue())

    def test_browse_all_dedup_cancel_and_no_recursive_scan_before_selection(self):
        context=MenuContext(self.root,self.root)
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"generated"),"all","all"]), \
             patch.object(menu,"ask_yes_no",side_effect=[True,False]),contextlib.redirect_stdout(io.StringIO()):
            rows=menu.browse_candidate_records(context,self.root,("Cu","Te"))
        self.assertEqual(len(rows),2)
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"generated"),"0"]), \
             patch.object(menu,"discover_energy_references") as discover,contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(menu.browse_candidate_records(context,self.root,("Cu","Te")),[])
            discover.assert_not_called()

    def test_average_adsorption_in_main_endpoints_and_entire_grid(self):
        two=self.write("two_ads",{"Cu":4,"Te":2},-21.)
        result=self.run_analysis(compound=self.compound,mode="scan_1d",points=3,candidate_workdirs=[two])
        r=next(r for r in result["results"] if r["label"]=="two_ads")
        self.assertAlmostEqual(r["adsorption_energy_ev_per_adsorbate"],-.5)
        poor=next(r for r in result["endpoints"]["poor"]["results"] if r["label"]=="two_ads")
        self.assertAlmostEqual(poor["adsorption_energy_ev_per_adsorbate"],.5)
        with Path(result["files"]["grid_csv"]).open(encoding="utf-8") as handle:
            grid=list(csv.DictReader(handle))
        self.assertAlmostEqual(json.loads(grid[0]["candidate_adsorption_energy_ev_per_adsorbate"])[str(r["structure_id"])],.5)
        self.assertAlmostEqual(json.loads(grid[-1]["candidate_adsorption_energy_ev_per_adsorbate"])[str(r["structure_id"])],-.5)
        self.assertTrue(any("adsorption_energy_per_atom.png" in p for p in result["files"]["plots"]))

    def test_mixed_defect_not_mislabeled_average_adsorption(self):
        result=report.adsorption_average({"delta_composition":{"Cu":-1,"Te":2}},"Te",-3)
        self.assertIsNone(result["adsorption_energy_ev_per_adsorbate"])
        self.assertEqual(result["adsorbate_count"],2)

    def test_endpoint_top_ten_union_and_numeric_mapping(self):
        energies=np.array([np.arange(35),np.arange(35)[::-1]],dtype=float)
        selected,poor,rich=report.endpoint_selection(energies,np.ones(2,dtype=bool))
        self.assertEqual(poor,list(range(10)))
        self.assertEqual(rich,list(range(34,24,-1)))
        self.assertEqual(len(selected),20)
        rows=[{"structure_id":i+1,"label":"long_structure_label_"+str(i),
               "workdir":str(self.root/"generated"/("very_long_triangle_registry_adsorption_directory_"*2)/f"candidate_{i:04d}")}
              for i in range(35)]
        files=report.plot_phase_1d(self.root,"Te",np.array([-1.,0.]),rows,energies,np.ones(2,dtype=bool))
        self.assertEqual(len(files),2)
        for path in files: self.assertGreater(Path(path).stat().st_size,1000)
        with (self.root/"structure_index.csv").open(encoding="utf-8") as handle:
            index=list(csv.DictReader(handle))
        self.assertEqual(len(index),35)
        self.assertEqual(sum(r["shown_in_phase_plot"]=="True" for r in index),35)
        self.assertEqual(sum(r["highlighted"]=="True" for r in index),20)


if __name__=="__main__": unittest.main()
