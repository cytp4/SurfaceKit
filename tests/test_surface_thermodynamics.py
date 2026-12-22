from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.results import (
    ChemicalPotentialRange,
    ReservoirReference,
    SurfaceReferencePolicy,
    analyze_surface_thermodynamics,
)


class SurfaceThermodynamicsTests(unittest.TestCase):
    def write_result(
        self,
        workdir: Path,
        composition: dict[str, int],
        energy: float,
        *,
        a: float = 4.0,
        b: float = 5.0,
        converged: bool = True,
    ) -> None:
        workdir.mkdir(parents=True, exist_ok=True)
        symbols = list(composition)
        counts = [composition[symbol] for symbol in symbols]
        total = sum(counts)
        coordinates = [f"{(index + 1) / (total + 1):.8f} 0.25 0.50" for index in range(total)]
        (workdir / "POSCAR").write_text(
            "\n".join(
                [
                    "thermodynamics test",
                    "1.0",
                    f"{a} 0 0",
                    f"0 {b} 0",
                    "0 0 20",
                    " ".join(symbols),
                    " ".join(str(value) for value in counts),
                    "Direct",
                    *coordinates,
                    "",
                ]
            ),
            encoding="utf-8",
        )
        (workdir / "OSZICAR").write_text(f" 1 F= {energy + 0.1} E0= {energy} d E =0\n", encoding="utf-8")
        marker = "reached required accuracy\n" if converged else "ionic relaxation stopped\n"
        (workdir / "OUTCAR").write_text(marker, encoding="utf-8")

    def test_adsorption_vacancy_substitution_and_molecular_reservoirs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.write_result(root / "bulk", {"Cu": 2}, -8.0)
            self.write_result(root / "clean", {"Cu": 4}, -14.0)
            self.write_result(root / "o2", {"O": 2}, -6.0)
            self.write_result(root / "co", {"C": 1, "O": 1}, -10.0)
            self.write_result(root / "oxygen_ads", {"Cu": 4, "O": 1}, -17.5)
            self.write_result(root / "vacancy", {"Cu": 3}, -10.5)
            self.write_result(root / "substitution", {"Cu": 3, "O": 1}, -13.5)
            self.write_result(root / "co_ads", {"Cu": 4, "C": 1, "O": 1}, -25.0)
            project = Project(root, WorkflowConfig())

            elemental = analyze_surface_thermodynamics(
                project,
                root / "bulk",
                root / "clean",
                [root / "oxygen_ads", root / "vacancy", root / "substitution"],
                reservoirs=[ReservoirReference("O", root / "o2")],
                surface_policy=SurfaceReferencePolicy("equivalent_symmetric", 2, 1),
            )
            by_label = {row["label"]: row for row in elemental["results"]}
            self.assertAlmostEqual(by_label["oxygen_ads"]["delta_omega_ev"], -0.5)
            self.assertAlmostEqual(by_label["vacancy"]["delta_omega_ev"], -0.5)
            self.assertAlmostEqual(by_label["substitution"]["delta_omega_ev"], -0.5)
            self.assertEqual(by_label["substitution"]["reservoir_reaction_coefficients"], {"substrate_bulk": -1.0, "O": 1.0})
            self.assertAlmostEqual(by_label["oxygen_ads"]["energy_per_exchange_unit_ev"], -0.5)
            self.assertAlmostEqual(by_label["vacancy"]["energy_per_exchange_unit_ev"], -0.5)
            self.assertTrue(Path(elemental["files"]["results_json"]).is_file())
            self.assertTrue(any(path.endswith(".pdf") for path in elemental["files"]["plots"]))

            molecular = analyze_surface_thermodynamics(
                project,
                root / "bulk",
                root / "clean",
                [root / "co_ads"],
                reservoirs=[ReservoirReference("CO", root / "co")],
            )
            row = molecular["results"][0]
            self.assertEqual(row["reservoir_reaction_coefficients"], {"CO": 1.0})
            self.assertAlmostEqual(row["delta_omega_ev"], -1.0)
            self.assertAlmostEqual(row["energy_per_exchange_unit_ev"], -1.0)

    def test_integer_surface_supercell_and_asymmetric_policy(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.write_result(root / "bulk", {"Cu": 1}, -4.0)
            self.write_result(root / "clean", {"Cu": 2}, -7.0)
            self.write_result(root / "h2", {"H": 2}, -6.0)
            self.write_result(root / "candidate", {"Cu": 4, "H": 1}, -17.4, a=8.0)
            payload = analyze_surface_thermodynamics(
                Project(root, WorkflowConfig()),
                root / "bulk",
                root / "clean",
                [root / "candidate"],
                reservoirs=[ReservoirReference("H", root / "h2")],
                surface_policy=SurfaceReferencePolicy("asymmetric_unknown", 2, 1),
            )
            row = payload["results"][0]
            self.assertEqual(row["surface_supercell_scale"], 2)
            self.assertAlmostEqual(row["delta_omega_ev"], -0.4)
            self.assertIsNone(row["gamma_target_ev_per_a2"])
            self.assertFalse(row["target_surface_energy_defined"])

    def test_one_dimensional_mu_scan_and_constraints(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.write_result(root / "bulk", {"Cu": 1}, -4.0)
            self.write_result(root / "clean", {"Cu": 2}, -7.0)
            self.write_result(root / "h2", {"H": 2}, -6.0)
            self.write_result(root / "one_h", {"Cu": 2, "H": 1}, -10.2)
            self.write_result(root / "two_h", {"Cu": 2, "H": 2}, -12.8)
            payload = analyze_surface_thermodynamics(
                Project(root, WorkflowConfig()),
                root / "bulk",
                root / "clean",
                [root / "one_h", root / "two_h"],
                reservoirs=[ReservoirReference("H", root / "h2")],
                chemical_potential_mode="scan_1d",
                chemical_potential_ranges=[ChemicalPotentialRange("H", -1.0, 0.0, 21)],
            )
            self.assertEqual(payload["chemical_potential_mode"], "scan_1d")
            self.assertTrue(payload["stable_phase_regions"])
            self.assertTrue(Path(payload["files"]["grid_csv"]).is_file())
            self.assertTrue(any(path.endswith("surface_phase_diagram_1d.png") for path in payload["files"]["plots"]))

            with self.assertRaisesRegex(ValueError, "no feasible region"):
                analyze_surface_thermodynamics(
                    Project(root, WorkflowConfig()),
                    root / "bulk",
                    root / "clean",
                    [root / "one_h"],
                    reservoirs=[ReservoirReference("H", root / "h2")],
                    chemical_potential_mode="scan_1d",
                    chemical_potential_ranges=[ChemicalPotentialRange("H", 0.1, 1.0, 5)],
                )

    def test_charged_and_dependent_reservoirs_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.write_result(root / "bulk", {"Cu": 1}, -4.0)
            self.write_result(root / "clean", {"Cu": 2}, -7.0)
            self.write_result(root / "candidate", {"Cu": 3}, -10.0)
            project = Project(root, WorkflowConfig())
            with self.assertRaisesRegex(ValueError, "Charged defects"):
                analyze_surface_thermodynamics(project, root / "bulk", root / "clean", [root / "candidate"], charge=1)
            with self.assertRaisesRegex(ValueError, "linearly dependent"):
                analyze_surface_thermodynamics(
                    project,
                    root / "bulk",
                    root / "clean",
                    [root / "candidate"],
                    reservoirs=[ReservoirReference("duplicate_Cu", root / "bulk")],
                )

    def test_two_dimensional_phase_diagram_and_competing_phase(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.write_result(root / "bulk", {"Cu": 1}, -4.0)
            self.write_result(root / "clean", {"Cu": 2}, -7.0)
            self.write_result(root / "h2", {"H": 2}, -6.0)
            self.write_result(root / "o2", {"O": 2}, -8.0)
            self.write_result(root / "ho_phase", {"H": 1, "O": 1}, -7.2)
            self.write_result(root / "h_candidate", {"Cu": 2, "H": 1}, -10.1)
            self.write_result(root / "o_candidate", {"Cu": 2, "O": 1}, -11.0)
            payload = analyze_surface_thermodynamics(
                Project(root, WorkflowConfig()),
                root / "bulk",
                root / "clean",
                [root / "h_candidate", root / "o_candidate"],
                reservoirs=[ReservoirReference("H", root / "h2"), ReservoirReference("O", root / "o2")],
                chemical_potential_mode="scan_2d",
                chemical_potential_ranges=[
                    ChemicalPotentialRange("H", -1.0, 0.0, 7),
                    ChemicalPotentialRange("O", -1.0, 0.0, 7),
                ],
                competing_phases=[root / "ho_phase"],
            )
            self.assertEqual(payload["chemical_potential_mode"], "scan_2d")
            self.assertTrue(Path(payload["files"]["stable_regions_csv"]).is_file())
            self.assertTrue(any(path.endswith("surface_phase_diagram.png") for path in payload["files"]["plots"]))
            self.assertTrue(any(path.endswith("minimum_surface_energy.pdf") for path in payload["files"]["plots"]))


if __name__ == "__main__":
    unittest.main()
