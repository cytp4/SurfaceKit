from __future__ import annotations

import io
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from surface_workflow.cli import build_parser, main as cli_main
from surface_workflow.config import DEFAULT_CONFIG_TEXT, WorkflowConfig, load_config, parse_toml_scalar, sync_workflow_defaults, update_config_values, write_default_config
from surface_workflow.interface.menu import (
    MenuContext,
    adsorption_menu,
    ask_slab_generation_cell,
    choose_project_poscars,
    handle_global_command,
    print_kspacing_guidance,
    print_poscar_analysis_summary,
    print_surface_analysis_summary,
    print_surface_vasp_convergence_summary,
    surface_latest_poscar_status,
    jobs_menu,
)
from surface_workflow.interface.prompts import ask_text_multiline, ask_yes_no
from surface_workflow.legacy import inventory, runtime_resource_root
from surface_workflow.parsing import (
    generate_nonempty_subsets,
    parse_elements,
    parse_layer_spec,
    parse_miller_index,
    parse_scale_factors,
    scale_label,
)
from surface_workflow.project import Project
from surface_workflow.scheduler import LSFScheduler, query_lsf_hosts, query_lsf_queues
from surface_workflow.vasp import analyze_vacuum_axis_for_structure, choose_potcar_folder, compute_encut_from_potcars, estimate_kmesh_for_structure, estimate_kmesh_from_lengths, inspect_kpoints_gamma_only, prepare_vasp_package, read_poscar_elements, read_potcar_enmax, resolve_kmesh_for_poscar, validate_vacuum_axis_for_structure, vasp_package_preview, write_fixed_kpoints, write_incar, write_kpoints, write_lsf_script
from surface_workflow.vasp import incar_values_for_profile
from surface_workflow.workflows.jobs import (
    assess_vasp_lsf_resources,
    classify_vasp_completion,
    classify_vasp_failure,
    discover_vasp_submit_groups,
    find_failed_vasp_jobs,
    find_vasp_workdirs,
    inspect_vasp_lsf_resources,
    kill_lsf_jobs,
    partition_vasp_submit_candidates,
    parse_available_vasp_modules,
    parse_bhosts_output,
    parse_bqueues_long_hosts,
    parse_bqueues_output,
    parse_job_id_spec,
    recommend_lsf_queues,
    query_available_vasp_modules,
    query_lsf_queues_with_recommendation,
    refresh_vasp_workdir,
    summarize_submit_group,
    submit_vasp_workdir,
    submit_vasp_workdirs,
)
from surface_workflow.workflows.mp import (
    QUERY_MODE_COMBINATIONS,
    QUERY_MODE_FULL_SYSTEM,
    build_mp_poscar_filename,
    create_mp_download_plan,
    get_mp_api_status,
    import_mp_poscars_to_project,
    list_mp_output_directories,
    list_mp_poscar_directories,
    mp_library_status,
    save_mp_api_key,
    summarize_downloaded_poscars,
)
from surface_workflow.workflows.bulk import (
    analyze_structure_object,
    analyze_bulk_scan_results,
    analyze_poscars,
    check_bulk_kpoints_consistency,
    classify_best_volume_position,
    discover_optimized_bulk_poscars,
    discover_bulk_scan_systems,
    export_optimized_bulk,
    export_optimized_bulk_to_inputs,
    find_poscar_files,
    format_poscar_analysis_report,
    generate_refinement_scan_points,
    generate_symmetry_bulk_scan_from_poscars,
    generate_symmetry_bulk_scan,
    get_independent_parameters,
    make_interpolated_scale_factors,
    optimize_bulk_lattice_from_analysis,
    summarize_bulk_workflow,
)
from surface_workflow.workflows.surface import (
    analyze_generated_slab_vasp_results,
    analyze_surface_poscar_files,
    analyze_surface_poscars,
    assign_layer_indices_by_z,
    generate_surface_slabs,
    hex_rn_matrix,
    resolve_named_supercell,
    summarize_generated_slabs,
)
from surface_workflow.workflows.adsorption import (
    analyze_reference_bond_geometry,
    generate_collective_adsorption,
    generate_interlayer_embedding,
    generate_single_atom_adsorption,
    generate_two_atom_adsorption,
    parse_integrated_single_atom_operation_choices,
    parse_collective_site_types,
    parse_coverage_value,
    parse_coverage_values,
    parse_single_atom_operation_choices,
    summarize_adsorption_outputs,
    validate_reference_surface_bond_distance,
)
from surface_workflow.workflows.cluster import summarize_cluster_outputs
from surface_workflow.workflows.results import analyze_adsorption_energies, inspect_vasp_result


class ParsingTests(unittest.TestCase):
    def test_parse_elements_dedupes_and_normalizes(self) -> None:
        self.assertEqual(parse_elements("cu, P Cu  o"), ["Cu", "P", "O"])

    def test_generate_subsets(self) -> None:
        self.assertEqual(generate_nonempty_subsets(["Cu", "P"]), [("Cu",), ("P",), ("Cu", "P")])

    def test_parse_layers(self) -> None:
        self.assertEqual(parse_layer_spec("4-6"), [4, 5, 6])
        self.assertEqual(parse_layer_spec("4 6"), [4, 6])

    def test_parse_miller_index(self) -> None:
        self.assertEqual(parse_miller_index("111"), (1, 1, 1))
        self.assertEqual(parse_miller_index("1, -1, 0"), (1, -1, 0))

    def test_parse_scale_factors(self) -> None:
        self.assertEqual(parse_scale_factors("1.0 1.000 1.02"), [1.0, 1.02])
        self.assertEqual(scale_label(1.0), "1.000")


class PromptTests(unittest.TestCase):
    def test_adsorption_menu_integrates_embedding_and_moves_collective_entry(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project = Project(Path(tmp), WorkflowConfig(dry_run=True))
            captured: list[object] = []

            def capture(_project: Project, _title: str, items: list[object], _context: MenuContext) -> None:
                captured.extend(items)

            with patch("surface_workflow.interface.menu.run_loop", side_effect=capture):
                adsorption_menu(project, MenuContext(root=Path(tmp), cwd=Path(tmp)))

            labels = {item.code: item.label for item in captured}  # type: ignore[attr-defined]
            self.assertIn("single-atom", labels["01"].lower())
            self.assertIn("collective adsorption", labels["02"].lower())
            self.assertIn("boundary-aware", labels["03"].lower())
            self.assertIn("compressed triangles", labels["04"].lower())
            self.assertEqual(sorted(labels), ["01", "02", "03", "04", "05", "06", "07"])

    def test_adsorption_single_atom_source_order_and_manual_bulk_dispatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bulk = root / "POSCAR_bulk"
            bulk.write_text("placeholder", encoding="utf-8")
            project = Project(root, WorkflowConfig(dry_run=True))

            def invoke_single_atom(_project: Project, _title: str, items: list[object], _context: MenuContext) -> None:
                items[0].action()  # type: ignore[attr-defined]

            with patch("surface_workflow.interface.menu.run_loop", side_effect=invoke_single_atom), patch(
                "surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                return_value={"count": 0, "records": []},
            ), patch(
                "surface_workflow.interface.menu.ask_fixed_layers_detailed",
                side_effect=RuntimeError("source selected"),
            ), patch("builtins.input", side_effect=["2", str(bulk)]), patch(
                "sys.stdout", new_callable=io.StringIO
            ) as stdout:
                with self.assertRaisesRegex(RuntimeError, "source selected"):
                    adsorption_menu(project, MenuContext(root=root, cwd=root))

            output = stdout.getvalue()
            manual = output.index("2  Manual bulk POSCAR")
            slab = output.index("3  Existing surface slab POSCAR")
            self.assertLess(manual, slab)

    def test_adsorption_existing_slab_dispatch_uses_recursive_current_picker(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            nested = root / "nested" / "surface"
            nested.mkdir(parents=True)
            (nested / "POSCAR_slab").write_text("placeholder", encoding="utf-8")
            project = Project(root, WorkflowConfig(dry_run=True))

            def invoke_single_atom(_project: Project, _title: str, items: list[object], _context: MenuContext) -> None:
                items[0].action()  # type: ignore[attr-defined]

            with patch("surface_workflow.interface.menu.run_loop", side_effect=invoke_single_atom), patch(
                "surface_workflow.interface.menu.discover_optimized_bulk_poscars",
                return_value={"count": 0, "records": []},
            ), patch(
                "surface_workflow.interface.menu.ask_fixed_layers_detailed",
                side_effect=RuntimeError("source selected"),
            ), patch("builtins.input", side_effect=["3", "2", "1", "1", "2"]), patch(
                "sys.stdout", new_callable=io.StringIO
            ) as stdout:
                with self.assertRaisesRegex(RuntimeError, "source selected"):
                    adsorption_menu(project, MenuContext(root=root, cwd=root))

            output = stdout.getvalue()
            self.assertIn("Current directory recursive search", output)
            self.assertIn("Directories containing POSCAR files", output)
            self.assertIn("preserve existing settings [recommended]", output)
            self.assertIn("redefine settings by fixed bottom-layer count", output)

    def test_kspacing_guidance_states_2pi_and_relaxation_targets(self) -> None:
        output = io.StringIO()
        with patch("sys.stdout", new=output):
            print_kspacing_guidance(include_vacuum=True)
        text = output.getvalue()
        self.assertIn("include 2*pi", text)
        self.assertIn("0.419 A^-1", text)
        self.assertIn("0.251 A^-1", text)
        self.assertIn("vacuum direction is automatically assigned k = 1", text)

    def test_yes_no_prompt_shows_options(self) -> None:
        with patch("builtins.input", return_value="") as mocked_input:
            self.assertTrue(ask_yes_no("Use the latest analyzed POSCAR files?", True))
        mocked_input.assert_called_once_with("Use the latest analyzed POSCAR files? yes/no [yes]: ")

    def test_multiline_prompt_keeps_label_separate_from_input(self) -> None:
        output = io.StringIO()
        with patch("builtins.input", return_value="0.98") as mocked_input, patch("sys.stdout", new=output):
            self.assertEqual(ask_text_multiline("请输入最小 scale factor", "0.98"), "0.98")
        text = output.getvalue()
        self.assertIn("请输入最小 scale factor", text)
        mocked_input.assert_called_once_with("Input [0.98]: ")


    def test_slab_generation_cell_menu_rejects_conventional(self) -> None:
        output = io.StringIO()
        with patch("builtins.input", side_effect=["3", "2"]), patch("sys.stdout", new=output):
            self.assertEqual(ask_slab_generation_cell(), "input")
        text = output.getvalue()
        self.assertIn("Conventional slab cell mode is no longer shown", text)
        self.assertNotIn("3  conventional", text)


class ProjectAndVaspTests(unittest.TestCase):
    def test_optional_lsf_runtime_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = root / 'workflow.toml'
            self.assertNotIn('#BSUB -W', write_lsf_script(root, load_config(cfg)).read_text())
            cfg.write_text('[scheduler]\nrun_limit_minutes = 10\n')
            script = write_lsf_script(root, load_config(cfg)).read_text()
            self.assertEqual(script.splitlines().count('#BSUB -W 10'), 1)
            for bad in ['true', '0', '-1', '1.5', '"10"']:
                cfg.write_text(f'[scheduler]\nrun_limit_minutes = {bad}\n')
                with self.assertRaises(ValueError):
                    load_config(cfg)

    def test_project_layout_and_db(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project = Project(tmp, WorkflowConfig())
            project.ensure_layout()
            self.assertTrue((Path(tmp) / ".swf" / "workflow.sqlite").exists())
            db = sqlite3.connect(Path(tmp) / ".swf" / "workflow.sqlite")
            try:
                names = [row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")]
            finally:
                db.close()
            self.assertIn("tasks", names)

    def test_project_configured_roots_and_libraries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(
                inputs_root=Path("project_inputs"),
                generated_root=Path("project_generated"),
                runs_root=Path("project_runs"),
                analysis_root=Path("project_analysis"),
                material_library=root / "library" / "materials",
                mp_library=root / "library" / "materials" / "mp",
            )
            project = Project(root, cfg)
            project.ensure_layout()
            self.assertEqual(project.path("inputs", "bulk"), root / "project_inputs" / "bulk")
            self.assertEqual(project.path("generated", "bulk"), root / "project_generated" / "bulk")
            self.assertTrue((root / "project_inputs").is_dir())
            self.assertTrue((root / "project_generated").is_dir())
            self.assertEqual(project.mp_library_root, root / "library" / "materials" / "mp")

    def test_lsf_scheduler_dry_run(self) -> None:
        scheduler = LSFScheduler(WorkflowConfig(dry_run=True))
        result = scheduler.submit(".", dry_run=True)
        self.assertEqual(result.status, "dry_run")
        self.assertEqual(result.command, "bsub < vasp.lsf")

    def test_runtime_resource_root_finds_legacy_scripts_in_source_tree(self) -> None:
        root = runtime_resource_root()
        self.assertTrue((root / "clusters_generic.py").is_file())
        rows = inventory(None)
        self.assertTrue(any(row["name"] == "cluster_generate" and row["exists"] == "True" for row in rows))

    def test_vasp_helpers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            cfg = WorkflowConfig(potcar_root=root / "pots")
            self.assertEqual(choose_potcar_folder("Cu", cfg), "Cu")
            poscar = root / "POSCAR"
            poscar.write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            self.assertEqual(read_poscar_elements(poscar), ["Cu"])
            write_incar(root, cfg, profile="bulk_relax_isif2", poscar_path=poscar)
            write_lsf_script(root, cfg, queue="mem64")
            self.assertTrue((root / "INCAR").exists())
            self.assertIn("ENCUT = 350", (root / "INCAR").read_text(encoding="utf-8"))
            self.assertTrue((root / "vasp.lsf").exists())

    def test_incar_profile_is_explicit_and_missing_profile_errors(self) -> None:
        cfg = WorkflowConfig()
        values = incar_values_for_profile(cfg, profile="bulk_relax_isif2")
        self.assertEqual(values["SYSTEM"], "surface-workflow")
        self.assertEqual(values["ENCUT"], "auto")
        self.assertEqual(values["PREC"], "Normal")
        self.assertNotIn("KPOINTS_MODE", values)
        self.assertNotIn("KSPACING", values)
        self.assertEqual(values["EDIFF"], "1E-6")
        self.assertEqual(values["ISIF"], 2)
        self.assertEqual(values["NSW"], 300)
        self.assertEqual(values["ISMEAR"], 0)
        self.assertEqual(values["SIGMA"], 0.2)
        self.assertEqual(values["LCHARG"], False)
        self.assertEqual(values["LWAVE"], False)
        self.assertEqual(values["EDIFFG"], -0.02)
        self.assertEqual(values["LREAL"], "Auto")
        self.assertEqual(values["NPAR"], 4)
        self.assertEqual(values["ALGO"], "Fast")
        with self.assertRaisesRegex(KeyError, "not_defined"):
            incar_values_for_profile(cfg, profile="not_defined")

    def test_relax_profiles_share_default_incar_template_and_static_stays_static(self) -> None:
        cfg = WorkflowConfig()
        for profile in ("bulk_relax_isif2", "surface_relax", "adsorption_relax", "cluster_relax"):
            values = incar_values_for_profile(cfg, profile=profile)
            self.assertEqual(values["ENCUT"], "auto")
            self.assertEqual(values["PREC"], "Normal")
            self.assertEqual(values["EDIFF"], "1E-6")
            self.assertEqual(values["IBRION"], 2)
            self.assertEqual(values["ISIF"], 2)
            self.assertEqual(values["NSW"], 300)
            self.assertEqual(values["ISMEAR"], 0)
            self.assertEqual(values["SIGMA"], 0.2)
            self.assertEqual(values["LCHARG"], False)
            self.assertEqual(values["LWAVE"], False)
            self.assertEqual(values["EDIFFG"], -0.02)
            self.assertEqual(values["LREAL"], "Auto")
            self.assertEqual(values["NPAR"], 4)
            self.assertEqual(values["ALGO"], "Fast")
        static = incar_values_for_profile(cfg, profile="bulk_static")
        self.assertEqual(static["ENCUT"], "auto")
        self.assertEqual(static["PREC"], "Normal")
        self.assertEqual(static["IBRION"], -1)
        self.assertEqual(static["NSW"], 0)

    def test_encut_is_computed_from_potcar_enmax(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for element, enmax in {"Cu": 337, "O": 425}.items():
                potcar = root / "pots" / element / "POTCAR"
                potcar.parent.mkdir(parents=True, exist_ok=True)
                potcar.write_text(f"{element} potcar\nENMAX = {enmax}.000; ENMIN = 100.000\n", encoding="utf-8")
            poscar = root / "POSCAR"
            poscar.write_text("Cu O test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu O\n1 1\nDirect\n0 0 0\n0.5 0.5 0.5\n", encoding="utf-8")
            cfg = WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True)
            self.assertEqual(read_potcar_enmax(root / "pots" / "Cu" / "POTCAR"), 337.0)
            self.assertEqual(compute_encut_from_potcars(poscar, cfg), 450)
            write_incar(root, cfg, profile="bulk_relax_isif2", poscar_path=poscar)
            self.assertIn("ENCUT = 450", (root / "INCAR").read_text(encoding="utf-8"))

    def test_fixed_profile_encut_overrides_auto_enmax(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar\nENMAX = 337.000; ENMIN = 100.000\n", encoding="utf-8")
            poscar = root / "POSCAR"
            poscar.write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            cfg = WorkflowConfig(
                potcar_root=root / "pots",
                potcar_allow_fallback=True,
                vasp_profiles={"bulk_relax_isif2": {"encut": 500, "prec": "Normal", "isif": 2}},
            )
            write_incar(root, cfg, profile="bulk_relax_isif2", poscar_path=poscar)
            self.assertIn("ENCUT = 500", (root / "INCAR").read_text(encoding="utf-8"))

    def test_profile_parameter_update_writes_workflow_toml(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg_path = write_default_config(root / "workflow.toml")
            update_config_values(
                cfg_path,
                {
                    ("vasp.profiles.surface_relax", "sigma"): parse_toml_scalar("0.1"),
                    ("vasp.profiles.cluster_relax", "npar"): parse_toml_scalar("8"),
                },
            )
            cfg = load_config(cfg_path)
            self.assertEqual(cfg.vasp_profiles["surface_relax"]["sigma"], 0.1)
            self.assertEqual(cfg.vasp_profiles["cluster_relax"]["npar"], 8)

    def test_kpoints_defaults_and_config_updates(self) -> None:
        cfg = WorkflowConfig()
        self.assertEqual(cfg.kspacing, 0.25)
        self.assertEqual(cfg.bulk_scan_kpoints_mode, "fixed_kmesh_for_scan")
        self.assertEqual(cfg.kspacing_bulk, 0.25)
        self.assertEqual(cfg.kspacing_surface, 0.25)
        self.assertEqual(cfg.kspacing_adsorption, 0.25)
        self.assertEqual(cfg.vasp_profiles["bulk_relax_isif2"]["kspacing"], 0.25)
        self.assertEqual(cfg.vasp_profiles["bulk_static"]["kspacing"], 0.25)
        self.assertEqual(cfg.vasp_profiles["surface_relax"]["kspacing"], 0.25)
        self.assertEqual(cfg.vasp_profiles["adsorption_relax"]["kspacing"], 0.25)
        self.assertNotIn("kspacing = 0.20", DEFAULT_CONFIG_TEXT)
        self.assertNotIn("kspacing = 0.30", DEFAULT_CONFIG_TEXT)
        self.assertNotIn("kspacing = 0.20", Path("workflow.toml.example").read_text(encoding="utf-8"))
        self.assertNotIn("kspacing = 0.30", Path("workflow.toml.example").read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg_path = write_default_config(root / "workflow.toml")
            update_config_values(
                cfg_path,
                {
                    ("vasp", "kspacing"): 0.25,
                    ("vasp", "bulk_scan_kpoints_mode"): "manual_kmesh",
                    ("vasp", "kspacing_bulk"): 0.25,
                    ("vasp", "kspacing_surface"): 0.25,
                    ("vasp", "kspacing_adsorption"): 0.25,
                    ("vasp.profiles.bulk_relax_isif2", "kspacing"): 0.25,
                    ("vasp.profiles.surface_relax", "kpoints_mode"): "manual",
                    ("vasp.profiles.surface_relax", "kmesh"): [4, 4, 4],
                },
            )
            updated = load_config(cfg_path)
            self.assertEqual(updated.kspacing, 0.25)
            self.assertEqual(updated.bulk_scan_kpoints_mode, "manual_kmesh")
            self.assertEqual(updated.kspacing_bulk, 0.25)
            self.assertEqual(updated.kspacing_surface, 0.25)
            self.assertEqual(updated.kspacing_adsorption, 0.25)
            self.assertEqual(updated.vasp_profiles["bulk_relax_isif2"]["kspacing"], 0.25)
            self.assertEqual(updated.vasp_profiles["surface_relax"]["kpoints_mode"], "manual")
            self.assertEqual(updated.vasp_profiles["surface_relax"]["kmesh"], [4, 4, 4])

    def test_sync_workflow_defaults_updates_only_stale_kspacing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = write_default_config(Path(tmp) / "workflow.toml")
            update_config_values(
                cfg_path,
                {
                    ("vasp", "kspacing"): 0.20,
                    ("vasp", "kspacing_bulk"): 0.30,
                    ("vasp", "kspacing_surface"): 0.27,
                    ("vasp", "kspacing_adsorption"): 0.20,
                    ("vasp.profiles.bulk_relax_isif2", "kspacing"): 0.30,
                    ("vasp.profiles.surface_relax", "kspacing"): 0.27,
                },
            )
            text = cfg_path.read_text(encoding="utf-8").replace('bulk_scan_kpoints_mode = "fixed_kmesh_for_scan"\n', "")
            cfg_path.write_text(text, encoding="utf-8")

            result = sync_workflow_defaults(cfg_path)
            cfg = load_config(cfg_path)

            self.assertGreaterEqual(result["changed_count"], 4)
            self.assertEqual(cfg.kspacing, 0.25)
            self.assertEqual(cfg.kspacing_bulk, 0.25)
            self.assertEqual(cfg.kspacing_surface, 0.27)
            self.assertEqual(cfg.kspacing_adsorption, 0.25)
            self.assertEqual(cfg.bulk_scan_kpoints_mode, "fixed_kmesh_for_scan")
            self.assertEqual(cfg.vasp_profiles["bulk_relax_isif2"]["kspacing"], 0.25)
            self.assertEqual(cfg.vasp_profiles["surface_relax"]["kspacing"], 0.27)

    def test_auto_encut_errors_when_enmax_is_missing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar without enmax\n", encoding="utf-8")
            poscar = root / "POSCAR"
            poscar.write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            cfg = WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True)
            with self.assertRaisesRegex(ValueError, "ENMAX"):
                write_incar(root, cfg, profile="bulk_relax_isif2", poscar_path=poscar)

    def test_prepare_vasp_package_uses_profiles_and_scheduler(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            workdir = root / "job"
            workdir.mkdir()
            poscar = workdir / "POSCAR"
            poscar.write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            cfg = WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True, default_nodes=2)
            preview = vasp_package_preview(workdir, poscar, cfg, profile="cluster_relax", queue="mem64", nodes=2)
            self.assertEqual(preview["total_cores"], 48)
            self.assertEqual(preview["potcar_folders"], ["Cu"])
            self.assertEqual(preview["incar"]["ENCUT"], 350)
            self.assertEqual(preview["potcar_enmax"][0]["enmax"], 337.0)
            self.assertEqual(preview["kpoints_mode"], "gamma")
            self.assertEqual(preview["kmesh"], (1, 1, 1))
            written = prepare_vasp_package(workdir, poscar, cfg, profile="cluster_relax", queue="mem64", nodes=2, overwrite=True, vasp_command="mpirun vasp_gam > cal.out")
            self.assertIn("INCAR", written)
            incar = (workdir / "INCAR").read_text(encoding="utf-8")
            lsf = (workdir / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("ALGO = Fast", incar)
            self.assertIn("LWAVE = .FALSE.", incar)
            self.assertIn("#BSUB -n 48", lsf)
            self.assertIn("mpirun vasp_gam > cal.out", lsf)
            no_lsf_dir = root / "job_no_lsf"
            no_lsf_dir.mkdir()
            no_lsf_poscar = no_lsf_dir / "POSCAR"
            no_lsf_poscar.write_text(poscar.read_text(encoding="utf-8"), encoding="utf-8")
            no_lsf_written = prepare_vasp_package(no_lsf_dir, no_lsf_poscar, cfg, profile="cluster_relax", overwrite=True, prepare_lsf=False)
            self.assertNotIn("vasp.lsf", no_lsf_written)
            self.assertFalse((no_lsf_dir / "vasp.lsf").exists())

    def test_kpoints_modes_bulk_surface_cluster_and_manual(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(potcar_allow_fallback=True)
            bulk = root / "POSCAR_bulk"
            bulk.write_text("bulk\n1.0\n4 0 0\n0 4 0\n0 0 4\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            bulk_mesh = resolve_kmesh_for_poscar(bulk, cfg, profile="bulk_relax_isif2")
            self.assertEqual(bulk_mesh["mode"], "bulk")
            self.assertEqual(bulk_mesh["kmesh"], (7, 7, 7))

            slab = root / "POSCAR_slab"
            slab.write_text("slab\n1.0\n3 0 0\n0 3 0\n0 0 20\nCu\n1\nDirect\n0 0 0.5\n", encoding="utf-8")
            slab_mesh = resolve_kmesh_for_poscar(slab, cfg, profile="surface_relax")
            self.assertEqual(slab_mesh["mode"], "surface")
            self.assertEqual(slab_mesh["vacuum_axis"], 2)
            self.assertEqual(slab_mesh["kmesh"][2], 1)

            cluster_mesh = resolve_kmesh_for_poscar(slab, cfg, profile="cluster_relax")
            self.assertEqual(cluster_mesh["mode"], "gamma")
            self.assertEqual(cluster_mesh["kmesh"], (1, 1, 1))

            manual_cfg = WorkflowConfig(
                vasp_profiles={"bulk_relax_isif2": {"encut": "auto", "kpoints_mode": "manual", "kmesh": [3, 3, 1]}}
            )
            manual_mesh = resolve_kmesh_for_poscar(bulk, manual_cfg, profile="bulk_relax_isif2")
            self.assertEqual(manual_mesh["kmesh"], (3, 3, 1))

    def test_write_kpoints_uses_profile_mode(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "POSCAR"
            poscar.write_text("slab\n1.0\n3 0 0\n0 3 0\n0 0 20\nCu\n1\nDirect\n0 0 0.5\n", encoding="utf-8")
            cfg = WorkflowConfig()
            write_kpoints(root, cfg, poscar, profile="surface_relax", overwrite=True)
            text = (root / "KPOINTS").read_text(encoding="utf-8")
            self.assertIn("surface", text)
            self.assertIn("reciprocal vectors include 2pi", text)
            self.assertRegex(text, r"\n\d+ \d+ 1\n")

    def test_vacuum_axis_detection_uses_periodic_atomic_gaps(self) -> None:
        from pymatgen.core import Lattice, Structure

        for expected, lengths in enumerate(((20, 3, 3), (3, 20, 3), (3, 3, 20))):
            structure = Structure(
                Lattice.orthorhombic(*lengths),
                ["Cu", "Cu"],
                [[0.45, 0.45, 0.45], [0.55, 0.55, 0.55]],
            )
            result = analyze_vacuum_axis_for_structure(structure)
            self.assertEqual(result["vacuum_axis"], expected)
            self.assertGreater(float(result["vacuum_gap_A"]), 10.0)

        no_vacuum = Structure(Lattice.cubic(3.0), ["Cu"], [[0, 0, 0]])
        with self.assertRaisesRegex(ValueError, "No vacuum direction"):
            analyze_vacuum_axis_for_structure(no_vacuum)

        ambiguous = Structure(Lattice.orthorhombic(20, 20, 3), ["Cu"], [[0.5, 0.5, 0]])
        with self.assertRaisesRegex(ValueError, "not unique"):
            analyze_vacuum_axis_for_structure(ambiguous)

    def test_surface_mesh_validates_geometry_expected_axis_and_manual_mesh(self) -> None:
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            slab = Structure(Lattice.orthorhombic(20, 3, 3), ["Cu", "Cu"], [[0.45, 0, 0], [0.55, 0.5, 0.5]])
            poscar = root / "POSCAR"
            Poscar(slab).write_file(str(poscar))
            cfg = WorkflowConfig()
            resolved = resolve_kmesh_for_poscar(poscar, cfg, profile="surface_relax")
            self.assertEqual(resolved["vacuum_axis"], 0)
            self.assertEqual(resolved["vacuum_axis_source"], "geometry_auto")
            self.assertEqual(resolved["kmesh"][0], 1)
            self.assertGreater(resolved["kmesh"][1], 1)
            self.assertGreater(resolved["kmesh"][2], 1)
            with self.assertRaisesRegex(ValueError, "Expected vacuum along c"):
                resolve_kmesh_for_poscar(poscar, cfg, profile="surface_relax", expected_vacuum_axis="c")

            c_slab = Structure(Lattice.orthorhombic(3, 3, 20), ["Cu"], [[0, 0, 0.5]])
            Poscar(c_slab).write_file(str(poscar))
            bad_manual = WorkflowConfig(
                vasp_profiles={"surface_manual": {"kpoints_mode": "manual", "kmesh": [3, 3, 2], "vacuum_axis": "auto"}}
            )
            with self.assertRaisesRegex(ValueError, "must use k=1"):
                resolve_kmesh_for_poscar(poscar, bad_manual, profile="surface_manual")
            good_manual = WorkflowConfig(
                vasp_profiles={"surface_manual": {"kpoints_mode": "manual", "kmesh": [3, 3, 1], "vacuum_axis": "auto"}}
            )
            self.assertEqual(
                resolve_kmesh_for_poscar(poscar, good_manual, profile="surface_manual")["kmesh"],
                (3, 3, 1),
            )

    def test_kpoints_uses_physical_reciprocal_vectors_with_2pi(self) -> None:
        from pymatgen.core import Lattice, Structure

        cubic = Structure(Lattice.cubic(3.0), ["Si"], [[0, 0, 0]])
        self.assertEqual(estimate_kmesh_for_structure(cubic, 0.42), (5, 5, 5))
        self.assertEqual(estimate_kmesh_for_structure(cubic, 0.25), (9, 9, 9))
        self.assertEqual(estimate_kmesh_for_structure(cubic, 0.04), (53, 53, 53))
        self.assertEqual(estimate_kmesh_from_lengths((3.0, 3.0, 3.0), 0.25), (9, 9, 9))

        hexagonal = Structure(Lattice.hexagonal(3.0, 5.0), ["Si"], [[0, 0, 0]])
        self.assertEqual(estimate_kmesh_for_structure(hexagonal, 0.25), (10, 10, 6))

    def test_legacy_kpoints_writers_use_2pi_reciprocal_lattice(self) -> None:
        legacy_paths = (
            "bulk_vasp_symm_scan_modified_v4_scale3.py",
            "lattice_opt_workflow_menu_input_checked_v3_preserve_primitive_basis.py",
            "surface_slabs.py",
            "surface_adsorption_dual_mode_revised.py",
        )
        for path in legacy_paths:
            source = Path(path).read_text(encoding="utf-8")
            self.assertNotIn("reciprocal_lattice_crystallographic", source, path)
            self.assertIn("structure.lattice.reciprocal_lattice", source, path)
            self.assertIn("reciprocal vectors include 2pi", source, path)
            if path in {"surface_slabs.py", "surface_adsorption_dual_mode_revised.py"}:
                self.assertIn("validate_vacuum_axis_for_structure(structure, \"c\")", source, path)

    def test_job_refresh_scans_and_fills_missing_vasp_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True))
            workdir = root / "job"
            workdir.mkdir()
            (workdir / "POSCAR").write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            rows = find_vasp_workdirs(project, root=root, recursive=True)
            self.assertEqual(len(rows), 1)
            self.assertFalse(rows[0]["has_incar"])
            payload = refresh_vasp_workdir(project, workdir, profile="bulk_relax_isif2", queue="mem64", mode="missing", prepare_potcar=True)
            self.assertTrue((workdir / "INCAR").is_file())
            self.assertTrue((workdir / "KPOINTS").is_file())
            self.assertTrue((workdir / "POTCAR").is_file())
            self.assertTrue((workdir / "vasp.lsf").is_file())
            self.assertEqual(payload["mode"], "missing")

            surface_job = root / "surface_job"
            surface_job.mkdir()
            (surface_job / "POSCAR").write_text(
                "Cu slab\n1.0\n3 0 0\n0 3 0\n0 0 20\nCu\n1\nDirect\n0 0 0.5\n",
                encoding="utf-8",
            )
            refresh_vasp_workdir(
                project, surface_job, profile="surface_relax", mode="missing", prepare_potcar=True
            )
            kpoints_lines = [
                line.strip()
                for line in (surface_job / "KPOINTS").read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            self.assertEqual(tuple(int(value) for value in kpoints_lines[3].split()), (9, 9, 1))

    def test_lsf_script_supports_multi_node_resources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(default_queue="mem64", default_nodes=2)
            write_lsf_script(root, cfg)
            text = (root / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("#!/bin/sh", text)
            self.assertIn("#BSUB -q mem64", text)
            self.assertIn("#BSUB -n 48", text)
            self.assertIn('span[ptile=24]', text)
            self.assertIn("module load vasp/6.5.0", text)
            self.assertIn("mpirun -np $NP vasp_std > cal.out", text)

            write_lsf_script(root, cfg, queue="mem256", nodes=2)
            text = (root / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("#BSUB -q mem256", text)
            self.assertIn("#BSUB -n 112", text)
            self.assertIn('span[ptile=56]', text)

    def test_lsf_half_nodes_and_single_host_core_requests(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(default_nodes=2, dry_run=True)
            project = Project(root, cfg)
            (root / "POSCAR").write_text("Cu\n1\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            for name in ("INCAR", "KPOINTS", "POTCAR"):
                (root / name).write_text("test input\n", encoding="utf-8")
            for queue, nodes, cores, total, ptile in (
                ("mem64", 2, None, 48, 24), ("mem128", 2, None, 48, 24),
                ("mem384", .5, None, 24, 24), ("mem256", .5, None, 28, 28),
                ("mem384", 2, None, 96, 48), ("mem256", 2, None, 112, 56),
                ("fat128", None, 64, 64, 64), ("fat144", None, 80, 80, 80),
                ("fat144", None, None, 144, 144),
            ):
                with self.subTest(queue=queue, nodes=nodes, cores=cores):
                    script = write_lsf_script(root, cfg, queue=queue, nodes=nodes, cores=cores).read_text(encoding="utf-8")
                    self.assertIn(f"#BSUB -n {total}\n", script)
                    self.assertIn(f"span[ptile={ptile}]", script)
                    result = submit_vasp_workdir(project, root, queue=queue, nodes=nodes, cores=cores, refresh_lsf=False)
                    self.assertEqual(result["status"], "dry_run")
                    self.assertEqual(result["requested_nodes"], nodes if nodes is not None else 1)
                    self.assertEqual(result["effective_total_cores"], total)
            mismatch = submit_vasp_workdir(project, root, queue="fat144", cores=16, refresh_lsf=False)
            self.assertEqual(mismatch["status"], "skipped_lsf_resource_mismatch")
            for queue, nodes, cores in (("mem64", .5, None), ("mem384", 1.5, None),
                                        ("fat128", 2, None), ("fat144", None, 145), ("mem256", None, 28)):
                with self.subTest(queue=queue, nodes=nodes, cores=cores), self.assertRaises(ValueError):
                    write_lsf_script(root, cfg, queue=queue, nodes=nodes, cores=cores)
            output = "QUEUE_NAME PRIO STATUS MAX JL/U JL/P JL/H NJOBS PEND RUN SUSP\nfat128 1 Open:Active - - - - 0 0 0 0\nfat144 1 Open:Active - - - - 0 0 0 0"
            self.assertEqual([row["cores_per_node"] for row in parse_bqueues_output(output)], [128, 144])

    def test_lsf_resource_inspection_and_assessment(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(default_queue="mem64", default_nodes=1)
            write_lsf_script(root, cfg, queue="mem64", nodes=2)
            resources = inspect_vasp_lsf_resources(root / "vasp.lsf", cfg)
            self.assertTrue(resources["reliable"])
            self.assertEqual(resources["queue"], "mem64")
            self.assertEqual(resources["total_cores"], 48)
            self.assertEqual(resources["ptile"], 24)
            self.assertEqual(resources["inferred_nodes"], 2)
            self.assertEqual(resources["node_inference"], "span_ptile")
            self.assertTrue(assess_vasp_lsf_resources(resources, "mem64", 2)["matches"])
            mismatch = assess_vasp_lsf_resources(resources, "mem128", 1)
            self.assertTrue(mismatch["requires_confirmation"])
            self.assertIn("Requested queue=mem128", " ".join(mismatch["reasons"]))
            self.assertIn("Requested nodes=1", " ".join(mismatch["reasons"]))

            (root / "vasp.lsf").write_text(
                "#!/bin/sh\n#BSUB -q mem64\n#BSUB -n 48\nmpirun vasp_std\n", encoding="utf-8"
            )
            estimated = inspect_vasp_lsf_resources(root / "vasp.lsf", cfg)
            self.assertFalse(estimated["reliable"])
            self.assertEqual(estimated["inferred_nodes"], 2)
            self.assertEqual(estimated["node_inference"], "configured_queue_cores_estimate")
            self.assertTrue(assess_vasp_lsf_resources(estimated, "mem64", 2)["requires_confirmation"])

    def test_submit_audits_effective_lsf_resources_and_guards_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            workdir = root / "job"
            workdir.mkdir()
            (workdir / "POSCAR").write_text(
                "Cu\n1.0\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8"
            )
            (workdir / "INCAR").write_text("NSW = 2\n", encoding="utf-8")
            (workdir / "KPOINTS").write_text("K\n0\nGamma\n2 2 2\n0 0 0\n", encoding="utf-8")
            (workdir / "POTCAR").write_text("Cu POTCAR\n", encoding="utf-8")
            cfg = WorkflowConfig(default_queue="mem64", default_nodes=1, dry_run=True)
            project = Project(root, cfg)
            write_lsf_script(workdir, cfg, queue="mem64", nodes=1)

            blocked = submit_vasp_workdir(project, workdir, queue="mem64", nodes=2, refresh_lsf=False)
            self.assertEqual(blocked["status"], "skipped_lsf_resource_mismatch")
            self.assertEqual(blocked["requested_nodes"], 2)
            self.assertEqual(blocked["effective_nodes"], 1)

            accepted = submit_vasp_workdir(
                project,
                workdir,
                queue="mem64",
                nodes=2,
                refresh_lsf=False,
                allow_lsf_resource_mismatch=True,
            )
            self.assertEqual(accepted["status"], "dry_run")
            self.assertEqual(accepted["requested_nodes"], 2)
            self.assertEqual(accepted["effective_nodes"], 1)
            self.assertEqual(accepted["effective_total_cores"], 24)

            refreshed = submit_vasp_workdir(project, workdir, queue="mem64", nodes=2, refresh_lsf=True)
            self.assertEqual(refreshed["status"], "dry_run")
            self.assertEqual(refreshed["effective_nodes"], 2)
            self.assertEqual(refreshed["effective_total_cores"], 48)
            self.assertEqual(refreshed["lsf_resource_warnings"], [])
            with self.assertRaisesRegex(ValueError, "positive integer"):
                submit_vasp_workdir(project, workdir, nodes=0)

            (workdir / "vasp.lsf").unlink()
            missing = submit_vasp_workdir(
                project,
                workdir,
                queue="mem64",
                nodes=1,
                refresh_lsf=False,
                allow_lsf_resource_mismatch=True,
            )
            self.assertEqual(missing["status"], "skipped_lsf_resource_mismatch")

    def test_lsf_script_auto_selects_gamma_executable_and_allows_overrides(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = WorkflowConfig(vasp_module="vasp/6.5.1")
            kpoints = root / "KPOINTS"

            kpoints.write_text("Gamma only\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
            self.assertTrue(inspect_kpoints_gamma_only(kpoints)["is_gamma_only"])
            write_lsf_script(root, cfg)
            text = (root / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("module load vasp/6.5.1", text)
            self.assertIn("mpirun -np $NP vasp_gam > cal.out", text)

            kpoints.write_text("Explicit Gamma\n1\nReciprocal\n0 0 0 1\n", encoding="utf-8")
            self.assertTrue(inspect_kpoints_gamma_only(kpoints)["is_gamma_only"])
            write_lsf_script(root, cfg)
            self.assertIn("vasp_gam", (root / "vasp.lsf").read_text(encoding="utf-8"))

            kpoints.write_text("Not Gamma only\n0\nGamma\n2 2 1\n0 0 0\n", encoding="utf-8")
            self.assertFalse(inspect_kpoints_gamma_only(kpoints)["is_gamma_only"])
            write_lsf_script(root, cfg)
            self.assertIn("vasp_std", (root / "vasp.lsf").read_text(encoding="utf-8"))

            kpoints.write_text("broken\n", encoding="utf-8")
            self.assertIsNone(inspect_kpoints_gamma_only(kpoints)["is_gamma_only"])
            write_lsf_script(root, cfg, vasp_executable="vasp_ncl")
            self.assertIn("vasp_ncl", (root / "vasp.lsf").read_text(encoding="utf-8"))
            write_lsf_script(root, cfg, vasp_executable="vasp_gam", vasp_command="custom_vasp_launcher")
            self.assertIn("custom_vasp_launcher", (root / "vasp.lsf").read_text(encoding="utf-8"))

    def test_lsf_status_queries_do_not_use_shell(self) -> None:
        with patch("surface_workflow.scheduler.subprocess.run") as run:
            run.return_value.returncode = 0
            run.return_value.stdout = "QUEUE_NAME PRIO STATUS\nmem64 30 Open:Active\n"
            run.return_value.stderr = ""
            result = query_lsf_queues()
        run.assert_called_once()
        args, kwargs = run.call_args
        self.assertEqual(args[0], ["bqueues"])
        self.assertFalse(kwargs["shell"])
        self.assertEqual(result.status, "ok")
        self.assertIn("mem64", result.output)

        with patch("surface_workflow.scheduler.subprocess.run", side_effect=FileNotFoundError):
            missing = query_lsf_hosts()
        self.assertEqual(missing.status, "not_found")

    def test_lsf_queue_recommendation_parses_managed_mem_queues(self) -> None:
        output = """QUEUE_NAME      PRIO STATUS          MAX JL/U JL/P JL/H NJOBS  PEND   RUN  SUSP
admin            50  Open:Active       -    -    -    -     0     0     0     0
mem384           30  Open:Active       -    -    -    - 21648 20688   960     0
mem256           30  Open:Active       -  672    -    - 10192  9072  1120     0
mem128           30  Open:Active       -    -    -    -  6120  5400   720     0
mem64            30  Open:Active       -    -    -    -  2016   888  1128     0
gpu              30  Open:Active       -   10    -    -     7     0     7     0
"""
        rows = parse_bqueues_output(output)
        self.assertEqual({row["queue"] for row in rows}, {"mem64", "mem128", "mem256", "mem384"})
        self.assertEqual({row["queue"]: row["cores_per_node"] for row in rows}["mem256"], 56)
        recommended = recommend_lsf_queues(output)
        self.assertEqual(recommended[0]["queue"], "mem64")

    def test_module_discovery_parses_terse_output_from_stderr(self) -> None:
        output = """/share/base/modulefiles:\nvasp/6.5.0\nvasp/6.5.1 (D)\nvasp/6.5.1_omp\nother/1.0\n"""
        self.assertEqual(parse_available_vasp_modules(output), ["vasp/6.5.0", "vasp/6.5.1", "vasp/6.5.1_omp"])
        with patch.dict("surface_workflow.workflows.jobs.os.environ", {"LMOD_CMD": "/opt/lmod/lmod"}, clear=True):
            with patch("surface_workflow.workflows.jobs.subprocess.run") as run:
                run.return_value.returncode = 0
                run.return_value.stdout = ""
                run.return_value.stderr = output
                payload = query_available_vasp_modules()
        self.assertEqual(payload["modules"], ["vasp/6.5.0", "vasp/6.5.1", "vasp/6.5.1_omp"])
        args, kwargs = run.call_args
        self.assertEqual(args[0], ["/opt/lmod/lmod", "bash", "--terse", "avail", "vasp"])
        self.assertFalse(kwargs["shell"])

    def test_queue_recommendation_prefers_ready_hosts_and_uses_config_fallback(self) -> None:
        bqueues = """QUEUE_NAME PRIO STATUS MAX JL/U JL/P JL/H NJOBS PEND RUN SUSP
mem64 30 Open:Active - - - - 102 100 2 0
mem128 30 Open:Active - - - - 10 0 10 0
mem256 30 Closed:Active - - - - 0 0 0 0
"""
        host_ready = """HOST_NAME STATUS JL/U MAX NJOBS RUN SSUSP USUSP RSV
h64a ok - 24 0 0 0 0 0
h64b closed - 24 0 0 0 0 0
"""
        host_full = """HOST_NAME STATUS JL/U MAX NJOBS RUN SSUSP USUSP RSV
h128a ok - 24 24 24 0 0 0
"""

        def fake_run(command: list[str], timeout: float | None = 20.0, env: dict[str, str] | None = None) -> dict[str, object]:
            del timeout, env
            if command == ["bqueues"]:
                output = bqueues
            elif command == ["bqueues", "-l", "mem64"]:
                output = "QUEUE: mem64\nHOSTS: mem64_group/\n"
            elif command == ["bqueues", "-l", "mem128"]:
                output = "QUEUE: mem128\nHOSTS: none\n"
            elif command == ["bqueues", "-l", "mem256"]:
                output = "QUEUE: mem256\nHOSTS: all\n"
            elif command == ["bhosts", "-w", "mem64_group"]:
                output = host_ready
            elif command == ["bhosts", "-w", "mem128_fallback"]:
                output = host_full
            elif command == ["bhosts", "-w"]:
                output = host_ready
            else:
                raise AssertionError(command)
            return {"command": command, "status": "ok", "output": output, "returncode": 0}

        cfg = WorkflowConfig(queue_host_selectors={"mem128": ("mem128_fallback",)})
        with patch("surface_workflow.workflows.jobs._run_lsf_command", side_effect=fake_run):
            payload = query_lsf_queues_with_recommendation(cfg, required_nodes=1)
        rows = payload["recommendations"]
        self.assertEqual(rows[0]["queue"], "mem64")
        self.assertEqual(rows[0]["availability"], "available")
        self.assertEqual(rows[0]["ready_hosts"], 1)
        by_queue = {row["queue"]: row for row in rows}
        self.assertEqual(by_queue["mem128"]["host_selector_source"], "config")
        self.assertEqual(by_queue["mem128"]["availability"], "insufficient")
        self.assertFalse(by_queue["mem256"]["active"])
        self.assertEqual(parse_bqueues_long_hosts("QUEUE: x\nHOSTS: all\n"), ["all"])
        parsed_hosts = parse_bhosts_output(host_ready)
        self.assertEqual(parsed_hosts[0]["free_slots"], 24)

    def test_job_id_range_parsing_and_bkill_use_shell_false(self) -> None:
        self.assertEqual(parse_job_id_spec("12345 12347-12349,12345"), ["12345", "12347", "12348", "12349"])
        with patch("surface_workflow.workflows.jobs.subprocess.run") as run:
            run.return_value.returncode = 0
            run.return_value.stdout = "Job <12345> is being terminated\n"
            run.return_value.stderr = ""
            rows = kill_lsf_jobs(["12345"])
        self.assertEqual(rows[0]["status"], "killed")
        args, kwargs = run.call_args
        self.assertEqual(args[0], ["bkill", "12345"])
        self.assertFalse(kwargs["shell"])

    def test_failed_job_detection_and_submit_completion_filter(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu potcar\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True, dry_run=True))
            fresh = root / "generated" / "fresh"
            good = root / "generated" / "good"
            failed = root / "generated" / "failed"
            incomplete = root / "generated" / "incomplete"
            for workdir in (fresh, good, failed, incomplete):
                workdir.mkdir(parents=True)
                (workdir / "POSCAR").write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            for workdir in (fresh, good, failed):
                (workdir / "INCAR").write_text("NSW = 2\n", encoding="utf-8")
                (workdir / "KPOINTS").write_text("K\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
                (workdir / "POTCAR").write_text("Cu potcar\nENMAX = 337.000\n", encoding="utf-8")
            (good / "OUTCAR").write_text("reached required accuracy\n", encoding="utf-8")
            (failed / "OUTCAR").write_text("not converged\n", encoding="utf-8")
            (failed / "OSZICAR").write_text(" 1 F= -1 E0= -1\n 2 F= -1 E0= -1\n", encoding="utf-8")
            (failed / "CONTCAR").write_text((failed / "POSCAR").read_text(encoding="utf-8"), encoding="utf-8")
            self.assertEqual(classify_vasp_failure(good)["status"], "CONVERGED")
            failed_row = classify_vasp_failure(failed)
            self.assertEqual(failed_row["status"], "FAILED")
            self.assertTrue(failed_row["has_valid_contcar"])
            payload = find_failed_vasp_jobs(project, root=root / "generated")
            self.assertEqual(len(payload["failed"]), 2)
            self.assertEqual(classify_vasp_completion(fresh)["status"], "not_started")
            self.assertEqual(classify_vasp_completion(good)["status"], "converged")
            self.assertEqual(classify_vasp_completion(failed)["status"], "existing_unconverged_or_failed")
            self.assertEqual(classify_vasp_completion(incomplete)["status"], "missing_inputs")
            partition = partition_vasp_submit_candidates(project, [fresh, good, failed, incomplete])
            self.assertEqual(len(partition["ready_to_submit"]), 1)
            self.assertEqual(len(partition["already_converged"]), 1)
            self.assertEqual(len(partition["existing_unconverged_or_failed"]), 1)
            self.assertEqual(len(partition["incomplete_inputs"]), 1)
            submitted = submit_vasp_workdirs(project, [fresh, good, failed, incomplete], queue="mem64", nodes=1, refresh_lsf=True)
            self.assertEqual(len(submitted["submitted"]), 1)
            self.assertEqual(Path(submitted["submitted"][0]["workdir"]), fresh)
            self.assertEqual(len(submitted["skipped_converged"]), 1)
            self.assertEqual(len(submitted["skipped_existing_unconverged"]), 1)
            self.assertEqual(len(submitted["skipped_missing_inputs"]), 1)
            forced = submit_vasp_workdirs(project, [good, failed], queue="mem64", nodes=1, refresh_lsf=True, allow_resubmit_converged=True, allow_submit_existing_unconverged=True)
            self.assertEqual(len(forced["submitted"]), 2)

    def test_discover_submit_groups_by_category_and_system(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = Project(root, WorkflowConfig(dry_run=True))

            def make_workdir(path: Path, complete: bool = True, outcar: str | None = None) -> None:
                path.mkdir(parents=True)
                (path / "POSCAR").write_text("Cu test\n1.0\n1 0 0\n0 1 0\n0 0 1\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
                if complete:
                    (path / "INCAR").write_text("NSW = 2\n", encoding="utf-8")
                    (path / "KPOINTS").write_text("K\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
                    (path / "POTCAR").write_text("Cu potcar\nENMAX = 337.000\n", encoding="utf-8")
                if outcar is not None:
                    (path / "OUTCAR").write_text(outcar, encoding="utf-8")

            make_workdir(root / "generated" / "bulk" / "Cu" / "a_1.000")
            make_workdir(root / "generated" / "bulk" / "ZnO" / "a_1.000", outcar="reached required accuracy\n")
            make_workdir(root / "generated" / "surface" / "Cu111" / "case_001", outcar="not converged yet\n")
            make_workdir(root / "generated" / "cluster" / "Cu10" / "case_001")
            make_workdir(root / "generated_clusters" / "Cu10" / "case_001", complete=False)

            payload = discover_vasp_submit_groups(project)
            categories = {row["category"]: row for row in payload["categories"]}
            self.assertIn("bulk", categories)
            self.assertIn("surface", categories)
            self.assertIn("cluster", categories)
            self.assertIn("legacy_clusters", categories)
            self.assertEqual(categories["bulk"]["system_count"], 2)
            self.assertEqual(categories["bulk"]["ready"], 1)
            self.assertEqual(categories["bulk"]["converged"], 1)
            self.assertEqual(categories["surface"]["existing"], 1)
            self.assertEqual(categories["cluster"]["ready"], 1)
            self.assertEqual(categories["legacy_clusters"]["incomplete"], 1)

            cu_summary = summarize_submit_group(project, root / "generated" / "bulk" / "Cu")
            self.assertEqual(cu_summary["name"], "Cu")
            self.assertEqual(cu_summary["ready"], 1)
            self.assertEqual(cu_summary["workdir_count"], 1)

    def test_pbe_recommended_potcar_policy_and_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommended = root / "pots" / "Li_sv" / "POTCAR"
            recommended.parent.mkdir(parents=True)
            recommended.write_text("Li_sv potcar\nENMAX = 200.000; ENMIN = 100.000\n", encoding="utf-8")
            cfg = WorkflowConfig(potcar_root=root / "pots")
            self.assertEqual(choose_potcar_folder("Li", cfg), "Li_sv")

            recommended.unlink()
            fallback = root / "pots" / "Li" / "POTCAR"
            fallback.parent.mkdir(parents=True, exist_ok=True)
            fallback.write_text("Li potcar\nENMAX = 150.000; ENMIN = 100.000\n", encoding="utf-8")
            with self.assertRaisesRegex(FileNotFoundError, "Recommended PBE POTCAR"):
                choose_potcar_folder("Li", cfg)
            cfg_fallback = WorkflowConfig(potcar_root=root / "pots", potcar_allow_fallback=True)
            self.assertEqual(choose_potcar_folder("Li", cfg_fallback), "Li")


class ConfigTests(unittest.TestCase):
    def test_load_config_defaults_when_missing(self) -> None:
        cfg = load_config("__definitely_missing__.toml")
        self.assertEqual(cfg.default_queue, "mem64")
        self.assertEqual(cfg.default_nodes, 1)
        self.assertIn("bulk_relax_isif2", cfg.vasp_profiles)
        self.assertIn("bulk_static", cfg.vasp_profiles)
        self.assertIn("cluster_relax", cfg.vasp_profiles)
        self.assertEqual(cfg.mp_library, Path("~/surfacekit_data/materials/mp"))

    def test_write_default_config(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "workflow.toml"
            write_default_config(path)
            self.assertTrue(path.exists())
            self.assertEqual(load_config(path).default_queue, "mem64")
            self.assertEqual(load_config(path).mp_library, Path("~/surfacekit_data/materials/mp"))

    def test_surface_slip_calculator_config_round_trip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "workflow.toml"
            write_default_config(path)
            kwargs = root / "models" / "au.json"
            update_config_values(
                path,
                {
                    ("surface_slip.calculator", "factory"): "my_models.au:create_calculator",
                    ("surface_slip.calculator", "kwargs_file"): "models/au.json",
                    ("surface_slip.calculator", "pre_relax"): True,
                    ("surface_slip.calculator", "registry_grid"): 9,
                    ("surface_slip.calculator", "fmax"): 0.03,
                    ("surface_slip.calculator", "max_steps"): 600,
                },
            )
            cfg = load_config(path)
            self.assertEqual(cfg.surface_slip_calculator_factory, "my_models.au:create_calculator")
            self.assertEqual(cfg.surface_slip_calculator_kwargs_file, kwargs.resolve())
            self.assertTrue(cfg.surface_slip_pre_relax)
            self.assertEqual(cfg.surface_slip_registry_grid, 9)
            self.assertAlmostEqual(cfg.surface_slip_fmax, 0.03)
            self.assertEqual(cfg.surface_slip_max_steps, 600)

    def test_update_potcar_config_values_and_lda_root(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "workflow.toml"
            write_default_config(path)
            update_config_values(
                path,
                {
                    ("paths", "potcar_pbe_root"): "/pbe",
                    ("paths", "potcar_lda_root"): "/lda",
                    ("paths", "potcar_root"): "/lda",
                    ("vasp", "potcar_family"): "LDA",
                    ("vasp", "potcar_allow_fallback"): True,
                    ("scheduler", "default_queue"): "mem128",
                    ("scheduler", "default_nodes"): 3,
                    ("directories", "mp_library"): "~/my_surfacekit/mp",
                },
            )
            cfg = load_config(path)
            self.assertEqual(cfg.potcar_family, "LDA")
            self.assertEqual(cfg.potcar_root, Path("/lda"))
            self.assertEqual(cfg.potcar_pbe_root, Path("/pbe"))
            self.assertTrue(cfg.potcar_allow_fallback)
            self.assertEqual(cfg.default_queue, "mem128")
            self.assertEqual(cfg.default_nodes, 3)
            self.assertEqual(cfg.mp_library, Path("~/my_surfacekit/mp"))

    def test_vasp_module_and_queue_host_selectors_round_trip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "workflow.toml"
            write_default_config(path)
            update_config_values(
                path,
                {
                    ("scheduler", "vasp_module"): "vasp/6.5.1",
                    ("scheduler.queue_host_selectors", "mem64"): ["mem64_group", "host01"],
                },
            )
            cfg = load_config(path)
            self.assertEqual(cfg.vasp_module, "vasp/6.5.1")
            self.assertEqual(cfg.queue_host_selectors["mem64"], ("mem64_group", "host01"))


class CliMenuTests(unittest.TestCase):
    def test_jobs_queue_snapshot_does_not_prompt_for_node_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = Project(root, WorkflowConfig(dry_run=True))
            context = MenuContext(root=root, cwd=root)
            payload = {
                "query": {"status": "ok", "output": "QUEUE_NAME\n"},
                "query_mode": "capacity_snapshot",
                "required_nodes": None,
                "recommendations": [],
            }
            output = io.StringIO()
            with patch("surface_workflow.interface.menu.query_lsf_queues_with_recommendation", return_value=payload) as query:
                with patch("builtins.input", side_effect=["01", "", "0"]), patch("sys.stdout", output):
                    jobs_menu(project, context)
            query.assert_called_once_with(project.config, required_nodes=None)
            self.assertNotIn("Node count", output.getvalue())

    def test_single_adsorption_cli_accepts_height_and_selective_policies(self) -> None:
        args = build_parser().parse_args(
            [
                "adsorption", "single",
                "--height-mode", "radius_scan",
                "--height-sampling", "scan",
                "--selective-dynamics-policy", "preserve_source",
            ]
        )
        self.assertEqual(args.height_mode, "radius_scan")
        self.assertEqual(args.height_sampling, "scan")
        self.assertEqual(args.selective_dynamics_policy, "preserve_source")

    def test_boundary_adsorption_cli_exact_counts_and_legacy_conflict(self) -> None:
        args = build_parser().parse_args(
            [
                "adsorption", "boundary-aware", "--source", "candidate",
                "--shifted-coverage", "sqrt3xsqrt3_R30", "--shifted-target-count", "9",
                "--boundary-adsorbate-count", "6",
            ]
        )
        self.assertEqual(args.shifted_target_count, 9)
        self.assertEqual(args.boundary_adsorbate_count, 6)
        self.assertIsNone(args.boundary_orbits)
        with self.assertRaisesRegex(ValueError, "Legacy regional counts cannot be mixed"):
            cli_main(
                [
                    "adsorption", "boundary-aware", "--source", "candidate",
                    "--shifted-count", "1", "--shifted-target-count", "3",
                ]
            )

    def make_complete_vasp_workdir(self, path: Path) -> None:
        path.mkdir(parents=True, exist_ok=True)
        (path / "POSCAR").write_text(
            "Cu\n1.0\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8"
        )
        (path / "INCAR").write_text("NSW = 2\n", encoding="utf-8")
        (path / "KPOINTS").write_text("K\n0\nGamma\n2 2 2\n0 0 0\n", encoding="utf-8")
        (path / "POTCAR").write_text("Cu POTCAR\n", encoding="utf-8")

    def test_root_without_subcommand_enters_menu_and_initializes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with patch("builtins.input", side_effect=["yes", "yes", "0"]):
                cli_main(["--root", tmp])
            self.assertTrue((Path(tmp) / "workflow.toml").exists())
            self.assertTrue((Path(tmp) / ".swf" / "workflow.sqlite").exists())

    def test_help_command_still_works(self) -> None:
        with self.assertRaises(SystemExit) as cm:
            cli_main(["--help"])
        self.assertEqual(cm.exception.code, 0)

    def test_prepare_lsf_selects_module_gamma_and_persists_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_default_config(root / "workflow.toml")
            workdir = root / "job"
            workdir.mkdir()
            (workdir / "KPOINTS").write_text("Gamma only\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
            project = Project(root)
            context = MenuContext(root=root, cwd=root)
            module_payload = {"status": "ok", "output": "vasp/6.5.0\nvasp/6.5.1", "modules": ["vasp/6.5.0", "vasp/6.5.1"]}
            responses = ["02", str(workdir), "2", "", "", "", "no", "", "0"]
            with patch("surface_workflow.interface.menu.query_available_vasp_modules", return_value=module_payload):
                with patch("builtins.input", side_effect=responses):
                    jobs_menu(project, context)
            text = (workdir / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("module load vasp/6.5.1", text)
            self.assertIn("vasp_gam", text)
            self.assertEqual(load_config(root / "workflow.toml").vasp_module, "vasp/6.5.1")

    def test_submit_one_selects_two_nodes_and_saves_project_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_default_config(root / "workflow.toml")
            workdir = root / "job"
            self.make_complete_vasp_workdir(workdir)
            project = Project(root)
            context = MenuContext(root=root, cwd=root)
            responses = ["03", str(workdir), "", "2", "yes", "yes", "no", "yes", "", "0"]
            with patch("builtins.input", side_effect=responses):
                jobs_menu(project, context)
            self.assertEqual(load_config(root / "workflow.toml").default_nodes, 2)
            lsf = (workdir / "vasp.lsf").read_text(encoding="utf-8")
            self.assertIn("#BSUB -n 48", lsf)
            info = json.loads((workdir / "submit_info.json").read_text(encoding="utf-8"))
            self.assertEqual(info["requested_nodes"], 2)
            self.assertEqual(info["effective_nodes"], 2)
            self.assertEqual(info["effective_total_cores"], 48)

    def test_submit_one_discovers_a_nested_workdir_from_scan_root(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_default_config(root / "workflow.toml")
            scan_root = root / "arbitrary" / "collection"
            workdir = scan_root / "level_one" / "level_two" / "job"
            self.make_complete_vasp_workdir(workdir)
            project = Project(root)
            context = MenuContext(root=root, cwd=root)
            responses = ["03", str(scan_root), "", "", "yes", "no", "yes", "", "0"]
            with patch("builtins.input", side_effect=responses):
                jobs_menu(project, context)
            info = json.loads((workdir / "submit_info.json").read_text(encoding="utf-8"))
            self.assertEqual(info["status"], "dry_run")
            self.assertEqual(Path(info["workdir"]), workdir)

    def test_submit_one_existing_lsf_mismatch_requires_confirmation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_default_config(root / "workflow.toml")
            workdir = root / "job"
            self.make_complete_vasp_workdir(workdir)
            project = Project(root)
            write_lsf_script(workdir, project.config, queue="mem64", nodes=1)
            context = MenuContext(root=root, cwd=root)

            reject = ["03", str(workdir), "", "2", "no", "no", "no", "", "0"]
            output = io.StringIO()
            with patch("builtins.input", side_effect=reject), patch("sys.stdout", output):
                jobs_menu(project, context)
            self.assertFalse((workdir / "submit_info.json").exists())
            self.assertIn("script uses nodes=1", output.getvalue())
            self.assertEqual(load_config(root / "workflow.toml").default_nodes, 1)

            accept = ["03", str(workdir), "", "2", "no", "no", "yes", "yes", "", "0"]
            with patch("builtins.input", side_effect=accept):
                jobs_menu(project, context)
            info = json.loads((workdir / "submit_info.json").read_text(encoding="utf-8"))
            self.assertEqual(info["status"], "dry_run")
            self.assertEqual(info["requested_nodes"], 2)
            self.assertEqual(info["effective_nodes"], 1)

    def test_batch_submit_uses_one_selected_node_count_and_can_save_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_default_config(root / "workflow.toml")
            workdir = root / "generated" / "bulk" / "Cu" / "case_001"
            self.make_complete_vasp_workdir(workdir)
            project = Project(root)
            context = MenuContext(root=root, cwd=root)
            queue_payload = {"query": {"status": "not_found", "output": ""}, "recommendations": []}
            responses = ["04", "", "", "", "2", "yes", "", "yes", "", "0"]
            with patch(
                "surface_workflow.interface.menu.query_lsf_queues_with_recommendation",
                return_value=queue_payload,
            ) as query:
                with patch("builtins.input", side_effect=responses):
                    jobs_menu(project, context)
            query.assert_called_once()
            self.assertEqual(query.call_args.kwargs["required_nodes"], 2)
            self.assertEqual(load_config(root / "workflow.toml").default_nodes, 2)
            self.assertIn("#BSUB -n 48", (workdir / "vasp.lsf").read_text(encoding="utf-8"))
            summary = (workdir.parent / "submitted_jobs_summary.txt").read_text(encoding="utf-8")
            self.assertIn("RequestedQueue\tRequestedNodes\tEffectiveQueue\tEffectiveNodes", summary)
            self.assertIn("mem64\t2\tmem64\t2\t48", summary)
            info = json.loads((workdir / "submit_info.json").read_text(encoding="utf-8"))
            self.assertEqual(info["requested_nodes"], 2)
            self.assertEqual(info["effective_nodes"], 2)


class MenuHelperCommandTests(unittest.TestCase):
    def test_ls_lt_pwd_do_not_change_current_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "a.txt").write_text("a", encoding="utf-8")
            (root / "b.txt").write_text("b", encoding="utf-8")
            (root / ".hidden").write_text("h", encoding="utf-8")
            context = MenuContext(root=root, cwd=root)
            with patch("sys.stdout", new_callable=io.StringIO) as out:
                self.assertTrue(handle_global_command(context, "pwd"))
                self.assertTrue(handle_global_command(context, "ls"))
                self.assertTrue(handle_global_command(context, "lt"))
                self.assertTrue(handle_global_command(context, "ll"))
                self.assertTrue(handle_global_command(context, "la"))
            text = out.getvalue()
            self.assertIn(str(root), text)
            self.assertIn("a.txt", text)
            self.assertIn("b.txt", text)
            self.assertIn(".hidden", text)
            self.assertEqual(context.cwd, root)

    def test_view_reads_text_file_and_reports_missing_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "sample.txt").write_text("line 1\nline 2\n", encoding="utf-8")
            context = MenuContext(root=root, cwd=root)
            with patch("sys.stdout", new_callable=io.StringIO) as out:
                self.assertTrue(handle_global_command(context, "view sample.txt"))
            self.assertIn("1: line 1", out.getvalue())
            with self.assertRaisesRegex(ValueError, "File not found"):
                handle_global_command(context, "view missing.txt")

    def test_cat_head_tail_find_grep_tree_helpers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            child = root / "generated"
            child.mkdir()
            sample = child / "sample.txt"
            sample.write_text("alpha\nbeta\nalpha beta\n", encoding="utf-8")
            context = MenuContext(root=root, cwd=root)
            with patch("sys.stdout", new_callable=io.StringIO) as out:
                self.assertTrue(handle_global_command(context, "tree"))
                self.assertTrue(handle_global_command(context, "find sample"))
                self.assertTrue(handle_global_command(context, "grep alpha generated/sample.txt"))
                self.assertTrue(handle_global_command(context, "head generated/sample.txt"))
                self.assertTrue(handle_global_command(context, "tail generated/sample.txt"))
                self.assertTrue(handle_global_command(context, "cat generated/sample.txt"))
            text = out.getvalue()
            self.assertIn("generated/", text)
            self.assertIn("sample.txt", text)
            self.assertIn("alpha beta", text)

    def test_cd_stays_within_project_root(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            child = root / "generated"
            child.mkdir()
            context = MenuContext(root=root, cwd=root)
            self.assertTrue(handle_global_command(context, "cd generated"))
            self.assertEqual(context.cwd, child.resolve())
            self.assertTrue(handle_global_command(context, "cd -"))
            self.assertEqual(context.cwd, root.resolve())
            self.assertTrue(handle_global_command(context, "cd generated"))
            self.assertTrue(handle_global_command(context, "cdroot"))
            self.assertEqual(context.cwd, root.resolve())
            self.assertTrue(handle_global_command(context, "cd generated"))
            self.assertTrue(handle_global_command(context, ".."))
            self.assertEqual(context.cwd, root.resolve())
            self.assertTrue(handle_global_command(context, "cd generated"))
            self.assertTrue(handle_global_command(context, "cd .."))
            self.assertEqual(context.cwd, root.resolve())
            with self.assertRaisesRegex(ValueError, "outside project root"):
                handle_global_command(context, "cd ..")

    def test_edit_uses_configured_editor_without_shell(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = MenuContext(root=root, cwd=root)
            with patch.dict("os.environ", {"SURFACEKIT_EDITOR": "mockedit -w"}, clear=False):
                with patch("surface_workflow.interface.menu.subprocess.run") as run:
                    self.assertTrue(handle_global_command(context, "edit workflow.toml"))
                    self.assertTrue(handle_global_command(context, "vim workflow.toml"))
            self.assertEqual(run.call_count, 2)
            args, kwargs = run.call_args
            self.assertEqual(args[0][0:2], ["mockedit", "-w"])
            self.assertEqual(Path(args[0][2]), root / "workflow.toml")
            self.assertFalse(kwargs["shell"])


class MaterialsProjectWorkflowTests(unittest.TestCase):
    def test_api_key_status_and_save(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            from unittest.mock import patch
            project = Project(Path(tmp) / "project", WorkflowConfig())
            with patch.object(Path, "home", return_value=Path(tmp)):
                self.assertFalse(get_mp_api_status(project)["configured"])
                self.assertEqual(save_mp_api_key(project, "abcdef123456"), {"status": "saved"})
                self.assertEqual(get_mp_api_status(project), {"configured": True, "source": "project-user-store"})

    def test_download_plan_query_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project = Project(tmp, WorkflowConfig())
            combo = create_mp_download_plan(project, "Cu P O", 0.2, 200, query_mode=QUERY_MODE_COMBINATIONS)
            self.assertEqual(len(combo["query_groups"]), 7)
            full = create_mp_download_plan(project, "Cu P O", 0.2, 200, query_mode=QUERY_MODE_FULL_SYSTEM)
            self.assertEqual(len(full["query_groups"]), 1)
            self.assertEqual(full["query_groups"][0]["chemsys"], "Cu-P-O")

    def test_summarize_downloaded_poscars(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar_dir = root / "inputs" / "mp_test" / "Cu_only"
            poscar_dir.mkdir(parents=True)
            (poscar_dir / "POSCAR_Cu").write_text(
                "Cu test\n1.0\n3.6 0 0\n0 3.6 0\n0 0 3.6\nCu\n1\nDirect\n0 0 0\n",
                encoding="utf-8",
            )
            project = Project(root, WorkflowConfig())
            payload = summarize_downloaded_poscars(project, source_dir=poscar_dir.parent)
            self.assertEqual(payload["metrics"]["total_poscars"], 1)
            self.assertTrue(Path(payload["files"]["materials_summary_table_csv"]).exists())

    def test_mp_library_status_and_import_copy_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            mp_library = root / "library" / "materials" / "mp"
            poscar_dir = mp_library / "Cu-P" / "full-system" / "eah_0.20_nsites_200" / "Cu_only"
            poscar_dir.mkdir(parents=True)
            (poscar_dir / "POSCAR_Cu").write_text(
                "Cu test\n1.0\n3.6 0 0\n0 3.6 0\n0 0 3.6\nCu\n1\nDirect\n0 0 0\n",
                encoding="utf-8",
            )
            project = Project(root, WorkflowConfig(material_library=root / "library" / "materials", mp_library=mp_library))
            status = mp_library_status(project)
            self.assertEqual(status["mp_library_poscar_count"], 1)
            self.assertEqual(status["mp_output_directory_count"], 1)
            self.assertEqual(Path(status["mp_output_directories"][0]["directory"]), poscar_dir.parent)
            copied = import_mp_poscars_to_project(project, source_dir=mp_library, mode="copy")
            self.assertEqual(copied["count"], 1)
            self.assertEqual(copied["records"][0]["space_group_symbol"], "Pm-3m")
            self.assertEqual(copied["records"][0]["space_group_number"], 221)
            self.assertEqual(copied["records"][0]["poscar_num_atoms"], 1)
            self.assertIn("poscar_cell_type_estimate", copied["records"][0])
            self.assertTrue((project.path("inputs", "bulk", "from_mp") / "POSCAR_Cu").is_file())
            referenced = import_mp_poscars_to_project(project, source_dir=mp_library, mode="reference", limit=1)
            self.assertEqual(referenced["count"], 1)
            self.assertEqual(referenced["records"][0]["space_group_symbol"], "Pm-3m")
            self.assertNotIn("target", referenced["records"][0])
            self.assertTrue((project.path("inputs", "bulk", "from_mp") / "mp_poscar_references.json").is_file())

    def test_mp_directory_listing_selected_import_and_filename_suffix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            mp_library = root / "library" / "materials" / "mp"
            first = mp_library / "Au" / "full-system" / "eah_0.20_nsites_200" / "Au_only"
            second = mp_library / "Cu" / "full-system" / "eah_0.20_nsites_200" / "Cu_only"
            first.mkdir(parents=True)
            second.mkdir(parents=True)
            (first / "POSCAR_Au").write_text("Au test\n1.0\n4 0 0\n0 4 0\n0 0 4\nAu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            (second / "POSCAR_Cu").write_text("Cu test\n1.0\n3.6 0 0\n0 3.6 0\n0 0 3.6\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            project = Project(root, WorkflowConfig(material_library=root / "library" / "materials", mp_library=mp_library))
            output_rows = list_mp_output_directories(project, include_legacy=False)
            self.assertEqual(len(output_rows), 2)
            self.assertEqual({Path(row["directory"]).name for row in output_rows}, {"eah_0.20_nsites_200"})
            self.assertEqual({Path(row["directory"]).parent.parent.name for row in output_rows}, {"Au", "Cu"})
            self.assertTrue(all(row["poscar_count"] == 1 for row in output_rows))
            rows = list_mp_poscar_directories(project, include_legacy=False)
            self.assertEqual(len(rows), 2)
            self.assertTrue(all("poscar_count" in row for row in rows))
            copied = import_mp_poscars_to_project(project, source_dir=mp_library, mode="copy", poscar_files=[first / "POSCAR_Au"])
            self.assertEqual(copied["count"], 1)
            self.assertEqual(copied["records"][0]["poscar_elements"], "Au")
            self.assertEqual(copied["records"][0]["poscar_num_atoms"], 1)
            self.assertTrue((project.path("inputs", "bulk", "from_mp") / "POSCAR_Au").is_file())
            self.assertFalse((project.path("inputs", "bulk", "from_mp") / "POSCAR_Cu").exists())
            name = build_mp_poscar_filename(
                "Au_only",
                "mp-1008634",
                "Au",
                {"space_group_symbol": "Fm-3m", "space_group_number": 225, "poscar_cell_type_estimate": "primitive_cell"},
            )
            self.assertEqual(name, "POSCAR_Au_only_mp-1008634_Au_Fm-3m_225_primitive")


class BulkWorkflowTests(unittest.TestCase):
    def make_project(self, root: Path) -> Project:
        potcar = root / "pots" / "Cu" / "POTCAR"
        potcar.parent.mkdir(parents=True)
        potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
        return Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))

    def write_cu_poscar(self, path: Path, a: float = 3.6) -> None:
        path.write_text(
            f"Cu test\n1.0\n{a} 0 0\n0 {a} 0\n0 0 {a}\nCu\n1\nDirect\n0 0 0\n",
            encoding="utf-8",
        )

    def read_kmesh_from_kpoints(self, path: Path) -> tuple[int, int, int]:
        lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        parts = lines[3].split()
        return (int(parts[0]), int(parts[1]), int(parts[2]))

    def write_tetragonal_cu_poscar(self, path: Path, a: float = 3.6, c: float = 5.2) -> None:
        path.write_text(
            f"Cu tetragonal test\n1.0\n{a} 0 0\n0 {a} 0\n0 0 {c}\nCu\n1\nDirect\n0 0 0\n",
            encoding="utf-8",
        )

    def write_converged_result(self, case_dir: Path, energy: float) -> None:
        (case_dir / "INCAR").write_text("NSW = 100\nEDIFFG = -0.02\n", encoding="utf-8")
        (case_dir / "OUTCAR").write_text("reached required accuracy - stopping structural energy minimisation\n", encoding="utf-8")
        (case_dir / "OSZICAR").write_text(f"  1 F= {energy} E0= {energy} d E =0\n", encoding="utf-8")

    def write_previous_vasp_inputs(self, case_dir: Path, tag: str = "previous") -> None:
        (case_dir / "INCAR").write_text(f"SYSTEM = {tag}\nNSW = 100\n", encoding="utf-8")
        (case_dir / "KPOINTS").write_text(f"{tag} kpoints\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
        (case_dir / "POTCAR").write_text(f"{tag} potcar\nENMAX = 337.000\n", encoding="utf-8")

    def test_bulk_poscar_analysis(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = analyze_poscars(project, source=root, mode="single")
            self.assertEqual(payload["count"], 1)
            record = payload["records"][0]
            self.assertEqual(record["elements"], "Cu")
            self.assertEqual(record["num_atoms"], 1)
            self.assertIn("space_group_symbol", record)
            self.assertIn("input_cell", record)
            self.assertIn("primitive_cell", record)
            self.assertIn("conventional_cell", record)
            text = Path(payload["files"]["text"]).read_text(encoding="utf-8")
            self.assertIn("Bulk POSCAR symmetry / lattice analysis", text)
            self.assertIn("Input POSCAR cell", text)
            self.assertIn("Primitive standard cell", text)
            self.assertIn("Conventional standard cell", text)
            csv_fields = set(Path(payload["files"]["csv"]).read_text(encoding="utf-8").splitlines()[0].split(","))
            self.assertNotIn("input_cell", csv_fields)
            self.assertNotIn("primitive_cell", csv_fields)
            self.assertNotIn("conventional_cell", csv_fields)

    def test_poscar_analysis_reports_fcc_primitive_and_conventional_lattices(self) -> None:
        from pymatgen.core import Lattice, Structure
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

        conventional = Structure(
            Lattice.cubic(4.156698),
            ["Au", "Au", "Au", "Au"],
            [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]],
        )
        primitive = SpacegroupAnalyzer(conventional, symprec=0.01).get_primitive_standard_structure()
        record = {"poscar": "POSCAR_Au", **analyze_structure_object(primitive, symprec=0.01)}
        primitive_cell = record["primitive_cell"]
        conventional_cell = record["conventional_cell"]
        self.assertIsInstance(primitive_cell, dict)
        self.assertIsInstance(conventional_cell, dict)
        self.assertAlmostEqual(primitive_cell["lattice_lengths"]["a"], 2.939230, places=5)
        self.assertAlmostEqual(primitive_cell["lattice_angles"]["alpha"], 60.0, places=3)
        self.assertAlmostEqual(conventional_cell["lattice_lengths"]["a"], 4.156698, places=5)
        self.assertAlmostEqual(conventional_cell["lattice_angles"]["alpha"], 90.0, places=3)
        self.assertEqual(set(primitive_cell["lattice_vectors"]), {"a", "b", "c"})
        self.assertTrue(all(len(vector) == 3 for vector in primitive_cell["lattice_vectors"].values()))

        report = format_poscar_analysis_report([record], "Au lattice report")
        self.assertIn("formula: Au, atoms: 1, elements: Au", report)
        self.assertIn("space group: Fm-3m (225)", report)
        self.assertIn("lattice vectors (Å):", report)
        self.assertIn("a=2.939229", report)
        self.assertIn("alpha=60.000", report)
        self.assertIn("a=4.156698", report)
        self.assertIn("alpha=90.000", report)

    def test_poscar_analysis_symmetry_failure_keeps_input_cell(self) -> None:
        from pymatgen.core import Lattice, Structure
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

        structure = Structure(Lattice.cubic(3.0), ["Cu"], [[0, 0, 0]])
        with patch.object(SpacegroupAnalyzer, "get_primitive_standard_structure", side_effect=RuntimeError("symmetry failed")):
            record = {"poscar": "POSCAR", **analyze_structure_object(structure)}
        self.assertIsInstance(record["input_cell"], dict)
        self.assertIsNone(record["primitive_cell"])
        self.assertIsNone(record["conventional_cell"])
        report = format_poscar_analysis_report([record], "Failure report")
        self.assertIn("Input POSCAR cell", report)
        self.assertIn("Primitive standard cell\n  unavailable: symmetry failed", report)
        self.assertIn("warning: symmetry failed", report)

    def test_find_poscar_files_recurses_for_auto_and_all(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = root / "inputs"
            nested = inputs / "mp" / "Cu"
            nested.mkdir(parents=True)
            self.write_cu_poscar(nested / "POSCAR_Cu")
            self.assertEqual(find_poscar_files(inputs, mode="auto"), [nested / "POSCAR_Cu"])
            self.assertEqual(find_poscar_files(inputs, mode="all"), [nested / "POSCAR_Cu"])

            self.write_cu_poscar(inputs / "POSCAR")
            self.assertEqual(find_poscar_files(inputs, mode="auto"), [inputs / "POSCAR"])
            self.assertEqual(find_poscar_files(inputs / "POSCAR", mode="single"), [inputs / "POSCAR"])
            with self.assertRaisesRegex(FileNotFoundError, "POSCAR not found"):
                find_poscar_files(nested, mode="single")

    def test_interpolated_scale_factors(self) -> None:
        self.assertEqual(make_interpolated_scale_factors(0.98, 1.02, 5), [0.98, 0.99, 1.0, 1.01, 1.02])
        seven = make_interpolated_scale_factors(0.98, 1.02, 7)
        self.assertEqual(len(seven), 7)
        self.assertEqual(seven[0], 0.98)
        self.assertEqual(seven[-1], 1.02)
        with self.assertRaisesRegex(ValueError, "positive"):
            make_interpolated_scale_factors(0.0, 1.02, 5)
        with self.assertRaisesRegex(ValueError, "greater"):
            make_interpolated_scale_factors(1.02, 0.98, 5)
        with self.assertRaisesRegex(ValueError, "at least 2"):
            make_interpolated_scale_factors(0.98, 1.02, 1)

    def test_independent_parameter_mapping(self) -> None:
        self.assertEqual(get_independent_parameters("cubic"), ["a"])
        self.assertEqual(get_independent_parameters("tetragonal"), ["a", "c"])
        self.assertEqual(get_independent_parameters("orthorhombic"), ["a", "b", "c"])
        self.assertEqual(get_independent_parameters("triclinic"), ["iso"])

    def test_generate_symmetry_scan_skips_existing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            first = generate_symmetry_bulk_scan(project, source=root / "POSCAR", scales="0.99 1.00 1.01", mode="single")
            self.assertEqual(first["created"], 3)
            scan_root = Path(first["roots"][0])
            self.assertEqual(scan_root.name, "Cu_Pm-3m221_primitive_conventional")
            self.assertTrue((scan_root / "a_1.000" / "POSCAR").exists())
            second = generate_symmetry_bulk_scan(project, source=root / "POSCAR", scales="0.99 1.00 1.01", mode="single")
            self.assertEqual(second["created"], 0)
            self.assertTrue(any(row["status"] == "skipped_existing" for row in second["rows"]))

    def test_generate_symmetry_scan_can_skip_lsf_script(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "POSCAR"
            self.write_cu_poscar(poscar)
            project = self.make_project(root)
            payload = generate_symmetry_bulk_scan_from_poscars(
                project,
                [poscar],
                scales=[1.0],
                lattice_basis="preserve_input",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            workdir = Path(payload["rows"][0]["workdir"])
            self.assertTrue((workdir / "POSCAR").exists())
            self.assertTrue((workdir / "INCAR").exists())
            self.assertTrue((workdir / "KPOINTS").exists())
            self.assertTrue((workdir / "POTCAR").exists())
            self.assertFalse((workdir / "vasp.lsf").exists())

    def test_bulk_scan_submission_with_half_node_and_potcar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "POSCAR"
            self.write_cu_poscar(poscar)
            project = self.make_project(root)
            with self.assertRaisesRegex(ValueError, "requires POTCAR"):
                generate_symmetry_bulk_scan(project, source=poscar, submit=True, prepare_potcar=False)
            payload = generate_symmetry_bulk_scan(
                project, source=poscar, scales=[1.0], queue="mem256", nodes=.5, submit=True, prepare_potcar=True,
            )
            row = payload["rows"][0]
            self.assertEqual(row["status"], "dry_run")
            self.assertEqual(row["submission"]["effective_total_cores"], 28)
            self.assertEqual(payload["lsf_resources"]["nodes"], .5)
            self.assertTrue((Path(row["workdir"]) / "POTCAR").is_file())

    def test_bulk_scan_kspacing_override_takes_precedence_over_old_profile(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "POSCAR"
            self.write_cu_poscar(poscar)
            potcar = root / "pots" / "Cu" / "POTCAR"
            potcar.parent.mkdir(parents=True)
            potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
            old_profiles = {key: dict(value) for key, value in WorkflowConfig().vasp_profiles.items()}
            old_profiles["bulk_relax_isif2"]["kspacing"] = 0.20
            project = Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True, vasp_profiles=old_profiles))
            payload = generate_symmetry_bulk_scan_from_poscars(
                project,
                [poscar],
                scales=[1.0],
                lattice_basis="preserve_input",
                prepare_potcar=True,
                prepare_lsf=False,
                kspacing=0.30,
                bulk_kpoints_mode="per_structure_kspacing",
            )
            workdir = Path(payload["rows"][0]["workdir"])
            text = (workdir / "KPOINTS").read_text(encoding="utf-8")
            self.assertIn("kspacing=0.300 A^-1", text)
            self.assertNotIn("kspacing=0.200 A^-1", text)

    def test_generate_symmetry_scan_accepts_kspacing_override(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = generate_symmetry_bulk_scan(
                project,
                source=root / "POSCAR",
                scales=[1.0],
                mode="single",
                kspacing=0.40,
                prepare_lsf=False,
                bulk_kpoints_mode="per_structure_kspacing",
            )
            workdir = Path(payload["rows"][0]["workdir"])
            text = (workdir / "KPOINTS").read_text(encoding="utf-8")
            self.assertIn("kspacing=0.400 A^-1", text)

    def test_bulk_scan_fixed_kpoints_mode_uses_one_mesh_for_all_scales(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            poscar = root / "POSCAR_Cu"
            self.write_cu_poscar(poscar, 3.6)
            payload = generate_symmetry_bulk_scan_from_poscars(project, [poscar], scales=[0.90, 1.00, 1.10], kspacing=0.30, prepare_lsf=False)
            self.assertEqual(payload["bulk_kpoints_mode"], "fixed_kmesh_for_scan")
            scan_root = Path(payload["roots"][0])
            meshes = {self.read_kmesh_from_kpoints(path / "KPOINTS") for path in scan_root.glob("a_*") if path.is_dir()}
            self.assertEqual(meshes, {(7, 7, 7)})
            fixed_text = (scan_root / "a_0.900" / "KPOINTS").read_text(encoding="utf-8")
            self.assertIn("fixed bulk-scan", fixed_text)
            self.assertIn("source kspacing=0.300 A^-1", fixed_text)
            self.assertIn("reciprocal vectors include 2pi", fixed_text)

    def test_bulk_scan_per_structure_kspacing_can_vary_mesh(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            poscar = root / "POSCAR_Cu"
            self.write_cu_poscar(poscar, 3.6)
            payload = generate_symmetry_bulk_scan_from_poscars(project, [poscar], scales=[0.90, 1.10], kspacing=0.30, prepare_lsf=False, bulk_kpoints_mode="per_structure_kspacing")
            self.assertEqual(payload["bulk_kpoints_mode"], "per_structure_kspacing")
            scan_root = Path(payload["roots"][0])
            self.assertEqual(self.read_kmesh_from_kpoints(scan_root / "a_0.900" / "KPOINTS"), (7, 7, 7))
            self.assertEqual(self.read_kmesh_from_kpoints(scan_root / "a_1.100" / "KPOINTS"), (6, 6, 6))

    def test_bulk_scan_manual_kpoints_mode_uses_requested_mesh(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            poscar = root / "POSCAR_Cu"
            self.write_cu_poscar(poscar, 3.6)
            payload = generate_symmetry_bulk_scan_from_poscars(project, [poscar], scales=[0.90, 1.10], kspacing=0.30, prepare_lsf=False, bulk_kpoints_mode="manual_kmesh", manual_kmesh=(4, 4, 4))
            scan_root = Path(payload["roots"][0])
            meshes = {self.read_kmesh_from_kpoints(path / "KPOINTS") for path in scan_root.glob("a_*") if path.is_dir()}
            self.assertEqual(meshes, {(4, 4, 4)})
            manual_text = (scan_root / "a_0.900" / "KPOINTS").read_text(encoding="utf-8")
            self.assertNotIn("kspacing", manual_text.lower())

    def test_bulk_kpoints_consistency_check_reports_mismatched_meshes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            scan_root = root / "generated" / "bulk" / "Cu"
            for label, mesh in {"a_0.900": (7, 7, 7), "a_1.100": (6, 6, 6)}.items():
                workdir = scan_root / label
                workdir.mkdir(parents=True)
                write_fixed_kpoints(workdir, mesh)
            payload = check_bulk_kpoints_consistency(scan_root)
            self.assertFalse(payload["consistent"])
            self.assertEqual(payload["unique_count"], 2)
            self.assertIn("not identical", payload["warning"])

    def test_bulk_scan_preserve_input_lattice_basis(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "POSCAR_hex"
            poscar.write_text(
                "Cu hex test\n1.0\n"
                "3.23735118 0.0 0.0\n"
                "-1.61867509 2.80362829 0.0\n"
                "0.0 0.0 5.22206130\n"
                "Cu\n1\nDirect\n0 0 0\n",
                encoding="utf-8",
            )
            project = self.make_project(root)
            payload = generate_symmetry_bulk_scan_from_poscars(project, [poscar], scales=[1.0], lattice_basis="preserve_input", prepare_potcar=False)
            from pymatgen.core import Structure

            generated = Structure.from_file(str(Path(payload["roots"][0]) / "a_1.000_c_1.000" / "POSCAR"))
            matrix = generated.lattice.matrix
            self.assertAlmostEqual(matrix[0][0], 3.23735118, places=5)
            self.assertAlmostEqual(matrix[0][1], 0.0, places=5)
            self.assertAlmostEqual(matrix[1][0], -1.61867509, places=5)
            self.assertAlmostEqual(matrix[1][1], 2.80362829, places=5)

    def test_analyze_results_eos_and_optimized_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.2), (1.00, -3.3), (1.01, -3.2), (1.02, -3.0)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
            payload = analyze_bulk_scan_results(project, root=scan_root)
            analysis = payload["analyses"][0]
            self.assertEqual(analysis["converged_count"], 5)
            self.assertTrue(Path(analysis["files"]["energy_volume_csv"]).exists())
            self.assertTrue(Path(analysis["eos"]["files"]["png"]).exists())
            optimized = export_optimized_bulk(project, root=scan_root)
            self.assertTrue(Path(optimized["outputs"][0]["best_calculated"]).exists())
            self.assertTrue(Path(optimized["outputs"][0]["eos_fitted"]).exists())

    def test_tetragonal_scan_uses_response_surface_not_volume_eos(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu_tetragonal"
            scan_root.mkdir(parents=True)
            self.write_tetragonal_cu_poscar(scan_root / "POSCAR", 3.6, 5.2)
            (scan_root / "scan_info.json").write_text(
                json.dumps({"symmetry": {"crystal_system": "tetragonal"}, "independent_parameters": ["a", "c"]}),
                encoding="utf-8",
            )
            for a_scale in (0.98, 1.00, 1.02):
                for c_scale in (0.98, 1.00, 1.02):
                    case = scan_root / f"a_{a_scale:.3f}_c_{c_scale:.3f}"
                    case.mkdir()
                    self.write_tetragonal_cu_poscar(case / "POSCAR", 3.6 * a_scale, 5.2 * c_scale)
                    da = a_scale - 1.003
                    dc = c_scale - 0.997
                    energy = -10.0 + 20.0 * da * da + 30.0 * dc * dc + 8.0 * da * dc
                    self.write_converged_result(case, energy)
                    self.write_previous_vasp_inputs(case)
            payload = analyze_bulk_scan_results(project, root=scan_root)
            analysis = payload["analyses"][0]
            self.assertFalse(analysis["eos"]["applicable"])
            self.assertFalse(analysis["eos"]["success"])
            response = analysis["lattice_response_fit"]
            self.assertTrue(response["success"])
            self.assertTrue(response["reliable"])
            self.assertAlmostEqual(response["optimum_scales"]["a"], 1.003, places=5)
            self.assertAlmostEqual(response["optimum_scales"]["c"], 0.997, places=5)
            self.assertTrue(Path(response["files"]["png"]).is_file())
            self.assertTrue(Path(response["files"]["pdf"]).is_file())
            self.assertTrue(Path(analysis["eos"]["files"]["png"]).is_file())
            optimized = optimize_bulk_lattice_from_analysis(project, root=scan_root, insertions_per_segment=0)
            fitted_rows = [row for row in optimized["rows"] if row.get("method") == "response_surface_fitted"]
            self.assertEqual(len(fitted_rows), 1)
            from pymatgen.core import Structure
            fitted = Structure.from_file(str(Path(fitted_rows[0]["workdir"]) / "POSCAR"))
            self.assertAlmostEqual(fitted.lattice.a, 3.6 * 1.003, places=4)
            self.assertAlmostEqual(fitted.lattice.c, 5.2 * 0.997, places=4)

    def test_orthorhombic_response_surface_finds_three_parameter_minimum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu_orthorhombic"
            scan_root.mkdir(parents=True)
            (scan_root / "POSCAR").write_text(
                "Cu orthorhombic\n1.0\n3 0 0\n0 4 0\n0 0 5\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8"
            )
            (scan_root / "scan_info.json").write_text(
                json.dumps({"symmetry": {"crystal_system": "orthorhombic"}, "independent_parameters": ["a", "b", "c"]}), encoding="utf-8"
            )
            for a_scale in (0.98, 1.00, 1.02):
                for b_scale in (0.98, 1.00, 1.02):
                    for c_scale in (0.98, 1.00, 1.02):
                        case = scan_root / f"a_{a_scale:.3f}_b_{b_scale:.3f}_c_{c_scale:.3f}"
                        case.mkdir()
                        (case / "POSCAR").write_text(
                            f"Cu\n1.0\n{3*a_scale} 0 0\n0 {4*b_scale} 0\n0 0 {5*c_scale}\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8"
                        )
                        energy = -5.0 + 25.0 * (a_scale - 1.002) ** 2 + 30.0 * (b_scale - 0.998) ** 2 + 20.0 * (c_scale - 1.004) ** 2
                        self.write_converged_result(case, energy)
            response = analyze_bulk_scan_results(project, root=scan_root)["analyses"][0]["lattice_response_fit"]
            self.assertTrue(response["reliable"])
            self.assertAlmostEqual(response["optimum_scales"]["a"], 1.002, places=5)
            self.assertAlmostEqual(response["optimum_scales"]["b"], 0.998, places=5)
            self.assertAlmostEqual(response["optimum_scales"]["c"], 1.004, places=5)

    def test_lsf_capacity_snapshot_does_not_apply_node_fit(self) -> None:
        bqueues = "QUEUE_NAME PRIO STATUS MAX JL/U JL/P JL/H NJOBS PEND RUN SUSP\nmem64 30 Open:Active - - - - 2 1 1 0\n"
        bhosts = "HOST_NAME STATUS JL/U MAX NJOBS RUN SSUSP USUSP RSV\nh1 ok - 24 1 1 0 0 0\n"

        def fake_run(command: list[str], timeout: float | None = 20.0, env: dict[str, str] | None = None) -> dict[str, object]:
            del timeout, env
            output = bqueues if command == ["bqueues"] else "QUEUE: mem64\nHOSTS: all\n" if command == ["bqueues", "-l", "mem64"] else bhosts
            return {"command": command, "status": "ok", "output": output, "returncode": 0}

        with patch("surface_workflow.workflows.jobs._run_lsf_command", side_effect=fake_run):
            payload = query_lsf_queues_with_recommendation(WorkflowConfig(), required_nodes=None)
        self.assertEqual(payload["query_mode"], "capacity_snapshot")
        self.assertIsNone(payload["required_nodes"])
        self.assertIsNone(payload["recommendations"][0]["can_run_now"])

    def test_lattice_optimization_exports_eos_and_interpolated_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.2), (1.00, -3.3), (1.01, -3.2), (1.02, -3.0)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analyze_bulk_scan_results(project, root=scan_root)
            payload = optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=5, insertions_per_segment=1)
            self.assertGreaterEqual(payload["created"], 5)
            eos_dirs = sorted(scan_root.glob("*_eos_fitted"))
            self.assertEqual(len(eos_dirs), 1)
            eos_dir = eos_dirs[0]
            self.assertTrue((eos_dir / "POSCAR").exists())
            self.assertTrue((eos_dir / "INCAR").read_text(encoding="utf-8").startswith("SYSTEM = case_1.000"))
            self.assertTrue((eos_dir / "KPOINTS").exists())
            self.assertTrue((eos_dir / "POTCAR").exists())
            self.assertFalse((eos_dir / "vasp.lsf").exists())
            self.assertTrue((scan_root / "a_0.995" / "POSCAR").exists())
            self.assertTrue((scan_root / "a_0.995" / "INCAR").exists())
            self.assertFalse((scan_root / "a_0.995" / "vasp.lsf").exists())
            self.assertTrue((scan_root / "lattice_optimization_plan.json").exists())
            self.assertTrue((scan_root / "lattice_optimization_summary.csv").exists())
            again = optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=5, insertions_per_segment=1)
            self.assertEqual(again["created"], 0)

    def test_export_optimized_bulk_to_inputs_prefers_eos_fitted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.2), (1.00, -3.3), (1.01, -3.2), (1.02, -3.0)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analyze_bulk_scan_results(project, root=scan_root)
            payload = export_optimized_bulk_to_inputs(project, root=scan_root)
            self.assertEqual(payload["exported"], 1)
            row = payload["outputs"][0]
            self.assertEqual(row["method"], "eos_fitted")
            dest = Path(row["destination_dir"])
            self.assertTrue(dest.name.startswith("opt_Cu-"))
            self.assertTrue((dest / "POSCAR").exists())
            self.assertTrue((dest / "INCAR").exists())
            self.assertTrue((dest / "KPOINTS").exists())
            self.assertTrue((dest / "POTCAR").exists())
            self.assertFalse((dest / "OUTCAR").exists())
            manifest = json.loads((dest / "optimized_bulk_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["method"], "eos_fitted")
            self.assertIn("structure_info", manifest)
            discovered = discover_optimized_bulk_poscars(project)
            self.assertEqual(discovered["count"], 1)
            self.assertEqual(discovered["records"][0]["method"], "eos_fitted")
            original_export = (dest / "POSCAR").read_bytes()
            other_root = scan_root.with_name("Cu_other")
            other_case = other_root / "a_1.000"
            other_case.mkdir(parents=True)
            self.write_cu_poscar(other_case / "POSCAR", 3.8)
            self.write_converged_result(other_case, -3.5)
            separate = export_optimized_bulk_to_inputs(project, root=other_root, prefer="best_calculated")
            second_dest = Path(separate["outputs"][0]["destination_dir"])
            self.assertNotEqual(dest, second_dest)
            self.assertTrue(second_dest.name.startswith(dest.name + "_id"))
            self.assertEqual((dest / "POSCAR").read_bytes(), original_export)
            self.assertEqual(discover_optimized_bulk_poscars(project)["count"], 2)

    def test_export_optimized_bulk_to_inputs_can_skip_boundary_risk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.1), (1.00, -3.2)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analyze_bulk_scan_results(project, root=scan_root)
            payload = export_optimized_bulk_to_inputs(project, root=scan_root, allow_boundary_export=False)
            self.assertEqual(payload["exported"], 0)
            self.assertEqual(payload["outputs"][0]["status"], "skipped_boundary_risk")

    def test_lattice_optimization_extends_larger_volume_boundary_minimum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.1), (1.00, -3.2)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analysis = analyze_bulk_scan_results(project, root=scan_root)["analyses"][0]
            position = classify_best_volume_position(analysis["results"])
            self.assertTrue(position["is_boundary"])
            self.assertEqual(position["extension_side"], "higher_volume")
            payload = optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=3, insertions_per_segment=0, boundary_extension_count=2)
            boundary_rows = [row for row in payload["rows"] if row.get("method") == "boundary_volume_extension"]
            self.assertEqual([row["label"] for row in boundary_rows], ["a_1.010", "a_1.020"])
            self.assertTrue((scan_root / "a_1.010" / "POSCAR").exists())
            self.assertTrue((scan_root / "a_1.010" / "INCAR").read_text(encoding="utf-8").startswith("SYSTEM = case_1.000"))
            self.assertTrue((scan_root / "a_1.010" / "KPOINTS").exists())
            self.assertTrue((scan_root / "a_1.010" / "POTCAR").exists())
            self.assertFalse((scan_root / "a_1.010" / "vasp.lsf").exists())

    def test_lattice_optimization_extends_smaller_volume_boundary_minimum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.2), (0.99, -3.1), (1.00, -3.0)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analysis = analyze_bulk_scan_results(project, root=scan_root)["analyses"][0]
            position = classify_best_volume_position(analysis["results"])
            self.assertTrue(position["is_boundary"])
            self.assertEqual(position["extension_side"], "lower_volume")
            payload = optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=3, insertions_per_segment=0, boundary_extension_count=1)
            boundary_rows = [row for row in payload["rows"] if row.get("method") == "boundary_volume_extension"]
            self.assertEqual([row["label"] for row in boundary_rows], ["a_0.970"])
            self.assertTrue((scan_root / "a_0.970" / "POSCAR").exists())
            self.assertTrue((scan_root / "a_0.970" / "INCAR").read_text(encoding="utf-8").startswith("SYSTEM = case_0.980"))
            self.assertFalse((scan_root / "a_0.970" / "vasp.lsf").exists())

    def test_lattice_optimization_extends_each_ac_boundary_axis_independently(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "ZnO_like"
            scan_root.mkdir(parents=True)
            self.write_tetragonal_cu_poscar(scan_root / "POSCAR", 3.2, 5.2)
            for a_scale, c_scale, energy in [(0.99, 0.99, -3.0), (1.00, 0.99, -3.1), (1.00, 1.00, -3.2)]:
                case = scan_root / f"a_{a_scale:.3f}_c_{c_scale:.3f}"
                case.mkdir()
                self.write_tetragonal_cu_poscar(case / "POSCAR", 3.2 * a_scale, 5.2 * c_scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_a_{a_scale:.3f}_c_{c_scale:.3f}")
            analysis = analyze_bulk_scan_results(project, root=scan_root)["analyses"][0]
            position = classify_best_volume_position(analysis["results"])
            self.assertTrue(position["is_boundary"])
            self.assertEqual(position["extension_side"], "higher_volume")
            payload = optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=3, insertions_per_segment=0, boundary_extension_count=1)
            boundary_rows = [row for row in payload["rows"] if row.get("method") == "parameter_boundary_extension"]
            self.assertEqual(len(boundary_rows), 2)
            self.assertEqual({tuple(sorted(row["scale_dict"].items())) for row in boundary_rows}, {
                (("a", 1.0), ("c", 1.01)),
                (("a", 1.01), ("c", 1.0)),
            })
            for label in ("a_1.000_c_1.010", "a_1.010_c_1.000"):
                self.assertTrue((scan_root / label / "POSCAR").exists())
                self.assertTrue((scan_root / label / "INCAR").read_text(encoding="utf-8").startswith("SYSTEM = case_a_1.000_c_1.000"))
                self.assertFalse((scan_root / label / "vasp.lsf").exists())

    def test_discover_bulk_scan_systems_summarizes_analysis_state(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            cu_root = root / "generated" / "bulk" / "Cu"
            zno_root = root / "generated" / "bulk" / "ZnO"
            cu_root.mkdir(parents=True)
            zno_root.mkdir(parents=True)
            self.write_cu_poscar(cu_root / "POSCAR", 3.6)
            self.write_cu_poscar(zno_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.1), (1.00, -3.2)]:
                case = cu_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            for scale in (0.99, 1.00):
                case = zno_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
            analyze_bulk_scan_results(project, root=cu_root)

            payload = discover_bulk_scan_systems(project)
            systems = {row["name"]: row for row in payload["systems"]}
            self.assertEqual(set(systems), {"Cu", "ZnO"})
            self.assertFalse(systems["Cu"]["analysis_missing"])
            self.assertEqual(systems["Cu"]["case_count"], 3)
            self.assertEqual(systems["Cu"]["converged_count"], 3)
            self.assertEqual(systems["Cu"]["best_directory"], "a_1.000")
            self.assertTrue(systems["Cu"]["boundary_risk"])
            self.assertTrue(systems["ZnO"]["analysis_missing"])
            self.assertEqual(systems["ZnO"]["case_count"], 2)

    def test_bulk_workflow_summary_is_compact_and_uses_analysis(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.98, -3.0), (0.99, -3.2), (1.00, -3.3), (1.01, -3.2), (1.02, -3.0)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
                self.write_previous_vasp_inputs(case, f"case_{scale:.3f}")
            analyze_bulk_scan_results(project, root=scan_root)
            optimize_bulk_lattice_from_analysis(project, root=scan_root, low_energy_point_count=5, insertions_per_segment=1)
            payload = summarize_bulk_workflow(project, root=scan_root)
            summary = payload["roots"][0]
            self.assertFalse(summary["analysis_missing"])
            self.assertGreaterEqual(summary["case_count"], 5)
            self.assertEqual(summary["status_counts"]["CONVERGED"], 5)
            self.assertEqual(summary["best_calculated"]["directory"], "a_1.000")
            self.assertAlmostEqual(summary["best_calculated"]["metrics"]["a"], 3.6)
            self.assertTrue(summary["eos"]["success"])
            self.assertTrue(summary["eos_fitted_poscar"].endswith("POSCAR"))
            self.assertGreaterEqual(summary["lattice_optimization"]["refinement_created"], 1)
            self.assertTrue((project.path("analysis") / "bulk_workflow_summary.json").exists())

    def test_bulk_workflow_summary_without_analysis_does_not_analyze(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            case = scan_root / "a_1.000"
            case.mkdir()
            self.write_cu_poscar(case / "POSCAR", 3.6)
            payload = summarize_bulk_workflow(project, root=scan_root)
            summary = payload["roots"][0]
            self.assertTrue(summary["analysis_missing"])
            self.assertEqual(summary["case_count"], 1)
            self.assertFalse((scan_root / "bulk_analysis.json").exists())

    def test_refinement_generates_new_points_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            scan_root = root / "generated" / "bulk" / "Cu"
            scan_root.mkdir(parents=True)
            self.write_cu_poscar(scan_root / "POSCAR", 3.6)
            for scale, energy in [(0.99, -3.2), (1.00, -3.3), (1.01, -3.2)]:
                case = scan_root / f"a_{scale:.3f}"
                case.mkdir()
                self.write_cu_poscar(case / "POSCAR", 3.6 * scale)
                self.write_converged_result(case, energy)
            payload = generate_refinement_scan_points(project, root=scan_root, span=0.005, step=0.005)
            self.assertGreaterEqual(payload["created"], 1)
            again = generate_refinement_scan_points(project, root=scan_root, span=0.005, step=0.005)
            self.assertEqual(again["created"], 0)


class SurfaceWorkflowTests(unittest.TestCase):
    def make_project(self, root: Path) -> Project:
        potcar = root / "pots" / "Cu" / "POTCAR"
        potcar.parent.mkdir(parents=True)
        potcar.write_text("Cu POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
        return Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))

    def write_cu_poscar(self, path: Path, a: float = 3.6) -> None:
        path.write_text(
            f"Cu test\n1.0\n{a} 0 0\n0 {a} 0\n0 0 {a}\nCu\n1\nDirect\n0 0 0\n",
            encoding="utf-8",
        )

    def write_primitive_fcc_cu_poscar(self, path: Path) -> None:
        path.write_text(
            """Cu1
1.0
   0.0000000000000003    1.7887153357848755    1.7887153357848755
   1.7887153357848755    0.0000000000000000    1.7887153357848755
   1.7887153357848757    1.7887153357848755    0.0000000000000002
Cu
1
direct
   0.0000000000000000    0.0000000000000000    0.0000000000000000 Cu
""",
            encoding="utf-8",
        )

    def write_conventional_fcc_cu_poscar(self, path: Path) -> None:
        path.write_text(
            """Cu4
1.0
   3.5774306715697510    0.0000000000000000    0.0000000000000000
   0.0000000000000000    3.5774306715697510    0.0000000000000000
   0.0000000000000000    0.0000000000000000    3.5774306715697510
Cu
4
direct
   0.0000000000000000    0.0000000000000000    0.0000000000000000 Cu
   0.0000000000000000    0.5000000000000000    0.5000000000000000 Cu
   0.5000000000000000    0.0000000000000000    0.5000000000000000 Cu
   0.5000000000000000    0.5000000000000000    0.0000000000000000 Cu
""",
            encoding="utf-8",
        )

    def slab_layer_sizes(self, poscar: Path) -> tuple[int, list[int]]:
        from pymatgen.core import Structure

        slab = Structure.from_file(str(poscar))
        atom_to_layer, layer_count = assign_layer_indices_by_z(slab)
        sizes = [list(atom_to_layer.values()).count(layer) for layer in range(1, layer_count + 1)]
        return len(slab), sizes

    def write_surface_vasp_workdir(self, workdir: Path, complete_inputs: bool = True, outcar: str | None = None, oszicar: str | None = None) -> None:
        workdir.mkdir(parents=True, exist_ok=True)
        self.write_cu_poscar(workdir / "POSCAR")
        if complete_inputs:
            (workdir / "INCAR").write_text("NSW = 2\n", encoding="utf-8")
            (workdir / "KPOINTS").write_text("K\n0\nGamma\n1 1 1\n0 0 0\n", encoding="utf-8")
            (workdir / "POTCAR").write_text("Cu potcar\nENMAX = 337.000\n", encoding="utf-8")
        if outcar is not None:
            (workdir / "OUTCAR").write_text(outcar, encoding="utf-8")
        if oszicar is not None:
            (workdir / "OSZICAR").write_text(oszicar, encoding="utf-8")
        (workdir / "workflow.json").write_text(
            json.dumps(
                {
                    "surface_hkl": "111",
                    "surface_hkl_generation": "111",
                    "termination_index": 1,
                    "requested_layers": 6,
                    "actual_detected_layers": 6,
                    "supercell_label": workdir.name,
                    "supercell_mode": "none",
                    "n_atoms": 6,
                }
            ),
            encoding="utf-8",
        )

    def read_kmesh_from_kpoints(self, path: Path) -> tuple[int, int, int]:
        lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        parts = lines[3].split()
        return (int(parts[0]), int(parts[1]), int(parts[2]))

    def test_surface_poscar_analysis_writes_latest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = analyze_surface_poscars(project, source=root, mode="single")
            self.assertEqual(payload["count"], 1)
            self.assertTrue((root / ".swf" / "latest_surface_analysis.json").exists())
            self.assertIn("space_group_symbol", payload["records"][0])
            text = Path(payload["files"]["text"]).read_text(encoding="utf-8")
            self.assertIn("Surface bulk POSCAR symmetry / lattice analysis", text)
            self.assertIn("Input POSCAR cell", text)
            self.assertIn("Primitive standard cell", text)
            self.assertIn("Conventional standard cell", text)
            csv_fields = set(Path(payload["files"]["csv"]).read_text(encoding="utf-8").splitlines()[0].split(","))
            self.assertNotIn("input_cell", csv_fields)
            self.assertNotIn("primitive_cell", csv_fields)
            self.assertNotIn("conventional_cell", csv_fields)

    def test_surface_poscar_analysis_accepts_selected_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "inputs" / "from_mp" / "POSCAR_Cu_1"
            second = root / "inputs" / "from_mp" / "POSCAR_Cu_2"
            first.parent.mkdir(parents=True)
            self.write_cu_poscar(first)
            self.write_cu_poscar(second, 3.7)
            project = self.make_project(root)
            payload = analyze_surface_poscar_files(project, [first, second], symprec=0.02)
            self.assertEqual(payload["count"], 2)
            latest = root / ".swf" / "latest_surface_analysis.json"
            self.assertTrue(latest.exists())
            text = latest.read_text(encoding="utf-8")
            self.assertIn("POSCAR_Cu_1", text)
            self.assertIn("POSCAR_Cu_2", text)
            self.assertIn('"symprec": 0.02', text)

    def test_shared_poscar_picker_inputs_recursive_ignores_generated(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs_poscar = root / "inputs" / "from_mp" / "POSCAR_Cu"
            generated_poscar = root / "generated" / "bulk" / "Cu" / "a_1.000" / "POSCAR"
            inputs_poscar.parent.mkdir(parents=True)
            generated_poscar.parent.mkdir(parents=True)
            self.write_cu_poscar(inputs_poscar)
            self.write_cu_poscar(generated_poscar, 3.7)
            project = self.make_project(root)
            context = MenuContext(root=root, cwd=root)
            with patch("builtins.input", side_effect=["2", "1", "all"]):
                selected = choose_project_poscars(project, context)
            self.assertEqual(selected, [inputs_poscar.resolve()])

    def test_surface_latest_status_marks_generated_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs_poscar = root / "inputs" / "from_mp" / "POSCAR_Cu"
            generated_poscar = root / "generated" / "bulk" / "Cu" / "a_1.000" / "POSCAR"
            inputs_poscar.parent.mkdir(parents=True)
            generated_poscar.parent.mkdir(parents=True)
            self.write_cu_poscar(inputs_poscar)
            self.write_cu_poscar(generated_poscar, 3.7)
            project = self.make_project(root)
            status = surface_latest_poscar_status(project, [inputs_poscar, generated_poscar, root / "missing" / "POSCAR"])
            self.assertEqual([item[1] for item in status], ["usable", "generated-output", "missing"])

    def test_surface_analysis_summary_is_compact(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            poscar = root / "inputs" / "from_mp" / "POSCAR_Cu"
            poscar.parent.mkdir(parents=True)
            self.write_cu_poscar(poscar)
            project = self.make_project(root)
            payload = analyze_surface_poscar_files(project, [poscar])
            with patch("sys.stdout", new_callable=io.StringIO) as stdout:
                print_surface_analysis_summary(payload)
            output = stdout.getvalue()
            self.assertIn("Surface POSCAR analysis summary", output)
            self.assertIn("space group:", output)
            self.assertIn("Input POSCAR cell", output)
            self.assertIn("Primitive standard cell", output)
            self.assertIn("Conventional standard cell", output)
            self.assertIn("lattice vectors (Å):", output)
            self.assertIn("lattice lengths (Å):", output)
            self.assertIn("lattice angles (degree):", output)
            self.assertNotIn('"task_type"', output)
            self.assertNotIn('"records"', output)

            with patch("sys.stdout", new_callable=io.StringIO) as bulk_stdout:
                print_poscar_analysis_summary(payload, "Bulk POSCAR analysis summary")
            bulk_output = bulk_stdout.getvalue()
            self.assertIn("Bulk POSCAR analysis summary", bulk_output)
            self.assertIn("Input POSCAR cell", bulk_output)
            self.assertNotIn('"records"', bulk_output)

    def test_surface_slab_vasp_convergence_analysis_is_compact_and_writes_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = self.make_project(root)
            slab_root = root / "generated" / "surface"
            converged = slab_root / "surface_111" / "termination_1" / "6_layers" / "1x1_M_1_0_0_1"
            failed = slab_root / "surface_111" / "termination_1" / "6_layers" / "2x2_M_2_0_0_2"
            not_started = slab_root / "surface_100" / "termination_1" / "4_layers" / "1x1_M_1_0_0_1"
            incomplete = slab_root / "surface_110" / "termination_1" / "4_layers" / "1x1_M_1_0_0_1"
            self.write_surface_vasp_workdir(converged, outcar="reached required accuracy\n", oszicar=" 1 F= -3.0 E0= -3.1\n")
            self.write_surface_vasp_workdir(failed, outcar="fatal error\n", oszicar=" 1 F= -2.0 E0= -2.0\n")
            self.write_surface_vasp_workdir(not_started)
            self.write_surface_vasp_workdir(incomplete, complete_inputs=False)

            payload = analyze_generated_slab_vasp_results(project)
            self.assertEqual(payload["workdir_count"], 4)
            self.assertEqual(payload["counts"]["CONVERGED"], 1)
            self.assertEqual(payload["counts"]["FAILED"], 1)
            self.assertEqual(payload["counts"]["NOT_STARTED"], 1)
            self.assertEqual(payload["counts"]["MISSING_INPUTS"], 1)
            self.assertEqual(payload["converged_sorted_by_energy"][0]["energy"], -3.1)
            self.assertTrue(Path(payload["files"]["json"]).exists())
            self.assertTrue(Path(payload["files"]["csv"]).exists())
            with patch("sys.stdout", new_callable=io.StringIO) as stdout:
                print_surface_vasp_convergence_summary(payload)
            output = stdout.getvalue()
            self.assertIn("Surface slab VASP convergence summary", output)
            self.assertIn("Converged: 1", output)
            self.assertIn("Failed: 1", output)
            self.assertNotIn('"rows"', output)
            self.assertNotIn('"task_type"', output)

    def test_hex_custom_rn_matrix(self) -> None:
        self.assertEqual(hex_rn_matrix(111).tolist(), [[10, 1], [-1, 11]])
        self.assertIsNone(hex_rn_matrix(5))

    def test_named_hex_rn_supercell_and_slab_generation(self) -> None:
        from pymatgen.core import Lattice, Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            hex_surface = Structure(Lattice.hexagonal(3.0, 15.0), ["Cu"], [[0, 0, 0.5]])
            resolved = resolve_named_supercell(hex_surface, "r111xr111")
            self.assertEqual(resolved["standard_matrix2d"].tolist(), [[10, 1], [-1, 11]])

            payload = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="100",
                layers="2",
                terminations="1",
                supercell_mode="none",
                fixed_bottom_layers=1,
                prepare_potcar=True,
            )
            self.assertGreaterEqual(payload["created"], 1)
            self.assertTrue(str(payload["output_root"]).endswith(str(Path("generated") / "surface")))
            first = Path(payload["rows"][0]["workdir"])
            self.assertRegex(first.parents[2].name, r"^Cu_100_[A-Za-z0-9+\-.]+\d+$")
            self.assertTrue((first.parents[2] / "surface_family.json").exists())
            self.assertTrue((first / "POSCAR").exists())
            self.assertTrue((first / "POTCAR").exists())
            summary = summarize_generated_slabs(project)
            self.assertTrue(str(summary["root"]).endswith(str(Path("generated") / "surface")))
            self.assertGreaterEqual(summary["poscar_count"], 1)

    def test_primitive_fcc_cu111_defaults_to_minimal_1x1_slab(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_primitive_fcc_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="111",
                layers="6",
                terminations="1",
                supercell_mode="none",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertEqual(payload["slab_generation_cell"], "primitive")
            self.assertEqual(payload["slab_generation_bulk_atoms"], 1)
            self.assertEqual(payload["created"], 1)
            slab = Structure.from_file(str(Path(payload["rows"][0]["workdir"]) / "POSCAR"))
            atom_to_layer, layer_count = assign_layer_indices_by_z(slab)
            layer_sizes = [list(atom_to_layer.values()).count(layer) for layer in range(1, layer_count + 1)]
            self.assertEqual(layer_count, 6)
            self.assertEqual(layer_sizes, [1, 1, 1, 1, 1, 1])

    def test_fcc_primitive_and_conventional_inputs_generate_equivalent_minimal_slabs(self) -> None:
        expected_generation_hkl = {"100": "011", "110": "112", "111": "111"}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            primitive = root / "POSCAR_primitive"
            conventional = root / "POSCAR_conventional"
            self.write_primitive_fcc_cu_poscar(primitive)
            self.write_conventional_fcc_cu_poscar(conventional)
            project = self.make_project(root)

            for surface in ("100", "110", "111"):
                results: list[tuple[int, list[int]]] = []
                generation_hkls: list[str] = []
                for label, source in (("primitive", primitive), ("conventional", conventional)):
                    payload = generate_surface_slabs(
                        project,
                        poscar=source,
                        max_miller=1,
                        surfaces=surface,
                        layers="4",
                        terminations="1",
                        supercell_mode="none",
                        prepare_potcar=True,
                        prepare_lsf=False,
                        output_root=root / f"out_{surface}_{label}",
                    )
                    row = payload["rows"][0]
                    generation_hkls.append(row["surface_hkl_generation"])
                    results.append(self.slab_layer_sizes(Path(row["workdir"]) / "POSCAR"))
                self.assertEqual(generation_hkls, [expected_generation_hkl[surface], expected_generation_hkl[surface]])
                self.assertEqual(results[0], results[1])
                self.assertEqual(results[0][1], [1, 1, 1, 1])

    def test_surface_supercell_atom_count_matches_determinant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_primitive_fcc_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            base = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="111",
                layers="6",
                terminations="1",
                supercell_mode="none",
                prepare_potcar=True,
                prepare_lsf=False,
                output_root=root / "base",
            )
            base_atoms, _ = self.slab_layer_sizes(Path(base["rows"][0]["workdir"]) / "POSCAR")
            for label, matrix, determinant in (
                ("sqrt7", [[2, 1], [-1, 3]], 7),
                ("sqrt13", [[3, 1], [-1, 4]], 13),
            ):
                payload = generate_surface_slabs(
                    project,
                    poscar=root / "POSCAR",
                    max_miller=1,
                    surfaces="111",
                    layers="6",
                    terminations="1",
                    supercell_mode="matrix2d",
                    matrix2d=matrix,
                    prepare_potcar=True,
                    prepare_lsf=False,
                    output_root=root / label,
                )
                atoms, layer_sizes = self.slab_layer_sizes(Path(payload["rows"][0]["workdir"]) / "POSCAR")
                self.assertEqual(atoms, base_atoms * determinant)
                self.assertEqual(layer_sizes, [determinant] * 6)

    def test_conventional_slab_generation_cell_keeps_larger_cu111_cell(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_primitive_fcc_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="111",
                layers="6",
                terminations="1",
                supercell_mode="none",
                slab_generation_cell="conventional",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertEqual(payload["slab_generation_cell"], "conventional")
            self.assertEqual(payload["slab_generation_bulk_atoms"], 4)
            slab = Structure.from_file(str(Path(payload["rows"][0]["workdir"]) / "POSCAR"))
            self.assertGreater(len(slab), 6)

    def test_surface_slabs_can_skip_lsf_and_use_surface_kpoints(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="100",
                layers="2",
                terminations="1",
                supercell_mode="none",
                kspacing=0.30,
                prepare_potcar=True,
                prepare_lsf=False,
            )
            first = Path(payload["rows"][0]["workdir"])
            self.assertTrue((first / "KPOINTS").exists())
            self.assertFalse((first / "vasp.lsf").exists())
            text = (first / "KPOINTS").read_text(encoding="utf-8")
            self.assertIn("SiMatKit surface KPOINTS", text)
            self.assertIn("kspacing=0.300 A^-1", text)
            self.assertIn("vacuum_axis=", text)
            mesh = self.read_kmesh_from_kpoints(first / "KPOINTS")
            self.assertEqual(mesh[2], 1)
            self.assertGreater(mesh[0], 1)
            self.assertGreater(mesh[1], 1)
            self.assertEqual(payload["rows"][0]["vacuum_axis"], "c")
            self.assertGreater(float(payload["rows"][0]["vacuum_gap_A"]), 5.0)

    def test_large_lateral_cu111_supercell_keeps_k1_on_real_c_vacuum(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_primitive_fcc_cu_poscar(root / "POSCAR")
            project = self.make_project(root)
            payload = generate_surface_slabs(
                project,
                poscar=root / "POSCAR",
                max_miller=1,
                surfaces="111",
                layers="6",
                terminations="1",
                supercell_mode="matrix2d",
                matrix2d=[[10, 0], [0, 10]],
                kspacing=0.25,
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertEqual(payload["errors"], [])
            row = payload["rows"][0]
            workdir = Path(row["workdir"])
            slab = Structure.from_file(str(workdir / "POSCAR"))
            self.assertGreater(slab.lattice.a, slab.lattice.c)
            self.assertGreater(slab.lattice.b, slab.lattice.c)
            self.assertEqual(self.read_kmesh_from_kpoints(workdir / "KPOINTS"), (2, 2, 1))
            self.assertEqual(row["vacuum_axis"], "c")
            self.assertAlmostEqual(float(row["vacuum_gap_A"]), 12.0, places=5)

    def test_surface_slab_metadata_records_optimized_bulk_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            opt_dir = root / "inputs" / "bulk" / "opt_Cu-Fm-3m-225-primitive"
            opt_dir.mkdir(parents=True)
            self.write_primitive_fcc_cu_poscar(opt_dir / "POSCAR")
            (opt_dir / "optimized_bulk_manifest.json").write_text('{"method": "eos_fitted"}', encoding="utf-8")
            project = self.make_project(root)
            payload = generate_surface_slabs(
                project,
                poscar=opt_dir / "POSCAR",
                max_miller=1,
                surfaces="111",
                layers="2",
                terminations="1",
                supercell_mode="none",
                prepare_potcar=True,
                prepare_lsf=False,
                bulk_source_metadata={
                    "bulk_source_type": "optimized_bulk",
                    "optimized_bulk_method": "eos_fitted",
                    "optimized_bulk_manifest": str(opt_dir / "optimized_bulk_manifest.json"),
                },
            )
            self.assertEqual(payload["bulk_source_type"], "optimized_bulk")
            row = payload["rows"][0]
            self.assertEqual(row["bulk_source_type"], "optimized_bulk")
            workflow = json.loads((Path(row["workdir"]) / "workflow.json").read_text(encoding="utf-8"))
            self.assertEqual(workflow["bulk_source_type"], "optimized_bulk")
            self.assertEqual(workflow["optimized_bulk_method"], "eos_fitted")


class ClusterWorkflowTests(unittest.TestCase):
    def test_cluster_summary_defaults_to_generated_cluster(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = Project(root, WorkflowConfig(dry_run=True))
            poscar = root / "generated" / "cluster" / "Cu10" / "case_001" / "POSCAR"
            poscar.parent.mkdir(parents=True)
            poscar.write_text("Cu cluster\n1.0\n10 0 0\n0 10 0\n0 0 10\nCu\n1\nDirect\n0 0 0\n", encoding="utf-8")
            summary = summarize_cluster_outputs(project)
            self.assertTrue(str(summary["root"]).endswith(str(Path("generated") / "cluster")))
            self.assertEqual(summary["total_poscar_files"], 1)
            self.assertEqual(summary["final_cluster_poscars"], 1)


class AdsorptionWorkflowTests(unittest.TestCase):
    def make_project(self, root: Path) -> Project:
        for element in ("Cu", "H", "O"):
            potcar = root / "pots" / element / "POTCAR"
            potcar.parent.mkdir(parents=True, exist_ok=True)
            potcar.write_text(f"{element} POTCAR\nENMAX = 337.000; ENMIN = 250.000\n", encoding="utf-8")
        return Project(root, WorkflowConfig(potcar_root=root / "pots", dry_run=True))

    def write_slab_poscar(self, path: Path) -> None:
        path.write_text(
            "Cu slab\n"
            "1.0\n"
            "2.55 0 0\n"
            "0 2.55 0\n"
            "0 0 15\n"
            "Cu\n"
            "2\n"
            "Direct\n"
            "0 0 0.35\n"
            "0.5 0.5 0.45\n",
            encoding="utf-8",
        )

    def write_three_layer_slab_poscar(self, path: Path) -> None:
        path.write_text(
            "Cu three layer slab\n"
            "1.0\n"
            "2.55 0 0\n"
            "0 2.55 0\n"
            "0 0 18\n"
            "Cu\n"
            "3\n"
            "Direct\n"
            "0 0 0.30\n"
            "0.5 0.5 0.40\n"
            "0 0 0.50\n",
            encoding="utf-8",
        )

    def write_selective_three_layer_slab_poscar(self, path: Path) -> None:
        path.write_text(
            "Cu selective three layer slab\n"
            "1.0\n"
            "2.55 0 0\n"
            "0 2.55 0\n"
            "0 0 18\n"
            "Cu\n"
            "3\n"
            "Selective dynamics\n"
            "Direct\n"
            "0 0 0.30 F F F\n"
            "0.5 0.5 0.40 T F T\n"
            "0 0 0.50 T T T\n",
            encoding="utf-8",
        )

    def write_close_packed_supercell(self, path: Path, matrix: list[list[int]]) -> None:
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.vasp import Poscar

        lattice = Lattice.hexagonal(3.2, 30.0)
        stacking = [(0, 0), (2 / 3, 1 / 3), (1 / 3, 2 / 3), (0, 0), (2 / 3, 1 / 3), (1 / 3, 2 / 3)]
        slab = Structure(lattice, ["Cu"] * 6, [[xy[0], xy[1], z] for xy, z in zip(stacking, (0.15, 0.23, 0.31, 0.39, 0.47, 0.55))])
        slab.make_supercell([[matrix[0][0], matrix[0][1], 0], [matrix[1][0], matrix[1][1], 0], [0, 0, 1]])
        Poscar(slab).write_file(path)
        (path.parent / "workflow.json").write_text(
            json.dumps({"surface_hkl": "111", "requested_layers": 6, "supercell_matrix2d": matrix}),
            encoding="utf-8",
        )

    def test_collective_adsorption_parsers(self) -> None:
        self.assertEqual(parse_collective_site_types("1 3 3"), ["top", "fcc_hollow"])
        self.assertEqual(parse_collective_site_types("all"), ["top", "bridge", "fcc_hollow", "hcp_hollow"])
        self.assertAlmostEqual(parse_coverage_value("1/3"), 1 / 3)
        self.assertAlmostEqual(parse_coverage_value("25%"), 0.25)
        self.assertEqual(parse_coverage_values("0.25 1/3 25%"), [0.25, round(1 / 3, 12)])

    def test_collective_root111_strict_r3_and_incommensurate_quarter_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR"
            self.write_close_packed_supercell(source, [[10, 1], [-1, 11]])
            project = self.make_project(root)
            strict = generate_collective_adsorption(
                project,
                source=source,
                site_types=["top"],
                coverage_templates=["sqrt3xsqrt3_R30"],
                height_mode="manual",
                preview_only=True,
                prepare_potcar=False,
            )
            self.assertEqual(strict["candidate_count"], 1)
            self.assertEqual(strict["preview_groups"][0]["adsorbate_count"], 37)
            self.assertEqual(strict["preview_groups"][0]["generation_mode"], "strict_periodic_template")
            self.assertFalse((root / "generated" / "adsorption" / "slab_mode").exists())

            fallback = generate_collective_adsorption(
                project,
                source=source,
                site_types=["top"],
                coverage_templates=["2x2"],
                height_mode="manual",
                preview_only=True,
                prepare_potcar=False,
            )
            self.assertLessEqual(fallback["candidate_count"], 6)
            self.assertEqual(fallback["preview_groups"][0]["adsorbate_count"], 28)
            self.assertAlmostEqual(fallback["preview_groups"][0]["actual_coverage"], 28 / 111)
            self.assertEqual(fallback["preview_groups"][0]["generation_mode"], "maximum_separation_fallback")

    def test_collective_adsorption_writes_complete_vasp_without_lsf(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR"
            self.write_close_packed_supercell(source, [[2, 0], [0, 2]])
            payload = generate_collective_adsorption(
                self.make_project(root),
                source=source,
                adsorbate_element="H",
                site_types=["top"],
                coverage_templates=["2x2"],
                height_mode="manual",
                adsorption_height=1.5,
                prepare_potcar=True,
            )
            self.assertEqual(payload["created"], 1)
            workdir = Path(payload["rows"][0]["workdir"])
            for name in ("POSCAR", "INCAR", "KPOINTS", "POTCAR", "adsorption.cif", "adsorption.xyz", "case_info.json"):
                self.assertTrue((workdir / name).is_file(), name)
            self.assertFalse((workdir / "vasp.lsf").exists())
            self.assertEqual(payload["rows"][0]["adsorbate_count"], 1)
            mesh = (workdir / "KPOINTS").read_text(encoding="utf-8").splitlines()[3].split()
            self.assertEqual(mesh[2], "1")

    def write_reference_cu_h_poscar(self, path: Path) -> None:
        path.write_text(
            "CuH reference\n"
            "1.0\n"
            "4 0 0\n"
            "0 4 0\n"
            "0 0 4\n"
            "Cu H\n"
            "2 1\n"
            "Cartesian\n"
            "0.0 0.0 0.0\n"
            "1.0 0.0 0.0\n"
            "0.5 0.8660254 1.2\n",
            encoding="utf-8",
        )

    def test_single_atom_operation_parser_removes_embedding(self) -> None:
        self.assertEqual(parse_single_atom_operation_choices("1"), ["surface_adsorption"])
        self.assertEqual(parse_single_atom_operation_choices("2"), ["substitution"])
        self.assertEqual(parse_single_atom_operation_choices("3"), ["surface_adsorption", "substitution"])
        with self.assertRaises(ValueError):
            parse_single_atom_operation_choices("4")
        with self.assertRaises(ValueError):
            parse_single_atom_operation_choices("embedding")

    def test_integrated_single_atom_operation_parser(self) -> None:
        parse = parse_integrated_single_atom_operation_choices
        self.assertEqual(parse("1"), ["surface_adsorption"])
        self.assertEqual(parse("2"), ["substitution"])
        self.assertEqual(parse("3"), ["top_second_embedding"])
        self.assertEqual(parse("1 2"), ["surface_adsorption", "substitution"])
        self.assertEqual(parse("1,3"), ["surface_adsorption", "top_second_embedding"])
        self.assertEqual(
            parse("1 2 3"),
            ["surface_adsorption", "substitution", "top_second_embedding"],
        )
        self.assertEqual(
            parse("all"),
            ["surface_adsorption", "substitution", "top_second_embedding"],
        )
        self.assertEqual(parse("3 1 3"), ["top_second_embedding", "surface_adsorption"])
        with self.assertRaises(ValueError):
            parse("4")

    def test_single_atom_adsorption_from_slab_mode(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_slab_poscar(root / "POSCAR111")
            project = self.make_project(root)
            payload = generate_single_atom_adsorption(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                adsorbate_element="H",
                operation="surface_adsorption",
                adsorption_height=1.5,
                kspacing=0.30,
                prepare_potcar=True,
                prepare_lsf=False,
                adsorption_source_metadata={"adsorption_source_type": "slab_poscar", "source_slab_poscar": str(root / "POSCAR111")},
            )
            self.assertGreaterEqual(payload["created"], 1)
            case = Path(payload["rows"][0]["workdir"])
            adsorption_parent = case.parent.parent
            self.assertNotIn("POSCAR", adsorption_parent.parts)
            self.assertRegex(adsorption_parent.parent.name, r"^Cu_slab_2L_[0-9a-f]{6}$")
            clean_slab = adsorption_parent / "clean_slab"
            self.assertTrue((clean_slab / "POSCAR").exists())
            self.assertTrue((clean_slab / "INCAR").exists())
            self.assertTrue((clean_slab / "KPOINTS").exists())
            self.assertTrue((clean_slab / "POTCAR").exists())
            self.assertTrue((case / "POSCAR").exists())
            self.assertTrue((case / "adsorption.cif").exists())
            self.assertTrue((case / "adsorption.xyz").exists())
            self.assertTrue((case / "POTCAR").exists())
            self.assertTrue((case / "KPOINTS").exists())
            self.assertFalse((case / "vasp.lsf").exists())
            case_info = json.loads((case / "case_info.json").read_text(encoding="utf-8"))
            self.assertEqual(case_info["adsorption_source_type"], "slab_poscar")
            self.assertEqual(case_info["source_slab_poscar"], str(root / "POSCAR111"))
            self.assertEqual(case_info["coordinate_validation_status"], "above_top_surface")
            self.assertGreater(case_info["adsorbate_z"], case_info["top_layer_max_z"])
            self.assertGreater(case_info["z_clearance_A"], 0.0)
            self.assertEqual(case_info["written_coordinate_validation_status"], "above_top_surface")
            self.assertEqual(case_info["vacuum_axis"], "c")
            self.assertGreater(float(case_info["vacuum_gap_A"]), 5.0)
            written = Structure.from_file(str(case / "POSCAR"))
            h_z = [float(site.coords[2]) for site in written if site.specie.symbol == "H"]
            self.assertTrue(h_z)
            self.assertGreater(min(h_z), case_info["top_layer_max_z"])
            self.assertIn("kspacing=0.300 A^-1", (case / "KPOINTS").read_text(encoding="utf-8"))
            kpoints_lines = [line.strip() for line in (case / "KPOINTS").read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(tuple(int(value) for value in kpoints_lines[3].split()), (9, 9, 1))
            summary = summarize_adsorption_outputs(project)
            self.assertGreaterEqual(summary["case_info_count"], 1)

    def test_existing_surface_adsorption_uses_audited_surface_name_and_clean_slab_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source_dir = root / "source_slab"
            source_dir.mkdir()
            source = source_dir / "POSCAR"
            self.write_slab_poscar(source)
            (source_dir / "workflow.json").write_text(
                json.dumps({"surface_hkl": "111", "termination_index": 2, "requested_layers": 2}),
                encoding="utf-8",
            )
            payload = generate_single_atom_adsorption(
                self.make_project(root),
                mode="slab",
                source=source,
                adsorbate_element="H",
                operation="surface_adsorption",
                adsorption_height=1.5,
                prepare_potcar=True,
                prepare_lsf=False,
            )
            case = Path(payload["rows"][0]["workdir"])
            supercell_root = case.parent.parent
            self.assertEqual(supercell_root.parent.name, "Cu_111_term2_2L")
            self.assertTrue((supercell_root / "clean_slab" / "POSCAR").is_file())
            self.assertTrue((supercell_root / "clean_slab" / "case_info.json").is_file())

    def test_single_atom_preserves_source_selective_dynamics_without_supercell(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR111"
            self.write_selective_three_layer_slab_poscar(source)
            payload = generate_single_atom_adsorption(
                self.make_project(root),
                mode="slab",
                source=source,
                adsorbate_element="H",
                operation="surface_adsorption",
                adsorption_height=1.5,
                selective_dynamics_policy="preserve_source",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreater(payload["created"], 0)
            row = payload["rows"][0]
            written = Poscar.from_file(str(Path(row["workdir"]) / "POSCAR"), check_for_potcar=False)
            self.assertIsNotNone(written.selective_dynamics)
            cu = sorted(
                (
                    float(site.coords[2]),
                    list(written.selective_dynamics[index]),
                )
                for index, site in enumerate(written.structure)
                if site.specie.symbol == "Cu"
            )
            self.assertEqual([flags for _, flags in cu], [[False, False, False], [True, False, True], [True, True, True]])
            h_flags = [
                list(written.selective_dynamics[index])
                for index, site in enumerate(written.structure)
                if site.specie.symbol == "H"
            ]
            self.assertEqual(h_flags, [[True, True, True]])
            self.assertEqual(row["selective_dynamics_policy"], "preserve_source")
            self.assertTrue(row["selective_dynamics_present"])
            self.assertEqual(row["selective_dynamics_fixed_atoms"], 2)

    def test_single_atom_preserves_selective_dynamics_through_surface_supercells(self) -> None:
        from pymatgen.io.vasp import Poscar

        cases = [
            {"supercell_mode": "diagonal", "diagonal": (2, 2), "copies": 4},
            {"supercell_mode": "matrix2d", "matrix2d": [[2, 1], [0, 1]], "copies": 2},
        ]
        for case in cases:
            with self.subTest(supercell_mode=case["supercell_mode"]), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "POSCAR111"
                self.write_selective_three_layer_slab_poscar(source)
                payload = generate_single_atom_adsorption(
                    self.make_project(root),
                    mode="slab",
                    source=source,
                    adsorbate_element="H",
                    operation="surface_adsorption",
                    adsorption_height=1.5,
                    selective_dynamics_policy="preserve_source",
                    prepare_potcar=True,
                    prepare_lsf=False,
                    **{key: value for key, value in case.items() if key != "copies"},
                )
                written = Poscar.from_file(
                    str(Path(payload["rows"][0]["workdir"]) / "POSCAR"),
                    check_for_potcar=False,
                )
                cu_flags = [
                    tuple(written.selective_dynamics[index])
                    for index, site in enumerate(written.structure)
                    if site.specie.symbol == "Cu"
                ]
                copies = int(case["copies"])
                self.assertEqual(cu_flags.count((False, False, False)), copies)
                self.assertEqual(cu_flags.count((True, False, True)), copies)
                self.assertEqual(cu_flags.count((True, True, True)), copies)

    def test_single_atom_preserve_source_keeps_absent_selective_dynamics_absent(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR111"
            self.write_three_layer_slab_poscar(source)
            payload = generate_single_atom_adsorption(
                self.make_project(root),
                mode="slab",
                source=source,
                adsorbate_element="H",
                operation="surface_adsorption",
                selective_dynamics_policy="preserve_source",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            row = payload["rows"][0]
            written = Poscar.from_file(str(Path(row["workdir"]) / "POSCAR"), check_for_potcar=False)
            self.assertIsNone(written.selective_dynamics)
            self.assertFalse(row["selective_dynamics_present"])

    def test_single_atom_substitution_inherits_source_selective_dynamics(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR111"
            self.write_selective_three_layer_slab_poscar(source)
            payload = generate_single_atom_adsorption(
                self.make_project(root),
                mode="slab",
                source=source,
                adsorbate_element="H",
                operation="substitution",
                selective_dynamics_policy="preserve_source",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            expected = {"first_layer": [True, True, True], "second_layer": [True, False, True]}
            for row in payload["rows"]:
                written = Poscar.from_file(str(Path(row["workdir"]) / "POSCAR"), check_for_potcar=False)
                h_index = next(index for index, site in enumerate(written.structure) if site.specie.symbol == "H")
                self.assertEqual(
                    list(written.selective_dynamics[h_index]),
                    expected[row["target"]["target_layer_label"]],
                )

    def test_single_atom_substitution_only_targets_first_and_second_layers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_three_layer_slab_poscar(root / "POSCAR111")
            project = self.make_project(root)
            payload = generate_single_atom_adsorption(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                adsorbate_element="H",
                operation="substitution",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreaterEqual(payload["created"], 2)
            labels = {row["target"]["target_layer_label"] for row in payload["rows"]}
            self.assertLessEqual(labels, {"first_layer", "second_layer"})
            self.assertIn("first_layer", labels)
            self.assertIn("second_layer", labels)

    def test_single_atom_reference_bond_height_records_metadata(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_slab_poscar(root / "POSCAR111")
            ref = root / "reference" / "POSCAR_CuH"
            ref.parent.mkdir(parents=True)
            self.write_reference_cu_h_poscar(ref)
            project = self.make_project(root)
            stats = analyze_reference_bond_geometry([ref], "H", ["Cu"])
            self.assertTrue(stats["valid"])
            self.assertGreater(stats["bond_count"], 0)
            payload = generate_single_atom_adsorption(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                adsorbate_element="H",
                operation="surface_adsorption",
                adsorption_height=1.5,
                height_mode="reference_bond",
                reference_poscars=[ref],
                generate_angle_variant=True,
                supercell_mode="diagonal",
                diagonal=(2, 2),
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreaterEqual(payload["created"], 1)
            variants = {row.get("geometry_variant") for row in payload["rows"]}
            self.assertIn("bond_length_matched", variants)
            self.assertIn("bond_angle_guided", variants)
            for row in payload["rows"]:
                self.assertEqual(row["coordinate_validation_status"], "above_top_surface")
                self.assertGreater(row["adsorbate_z"], row["top_layer_max_z"])
                self.assertEqual(row["written_coordinate_validation_status"], "above_top_surface")
            case = Path(payload["rows"][0]["workdir"])
            case_info = json.loads((case / "case_info.json").read_text(encoding="utf-8"))
            self.assertEqual(case_info["height_mode"], "reference_bond")
            self.assertIn("reference_bond_info", case_info)
            self.assertEqual(case_info["coordinate_validation_status"], "above_top_surface")
            self.assertEqual(case_info["written_coordinate_validation_status"], "above_top_surface")
            ontop_rows = [
                row
                for row in payload["rows"]
                if row.get("geometry_variant") == "bond_length_matched" and row.get("target", {}).get("raw_site_type") == "ontop"
            ]
            self.assertTrue(ontop_rows)
            self.assertAlmostEqual(
                float(ontop_rows[0]["nearest_top_bond_A"]),
                float(stats["bond_mean_A"]),
                delta=1e-3,
            )
            written = Structure.from_file(str(case / "POSCAR"))
            h_z = [float(site.coords[2]) for site in written if site.specie.symbol == "H"]
            self.assertGreater(min(h_z), case_info["top_layer_max_z"])
            self.assertFalse((case / "vasp.lsf").exists())

    def test_single_atom_radius_scan_reuses_support_bond_height_fitting(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_three_layer_slab_poscar(root / "POSCAR111")
            project = self.make_project(root)
            recommended = generate_single_atom_adsorption(
                project,
                mode="slab",
                source=root / "POSCAR111",
                adsorbate_element="H",
                operation="surface_adsorption",
                height_mode="radius_scan",
                height_sampling_policy="recommended",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreater(recommended["created"], 0)
            self.assertEqual(
                {row["target"]["height_variant"] for row in recommended["rows"]},
                {"radius_scan_1.00"},
            )
            for row in recommended["rows"]:
                target = row["target"]
                self.assertEqual(row["height_mode"], "radius_scan")
                self.assertGreater(float(target["target_bond_A"]), 0.0)
                self.assertTrue(target["support_indices_1based"])
                self.assertGreater(float(row["adsorbate_z"]), float(row["top_layer_max_z"]))

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_three_layer_slab_poscar(root / "POSCAR111")
            scanned = generate_single_atom_adsorption(
                self.make_project(root),
                mode="slab",
                source=root / "POSCAR111",
                adsorbate_element="H",
                operation="surface_adsorption",
                height_mode="radius_scan",
                height_sampling_policy="scan",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertEqual(
                {row["target"]["height_variant"] for row in scanned["rows"]},
                {"radius_scan_0.95", "radius_scan_1.00", "radius_scan_1.05"},
            )

    def test_single_atom_reference_bond_defaults_to_no_angle_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_slab_poscar(root / "POSCAR111")
            ref = root / "reference" / "POSCAR_CuH"
            ref.parent.mkdir(parents=True)
            self.write_reference_cu_h_poscar(ref)
            project = self.make_project(root)
            payload = generate_single_atom_adsorption(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                adsorbate_element="H",
                operation="surface_adsorption",
                adsorption_height=1.5,
                height_mode="reference_bond",
                reference_poscars=[ref],
                supercell_mode="diagonal",
                diagonal=(2, 2),
                prepare_potcar=True,
                prepare_lsf=False,
            )
            variants = {row.get("geometry_variant") for row in payload["rows"]}
            self.assertEqual(variants, {"bond_length_matched"})

    def test_reference_surface_bond_distance_rejects_too_close_target(self) -> None:
        ok, payload = validate_reference_surface_bond_distance(
            {"nearest_top_bond_A": 1.0},
            {"valid": True, "bond_mean_A": 2.0, "bond_target_A": 2.0},
        )
        self.assertFalse(ok)
        self.assertEqual(payload["bond_distance_validation_status"], "too_close_to_top_surface")

    def test_interlayer_embedding_generates_top_second_and_second_third(self) -> None:
        from pymatgen.core import Structure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_three_layer_slab_poscar(root / "POSCAR111")
            project = self.make_project(root)
            payload = generate_interlayer_embedding(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                embedded_element="H",
                layer_pair="both",
                embedding_mode="void_far",
                n_embedded_atoms=1,
                max_output_structures=3,
                supercell_mode="diagonal",
                diagonal=(2, 2),
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreaterEqual(payload["created"], 2)
            pairs = {row["layer_pair"] for row in payload["rows"]}
            self.assertIn("top_second", pairs)
            self.assertIn("second_third", pairs)
            first = Path(payload["rows"][0]["workdir"])
            self.assertTrue((first / "POSCAR").exists())
            self.assertFalse((first / "vasp.lsf").exists())
            case_info = json.loads((first / "case_info.json").read_text(encoding="utf-8"))
            target_z = case_info["targets"][0]["cart_coord"][2]
            lower = min(case_info["lower_layer_z"], case_info["upper_layer_z"])
            upper = max(case_info["lower_layer_z"], case_info["upper_layer_z"])
            self.assertGreater(target_z, lower)
            self.assertLess(target_z, upper)
            self.assertEqual(case_info["layer_pair_validation_status"], "inside_selected_layer_interval")
            self.assertEqual(case_info["written_layer_pair_validation_status"], "inside_selected_layer_interval")
            written = Structure.from_file(str(first / "POSCAR"))
            h_z = [float(site.coords[2]) for site in written if site.specie.symbol == "H"]
            self.assertTrue(h_z)
            self.assertGreater(min(h_z), lower)
            self.assertLess(max(h_z), upper)
            self.assertGreater(case_info["targets"][0]["metrics"]["min_distance_A"], 0.0)

    def test_integrated_top_second_embedding_limits_output_and_preserves_selective_dynamics(self) -> None:
        from pymatgen.io.vasp import Poscar

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "POSCAR111"
            self.write_selective_three_layer_slab_poscar(source)
            payload = generate_interlayer_embedding(
                self.make_project(root),
                mode="slab",
                source=source,
                embedded_element="H",
                layer_pair="top_second",
                embedding_mode="void_far",
                n_embedded_atoms=1,
                arrangement_mode="all_ranked",
                max_output_structures=3,
                selective_dynamics_policy="preserve_source",
                supercell_mode="matrix2d",
                matrix2d=[[2, 1], [0, 1]],
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreater(payload["created"], 0)
            self.assertLessEqual(payload["created"], 3)
            for row in payload["rows"]:
                self.assertEqual(row["layer_pair"], "top_second")
                self.assertEqual(row["adsorbate_count"], 1)
                workdir = Path(row["workdir"])
                self.assertFalse((workdir / "vasp.lsf").exists())
                written = Poscar.from_file(str(workdir / "POSCAR"), check_for_potcar=False)
                cu_flags = [
                    tuple(written.selective_dynamics[index])
                    for index, site in enumerate(written.structure)
                    if site.specie.symbol == "Cu"
                ]
                self.assertEqual(cu_flags.count((False, False, False)), 2)
                self.assertEqual(cu_flags.count((True, False, True)), 2)
                self.assertEqual(cu_flags.count((True, True, True)), 2)
                h_flags = [
                    tuple(written.selective_dynamics[index])
                    for index, site in enumerate(written.structure)
                    if site.specie.symbol == "H"
                ]
                self.assertEqual(h_flags, [(True, True, True)])

    def test_interlayer_embedding_reference_and_far_near_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_three_layer_slab_poscar(root / "POSCAR111")
            ref = root / "reference" / "POSCAR_CuH"
            ref.parent.mkdir(parents=True)
            self.write_reference_cu_h_poscar(ref)
            project = self.make_project(root)
            common = {
                "mode": "slab",
                "source": root,
                "slab_name": "111",
                "embedded_element": "H",
                "layer_pair": "top_second",
                "embedding_mode": "reference_bond",
                "n_embedded_atoms": 2,
                "min_embedded_embedded_dist": 0.5,
                "max_output_structures": 3,
                "reference_poscars": [ref],
                "supercell_mode": "diagonal",
                "diagonal": (3, 3),
                "prepare_potcar": True,
                "prepare_lsf": False,
            }
            near = generate_interlayer_embedding(project, arrangement_mode="near", **common)
            far = generate_interlayer_embedding(project, arrangement_mode="far", **common)
            self.assertGreaterEqual(near["created"], 1)
            self.assertGreaterEqual(far["created"], 1)
            near_distance = min(near["rows"][0]["embedded_pair_distances_A"])
            far_distance = min(far["rows"][0]["embedded_pair_distances_A"])
            self.assertGreaterEqual(far_distance, near_distance)
            info = json.loads((Path(far["rows"][0]["workdir"]) / "case_info.json").read_text(encoding="utf-8"))
            self.assertEqual(info["adsorption_form"], "interlayer_embedding")
            self.assertTrue(info["reference_bond_info"]["valid"])
            self.assertEqual(info["layer_pair_validation_status"], "inside_selected_layer_interval")
            self.assertEqual(info["written_layer_pair_validation_status"], "inside_selected_layer_interval")

    def test_two_atom_dimer_adsorption_from_slab_mode(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.write_slab_poscar(root / "POSCAR111")
            project = self.make_project(root)
            payload = generate_two_atom_adsorption(
                project,
                mode="slab",
                source=root,
                slab_name="111",
                adsorbate_elements="H O",
                adsorption_form="dimer",
                orientations="vertical",
                prepare_potcar=True,
                prepare_lsf=False,
            )
            self.assertGreaterEqual(payload["created"], 1)
            case = Path(payload["rows"][0]["workdir"])
            self.assertTrue((case / "POSCAR").exists())
            self.assertTrue((case / "case_info.json").exists())
            self.assertFalse((case / "vasp.lsf").exists())


class AdsorptionEnergyAnalysisTests(unittest.TestCase):
    def write_result(
        self,
        workdir: Path,
        composition: dict[str, int],
        energy: float,
        *,
        converged: bool = True,
        contcar_composition: dict[str, int] | None = None,
        a: float = 4.0,
        b: float = 5.0,
    ) -> None:
        workdir.mkdir(parents=True, exist_ok=True)

        def poscar_text(comp: dict[str, int]) -> str:
            symbols = list(comp)
            counts = [comp[symbol] for symbol in symbols]
            total = sum(counts)
            coords = [f"{(index + 1) / (total + 1):.8f} 0.25 0.50" for index in range(total)]
            return "\n".join(
                [
                    "test",
                    "1.0",
                    f"{a} 0 0",
                    f"0 {b} 0",
                    "0 0 20",
                    " ".join(symbols),
                    " ".join(str(value) for value in counts),
                    "Direct",
                    *coords,
                    "",
                ]
            )

        (workdir / "POSCAR").write_text(poscar_text(composition), encoding="utf-8")
        if contcar_composition is not None:
            (workdir / "CONTCAR").write_text(poscar_text(contcar_composition), encoding="utf-8")
        (workdir / "OSZICAR").write_text(f" 1 F= {energy + 0.1} E0= {energy} d E =0\n", encoding="utf-8")
        marker = "reached required accuracy\n" if converged else "ionic relaxation stopped without convergence\n"
        (workdir / "OUTCAR").write_text(marker, encoding="utf-8")

    def test_structure_prefers_contcar_and_falls_back_to_poscar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            preferred = root / "preferred"
            fallback = root / "fallback"
            self.write_result(preferred, {"Cu": 2}, -2.0, contcar_composition={"Cu": 3})
            self.write_result(fallback, {"Cu": 2}, -2.0)
            first = inspect_vasp_result(preferred)
            second = inspect_vasp_result(fallback)
            self.assertEqual(first["structure_source"], "CONTCAR")
            self.assertEqual(first["atom_count"], 3)
            self.assertEqual(second["structure_source"], "POSCAR")
            self.assertTrue(any("CONTCAR not found" in warning for warning in second["warnings"]))

    def test_adsorption_and_stoichiometric_surface_energy_formulas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            substrate = root / "substrate"
            clean = root / "clean"
            ads_bulk = root / "ads_bulk"
            ads1 = root / "ads1"
            ads2 = root / "ads2"
            bad_cell = root / "bad_cell"
            bad_composition = root / "bad_composition"
            self.write_result(substrate, {"Cu": 2}, -8.0)
            self.write_result(clean, {"Cu": 4}, -14.0)
            self.write_result(ads_bulk, {"H": 2}, -6.0)
            self.write_result(ads1, {"Cu": 4, "H": 2}, -21.0)
            self.write_result(ads2, {"Cu": 4, "H": 1}, -17.5, converged=False)
            self.write_result(bad_cell, {"Cu": 4, "H": 1}, -17.5, a=4.1)
            self.write_result(bad_composition, {"Cu": 3, "H": 1}, -14.0)
            project = Project(root, WorkflowConfig())

            payload = analyze_adsorption_energies(
                project,
                substrate,
                clean,
                ads_bulk,
                [ads1, ads2, bad_cell, bad_composition],
                "H",
                adsorbed_face_count=1,
                slab_surface_count=2,
            )
            self.assertEqual(len(payload["results"]), 1)
            self.assertEqual(len(payload["skipped"]), 3)
            self.assertTrue(any("in-plane lattice" in row["reason"] for row in payload["skipped"]))
            self.assertTrue(any("other changes" in row["reason"] for row in payload["skipped"]))
            row = payload["results"][0]
            self.assertAlmostEqual(row["delta_e_ads_ev"], -1.0)
            self.assertAlmostEqual(row["adsorption_energy_ev_per_adsorbate"], -0.5)
            self.assertAlmostEqual(row["adsorption_energy_ev_per_a2"], -0.05)
            self.assertAlmostEqual(payload["gamma_clean_ev_per_a2"], 0.05)
            self.assertAlmostEqual(row["gamma_adsorbed_ev_per_a2"], 0.025)
            self.assertTrue(Path(payload["files"]["json"]).is_file())
            self.assertTrue(Path(payload["files"]["csv"]).is_file())

            accepted = analyze_adsorption_energies(
                project,
                substrate,
                clean,
                ads_bulk,
                [ads2],
                "H",
                adsorbed_face_count=2,
                accepted_unconverged=[ads2],
            )
            accepted_row = accepted["results"][0]
            self.assertTrue(accepted_row["accepted_unconverged"])
            self.assertAlmostEqual(accepted_row["adsorption_energy_ev_per_a2"], -0.0125)

    def test_compound_stoichiometry_and_nonstoichiometric_surface_behavior(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            substrate = root / "substrate"
            clean_stoich = root / "clean_stoich"
            clean_nonstoich = root / "clean_nonstoich"
            ads_bulk = root / "ads_bulk"
            ads_stoich = root / "ads_stoich"
            ads_nonstoich = root / "ads_nonstoich"
            self.write_result(substrate, {"Cu": 1, "O": 1}, -10.0)
            self.write_result(clean_stoich, {"Cu": 2, "O": 2}, -18.0)
            self.write_result(clean_nonstoich, {"Cu": 2, "O": 1}, -13.0)
            self.write_result(ads_bulk, {"H": 2}, -6.0)
            self.write_result(ads_stoich, {"Cu": 2, "O": 2, "H": 1}, -21.5)
            self.write_result(ads_nonstoich, {"Cu": 2, "O": 1, "H": 1}, -16.5)
            project = Project(root, WorkflowConfig())
            stoich = analyze_adsorption_energies(project, substrate, clean_stoich, ads_bulk, [ads_stoich], "H")
            self.assertTrue(stoich["surface_energy_available"])
            nonstoich = analyze_adsorption_energies(project, substrate, clean_nonstoich, ads_bulk, [ads_nonstoich], "H")
            self.assertFalse(nonstoich["surface_energy_available"])
            self.assertIsNone(nonstoich["results"][0]["gamma_adsorbed_ev_per_a2"])
            self.assertAlmostEqual(nonstoich["results"][0]["delta_e_ads_ev"], -0.5)

    def test_unaccepted_reference_and_invalid_adsorbate_bulk_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            substrate = root / "substrate"
            clean = root / "clean"
            ads_bulk = root / "ads_bulk"
            ads = root / "ads"
            self.write_result(substrate, {"Cu": 1}, -4.0, converged=False)
            self.write_result(clean, {"Cu": 2}, -7.0)
            self.write_result(ads_bulk, {"H": 1, "O": 1}, -7.0)
            self.write_result(ads, {"Cu": 2, "H": 1}, -10.5)
            project = Project(root, WorkflowConfig())
            with self.assertRaisesRegex(ValueError, "substrate_bulk"):
                analyze_adsorption_energies(project, substrate, clean, ads_bulk, [ads], "H")
            with self.assertRaisesRegex(ValueError, "must contain only H"):
                analyze_adsorption_energies(
                    project,
                    substrate,
                    clean,
                    ads_bulk,
                    [ads],
                    "H",
                    accepted_unconverged=[substrate],
                )


if __name__ == "__main__":
    unittest.main()
