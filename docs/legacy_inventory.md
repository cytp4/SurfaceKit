# Legacy Inventory And Migration Map

This repository now keeps the original one-file scripts as a runnable baseline.
The new `surface_workflow` package is the target architecture for gradual
extraction.

## Current Legacy Scripts

| Legacy file | New target area | Notes |
| --- | --- | --- |
| `mp-elements_readable_summary.py` | `surface_workflow.workflows.mp` | First pass creates explicit download plans; API/network download should move next. |
| `bulk_vasp_symm_scan_modified_v4_scale3.py` | `surface_workflow.workflows.bulk`, `surface_workflow.vasp` | Shared VASP input, queue handling, and task records are extracted. Symmetry-specific scaling still needs migration. |
| `lattice_opt_workflow_menu_input_checked_v3_preserve_primitive_basis.py` | `surface_workflow.workflows.bulk`, `surface_workflow.workflows.results` | EOS and convergence analysis should be extracted after stable OUTCAR parsing fixtures are added. |
| `surface_slabs.py` | `surface_workflow.workflows.surface` | First pass records surface tasks; slab construction should be moved into a core slab module. |
| `surface_symmetry_workflow_special4_fixed_v4.py` | `surface_workflow.core.symmetry` | This should become the single wallpaper/symmetry implementation. |
| `wallpaper-asu.py` | `surface_workflow.core.symmetry` | Identical to the current symmetry workflow file by hash; should not remain a separate implementation. |
| `surface_symmetry_adsorption_v15.py` | `surface_workflow.workflows.adsorption` | Dynamic import of the symmetry script should be replaced by direct imports from core symmetry APIs. |
| `clusters_generic.py` | `surface_workflow.workflows.cluster` | Planning and element parsing are extracted; structure generation and scoring should move next. |
| `job_info_analyzer_fixed.py` | `surface_workflow.workflows.jobs`, `surface_workflow.workflows.results` | Encoding-safe LSF parsing should be extracted into jobs/results modules. |
| `kill_jobs_from_submitted_ids.py` | `surface_workflow.workflows.jobs` | Dry-run capable job killing is represented in the new jobs module. |

## Migration Rule

New feature work should target the package modules first. Legacy scripts can be
kept for validation, but should not be imported dynamically by new code.

## First Stable Commands

Run from the project root:

```powershell
surfacekit
surfacekit --help
py -m surface_workflow init
py -m surface_workflow inventory
py -m surface_workflow bulk generate --poscar POSCAR --scales "0.98 1.00 1.02"
py -m surface_workflow bulk analyze
py -m surface_workflow jobs status
py -m surface_workflow results summarize
```

The preferred interactive entry point is now `surfacekit`. It opens a
numbered workflow menu and keeps the command-line subcommands available
for automation.
