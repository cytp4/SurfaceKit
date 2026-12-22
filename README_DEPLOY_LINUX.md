# SiMatKit v0.1.70 Linux Deployment

Windows users can double-click `Open_SurfaceKit_Web.vbs` after the one-time
Python dependency setup. Run `Create_Desktop_Shortcut.cmd` once for a desktop
icon. See `README_WEB.md`; the Linux command-line launch remains available.

The package includes the local-first web workbench. Install
`python -m pip install -e ".[web,mp]"`, then run `python -m surface_workflow.web`
or `surfacekit web`. Precompiled frontend assets are included; Node.js is only
required for frontend development. See `README_WEB.md` for SSH, credentials,
projects, DeepSeek, examples and the B-mode migration boundary.

The deployment notes below describe the retained scientific workflows.

Surface 04→06 now recommends `flexible_triangle_channels` in the menu:
complete triangular cores, one finite outer row per edge and optional C3 vertex
clusters. Python/CLI defaults remain compatible (`paired_triangle_channels`).
Use `--construction-mode flexible_triangle_channels` to enable the new mode.
The source ZIP excludes user structures, examples and test/runtime outputs;
provide your own POSCAR and licensed POTCAR. Only Surface 06 is regression-tested
for this release. See `docs/SURFACE_C3_TRIANGLE_CONTRACTION.md` and `HANDOFF.md`.

The following describes the retained v0.1.54 complete-triangle mode:

Surface 04→06 now builds two exact same-scale solid triangles separated by
three empty periodic channels (`paired_triangle_channels`, width 0.9–1.1 g0).
The included 324-atom Au seed, from the 333-atom input, has n=8/n=11 triangles,
2% common contraction and nine channel-atom deletions, with exact C3.
Only accepted geometry seeds receive constrained VASP inputs. See
`docs/SURFACE_C3_TRIANGLE_CONTRACTION.md` for the interface and limits.

04→05 defaults to separate whole-region C3 contraction scales and reports
periodic compensation, anchor and paired-edge exceptions. Strict geometry
gates are unchanged; a provisional seed is not a production structure.

04→05 now measures contraction in the interface bands, screens C3 vertex-gap
addition/exchange orbits, and automatically tries bounded top-layer buckling
after planar failure. Accepted still means every strict geometry gate passed;
inspect provisional diagnostics before any VASP preparation.

04→05 in v0.1.46 requires three regular paired C3 outer edges before a
strain-slip candidate is marked accepted. Historical v0.1.45 open-corridor
seeds may now be provisional; inspect per-side audit fields before VASP setup.

This source bundle deploys SiMatKit on a Linux VASP server. It does not bundle
third-party wheels or local calculation data.

## Install

```bash
unzip surfacekit-linux-deploy-20260923-simatkit-v0.1.51.zip
cd surfacekit
bash install_linux.sh
source .venv/bin/activate
surfacekit --version
surfacekit
```

The installer requires Python 3.11 or newer. By default it creates `.venv` with
access to available system packages and installs only missing dependencies from
`requirements-linux.txt`. Useful environment variables are:

- `SURFACEKIT_USE_SYSTEM_SITE_PACKAGES=1|0`
- `SURFACEKIT_INSTALL_DEPS=missing|auto|1|0`
- `SURFACEKIT_UPGRADE_PIP=auto|1|0`
- `SURFACEKIT_VENV=/path/to/environment`
- `PYTHON_BIN=/path/to/python3.11`

Configure the POTCAR root, scheduler, queue and optional material libraries in
`workflow.toml`. Job submission remains exclusively under menu 08.

## Surface symmetry workflow

Menu 06 provides these native workflows in v0.1.39:

- 01 analyzes an ideal slab POSCAR/CONTCAR and distinguishes lattice-compatible
  wallpaper groups from groups confirmed by the atomic motif.
- 02 writes a metric-aware asymmetric surface unit, independent atoms and full
  symmetry orbits. It does not create a truncated slab POSCAR.
- 03 creates symmetry-reduced adsorption catalogs and complete VASP structures
  from ideal top/bridge/fcc/hcp sites, a sparse grid snapped to those sites, or
  a substrate-independent grid parallel to input a/b. It supports up to five
  elements, ASU-orbit composition controls, adaptive heights and streaming
  duplicate removal.
- 03 also accepts lists/ranges for ASU orbit K and final atom N in one run.
- 04 creates substrate-independent ASU free-grid atomic or rigid reference-
  POSCAR fragment decorations. It supports final total/per-element counts and
  independent decorator counts, while preserving each fragment's geometry.
- 05 summarizes and visualizes symmetry outputs; 06 lists workflow records.

The implementation includes all 17 wallpaper groups and the verified
`p3m1 -> m30`, `p31m -> m0` convention. It has no runtime dependency on STMpat.
The menu uses continuous numbering 01-06; former compatibility functions remain
available through the Python API/CLI where documented.

The new CLI entry is `surface symmetry generate-grid-adsorption`; see
`docs/ASU_FREE_GRID_FRAGMENT_ADSORPTION.md` for count syntax and fragment rules.

## Strain-distributed registry slip

Menu 04→05 defaults to strict-C3 `junction_contraction`: it preserves source-atom
mapping, adds no seam connector atoms, protects edge-middle sites from edits, and
uses only complete three-atom deletion orbits near the three triangle vertices.
The older discrete seam rebuild is available only as an explicitly selected legacy
geometry. See `docs/SURFACE_STRAIN_DISTRIBUTED_SLIP.md`.

## Notes

- Keep the top-level legacy scripts because workflows outside the enabled 06
  entries may still load them dynamically.
- The deployment archive excludes `.venv`, caches, `.swf`, API keys, databases,
  and local `analysis`, `generated`, `inputs`, `runs`, and VASP result trees.
- Activate the environment and run `python -m unittest discover -s tests -v`
  from a source checkout for the complete regression suite.
