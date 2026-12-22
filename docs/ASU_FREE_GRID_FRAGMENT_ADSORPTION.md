# ASU free-grid and reference-fragment adsorption (v0.1.41)

Menu `06 -> 04` generates atomic and rigid-fragment decorations on a locked,
lattice-aligned ASU grid. Summary and record queries are now `06 -> 05` and
`06 -> 06`. The established `06 -> 03` workflow remains available.

## Grid and symmetry contract

- The workflow always uses `input_cell_metric` and `lattice_aligned_grid`.
- Lateral points depend only on input a/b, wallpaper group, origin,
  orientation and spacing. The substrate lateral atom pattern is not sampled.
- Substrate atoms are used only for height/bond and collision checks. They are
  never replaced or moved.
- Every occupied ASU slot is expanded with the complete wallpaper operation
  set. Special-position fragment stabilizers and the final mapping residual are
  audited.

Grid spacing may be manual, covalent-radius based, or taken from nearest
neighbours in reference POSCAR files.

## Count expressions

Both workflows accept a single count (`9`), list (`3,6,9`), inclusive range
(`3..12`), stepped range (`3..12:3`) or `all`. In `06 -> 03`, these are exposed
as multiple/range K and N occupancy modes and as
`--independent-orbit-counts`/`--target-adsorbate-counts` in the CLI.

`06 -> 04` additionally accepts final expanded-cell counts per element and ASU
counts per decorator label. Counts are checked after symmetry expansion and
periodic deduplication; an impossible request is never rounded.

## Reference fragments

`ReferenceFragmentSpec` describes an elemental or compound bulk POSCAR, exact
fragment size/composition, bond threshold, anchor and rigid orientation policy.
The extractor builds an element-aware periodic bond graph, enumerates connected
subgraphs, unwraps minimum-image bonds, and deduplicates by labelled pair
distances. Internal coordinates remain unchanged.

Auto orientation aligns the fragment principal plane with the surface. Manual
in-plane angles and a normal flip are optional. Every wallpaper operation acts
on every fragment atom, not only its anchor. A fragment incompatible with the
stabilizer of a special grid point is rejected.

Compound references are preferred for a known mixed-element fragment. Without
one, atomic decorators may be combined and screened with element-aware pair
rules and the adsorbate-only connectivity audit. Separate rigid fragments are
not silently fused into an invented geometry.

## CLI

```bash
surfacekit surface symmetry generate-grid-adsorption \
  --source POSCAR --wallpaper-group p3 \
  --decoration-mode reference_fragment \
  --fragment bulk_P/POSCAR:4:P=4 \
  --independent-orbit-counts all \
  --target-adsorbate-counts 12 \
  --lateral-spacing-mode manual --lateral-spacing 3.0 \
  --preview-only
```

Use `--final-count-by-element P=12` for final composition and
`--asu-count-by-decorator reference:1=1` for decorator-orbit composition.
Outputs include complete VASP workdirs plus `asu_grid_adsorption_summary.json`
and `.csv`; no LSF script is created and no job is submitted.
