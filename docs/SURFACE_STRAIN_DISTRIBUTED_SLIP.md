# Historical: removed strain-distributed workflow (v0.1.51)

**Removed in v0.1.56.** This page is historical, not current usage instructions.
The old menu, Python implementation and `surface strain-slip` command have been
removed. Original 04→06 is now 04→05; see `SURFACE_MENU_V056.md` and
`SURFACE_C3_TRIANGLE_CONTRACTION.md`. Historical ZIPs and user outputs remain intact.

`04 Surface Slab Workflow → 05` generates top-layer-only registry-slip relaxation
seeds. The cell and every second/deeper-layer coordinate remain fixed. These are
geometry-screened starting structures, not stable reconstructions or ground states.

## v0.1.51 shape-preserving periodic default

For a triangle patch the default is `shape_preserving_periodic`. It first
builds the complete target-registry triangle, then applies one scale to its
strict interior and a bounded, common adjustment to the outermost row. The
near-interface unshifted rows target the same scale; remote rows compensate
smoothly for the fixed periodic cell. Auto mode tests core bond ratios
`0.98, 0.96, 0.94, 0.92, 0.90` (least contraction first) and targets a
cross-domain separation of `1.10 dNN`. The original 0.75 dNN short-contact
and 1.30 dNN final-connection gates are unchanged.

The additional hard audit requires complete triangular rows, straight C3
edges, one active seam row, nearly common core and near-outside bond ratios,
and no second far-field crack. Only if conserved trials all fail may complete
three-corner C3 vacancy orbits be tried; nothing is inserted into the seam.
The actual registry deviation caused by contraction is reported. A small
cell or incompatible constraints produce marked diagnostic POSCAR/CIF/XYZ
without INCAR/KPOINTS/POTCAR; such output is **not** a VASP-ready candidate.
The previous `boundary_tapered` mode remains available explicitly.

## v0.1.50 top-layer C3 boundary-tapered mode

For a closed triangle, the strict C3 rotation center is inside the triangle.
The input `center_atom` is a location hint: the program tests atom and hollow
centers against the original and target registries, then builds an exact
`n(n+1)/2` target-site triangle and matches full C3 source orbits to its sites.
The final top-layer atoms, including the outside domain, must obey one global
C3 rotation. No symmetry is demanded of the second or deeper layers, which
stay at their input coordinates in the geometry seed.

The default `boundary_tapered` mode varies only C3-related top-layer triplets
near the interface. It permits old cross-interface neighbours to reconnect;
acceptance uses the transformed periodic neighbour graph, 0.75 dNN minimum
contact, 1.30 dNN maximum boundary connection, coordination, void and
second-layer support checks. Straightness and old pairing are diagnostics, not
the sole acceptance test. Optional atom-count changes touch complete C3
triplets near the three corners only (nine edited atoms at most). A failed
provisional output is marked `DIAGNOSTIC_FAILED.txt` and has no INCAR, KPOINTS
or POTCAR. Every accepted candidate gets a complete VASP input directory.

The explicit `whole_region_homothety` and `paired_local` modes retain their
older results. Geometry screening does not establish energetic stability;
relaxation and energy comparisons remain necessary.

## v0.1.49 whole-region C3 contraction

Strict-C3 triangular patches now default to `c3_contraction_mode="whole_region_homothety"`.
The shifted and unshifted top-layer domains use separate C3-fixed centres and
independently optimized uniform in-plane scales (up to 8% by default, 12% by
explicit advanced request). The nearest complete three-atom C3 orbit in each
domain stays fixed; no single off-axis atom is falsely treated as a C3 centre.
The registry displacement starts as a binary domain field rather than a graded
field across all rows. Extra lateral freedom is restricted to paired edges and
the periodic compensation seam. A separate hard audit reports every interior
core bond ratio; paired edge rows, anchor bonds, C3-sector seams and periodic
compensation bonds are counted explicitly and still obey the existing geometry
gates. `paired_local` retains the v0.1.48 fit for comparison.

With a fixed supercell, deep layers and source atom count, literally every
periodic top-layer bond cannot shorten. The branch seam is reported, never
silently treated as a normally contracted core. Failed hard gates remain
provisional at most; no accepted geometry is promised for every input.

## v0.1.48 flexible interface search

The established paired-row fit is evaluated first; if strict geometry still
fails, a wider C3-covariant outer-band fit is tried and retained only when
its independently measured bond, pairing, and local-contraction defects
improve. Both shifted and unshifted contraction are audited in the two
near-interface bands, not inferred from the anchored far-field average.

Complete C3 three-atom additions are searched only in genuine gaps near the
three triangle vertices. Each proposed site must have shifted and unshifted
support without short contacts. Deletions and equal-number exchanges stay in
the same vertex zones; edge middles are never edited. If no physical gap
passes screening, the preview reports zero feasible addition orbits.
Top-layer-only C3 buckling is now the automatic last fallback; `off` disables
it. Final hard gates, cell, and second/deeper-layer coordinates are unchanged.

## v0.1.47 geometry search and progress

The paired-row fit now penalizes periodic short contacts and all required
original nearest-neighbour edges, including cross-domain edges. Only deliberately
open cross-interface corridors retain the documented long-edge exemption. Final
acceptance always uses the independent full-structure audit.

Corner-vacancy recovery searches bounded, deterministic combinations of complete
C3 orbits at each Delta N instead of only deletion prefixes. Progress totals
include those recovery trials, with conserved/composition/buckling phase timings.
The preview reports signed distance-to-gate margins and distinguishes bounded
search exhaustion from optimizer failure.
Written ensembles also include `surface_strain_slip_attempts.csv` with each
composition/buckling attempt and its failure reason.

An explicit `top_layer_buckling="fallback"` option runs only if no planar
candidate passes. It jointly adjusts C3-covariant lateral positions and bounded
top-layer z positions (`buckling_max_height_ratio=0.15` by default, meaning
`|dz| <= 0.15 dNN`). The second and deeper layers and the cell remain fixed.
Every result is re-audited against the original structure. The default is now
`auto`; it cannot make a failed seed accepted by changing the hard gates.

## Default C3 junction-contraction geometry

Triangle patches use a strict three-direction C3 star and require a complete-structure
120-degree mapping residual no larger than `1e-6 A`. The default
`c3_recovery_geometry="junction_contraction"` keeps every surviving source atom and
never inserts an entire transition/connector row. The shifted and unshifted sides are optimized
together. The default now identifies the three exact source-lattice edge rows
and jointly fits both regions, every interior triangle row and their opposed
edge pairs with C3-covariant corrections. A size-n triangle has n atoms on each
inner edge and n+1 in the
adjacent outer row: n pairs are identified by lattice coordinates and the
remaining outer atom is a corner continuation. Signed mean and RMS strains,
scale, maximum correction, line deviations, pair offsets and gap ranges are audited.
Hard tolerances relative to source dNN are: edge straightness 0.03, interior-row
straightness 0.05, row spacing deviation 0.08, tangential pair offset 0.10,
pair-gap spread 0.12, and pair-gap range 0.75–1.35. These are geometric
screening limits for initial structures, not optimized bond lengths.

The three triangle vertices define C3-related junction zones. One nearest-neighbour
shell is eligible by default (`c3_junction_shell_rows=1`). If a conserved structure
does not pass, complete three-atom C3 orbits in those zones may be deleted, in the
order `Delta N = -3, -6, ...`; screened corner gaps may also host +3 additions
or equal-number exchanges. Every survivor is then re-optimized. The edge middle is
protected from additions and deletions. A deliberately open edge-middle corridor is
not treated as a missing chemical bond. Only cross-interface long edges can be
exempted; within-domain bonds, short contacts, oversized voids, incomplete or
non-straight rows, and poor opposing-site alignment remain hard failures.
Symmetric inner-corner deletion is recorded as a chamfered triangle, never as
the original complete n-row triangle. Outer-junction vacancies are labelled
separately.

The v0.1.44 discrete seam reconstruction remains available only as
`c3_recovery_geometry="legacy_seam_rebuild"`. It may replace many source atoms and add
cross-boundary connectors, so its candidates are explicitly labelled as discrete seam
reconstructions rather than continuous contractions.

## Accepted, provisional, and rejected

- `accepted`: passes contact, non-exempt edge, coordination/support, fixed-layer,
  C3, three straight-row and opposing-pair gates.
- `provisional`: preserves C3, mapping, fixed layers, and overlap safety, but still needs top-layer relaxation.
- `rejected`: fails a non-negotiable invariant or overlap check.

The ordinary bond window remains `0.75–1.30 dNN` within domains. Unbonded
cross-interface pairs have separate collision, gap-uniformity and alignment checks.
Provisional output is
opt-in and never silently receives a production VASP package.

## API and CLI

```python
ensemble = surface_strain_distributed_candidates(
    structure,
    shape="triangle", center_atom=123, size=8, orientation=1,
    c3_composition_policy="auto",
    c3_recovery_geometry="junction_contraction",
    c3_junction_shell_rows=1,
    c3_delta_n_range=(-12, 0),       # optional
    top_layer_buckling="auto",       # default; "off" disables
    buckling_max_height_ratio=0.15,
)
```

```bash
surfacekit surface strain-slip --poscar POSCAR \
  --shape triangle --center-atom 123 --size 8 --orientation 1 \
  --c3-composition-policy auto \
  --c3-recovery-geometry junction_contraction \
  --c3-junction-shell-rows 1 \
  --top-layer-buckling auto --buckling-max-height-ratio 0.15
```

Use `--c3-recovery-geometry legacy_seam_rebuild` together with the existing
`--c3-edit-modes` and composition limits only when the older discrete reconstruction
is intentionally required. JSON/CSV record the junction zones, protected edge middle,
actual strain, per-side row/pair audits, source mapping, edits and C3 residual.
No `vasp.lsf` is created and no
job is submitted.

Dedicated Au(111) 23-on-22 or general `(m+1)-on-m` cell reconstruction remains outside
this workflow; no mode adds cell strain or deeper-layer reconstruction physics.
