# ASU adsorption chemistry constraints (v0.1.40)

## Why the old structures passed

The previous generator compared every adsorbate pair with the single value
`min_ads_ads_dist` (normally 1.2 Å). `lateral_spacing` only selected candidate
seed orbits; it was not a chemical-distance constraint. Consequently, a full
p6mm orbit could contain 1.4696 Å P-P or Au-Au images and still pass. The
problem occurred inside complete symmetry orbits as well as between orbits.

The 12 existing candidates below
`D:\work\xyz\input_cell_metric\group_p6mm\decorations\physical_snap_grid`
were audited read-only. All 12 contain a 1.4696 Å P-P and/or Au-Au contact and
are rejected by the new defaults. The machine-readable audit is released as
`releases/p_au_legacy_12_audit_v0.1.40.json`.

## New decision layers

1. `lateral_spacing` controls candidate density only.
2. Every complete orbit is checked with a three-dimensional periodic minimum
   image before entering the combination search.
3. Every pair of chosen orbits is checked during the search.
4. The complete decoration is independently checked immediately before POSCAR
   output.
5. A bond graph is formed only from distances inside pair-specific bond
   windows. Far-away, non-bonded pairs have no upper-distance rejection.

`distance_policy=element_aware` uses a hard minimum of
`max(min_ads_ads_dist, 0.80 * covalent-radius sum)` unless a higher-priority
source supplies the pair rule. Resolution order is: explicit pair override,
reference POSCAR, chemistry profile, covalent-radius fallback.
`distance_policy=legacy_global` reproduces the old shared cutoff.

The `p_au_au111` profile is deliberately broad. It supports pure-P and mixed
P-Au adlayers and records P-P, P-Au and Au-Au targets. Its P-Au target is
2.33 Å. It is a generation and ranking prior, not a declaration that an
unrelaxed candidate is a ground state.

Topology policies are:

- `off`: hard short-contact rejection only.
- `guided`: retain unknown topology, record graph/coordination/connectivity and
  use its score in ranking. This is the menu default for P/Au searches.
- `strict`: additionally reject candidates that violate the selected profile's
  coordination or connected-network constraints.

The graph contains adsorbate atoms only. Substrate Au is excluded, while an Au
atom deliberately added to the adlayer remains an adsorbate graph node.

## CLI examples

```text
surfacekit surface symmetry generate-adsorption ... \
  --adsorbate-elements "P Au" --distance-policy element_aware \
  --chemistry-profile p_au_au111 --topology-policy guided
```

Override a pair and use a relaxed reference:

```text
surfacekit surface symmetry generate-adsorption ... \
  --pair-distance P-Au=1.95:2.33:1.98:2.68 \
  --pair-reference-poscar path/to/POSCAR
```

Audit existing candidate directories without modifying them:

```text
python scripts/audit_adsorbate_pair_distances.py PATH \
  --chemistry-profile p_au_au111 --output audit.json
```

Generated summary JSON/CSV and each `case_info.json` record the resolved rules,
actual minimum for every present pair, bond graph, coordination constraints,
connectivity, topology score and the three conflict-layer flags. Rejection
records include pair, atom IDs, actual distance, threshold and rule source.

## Scientific workflow boundary

The generator enumerates symmetry-consistent, chemically non-colliding
hypotheses. Reliable structure identification still requires relaxation,
formation energy versus chemical potential, and comparison of simulated and
experimental images. v0.1.40 does not automatically run DFT, menu 08/09, or STM
simulation.
