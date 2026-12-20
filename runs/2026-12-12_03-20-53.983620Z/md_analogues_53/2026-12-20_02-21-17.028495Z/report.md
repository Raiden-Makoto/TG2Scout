# Explicit-Solvent OpenMM MD — Top 3 Planar Candidate 53 Analogues (`1 ns × 3`)

Engine: **OpenMM 8.6.1** (`OpenCL`, `single` precision, PME cutoff `0.9 nm`, HMR `3.0 amu`, 4 fs step) · Parameterization: **AmberTools ff14SB + GAFF2/AM1-BCC** (`PY3`, `F3P`, `CN3` with SYBYL `N.1` nitrile typing, `Cys370–Cys371` disulfide, `His335=HIP`, neutral `ACE`/`NME` caps at the 5 chain breaks) · Solvent: **PCA-aligned rectangular TIP3P box, 0.15 M NaCl**. Benchmarked directly against frozen `9BC2_native` and `lead_53_refined` trajectories from `runs/2026-12-12_03-20-53.983620Z/md_stability/2026-12-19_20-35-23.455030Z`.

| System | Source | Pocket Cα med (Å) | Ligand RMSD med [IQR] (Å) | 2nd-half med (Å) | % < 2.0 / 2.5 Å | Cβ–S (Å) | TRP241 dir | ASN333 dir | GLN276 H₂O | ΔE_loc MD−dock med [IQR] |
|---|---|---:|---|---:|---|---|---:|---:|---:|---|
| `9BC2_native` | baseline_md | 0.774 | 1.186 [1.109-1.312] | 1.172 | 100.0% / 100.0% | 1.762-1.955 | 100% | 100% | 60% | ref |
| `lead_53_refined` | baseline_md | 0.593 | 2.603 [2.329-3.515] | 3.524 | 11.0% / 39.0% | 1.756-1.940 | 99% | 36% | 74% | ref |
| `53_E_3pyridyl_NH` | new_md | 1.152 | 6.074 [5.779-6.624] | 6.630 | 0.0% / 0.0% | 1.750-1.921 | 71% | 0% | 82% | -1.79 [-2.16–-1.03] |
| `53_E_3F_Ph` | new_md | 0.615 | 2.216 [2.089-2.335] | 2.237 | 11.0% / 96.0% | 1.769-1.960 | 96% | 0% | 45% | -3.98 [-6.54–-3.52] |
| `53_E_3CN_Ph` | new_md | 0.768 | 4.055 [2.172-4.893] | 4.864 | 17.0% / 36.0% | 1.734-1.983 | 100% | 12% | 79% | -6.17 [-6.51–-3.64] |

## Verdict vs `lead_53_refined` (`2.603 Å`, `TRP241 99%`, `ASN333 36%`, `GLN276-H₂O 74%`)

- **`53_E_3pyridyl_NH`:** median RMSD **6.074 Å** (higher (more drift) than `53`'s `2.603 Å`), `TRP241` **71%**, `ASN333` **0%**, `GLN276` water bridge **82%** (matches/beats `74%`); top direct `TRP241:NE1 -> O01 (71.0%)`, top water bridge `O02 ~ H2O ~ GLN276 (82.0%)`.
- **`53_E_3F_Ph`:** median RMSD **2.216 Å** (lower (tighter) than `53`'s `2.603 Å`), `TRP241` **96%**, `ASN333` **0%**, `GLN276` water bridge **45%** (below `74%`); top direct `TRP241:NE1 -> O03 (96.0%)`, top water bridge `O01 ~ H2O ~ GLN276 (45.0%)`.
- **`53_E_3CN_Ph`:** median RMSD **4.055 Å** (higher (more drift) than `53`'s `2.603 Å`), `TRP241` **100%**, `ASN333` **12%**, `GLN276` water bridge **79%** (matches/beats `74%`); top direct `TRP241:NE1 -> O03 (100.0%)`, top water bridge `O01 ~ H2O ~ GLN276 (79.0%)`.

## Limits

- Single 1 ns trajectory per analogue tests short-timescale hydration, local water bridging, and initial pose drift—not equilibrium binding free energies (ΔG), k_inact/K_I, or long-timescale (>100 ns) conformational switching.
- Within-compound `ΔE_local_min (MD − docked)` compares each molecule strictly against its own docked local minimum (never subtracted across different analogues).
- The 5 missing crystal loops are neutral-capped with gentle `1.0 kcal/mol/Å²` break-flanking Cα restraints rather than fabricated.

## Artifacts

- [md_analogues_summary.csv](md_analogues_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_shift.csv](md_strain_shift.csv)
- [md_analogues_53.png](md_analogues_53.png) · [md_analogues_53.pdf](md_analogues_53.pdf) · [md_analogues_53.json](md_analogues_53.json)
