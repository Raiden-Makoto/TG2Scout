# Explicit-Solvent OpenMM MD Stress-Test (`1 ns × 3`)

Engine: **OpenMM 8.6.1** (`OpenCL`, `single` precision, PME cutoff `0.9 nm`, HMR `3.0 amu`, 4 fs step) · Parameterization: **AmberTools ff14SB + GAFF2/AM1-BCC** (`C9B`, `C06`, `C53` covalent Cys277 adducts, `Cys370–Cys371` disulfide, `His335=HIP`, neutral `ACE`/`NME` caps at the 5 chain breaks) · Solvent: **PCA-aligned rectangular TIP3P box, 0.15 M NaCl**. RMSDs are measured against the docked starting pose after `pocket-Cα` alignment with periodic unwrapping; residue numbers match `9BC2` crystal numbering.

| System | ns/day | Pocket Cα RMSD med (Å) | Ligand RMSD med [IQR] (Å) | 2nd-half med (Å) | % < 2.0 / 2.5 Å | Cβ–S range (Å) | Top direct H-bond | Top water bridge |
|---|---:|---:|---|---:|---|---|---|---|
| `9BC2_native` | 66.6 | 0.774 | 1.186 [1.109-1.312] | 1.172 | 100.0% / 100.0% | 1.762-1.955 | TRP241:NE1 -> O04 (100.0%) | O03 ~ H2O ~ GLN276 (60.0%) |
| `lead_6_39_refined` | 66.6 | 0.867 | 5.376 [4.254-6.237] | 6.225 | 5.0% / 21.0% | 1.758-1.968 | TRP241:NE1 -> O01 (72.0%) | N01 ~ H2O ~ PHE334 (50.0%) |
| `lead_53_refined` | 67.0 | 0.593 | 2.603 [2.329-3.515] | 3.524 | 11.0% / 39.0% | 1.756-1.940 | TRP241:NE1 -> O03 (99.0%) | O01 ~ H2O ~ GLN276 (74.0%) |

## Post-MD MMFF94 conformational strain (25 frames from 0.5–1 ns)

Panel C compares the **thermal-stripped MD local-min excess** (`two_cap_atoms_fixed − ref_e`, removing 300 K thermal `Bond+Angle` jitter and GAFF2/MMFF94 equilibrium bond mismatch while preserving the MD basin) against the 0 K post-docking H-only baseline and frozen docking local-min excess. Raw 300 K fixed-heavy-atom H-only penalties are reported separately for full transparency.

| Lead | Post-docking H-only (kcal/mol) | Frozen dock local-min (kcal/mol) | MD local-min excess med [IQR] | Raw 300 K H-only med [IQR] | Relax RMSD med (Å) | Amide max dev med (°) |
|---|---:|---:|---|---|---:|---:|
| `lead_6_39_refined` | 15.45 | 0.00 | 0.42 [0.30–1.28] | 45.25 [43.32–49.19] | 3.625 | 37.2 |
| `lead_53_refined` | 20.24 | 7.46 | 2.08 [0.92–2.70] | 49.99 [46.61–53.33] | 6.919 | 58.4 |

## Limits

- Single 1 ns trajectory per complex tests short-timescale solvated relaxation, local water bridging, and initial pose drift—it does not establish equilibrium binding free energies (ΔG), k_inact/K_I, or long-timescale (>100 ns) conformational switching.
- Separate product-specific MMFF94 references (`34.98` vs `88.06 kcal/mol`) are never subtracted across compounds.
- The 5 missing crystal loops are neutral-capped with gentle `1.0 kcal/mol/Å²` break-flanking Cα restraints rather than fabricated.

## Artifacts

- [md_summary.csv](md_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_relief.csv](md_strain_relief.csv)
- [md_stability.png](md_stability.png) · [md_stability.pdf](md_stability.pdf) · [md_stability.json](md_stability.json)
