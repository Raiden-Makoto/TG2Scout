# Replicate & Time-Extension OpenMM MD — `53_E_3F_Ph` vs `53-(E)` (`2 × 2.0 ns` + Seed 1 `1.0 ns`)

Engine: **OpenMM 8.6.1** (`OpenCL`, `single` precision, `0.9 nm` PME, HMR `3.0 amu`, `4 fs` step, PCA-aligned rectangular TIP3P box, `0.15 M NaCl`, `His335=HIP`). Combines frozen `1.0 ns` Seed 1 runs with fresh independent `2.0 ns` Seed 2 trajectories (`3.0 ns` aggregate per ligand; `53-(E)` and `53` share the identical saturated Cys277 covalent adduct).

| Trajectory | Duration | Pocket Cα med (Å) | RMSD med [IQR] (Å) | 0–1 ns med | 1–2 ns med | % < 2.5 Å | Cβ–S (Å) | TRP241 dir | ASN333 dir | GLN276 H₂O | ΔE_loc MD−dock |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---|
| `9BC2_native_s1` | 1.0 ns | 0.774 | 1.186 [1.109-1.312] | 1.186 | — | 100.0% | 1.762-1.955 | 100% | 100% | 60% | ref |
| `53_E_3F_Ph_s1` | 1.0 ns | 0.615 | 2.216 [2.089-2.335] | 2.216 | — | 96.0% | 1.769-1.960 | 96% | 0% | 45% | ref |
| `53_E_3F_Ph_rep2` | 2.0 ns | 0.696 | 5.519 [5.099-5.814] | 5.445 | 5.554 | 2.5% | 1.750-1.993 | 98% | 0% | 78% | -1.04 [-1.82–-0.63] |
| `53_E_Br_s1` | 1.0 ns | 0.593 | 2.603 [2.329-3.515] | 2.603 | — | 39.0% | 1.756-1.940 | 99% | 36% | 74% | ref |
| `53_E_Br_rep2` | 2.0 ns | 0.659 | 4.629 [1.921-7.632] | 1.921 | 7.635 | 43.0% | 1.750-1.944 | 98% | 32% | 57% | -5.10 [-5.37–-4.68] |

## Replicate consistency takeaway

- **`53_E_3F_Ph` (3.0 ns aggregate):** Seed 1 **`2.216 Å`** (`96% < 2.5 Å`) · Seed 2 **`5.519 Å`** (`0–1 ns: 5.445`, `1–2 ns: 5.554`, `2% < 2.5 Å`) · `TRP241` **`96% / 98%`** · `GLN276-H₂O` **`45% / 78%`**.
- **`53-(E)/53` (3.0 ns aggregate):** Seed 1 **`2.603 Å`** (`39% < 2.5 Å`) · Seed 2 **`4.629 Å`** (`0–1 ns: 1.921`, `1–2 ns: 7.635`, `43% < 2.5 Å`) · `TRP241` **`99% / 98%`** · `GLN276-H₂O` **`74% / 57%`**.

## Limits

- Two independent trajectories (`1.0 ns` + `2.0 ns`) per ligand test short-timescale reproducibility and initial pose retention—not equilibrium free energies (ΔG), `k_inact/K_I`, or long-timescale (>100 ns) conformational switching.
- Within-compound `ΔE_local_min (MD − docked)` compares each ligand strictly against its own docked local minimum.
- Experimental TG2 gluten-deamidation assays remain required to measure potency, kinetics, and selectivity.

## Artifacts

- [replicate_summary.csv](replicate_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_shift.csv](md_strain_shift.csv)
- [md_replicates_53.png](md_replicates_53.png) · [md_replicates_53.pdf](md_replicates_53.pdf) · [md_replicates_53.json](md_replicates_53.json)
