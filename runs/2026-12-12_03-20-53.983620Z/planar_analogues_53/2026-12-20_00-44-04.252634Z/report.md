# Planar Warhead Analogues of Candidate 53 (`(Z)`-Br-cinnamamide)

Stage 1: **xtb version 6.7.1 (edcfbbe) compiled by 'runner@sat12-gn217-0cbadaec-b866-44ae-a866-732403219ae3-6E01A8DFFD18.local' on 2026-06-10** (`GFN2-xTB / ALPB(water)`, `opt normal`, `n<=5` conformers, `--vfukui`) · Stage 2/3: **AutoDock-GPU (`Apple M3 Pro`)** covalent docking into `9BC2` (`3 seeds × 50 runs`, native gate **`3/3`** ≤ 2.0 Å). All 8 new adducts match `53` stereo_01's 3D β-carbon steric face (`(S)` for aryl/heteroaryl; **`(R)`** CIP label for `53_E_crotonamide` because `-CH₃` has lower CIP priority than `-CH₂C(=O)`). Note: `53_Z_Br_parent` and `53_E_Br_isomer` yield the **identical saturated covalent adduct** and therefore share `53_refined_control` in docking.

## Integrated ranking (QM planarity/reactivity + developability + 9BC2 docking)

| Analogue | CIP | Twist (°) | ΔE_enolate (kcal/mol) | f⁺(β) | MW / cLogP / TPSA | QED / SA | Clean top1 | 9BC2 med (kcal/mol) | Core RMSD (Å) | Obs. H-bonds | His335 ≤4Å | MMFF loc pen |
|---|---|---:|---:|---:|---|---|---|---:|---:|---|---|---:|
| `53_E_3pyridyl` | S | 11.9 | -7.01 | 0.0530 | 465 / 2.83 / 73.8 | 0.607 / 3.82 | 3/3 | -14.65 | 13.305 | CYS277:N | 3/3 | 62.55 |
| `53_E_3F_Ph_NH` | S | 0.1 | -5.33 | 0.0550 | 454 / 2.84 / 69.7 | 0.697 / 3.67 | 3/3 | -14.16 | 13.425 | CYS277:N;TRP241:NE1 | 3/3 | 43.36 |
| `53_E_Br_isomer` | S | 5.3 | -9.04 | 0.0530 | 543 / 4.20 / 60.9 | 0.507 / 3.80 | 3/3 | -14.15 | 0.224 | none | 3/3 | 13.08 |
| `53_Z_Br_parent` | S | 50.6 | -8.58 | 0.0500 | 543 / 4.20 / 60.9 | 0.507 / 3.80 | 3/3 | -14.15 | 0.224 | none | 3/3 | 13.08 |
| `53_E_3CN_Ph` | S | 17.2 | -5.76 | 0.0410 | 489 / 3.31 / 84.7 | 0.575 / 3.87 | 3/3 | -13.95 | 0.254 | none | 3/3 | 18.48 |
| `53_E_Ph` | S | 14.0 | -3.67 | 0.0590 | 464 / 3.44 / 60.9 | 0.608 / 3.68 | 3/3 | -13.23 | 2.676 | none | 3/3 | 30.16 |
| `53_E_4pyridyl` | S | 1.0 | -7.60 | 0.0510 | 465 / 2.83 / 73.8 | 0.607 / 3.83 | 3/3 | -13.04 | 1.204 | none | 3/3 | 29.57 |
| `53_E_3F_Ph` | S | 0.1 | -7.11 | 0.0540 | 482 / 3.58 / 60.9 | 0.584 / 3.77 | 3/3 | -12.92 | 2.156 | ASN333:ND2 | 3/3 | 16.56 |
| `53_E_3pyridyl_NH` | S | 6.3 | -8.09 | 0.0550 | 437 / 2.10 / 82.6 | 0.717 / 3.72 | 3/3 | -12.79 | 1.300 | ASN333:OD1 | 3/3 | 22.46 |
| `53_E_crotonamide` | R | 13.1 | -6.32 | 0.1000 | 402 / 2.30 / 60.9 | 0.664 / 3.82 | 3/3 | -11.65 | 13.025 | CYS277:N;TRP241:NE1 | 3/3 | 47.03 |

## Reference benchmarks (frozen GFN2-xTB run)

- **ChEMBL active acrylamides (n=3):** ΔE_enolate **-11.87** to **-11.05 kcal/mol**, f⁺(β) **0.0670–0.0690**.
- **9BC2 native `(E)`-enoate amide:** ΔE_enolate **-3.14 kcal/mol**, f⁺(β) **0.1140**.
- **PAINS / non-warhead Brenk alerts:** `0` PAINS and `0` non-warhead Brenk alerts across all 10 analogues.

## Limits

- Single `9BC2` baseline rigid receptor (`3 seeds × 50 runs`) screens initial pose hypotheses; top planar analogues still require Glu329/His335 sensitivity, full explicit-solvent MD, and biochemical TG2 deamidation assays.
- Local MMFF94 relaxation penalty (`hydrogens_only − two_cap_atoms_fixed`) measures internal relaxation within each molecule and is never subtracted across different compounds or added to docking scores.
- `ΔE_enolate` and `f⁺(β)` are thermodynamic/electronic proxies on truncated models, not experimental `k_inact/K_I`.

## Artifacts

- [analogue_summary.csv](analogue_summary.csv) · [qm_warhead_panel.csv](qm_warhead_panel.csv) · [docking_winners.csv](docking_winners.csv)
- [planar_analogues_53.png](planar_analogues_53.png) · [planar_analogues_53.pdf](planar_analogues_53.pdf) · [planar_analogues_53.json](planar_analogues_53.json)
