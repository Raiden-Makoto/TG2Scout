# TG2Scout Deliverable #2 — Integrated Portfolio Package (`deliverable_02`)

Reproducible, hash-verified portfolio checkpoint uniting all post-Deliverable #1 evidence in **separate columns** (no composite scores; zero new docking, QM, or MD performed). **Deliverable #1 (`runs/active_deliverable.json` / `portfolio_candidates`) remains frozen and untouched.**

## Updated portfolio ranking (5 lead rows across Priorities 1–3 + 2 MD-evaluated backups)

| Priority | Entry (idx) | Origin | Parent ChEMBL (Ki) | Twist (°) | ΔE_eno | MW / cLogP / TPSA | QED / SA | Glu329 top-1 | His335 top-1 | MD RMSD med (2nd-half, %<2.5Å) | TRP241 / GLN276-H₂O |
|---:|---|---|---|---:|---:|---|---|---|---|---|---|
| 1 | `53_E_3F_Ph` | `rational_planar_analogue` | CHEMBL6160356 (19000 nM) | 0.1 | -7.11 | 482 / 3.58 / 60.9 | 0.584 / 3.77 | 5/5 / 5/5 / 5/5 | 5/5 / 5/5 / 5/5 | 2.216 Å (2.237, 96%) | 96% / 45% |
| 2 | `53_E_Br_isomer` | `rational_isomer_flip` | CHEMBL6160356 (19000 nM) | 5.3 | -9.04 | 543 / 4.20 / 60.9 | 0.507 / 3.80 | 5/5 / 5/5 / 5/5 | 5/5 / 5/5 / 5/5 | 2.603 Å (3.524, 39%) | 99% / 74% |
| 2 | `candidate_053_site_01_stereo_01` (idx 53) | `mol2mol_generated` | CHEMBL6160356 (19000 nM) | 50.6 | -8.58 | 543 / 4.20 / 60.9 | 0.507 / 3.80 | 5/5 / 5/5 / 5/5 | 5/5 / 5/5 / 5/5 | 2.603 Å (3.524, 39%) | 99% / 74% |
| 3 | `candidate_006_site_01_stereo_01` (idx 6) | `mol2mol_generated` | CHEMBL6149222 (112000 nM) | 0.4 | -7.12 | 428 / 2.74 / 69.7 | 0.702 / 4.45 | 5/5 / 5/5 / 4/5 | 5/5 / 5/5 / 5/5 | 5.376 Å (6.225, 21%) | 72% / 7% |
| 3 | `candidate_006_site_01_stereo_01` (idx 39) | `mol2mol_generated` | CHEMBL6149222 (112000 nM) | 2.7 | -8.93 | 428 / 2.74 / 69.7 | 0.702 / 4.45 | 5/5 / 5/5 / 4/5 | 5/5 / 5/5 / 5/5 | 5.376 Å (6.225, 21%) | 72% / 7% |
| backup | `53_E_3CN_Ph` | `rational_planar_analogue` | CHEMBL6160356 (19000 nM) | 17.2 | -5.76 | 489 / 3.31 / 84.7 | 0.575 / 3.87 | pending | pending | 4.055 Å (4.864, 36%) | 100% / 79% |
| backup | `53_E_3pyridyl_NH` | `rational_planar_analogue` | CHEMBL6160356 (19000 nM) | 6.3 | -8.09 | 437 / 2.10 / 82.6 | 0.717 / 3.72 | pending | pending | 6.074 Å (6.630, 0%) | 71% / 82% |

## Provenance & decision highlights

- **Priority 1 — `53_E_3F_Ph` (`rational_planar_analogue`):** designed after `53` MD & QM showed a twisted `(Z)`-Br-cinnamamide. Achieves **full evidence parity** (`Glu329 5/5 / 5/5 / 5/5`, `His335 5/5 / 5/5 / 5/5`, `ASN333:ND2` `25/25`, `0` rebuilt exceptions), dead-flat **`0.1°` conjugation**, **`−61 Da` / `−0.62 cLogP`** vs `53`, and the **tightest explicit-solvent MD pose (`2.216 Å`, `96% < 2.5 Å`, `−3.98 kcal/mol` strain drop)**. Exported: [docked SDF](poses/priority1_53_E_3F_Ph_baseline_leader.sdf) · [MD final PDB](poses/priority1_53_E_3F_Ph_md_final_dry.pdb).
- **Priority 2 — `53_E_Br_isomer` (`rational_isomer_flip`) & `candidate_053_site_01_stereo_01` (`mol2mol_generated`, idx 53):** share the identical saturated covalent adduct (`Glu329` `5/5`, `His335` `5/5`, `MD 2.603 Å`, `TRP241 99%`, `ASN333 36%`, `GLN276-H₂O 74%`). The `(E)` isomer restores planar conjugation (`5.3°` vs `50.6°`). Exported: [docked SDF](poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf) · [MD final PDB](poses/priority2_53_md_final_dry.pdb).
- **Priority 3 — `candidate_006_site_01_stereo_01` (`mol2mol_generated`, idx 6 & 39 alias):** demoted from Deliverable #1 Priority 1 because explicit-solvent MD drifted at `0.22 ns` to **`5.376 Å`** (`6.225 Å` 2nd-half, losing direct `GLN276`, `7%` water-bridged) and carried one `mp0` Glu329 seed 5101 exception. Note: `cand_039` has an unspecified alkene (`(Z)` QM row `2.7°`, `−8.93`). Exported: [docked SDF](poses/priority3_6_39_stereo01_core02_refined_baseline_leader.sdf) · [MD final PDB](poses/priority3_6_39_md_final_dry.pdb).
- **Backups (`53_E_3CN_Ph`, `53_E_3pyridyl_NH`):** evaluated by QM, developability, 3-seed docking, and `1 ns` MD (`4.055 Å` / `100% TRP241` / `79% GLN276-H₂O` and `6.074 Å` / `82% GLN276-H₂O`); full Glu329/His335 sensitivity pending.
- **Safety flags:** `0` PAINS and `0` non-warhead Brenk alerts across all 7 portfolio rows; all sit below TPSA `120–131.6 Å²` (Egan GI-absorbable).

## Query in DuckDB

```sql
SELECT priority, entry_id, candidate_index, origin, parent_molecule_chembl_id,
       generation_nll, warhead_twist_deg, delta_E_enolate_kcal_mol,
       glu329_clean_top1, his335_clean_top1, md_ligand_rmsd_med_A, md_pct_lt_2p5A
FROM portfolio_candidates_v2
ORDER BY priority NULLS LAST, md_ligand_rmsd_med_A;
```

## Limits

- **Provenance distinction:** `53_E_3F_Ph`, `53_E_Br_isomer`, `53_E_3CN_Ph`, and `53_E_3pyridyl_NH` are **rational follow-up analogues**, not raw outputs of the initial Mol2Mol run (`mol2mol_generated`).
- **Computational proxies only:** `ΔE_enolate`, `1 ns` single-trajectory OpenMM MD, and rigid-receptor docking do not measure equilibrium ΔG, `k_inact/K_I`, off-target selectivity, or celiac disease efficacy. Biochemical TG2 gluten-deamidation assays are required next.
- **Non-comparability:** MMFF94 strain metrics are strictly within-molecule and never subtracted across different compounds.

## Package files & upstream reports

- Package: [deliverable_02_candidates.csv](deliverable_02_candidates.csv) · [deliverable_02_leads.csv](deliverable_02_leads.csv) · [deliverable_02_leads.smi](deliverable_02_leads.smi) · [deliverable_02_summary.png](deliverable_02_summary.png) · [deliverable_02_summary.pdf](deliverable_02_summary.pdf) · [deliverable_02.json](deliverable_02.json)
- Upstream: [Deliverable #1](../../deliverable/2026-12-19_04-41-20.061137Z/report.md) · [Reactivity & developability](../../reactivity_developability/2026-12-19_17-56-49.696448Z/report.md) · [Baseline MD](../../md_stability/2026-12-19_20-35-23.455030Z/report.md) · [Planar analogues 53](../../planar_analogues_53/2026-12-20_00-44-04.252634Z/report.md) · [Analogue MD](../../md_analogues_53/2026-12-20_02-21-17.028495Z/report.md) · [53_E_3F_Ph sensitivity](../../sensitivity_53_E_3F_Ph/2026-12-20_18-39-37.608440Z/report.md)
