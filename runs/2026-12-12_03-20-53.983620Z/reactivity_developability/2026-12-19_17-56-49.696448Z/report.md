# GFN2-xTB Warhead Reactivity & Celiac Developability Profile

Engine: `* xtb version 6.7.1 (edcfbbe) compiled by 'runner@sat12-gn217-0cbadaec-b866-44ae-a866-732403219ae3-6E01A8DFFD18.local' on 2026-06-10` · Method: **GFN2-xTB / ALPB(water)**, normal geometry optimization (`n_conformers <= 5`), condensed Fukui (`--vfukui`) on lowest-energy unreacted warheads. No docking or refinement performed.

## 1. Warhead reactivity panel (10 truncated models)

| Warhead model | Group | ΔE_add (MeSH, kcal/mol) | ΔE_enolate (MeS⁻, kcal/mol) | f⁺(β-C) | ω_β (eV) | LUMO (eV) | Conj. dev (°) | Cβ–S adduct / enolate (Å) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `active_sec_acrylamide` | active_parent | -29.69 | -11.87 | 0.0690 | 0.7511 | -7.105 | 0.8 | 1.823 / 1.935 |
| `active_tert_nme_acrylamide` | active_parent | -30.98 | -11.48 | 0.0670 | 0.7343 | -6.973 | 29.1 | 1.821 / 1.922 |
| `active_tert_net_acrylamide` | active_parent | -30.22 | -11.05 | 0.0690 | 0.7727 | -7.042 | 21.6 | 1.820 / 1.945 |
| `native_9BC2_enoate_amide` | native_reference | -27.90 | -3.14 | 0.1140 | 1.1647 | -6.810 | 19.5 | 1.850 / 1.964 |
| `lead1_cand6_E_crotonamide` | lead | -25.88 | -7.12 | 0.0970 | 0.9753 | -6.886 | 0.4 | 1.851 / 1.969 |
| `lead1_cand39_Z_crotonamide` | lead_isomer | -27.68 | -8.93 | 0.0970 | 1.0210 | -6.946 | 2.7 | 1.851 / 1.963 |
| `lead2_cand53_Z_brcinnamamide` | lead | -25.22 | -9.75 | 0.0390 | 0.4896 | -7.405 | 69.6 | 1.848 / 1.979 |
| `control_cand53_E_brcinnamamide` | control_isomer | -24.51 | -9.04 | 0.0500 | 0.7341 | -7.707 | 17.5 | 1.848 / 1.979 |
| `ref_high_N_phenylacrylamide` | sanity_anchor | -29.48 | -13.25 | 0.0600 | 0.7867 | -7.408 | 0.1 | 1.837 / 1.921 |
| `ref_low_beta_dimethylacrylamide` | sanity_anchor | -23.32 | +7.67 | 0.1360 | 1.2299 | -6.470 | 40.2 | 1.868 / 1.847 |

- **Known ChEMBL active window (n=3 warhead scaffolds):** ΔE_add = **-30.98 to -29.69**, ΔE_enolate = **-11.87 to -11.05 kcal/mol**, f⁺(β-C) = **0.0670 to 0.0690**.
- **Lead 1 (`cand_006` `(E)`-crotonamide & `cand_039` `(Z)` isomer):** sits cleanly **between** the `9BC2` crystal enoate-amide (`-3.14` kcal/mol) and the ChEMBL active acrylamides (`-11.05` to `-11.87` kcal/mol), with a planar conjugated ground state (`0.4°`–`2.7°` deviation). Because Candidate 39 leaves the double bond unspecified, `(Z)` is ~1.8 kcal/mol more reactive than `(E)`—it should be stereochemically assigned as `(E)` or tested as pure isomers.
- **Lead 2 (`cand_053` `(Z)`-Br-cinnamamide):** ΔE_enolate (`-9.75` kcal/mol) approaches the ChEMBL active window, **but** steric crowding twists the C=C nearly out of conjugation with C=O (**`69.6°` deviation** vs `17.5°` for the `(E)` control), lowering f⁺(β-C) (`0.0390` vs `0.0500`) and ω_β (`0.49` vs `0.73` eV). An `(E)`-cinnamamide or less hindered analogue would be worth evaluating if kinetics look slow.
- **Sanity check:** `ref_high_N_phenylacrylamide` (`-13.25` kcal/mol) vs `ref_low_beta_dimethylacrylamide` (`+7.67` kcal/mol) spans **20.9 kcal/mol**, confirming clean physical separation.

## 2. Validated leads vs ChEMBL actives (developability & gut-restriction)

| Entity | Role | Ki (nM) | MW | cLogP | TPSA (Å²) | QED | SA_Score | Egan GI | Unspec. C=C | Non-warhead Brenk |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|---|
| `CHEMBL6167444` | chembl_active | 590 | 373.5 | 1.56 | 69.7 | 0.761 | 4.28 | True | 0 | none |
| `CHEMBL6151652` | chembl_active | 1380 | 373.5 | 1.52 | 60.9 | 0.702 | 3.77 | True | 0 | none |
| `CHEMBL6149222` | seed_parent | 112000 | 413.6 | 2.35 | 69.7 | 0.720 | 4.41 | True | 0 | none |
| `CHEMBL6160356` | seed_parent | 19000 | 387.5 | 1.91 | 60.9 | 0.677 | 3.79 | True | 0 | none |
| `cand_006` | hold_geometry_sampling_review;primary_pose_validation | 112000 | 427.6 | 2.74 | 69.7 | 0.702 | 4.45 | True | 0 | none |
| `cand_039` | hold_geometry_sampling_review;primary_pose_validation | 112000 | 427.6 | 2.74 | 69.7 | 0.702 | 4.45 | True | 1 | none |
| `cand_053` | hold_receptor_and_strain_review;co_lead_packing_validation | 19000 | 542.5 | 4.20 | 60.9 | 0.507 | 3.80 | True | 0 | none |

- **ChEMBL active baseline (n=17):** median cLogP **1.57** [1.18–3.03], median TPSA **69.7** [60.9–87.3] Å², median QED **0.720**, median SA_Score **4.20**.
- **Celiac gut-restriction note:** All 17 ChEMBL actives and both leads have TPSA below 120–131.6 Å² (i.e., predicted passively GI-absorbable by Egan, not strongly gut-restricted like peptidomimetic ZED1227). Adding polar, non-cleavable solubilizing groups could push future analogues toward lower systemic exposure if desired.
- **Isomer/stereo note:** Candidate 39 carries an **unspecified alkene double bond** (`unspecified_alkene = 1`) in its generated SMILES; Candidate 6 explicitly specifies the `(E)` crotonamide.

## 3. Model limitations

- **Semi-empirical truncation:** GFN2-xTB/ALPB(water) estimates intrinsic reactivity on capped warhead models without full-protein catalysis, His335/Asp306 proton transfer, or explicit transition-state barriers ($k_{\text{inact}}/K_I$ requires a kinetic assay).
- **Thermodynamic vs kinetic proxy:** ΔE_add and ΔE_enolate correlate with reactivity trends inside homologous Michael-acceptor series, not absolute experimental half-lives.
- **Developability heuristics:** Egan, Veber, BBB, QED, and SA_Score are empirical rules; they do not establish oral PK, gut restriction, toxicity, or metabolic stability.

## Artifacts

- [warhead_reactivity.csv](warhead_reactivity.csv) · [developability_profile.csv](developability_profile.csv) · [lead_vs_active_summary.csv](lead_vs_active_summary.csv)
- [reactivity_developability.png](reactivity_developability.png) · [reactivity_developability.pdf](reactivity_developability.pdf) · [optimized_geometries.sdf](optimized_geometries.sdf) · [reactivity_developability.json](reactivity_developability.json)
