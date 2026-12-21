# Deliverable #3 — Synthesis & TG2 Gluten-Deamidation Assay Handoff

**Status:** Ready for CRO / wet-lab handoff (zero new compute; frozen computational inputs).  
**Scope:** **3 test leads** (`53_E_3F_Ph`, `53-(E)`, `6/39-(E)`) + **2 matched ChEMBL active parent controls** (`CHEMBL6160356`, `CHEMBL6149222`).  
**Target mechanism:** Reversible-or-irreversible covalent inhibition of active, Ca²⁺-bound human transglutaminase 2 (`TG2`, Cys277).

![2D handoff structures and Common Intermediate A](handoff_2d_structures.png)

---

## 1. Target Panel & Analytical Specifications

All 5 compounds have **0 unspecified non-cage stereocenters** and **0 unspecified alkene geometries** (RDKit `FindPotentialStereo`; the 4 symmetric bridgehead carbons of the achiral monosubstituted adamant-1-yl cage are excluded). Mass specs are monoisotopic (`[M+H]+` = ExactMass + `1.007276`).

| Priority | Compound ID | Role & Origin | Formula | MW (Da) | Exact Mass | `[M+H]+` | InChIKey |
|---|---|---|---|---:|---:|---:|---|
| 1 | `53_E_3F_Ph` | Test lead (`rational_planar_analogue`) | `C28H36FN3O3` | 481.61 | 481.2741 | `482.2813` | `UZWOAZARBLXXLH-VOTSOKGWSA-N` |
| 2 | `53_E_Br_isomer` | Test lead (`rational_isomer_flip`) | `C28H36BrN3O3` | 542.52 | 541.1940 | `542.2013` / `544.1992` (`⁷⁹Br/⁸¹Br`) | `ICWYBXWEADJJRE-VOTSOKGWSA-N` |
| 3 | `cand_006_E` | Test lead (`mol2mol_generated`) | `C25H37N3O3` | 427.59 | 427.2835 | `428.2908` | `MMJDTFZYNNRGEF-NSCUHMNNSA-N` |
| — | `CHEMBL6160356` | Parent control (`Ki = 19,000 nM`) | `C22H33N3O3` | 387.52 | 387.2522 | `388.2595` | `VAAMIODQYZNBPG-UHFFFAOYSA-N` |
| — | `CHEMBL6149222` | Parent control (`Ki = 112,000 nM`) | `C24H35N3O3` | 413.56 | 413.2678 | `414.2751` | `GTESYQSMYGDEPR-UHFFFAOYSA-N` |

### Key Computational Prior & Replicate-MD Context

| Compound ID | Route | Alkene Twist | `ΔE_add` / `ΔE_enolate` (kcal/mol) | cLogP / TPSA (Å²) | PAINS / Non-WH Brenk | Glu329 / His335 Clean Top-1 | Explicit-Solvent MD (`TRP241` / `GLN276-H₂O`) |
|---|---|---:|---:|---:|---:|---|---|
| `53_E_3F_Ph` | Route A | 0.1° | -26.11 / -7.11 | 3.58 / 60.9 | 0 / 0 | `5/5 / 5/5 / 5/5` / `5/5 / 5/5 / 5/5` | s1 `2.216 Å` (1 ns), s2 `5.519 Å` (2 ns) · `96.0-98.5%` / `45.0-78.5%` |
| `53_E_Br_isomer` | Route A | 5.3° | -27.62 / -9.04 | 4.20 / 60.9 | 0 / 0 | `5/5 / 5/5 / 5/5` / `5/5 / 5/5 / 5/5` | s1 `2.603 Å` (1 ns), s2 `4.629 Å` (2 ns) · `98.5-99.0%` / `57.0-74.0%` |
| `cand_006_E` | Route B | 0.4° | -25.88 / -7.12 | 2.74 / 69.7 | 0 / 0 | `5/5 / 5/5 / 4/5` / `5/5 / 5/5 / 5/5` | s1 `5.376 Å` (1 ns, drift) · `72.0%` / `7.0%` |
| `CHEMBL6160356` | Route A | 21.6° | -30.22 / -11.05 | 1.91 / 60.9 | 0 / 0 | n/a | Reference active parent (not run in MD) |
| `CHEMBL6149222` | Route B | 0.8° | -29.69 / -11.87 | 2.35 / 69.7 | 0 / 0 | n/a | Reference active parent (not run in MD) |

Replicate-MD takeaway: both `53_E_3F_Ph` and `53-(E)` keep the `TRP241:NE1` anchor (`96–99%`) and `GLN276`-water bridge (`45–78%`) across both seeds, but **neither stays locked `< 2.5 Å` in Seed 2** — `53_E_3F_Ph` plateaus at `5.52 Å` while `53-(E)` drifts after `1 ns` (`1.92 → 7.64 Å`). This reinforces testing both directly in wet lab rather than relying on further short MD.

*(Exact canonical SMILES are in [handoff_compounds.smi](handoff_compounds.smi), [handoff_compounds.csv](handoff_compounds.csv), and 2D coordinates with metadata in [handoff_compounds.sdf](handoff_compounds.sdf).)*

---

## 2. Convergent 3-Step Synthesis Plan & QC Gates

Target `5–10 mg` purified solid per compound (sufficient for Tiers 1–3 with replicates). Two convergent routes share standard commercial building blocks and amide-coupling conditions (e.g., HATU/DIPEA or T3P/DIPEA in DMF/DCM; Boc deprotection with `4 M HCl/dioxane` or `TFA/DCM`).

### Route A — Divergent Piperazine Series (`53_E_3F_Ph`, `53_E_Br_isomer`, `CHEMBL6160356`)

1. **Step 1 (Core acylation + deprotection):** `1-Boc-piperazine` + `adamantane-1-carbonyl chloride` (`Et3N`, DCM) → Boc deprotection (`HCl/dioxane`).
2. **Step 2 (Linker installation + deprotection):** Amide coupling with `Boc-N-ethylglycine` (`Boc-N-Et-Gly-OH`, HATU/DIPEA) → Boc deprotection → **Common Intermediate A**:
   - SMILES: `CCNCC(=O)N1CCN(C(=O)C23CC4CC(CC(C4)C2)C3)CC1` (`C19H31N3O2`, MW `333.48`, `[M+H]+` `334.2489`)
3. **Step 3 (Divergent warhead capping from Common Intermediate A):**
   - `53_E_3F_Ph`: couple with **`(E)`-3-fluorocinnamic acid** (HATU/DIPEA or acid chloride; verify no `(Z)` isomerization).
   - `53_E_Br_isomer`: couple with **`(E)`-3-bromocinnamic acid** (note `⁷⁹Br/⁸¹Br` isotope doublet).
   - `CHEMBL6160356`: acylate with **`acryloyl chloride`** (`Et3N`, DCM, `0 °C` → rt; keep cold to minimize Michael poly-addition).

### Route B — Spiro Series (`cand_006_E`, `CHEMBL6149222`)

1. **Step 1 (Core acylation + deprotection):** `8-Boc-2,8-diazaspiro[4.5]decane` + `adamantane-1-carbonyl chloride` (`Et3N`, DCM) → Boc deprotection.
2. **Step 2 (Linker installation + deprotection):** Amide coupling with `Boc-Gly-OH` (HATU/DIPEA) → Boc deprotection → **Spiro Intermediate B**.
3. **Step 3 (Divergent warhead capping from Intermediate B):**
   - `cand_006_E`: couple with **`(E)`-crotonic acid** (HATU/DIPEA or `(E)`-crotonoyl chloride).
   - `CHEMBL6149222`: acylate with **`acryloyl chloride`** (`Et3N`, DCM, `0 °C` → rt).

### Synthesis QC & Storage Gates

- **Purity & identity:** `≥ 95%` purity by LC-MS (`UV 214/254 nm` + ELSD if needed); HRMS `[M+H]+` within `±5 ppm` of Section 1 (confirm `542.2013 / 544.1992` `1:1` `⁷⁹Br/⁸¹Br` doublet for `53_E_Br_isomer`).
- **Double-bond geometry:** ¹H NMR olefinic coupling **`³J_HH ≈ 15–16 Hz`** confirming pure **`(E)`** stereochemistry for `53_E_3F_Ph`, `53_E_Br_isomer`, and `cand_006_E` (no detectable `(Z)` isomer at `³J_HH ≈ 11–12 Hz`).
- **Rotamer resolution:** Route A compounds contain a tertiary cinnamamide/acrylamide (`N-Et`), so run **VT-¹H NMR (`80 °C`, DMSO-d₆)** to coalesce amide rotamer peaks before final integration and purity sign-off.
- **Handling & storage:** Store solids dry under N₂/Ar at **`−20 °C`**; prepare fresh `10 mM` DMSO aliquots stored at `−80 °C` (avoid freeze–thaw cycles).

---

## 3. Three-Tier Biochemical Assay Plan & Go/No-Go Gates

### Tier 1 — Primary TG2 Time-Dependent Inhibition (`k_inact/K_I`)

- **Enzyme & buffer:** Recombinant human TG2 activated with **`2–5 mM CaCl₂`**, `pH 7.4`, `37 °C`; use **`TCEP`** as reducing agent (**do NOT use DTT or GSH**, which scavenge Michael acceptors).
- **Design:** Pre-incubation timepoints **`0, 5, 15, 30, 60 min`** × **10-point concentration series (`10 nM – 100 μM`)**, **`n = 3`** independent replicates. Readout: standard fluorogenic/chromogenic TG2 transamidation/isopeptidase activity (e.g., Z-Gln-Gly + monodansylcadaverine or Abz-APE(CAD-DNP)QEA).
- **Benchmarks:** Matched parent controls (`CHEMBL6160356`, `CHEMBL6149222`) + **clinical positive control `ZED1227`** + DMSO vehicle.
- **Go / No-Go gate:** **`k_inact/K_I ≥ 3–5×`** over matched parent `CHEMBL6160356` (or `CHEMBL6149222` for Route B), monotonic time-dependent inactivation, and no solubility/aggregation precipitation at `≤ 30 μM`.

### Tier 2 — Covalent Mechanism, Site & Chemical Stability

- **Intact-protein LC-MS:** Confirm single-adduct mass shifts matching each compound MW: **`+481.6 Da`** (`53_E_3F_Ph`), **`+542.5 Da`** (`53_E_Br_isomer`), **`+427.6 Da`** (`cand_006_E`).
- **Jump-dilution:** **`100×` dilution** after pre-incubation to distinguish irreversible inactivation from slowly reversible covalent engagement.
- **Peptide mapping:** Tryptic digest LC-MS/MS confirming selective labeling of catalytic **`Cys277`** (check for off-site Cys labeling).
- **Thiol reactivity (GSH):** Incubate with **`5 mM GSH`** at `pH 7.4`, `37 °C` (LC-MS depletion) — **gate: `t₁/₂ > 4–6 h`** (selective for TG2 over indiscriminate Michael scavenging).

### Tier 3 — Disease-Relevant Gluten Deamidation, Selectivity & GI Developability

- **Gliadin deamidation (LC-MS):** Active TG2 + celiac **`α2-gliadin` (`PQPQLPY`) or `33-mer` peptide**; monitor **`Q → E` deamidation (`+0.984 Da` shift)** vs compound dose (plus `ZED1227` and parent controls).
- **Transglutaminase counter-screen:** **`FXIIIa`, `TG1`, `TG3`** (same Ca²⁺/TCEP buffer logic adjusted per isoform) to flag isoform selectivity liabilities.
- **Early GI/ADME check:** **Caco-2 permeability** + **SGF/SIF stability** (`pH 1.2` / `pH 6.8`). *Note:* TPSA (`60.9–69.7 Å²`) predicts **GI-absorbable** rather than gut-restricted exposure (unlike `ZED1227`), so decide early whether systemic vs gut-restricted polarity optimization is required.

---

## 4. Evidence Boundaries & Provenance

- **Computational only:** All metrics above (`ΔE_add`, `ΔE_enolate`, GPU docking, `1–2 ns` explicit-solvent OpenMM MD) are computational proxies. None measure experimental `k_inact/K_I`, equilibrium `ΔG`, isoform selectivity, or celiac efficacy.
- **Provenance split:** `53_E_3F_Ph` (`rational_planar_analogue`) and `53_E_Br_isomer` (`rational_isomer_flip`) are **rational follow-up designs** derived from `cand_053`; only `cand_006_E` (`cand_006`, resolving `cand_039`’s unspecified alkene) originates directly from the initial **Mol2Mol** run.
- **Frozen upstream snapshots:** [Deliverable #2](../../deliverable_02/2026-12-20_19-30-59.829765Z/report.md) · [Replicate MD](../../md_replicates_53/2026-12-20_23-04-58.523297Z/report.md) · [Reactivity & developability](../../reactivity_developability/2026-12-19_17-56-49.696448Z/report.md)

## 5. Package Files

- [handoff_compounds.csv](handoff_compounds.csv) — full analytical & computational table (5 rows)
- [handoff_compounds.smi](handoff_compounds.smi) — canonical isomeric SMILES (`<smiles>\t<compound_id>`)
- [handoff_compounds.sdf](handoff_compounds.sdf) — 2D RDKit coordinates + metadata properties
- [handoff_2d_structures.png](handoff_2d_structures.png) · [handoff_2d_structures.pdf](handoff_2d_structures.pdf) — 2×3 structure sheet (incl. Common Intermediate A)
- [deliverable_03.json](deliverable_03.json) — hash-verified manifest (`new_compute_performed = false`)
