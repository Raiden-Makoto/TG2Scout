# TG2Scout — project summary

Last verified: 2026-12-21 (computational project closed at Deliverable #3).

## Final state & deliverables

**Computational work is complete and closed at Deliverable #3.** No project compute jobs are running. All three deliverable checkpoints and the supporting `2 × 2.0 ns` replicate OpenMM MD run are hash-verified and byte-for-byte reproducible.

| Milestone | Scope | Pointer | Report |
|---|---|---|---|
| **Deliverable #1 (`deliverable_01`)** | Initial DuckDB-linked Mol2Mol shortlist (`cand_006`/`039`, `cand_053`), paired redocking, and 9BC2 His335 protonation check | [active_deliverable.json](runs/active_deliverable.json) | [report.md](runs/2026-12-12_03-20-53.983620Z/deliverable/2026-12-19_04-41-20.061137Z/report.md) |
| **Deliverable #2 (`deliverable_02`)** | Integrated portfolio (`deliverable_02_evidence` / `portfolio_candidates_v2`): GFN2-xTB reactivity & developability, explicit-solvent OpenMM MD (`1 ns`), planar `53` analogues, and full `53_E_3F_Ph` Glu329 + His335 sensitivity parity | [active_deliverable_02.json](runs/active_deliverable_02.json) | [report.md](runs/2026-12-12_03-20-53.983620Z/deliverable_02/2026-12-20_19-30-59.829765Z/report.md) |
| **Replicate MD (`md_replicates_53`)** | Independent `2 × 2.0 ns` Seed 2 OpenMM MD (`53_E_3F_Ph` vs `53-(E)`) paired with frozen `1.0 ns` Seed 1 runs (`TRP241 96–99%`, `GLN276-H₂O 45–78%`; whole-ligand RMSD seed-dependent) | — | [report.md](runs/2026-12-12_03-20-53.983620Z/md_replicates_53/2026-12-20_23-04-58.523297Z/report.md) |
| **Deliverable #3 (`deliverable_03`)** | Final CRO-ready synthesis & Tier 1–3 TG2 gluten-deamidation assay handoff (`53_E_3F_Ph`, `53_E_Br_isomer`, `cand_006_E` + parent controls `CHEMBL6160356`, `CHEMBL6149222`; `0` unspecified non-cage stereocenters/double bonds; zero new compute) | [active_deliverable_03.json](runs/active_deliverable_03.json) | [synthesis_assay_handoff.md](runs/2026-12-12_03-20-53.983620Z/deliverable_03/2026-12-21_01-47-36.950952Z/synthesis_assay_handoff.md) |

All upstream metrics are computational proxies (not experimental `k_inact/K_I`, ΔG, selectivity, or celiac efficacy). Provenance distinguishes raw **Mol2Mol** generation (`cand_006_E`, resolving `cand_039`'s unspecified alkene) from **rational follow-up designs** derived from `cand_053` (`53_E_3F_Ph`, `53_E_Br_isomer`).

## Purpose, scope & working conventions

- **Project goal:** Reproducible computational pipeline targeting human transglutaminase 2 (`TG2`, PDB `9BC2`), linking ChEMBL `Ki` data, R/SQL seed selection, pretrained **REINVENT4 Mol2Mol** generation (no training or fine-tuning), covalent-adduct preparation, AutoDock-GPU docking, GFN2-xTB warhead reactivity, and explicit-solvent OpenMM MD.
- **Privacy:** Reports, logs, manifests, and committed files store project-relative paths only; local user, home, host, and temporary paths are redacted via `scripts/common/path_privacy.py` and `scripts/common/paths.r`.
- **Frozen provenance:** Historical experiment scripts, TOMLs in `runs/`, and completed run directories are hashed in upstream manifests. Do not modify frozen producers or completed snapshots.
- **Layout:** R entrypoints orchestrate workflow phases (`scripts/data/`, `scripts/seeds/`, `scripts/generation/`, `scripts/screening/`, `scripts/target/`, `scripts/docking/`, `scripts/reactivity/`, `scripts/md/`, `scripts/analogues/`, `scripts/deliverable/`), SQL queries live in `sql/`, tests in `tests/`, and shared TOMLs directly in `runs/`.

## Environments & database summary

Hardware/platform: Apple Silicon **M3 Pro**, macOS `arm64`.

| Environment / Tool | Specification | Role |
|---|---|---|
| `celiac-reinvent` | [environment.yml](environment.yml) | REINVENT4 v4.9 Mol2Mol generation (PyTorch MPS) |
| `.conda/docking` | [environment.docking.lock.yml](environment.docking.lock.yml) | RDKit, Meeko, ProDy, Reduce2, AutoGrid, AutoDock-GPU (OpenCL), matplotlib |
| `.conda/qm` | [environment.qm.lock.yml](environment.qm.lock.yml) | GFN2-xTB warhead reactivity calculations (`scripts/reactivity/run_xtb.sh`) |
| `.conda/md` | [environment.md.lock.yml](environment.md.lock.yml) | OpenMM 8.6.1 explicit-solvent MD (OpenCL single precision, `scripts/md/run_md.sh`) |
| R 4.5.0 + DuckDB 2.0.1 | `DBI`, `duckdb`, `jsonlite`, `dplyr` | Workflow orchestration and SQL analytics |

Database (`celiac.duckdb`, open read-only with `DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE)`):

| Table / view | Contents |
|---|---|
| `tg2_measurements` | 17 human TG2 `Ki` measurements in nM (`CHEMBL6115455` / `CHEMBL6114950` / `CHEMBL2730`) |
| `generated_candidates` | 55 imported Mol2Mol structures with run/parent provenance |
| `candidate_filters` | 55 descriptor/filter records |
| `screening_candidates` | Screening view joining generated structures and filters |
| `docking_shortlist_evidence` | 8 verified shortlist/docking/strain/His335 rows for `deliverable_01` |
| `portfolio_candidates` | Joined SQL view for `deliverable_01` |
| `deliverable_02_evidence` | 7 integrated reactivity/MD/sensitivity rows for `deliverable_02` |
| `portfolio_candidates_v2` | Joined SQL view for `deliverable_02` |

Note: fresh clones do not include git-ignored `.conda/`, downloaded `tools/` binaries/REINVENT source, grids, raw logs, or `models/*.prior`.

## Verification commands

Run from the project root:

```sh
# Deliverable #3 (synthesis & assay handoff; zero new compute, does not touch celiac.duckdb)
python3 tests/test_deliverable_03.py

# Replicate OpenMM MD (2 x 2.0 ns)
python3 tests/test_md_replicates_53.py

# Deliverable #2 (integrated portfolio; re-exports DuckDB view on rerun)
python3 tests/test_deliverable_02.py

# Deliverable #1 (frozen initial shortlist)
bash scripts/docking/run.sh python tests/test_deliverable_outputs.py
```

Deterministic report/bundle reruns (writing into the existing frozen snapshot dirs):

```sh
Rscript scripts/deliverable/export_deliverable_03.r --output runs/2026-12-12_03-20-53.983620Z/deliverable_03/2026-12-21_01-47-36.950952Z
Rscript scripts/md/report_md_replicates_53.r runs/2026-12-12_03-20-53.983620Z/md_replicates_53/2026-12-20_23-04-58.523297Z
Rscript scripts/deliverable/export_deliverable_02.r --output runs/2026-12-12_03-20-53.983620Z/deliverable_02/2026-12-20_19-30-59.829765Z
```
