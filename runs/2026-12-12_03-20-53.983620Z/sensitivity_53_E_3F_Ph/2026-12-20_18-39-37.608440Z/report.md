# Glu329 & His335 Sensitivity Docking — `53_E_3F_Ph`

Seeds: `[7501, 7607, 7717, 7823, 7933]` (`50` runs/seed, `2,500` total Apple M3 Pro GPU searches across `9BC2_native` controls and `53_E_3F_Ph`). Strict clean top-1 requires `target_rmsd <= 2.0 Å`, zero severe overlaps, and zero repaired-atom contacts.

| Variant | Panel | Native gate (med Å) | Valid / Clean | Target top-1 | Strict clean top-1 | Score med (Δ vs base) | Target RMSD med (Å) | Core RMSD med (Å) | ASN333:ND2 | His335 ≤4 Å | Rebuilt exc. | MMFF loc pen |
|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `baseline_HIP` | both | 5/5 (1.35) | 250 / 250 | 5/5 | 5/5 | -12.92 (+0.00) | 1.748 | 2.128 | 5/5 | 5/5 | 0 | 21.02 |
| `glu329_mm_30` | glu329 | 5/5 (1.35) | 250 / 250 | 5/5 | 5/5 | -12.92 (+0.00) | 0.023 | 2.144 | 5/5 | 5/5 | 0 | 16.85 |
| `glu329_mp0` | glu329 | 5/5 (1.35) | 250 / 250 | 5/5 | 5/5 | -12.92 (+0.00) | 1.755 | 2.137 | 5/5 | 5/5 | 0 | 20.74 |
| `his335_HID` | his335 | 5/5 (1.35) | 250 / 250 | 5/5 | 5/5 | -13.02 (-0.10) | 0.198 | 2.154 | 5/5 | 5/5 | 0 | 16.59 |
| `his335_HIE` | his335 | 4/5 (2.26) | 250 / 250 | 5/5 | 5/5 | -13.01 (-0.09) | 0.201 | 2.309 | 5/5 | 5/5 | 0 | 16.48 |

## Parity comparison vs Deliverable #1 leads

- **`53_E_3F_Ph` (this run):** Glu329 strict clean top-1 **`5/5 / 5/5 / 5/5`** (`base / mm_30 / mp0`) · His335 strict clean top-1 **`5/5 / 5/5 / 5/5`** (`HIP / HID / HIE`).
- **`lead_53_refined` (Deliverable #1):** Glu329 `5/5 / 5/5 / 5/5` · His335 `5/5 / 5/5 / 5/5`.
- **`lead_6_39_refined` (Deliverable #1):** Glu329 `5/5 / 5/5 / 4/5` (1 `mp0` Glu329 exception) · His335 `5/5 / 5/5 / 5/5`.

## Limits

- Dry, rigid-receptor docking tests sensitivity to Glu329 rotamer and His335 protonation state; it is not binding affinity (ΔG) or experimental kinetics (`k_inact/K_I`).
- Local MMFF94 relaxation penalty is strictly within-molecule (`hydrogens_only − two_cap_atoms_fixed`).

## Artifacts

- [variant_summary.csv](variant_summary.csv) · [seed_winners.csv](seed_winners.csv) · [native_controls.csv](native_controls.csv)
- [sensitivity_53_E_3F_Ph.png](sensitivity_53_E_3F_Ph.png) · [sensitivity_53_E_3F_Ph.pdf](sensitivity_53_E_3F_Ph.pdf) · [sensitivity.json](sensitivity.json)
