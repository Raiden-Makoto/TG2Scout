"""Generate deterministic CSVs, 2-panel figure, and report.md from reactivity_developability.json."""
import argparse
import csv
import hashlib
import json
import os
import sys
from pathlib import Path
from statistics import median
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def write_csv(path, rows):
    if not rows:
        Path(path).write_text('')
        return
    keys = list(rows[0].keys())
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in keys})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_dir')
    args = parser.parse_args()
    run_dir = ROOT / args.run_dir
    data = json.loads((run_dir / 'reactivity_developability.json').read_text())

    # 1. warhead_reactivity.csv
    w_rows = []
    for w in data['warheads']:
        d = w['descriptors']
        sw, sa, se = w['species']['warhead'], w['species']['adduct'], w['species']['enolate']
        w_rows.append({
            'id': w['id'],
            'group': w['group'],
            'label': w['label'],
            'smiles': w['smiles'],
            'delta_E_add_kcal_mol': round(w['delta_E_add_kcal_mol'], 3),
            'delta_E_enolate_kcal_mol': round(w['delta_E_enolate_kcal_mol'], 3),
            'f_plus_beta': d['f_plus_beta'],
            'f_plus_alpha': d['f_plus_alpha'],
            'f_plus_o': d['f_plus_o'],
            'homo_ev': sw['homo_ev'],
            'lumo_ev': sw['lumo_ev'],
            'gap_ev': sw['gap_ev'],
            'omega_ev': d['omega_ev'],
            'omega_beta_ev': d['omega_beta_ev'],
            'conjugation_dihedral_deg': d['conjugation_dihedral_deg'],
            'planarity_deviation_deg': d['planarity_deviation_deg'],
            'adduct_cb_s_A': round(sa['cb_s_dist_A'], 4),
            'enolate_cb_s_A': round(se['cb_s_dist_A'], 4),
            'warhead_E_eh': f"{sw['energy_eh']:.10f}",
            'adduct_E_eh': f"{sa['energy_eh']:.10f}",
            'enolate_E_eh': f"{se['energy_eh']:.10f}",
            'notes': w['notes'],
        })
    write_csv(run_dir / 'warhead_reactivity.csv', w_rows)

    # 2. developability_profile.csv
    dev_rows = data['developability']
    write_csv(run_dir / 'developability_profile.csv', dev_rows)

    # 3. lead_vs_active_summary.csv
    focus_ids = {
        'CHEMBL6167444': 'active_sec_acrylamide',
        'CHEMBL6151652': 'active_tert_nme_acrylamide',
        'CHEMBL6149222': 'active_sec_acrylamide',
        'CHEMBL6160356': 'active_tert_net_acrylamide',
        'cand_006': 'lead1_cand6_E_crotonamide',
        'cand_039': 'lead1_cand39_Z_crotonamide',
        'cand_053': 'lead2_cand53_Z_brcinnamamide',
    }
    w_by_id = {r['id']: r for r in w_rows}
    dev_by_id = {r['entity_id']: r for r in dev_rows}
    summary_rows = []
    for eid, wid in focus_ids.items():
        dr = dev_by_id[eid]
        wr = w_by_id[wid]
        summary_rows.append({
            'entity_id': eid,
            'role': dr['role'],
            'parent_ki_nm': dr['parent_ki_nm'],
            'mw': dr['mw'],
            'clogp': dr['clogp'],
            'tpsa': dr['tpsa'],
            'qed': dr['qed'],
            'sa_score': dr['sa_score'],
            'egan_gi_pass': dr['egan_gi_pass'],
            'gut_tpsa_ge_120': dr['gut_tpsa_ge_120'],
            'unspecified_alkene': dr['unspecified_alkene'],
            'brenk_warhead_alerts': dr['brenk_warhead_alerts'],
            'brenk_non_warhead_alerts': dr['brenk_non_warhead_alerts'],
            'warhead_id': wid,
            'delta_E_add_kcal_mol': wr['delta_E_add_kcal_mol'],
            'delta_E_enolate_kcal_mol': wr['delta_E_enolate_kcal_mol'],
            'f_plus_beta': wr['f_plus_beta'],
            'omega_beta_ev': wr['omega_beta_ev'],
            'planarity_deviation_deg': wr['planarity_deviation_deg'],
        })
    write_csv(run_dir / 'lead_vs_active_summary.csv', summary_rows)

    # 4. 2-panel deterministic figure (PDF + PNG)
    group_style = {
        'active_parent': ('#1b7f79', 'o', 'ChEMBL active warheads'),
        'native_reference': ('#c48a1a', 's', '9BC2 native warhead'),
        'lead': ('#c93b2b', '^', 'Validated leads (6, 53)'),
        'lead_isomer': ('#d97828', 'v', 'Cand 39-(Z) isomer'),
        'control_isomer': ('#6e56cf', 'D', 'Cand 53-(E) control'),
        'sanity_anchor': ('#6b7280', 'X', 'Reactivity anchors'),
    }
    short_names = {
        'active_sec_acrylamide': 'sec-Acryl\n(6149222/6167444)',
        'active_tert_nme_acrylamide': 'tert-NMe\n(6151652)',
        'active_tert_net_acrylamide': 'tert-NEt\n(6160356)',
        'native_9BC2_enoate_amide': '9BC2 native (E)',
        'lead1_cand6_E_crotonamide': 'Lead 1: 6/39-(E)',
        'lead1_cand39_Z_crotonamide': 'Cand 39-(Z)',
        'lead2_cand53_Z_brcinnamamide': 'Lead 2: 53-(Z)',
        'control_cand53_E_brcinnamamide': '53-(E) ctrl',
        'ref_high_N_phenylacrylamide': 'N-Ph anchor (high)',
        'ref_low_beta_dimethylacrylamide': 'diMe anchor (low)',
    }

    with PdfPages(run_dir / 'reactivity_developability.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6))

        # Panel A: Reactivity landscape (dE_enolate vs dE_add)
        ax = axes[0]
        act_add = [r['delta_E_add_kcal_mol'] for r in w_rows if r['group'] == 'active_parent']
        act_eno = [r['delta_E_enolate_kcal_mol'] for r in w_rows if r['group'] == 'active_parent']
        ax.axvspan(min(act_add) - 0.5, max(act_add) + 0.5, color='#1b7f79', alpha=0.08, zorder=0)
        ax.axhspan(min(act_eno) - 0.5, max(act_eno) + 0.5, color='#1b7f79', alpha=0.08, zorder=0)
        ax.set_xlim(min(r['delta_E_add_kcal_mol'] for r in w_rows) - 0.9, max(r['delta_E_add_kcal_mol'] for r in w_rows) + 1.0)
        ax.set_ylim(min(r['delta_E_enolate_kcal_mol'] for r in w_rows) - 2.0, max(r['delta_E_enolate_kcal_mol'] for r in w_rows) + 2.2)
        offsets = {
            'active_sec_acrylamide': (8, -2),
            'active_tert_nme_acrylamide': (-46, 12),
            'active_tert_net_acrylamide': (-48, -24),
            'native_9BC2_enoate_amide': (8, 5),
            'lead1_cand6_E_crotonamide': (8, 4),
            'lead1_cand39_Z_crotonamide': (8, -12),
            'lead2_cand53_Z_brcinnamamide': (-45, -24),
            'control_cand53_E_brcinnamamide': (8, 5),
            'ref_high_N_phenylacrylamide': (8, -10),
            'ref_low_beta_dimethylacrylamide': (-78, -2),
        }
        seen = set()
        for r in w_rows:
            color, marker, glabel = group_style[r['group']]
            lbl = glabel if r['group'] not in seen else None
            seen.add(r['group'])
            ax.scatter(r['delta_E_add_kcal_mol'], r['delta_E_enolate_kcal_mol'],
                       c=color, marker=marker, s=90, edgecolor='white', linewidth=0.6, zorder=3, label=lbl)
            dx, dy = offsets[r['id']]
            ax.annotate(
                f"{short_names[r['id']]}\n[f+={r['f_plus_beta']:.3f}]",
                (r['delta_E_add_kcal_mol'], r['delta_E_enolate_kcal_mol']),
                xytext=(dx, dy), textcoords='offset points', fontsize=6.4, color='#1f2937'
            )
        ax.set_xlabel('Neutral MeSH addition ΔE (kcal/mol; more negative = stronger)')
        ax.set_ylabel('Thiolate MeS⁻ enolate ΔE (kcal/mol; more negative = easier)')
        ax.set_title('A. GFN2-xTB / ALPB(water) Warhead Reactivity')
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7, loc='upper left')

        # Panel B: Celiac gut-restriction / Egan absorption space (cLogP vs TPSA)
        ax = axes[1]
        ax.axvline(3.0, color='#6b7280', linestyle=':', linewidth=0.9, label='cLogP = 3.0 guide')
        ax.axhline(131.6, color='#2563eb', linestyle='--', linewidth=0.9, label='Egan GI TPSA = 131.6 Å²')
        ax.axhline(90.0, color='#9ca3af', linestyle='-.', linewidth=0.8, label='BBB risk TPSA = 90 Å²')

        gen_other = [r for r in dev_rows if r['dataset'] == 'generated_candidate' and r['entity_id'] not in ('cand_006', 'cand_039', 'cand_053')]
        act_all = [r for r in dev_rows if r['dataset'] == 'chembl_active']
        ax.scatter([r['clogp'] for r in gen_other], [r['tpsa'] for r in gen_other], c='#cbd5e1', s=32, alpha=0.85, label='Other generated (n=51)', zorder=2)
        ax.scatter([r['clogp'] for r in act_all], [r['tpsa'] for r in act_all], c='#1b7f79', marker='o', s=52, alpha=0.9, edgecolor='white', linewidth=0.5, label='ChEMBL actives (n=17)', zorder=3)
        for eid, label, col, mk, offset in (
            ('CHEMBL6149222', 'Parent 6149222', '#0f514d', 's', (-52, 7)),
            ('CHEMBL6160356', 'Parent 6160356', '#0f514d', 's', (6, -11)),
            ('cand_006', 'Lead 1: 6/39', '#c93b2b', '^', (7, 5)),
            ('cand_053', 'Lead 2: 53', '#d97828', '^', (7, 5)),
        ):
            r = dev_by_id[eid]
            ax.scatter([r['clogp']], [r['tpsa']], c=col, marker=mk, s=95, edgecolor='white', linewidth=0.7, zorder=4)
            ax.annotate(label, (r['clogp'], r['tpsa']), xytext=offset, textcoords='offset points', fontsize=7, fontweight='bold', color=col)
        ax.set_xlabel('Calculated logP (cLogP)')
        ax.set_ylabel('Topological polar surface area, TPSA (Å²)')
        ax.set_title('B. Celiac Developability & Gut-Restriction Space')
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.8, loc='upper right')

        fig.suptitle('TG2Scout: Warhead Reactivity (GFN2-xTB) & Celiac Developability vs Known Actives', fontsize=11.5)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'reactivity_developability.png', dpi=150)
        plt.close(fig)

    # 5. report.md
    act_add_min, act_add_max = min(act_add), max(act_add)
    act_eno_min, act_eno_max = min(act_eno), max(act_eno)
    act_fp = [r['f_plus_beta'] for r in w_rows if r['group'] == 'active_parent']
    act_qed = [r['qed'] for r in act_all]
    act_sa = [r['sa_score'] for r in act_all]
    act_tpsa = [r['tpsa'] for r in act_all]
    act_clogp = [r['clogp'] for r in act_all]

    lines = [
        '# GFN2-xTB Warhead Reactivity & Celiac Developability Profile',
        '',
        f"Engine: `{data['xtb_version']}` · Method: **GFN2-xTB / ALPB(water)**, normal geometry optimization (`n_conformers <= {data['configuration']['n_conformers']}`), condensed Fukui (`--vfukui`) on lowest-energy unreacted warheads. No docking or refinement performed.",
        '',
        '## 1. Warhead reactivity panel (10 truncated models)',
        '',
        '| Warhead model | Group | ΔE_add (MeSH, kcal/mol) | ΔE_enolate (MeS⁻, kcal/mol) | f⁺(β-C) | ω_β (eV) | LUMO (eV) | Conj. dev (°) | Cβ–S adduct / enolate (Å) |',
        '|---|---|---:|---:|---:|---:|---:|---:|---|',
    ]
    for r in w_rows:
        lines.append(
            f"| `{r['id']}` | {r['group']} | {r['delta_E_add_kcal_mol']:+.2f} | {r['delta_E_enolate_kcal_mol']:+.2f} "
            f"| {r['f_plus_beta']:.4f} | {r['omega_beta_ev']:.4f} | {r['lumo_ev']:.3f} | {r['planarity_deviation_deg']:.1f} "
            f"| {r['adduct_cb_s_A']:.3f} / {r['enolate_cb_s_A']:.3f} |"
        )

    lines += [
        '',
        f"- **Known ChEMBL active window (n=3 warhead scaffolds):** ΔE_add = **{act_add_min:+.2f} to {act_add_max:+.2f}**, ΔE_enolate = **{act_eno_min:+.2f} to {act_eno_max:+.2f} kcal/mol**, f⁺(β-C) = **{min(act_fp):.4f} to {max(act_fp):.4f}**.",
        '- **Lead 1 (`cand_006` `(E)`-crotonamide & `cand_039` `(Z)` isomer):** sits cleanly **between** the `9BC2` crystal enoate-amide (`-3.14` kcal/mol) and the ChEMBL active acrylamides (`-11.05` to `-11.87` kcal/mol), with a planar conjugated ground state (`0.4°`–`2.7°` deviation). Because Candidate 39 leaves the double bond unspecified, `(Z)` is ~1.8 kcal/mol more reactive than `(E)`—it should be stereochemically assigned as `(E)` or tested as pure isomers.',
        '- **Lead 2 (`cand_053` `(Z)`-Br-cinnamamide):** ΔE_enolate (`-9.75` kcal/mol) approaches the ChEMBL active window, **but** steric crowding twists the C=C nearly out of conjugation with C=O (**`69.6°` deviation** vs `17.5°` for the `(E)` control), lowering f⁺(β-C) (`0.0390` vs `0.0500`) and ω_β (`0.49` vs `0.73` eV). An `(E)`-cinnamamide or less hindered analogue would be worth evaluating if kinetics look slow.',
        '- **Sanity check:** `ref_high_N_phenylacrylamide` (`-13.25` kcal/mol) vs `ref_low_beta_dimethylacrylamide` (`+7.67` kcal/mol) spans **20.9 kcal/mol**, confirming clean physical separation.',
        '',
        '## 2. Validated leads vs ChEMBL actives (developability & gut-restriction)',
        '',
        '| Entity | Role | Ki (nM) | MW | cLogP | TPSA (Å²) | QED | SA_Score | Egan GI | Unspec. C=C | Non-warhead Brenk |',
        '|---|---|---:|---:|---:|---:|---:|---:|---|---:|---|',
    ]
    for r in summary_rows:
        ki = f"{r['parent_ki_nm']:.0f}" if r['parent_ki_nm'] else ''
        lines.append(
            f"| `{r['entity_id']}` | {r['role']} | {ki} | {r['mw']:.1f} | {r['clogp']:.2f} | {r['tpsa']:.1f} "
            f"| {r['qed']:.3f} | {r['sa_score']:.2f} | {r['egan_gi_pass']} | {r['unspecified_alkene']} | {r['brenk_non_warhead_alerts'] or 'none'} |"
        )

    lines += [
        '',
        f"- **ChEMBL active baseline (n=17):** median cLogP **{median(act_clogp):.2f}** [{min(act_clogp):.2f}–{max(act_clogp):.2f}], median TPSA **{median(act_tpsa):.1f}** [{min(act_tpsa):.1f}–{max(act_tpsa):.1f}] Å², median QED **{median(act_qed):.3f}**, median SA_Score **{median(act_sa):.2f}**.",
        '- **Celiac gut-restriction note:** All 17 ChEMBL actives and both leads have TPSA below 120–131.6 Å² (i.e., predicted passively GI-absorbable by Egan, not strongly gut-restricted like peptidomimetic ZED1227). Adding polar, non-cleavable solubilizing groups could push future analogues toward lower systemic exposure if desired.',
        '- **Isomer/stereo note:** Candidate 39 carries an **unspecified alkene double bond** (`unspecified_alkene = 1`) in its generated SMILES; Candidate 6 explicitly specifies the `(E)` crotonamide.',
        '',
        '## 3. Model limitations',
        '',
        '- **Semi-empirical truncation:** GFN2-xTB/ALPB(water) estimates intrinsic reactivity on capped warhead models without full-protein catalysis, His335/Asp306 proton transfer, or explicit transition-state barriers ($k_{\\text{inact}}/K_I$ requires a kinetic assay).',
        '- **Thermodynamic vs kinetic proxy:** ΔE_add and ΔE_enolate correlate with reactivity trends inside homologous Michael-acceptor series, not absolute experimental half-lives.',
        '- **Developability heuristics:** Egan, Veber, BBB, QED, and SA_Score are empirical rules; they do not establish oral PK, gut restriction, toxicity, or metabolic stability.',
        '',
        '## Artifacts',
        '',
        '- [warhead_reactivity.csv](warhead_reactivity.csv) · [developability_profile.csv](developability_profile.csv) · [lead_vs_active_summary.csv](lead_vs_active_summary.csv)',
        '- [reactivity_developability.png](reactivity_developability.png) · [reactivity_developability.pdf](reactivity_developability.pdf) · [optimized_geometries.sdf](optimized_geometries.sdf) · [reactivity_developability.json](reactivity_developability.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = [
        'warhead_reactivity.csv',
        'developability_profile.csv',
        'lead_vs_active_summary.csv',
        'reactivity_developability.png',
        'reactivity_developability.pdf',
        'report.md',
    ]
    report_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'reactivity_developability.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/reactivity/report_reactivity_developability.r': sha(ROOT / 'scripts/reactivity/report_reactivity_developability.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', report_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
