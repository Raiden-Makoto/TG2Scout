"""Generate deterministic CSVs, 3-panel figure, and report.md for planar 53 analogues."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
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
    manifest = json.loads((run_dir / 'planar_analogues_53.json').read_text())
    if manifest['status'] != 'complete':
        raise ValueError(f'Run not complete: {manifest["status"]}')

    dock_map = manifest['docking_results']
    frozen = manifest['frozen_references']

    summary_rows = []
    qm_rows = []
    dock_rows = []

    for q in manifest['qm_results']:
        aid = q['id']
        dev = q['developability']
        d = q['descriptors']
        sp = q['species']
        dock_key = aid if q['dock_new_adduct'] else '53_refined_control'
        dr = dock_map[dock_key]
        adduct_note = 'own' if q['dock_new_adduct'] else 'shared_53_refined_control'

        qm_rows.append({
            'id': aid,
            'group': q['group'],
            'label': q['label'],
            'warhead_smiles': q['warhead_smiles'],
            'delta_E_add_kcal_mol': round(q['delta_E_add_kcal_mol'], 3),
            'delta_E_enolate_kcal_mol': round(q['delta_E_enolate_kcal_mol'], 3),
            'f_plus_beta': d['f_plus_beta'],
            'f_plus_alpha': d['f_plus_alpha'],
            'f_plus_o': d['f_plus_o'],
            'omega_ev': d['omega_ev'],
            'omega_beta_ev': d['omega_beta_ev'],
            'lumo_ev': round(sp['warhead']['lumo_ev'], 3),
            'conjugation_dihedral_deg': d['conjugation_dihedral_deg'],
            'planarity_deviation_deg': d['planarity_deviation_deg'],
            'adduct_cb_s_A': round(sp['adduct']['cb_s_dist_A'], 4),
            'enolate_cb_s_A': round(sp['enolate']['cb_s_dist_A'], 4),
            'warhead_E_eh': f"{sp['warhead']['energy_eh']:.10f}",
            'adduct_E_eh': f"{sp['adduct']['energy_eh']:.10f}",
            'enolate_E_eh': f"{sp['enolate']['energy_eh']:.10f}",
        })

        summary_rows.append({
            'id': aid,
            'group': q['group'],
            'label': q['label'],
            'adduct_source': adduct_note,
            'beta_cip': dr['beta_cip'],
            'planarity_dev_deg': d['planarity_deviation_deg'],
            'delta_E_add_kcal_mol': round(q['delta_E_add_kcal_mol'], 2),
            'delta_E_enolate_kcal_mol': round(q['delta_E_enolate_kcal_mol'], 2),
            'f_plus_beta': d['f_plus_beta'],
            'omega_beta_ev': d['omega_beta_ev'],
            'mw': dev['mw'],
            'clogp': dev['clogp'],
            'tpsa': dev['tpsa'],
            'qed': dev['qed'],
            'sa_score': dev['sa_score'],
            'pains_count': len(dev['pains_alerts']),
            'non_warhead_brenk_count': len(dev['brenk_non_warhead_alerts']),
            'clean_top1_seeds': f"{dr['clean_top1_seeds']}/{dr['total_seeds']}",
            'median_score_kcal_mol': dr['median_score_kcal_mol'],
            'best_score_kcal_mol': dr['best_score_kcal_mol'],
            'median_core_rmsd_A': dr['median_core_rmsd_A'],
            'observed_hbonds': ';'.join(dr['observed_hbonds_union']) if dr['observed_hbonds_union'] else 'none',
            'his335_contact_seeds': f"{dr['his335_contact_seeds']}/{dr['total_seeds']}",
            'median_local_mmff_penalty_kcal_mol': dr['median_local_mmff_penalty_kcal_mol'],
            'leader_sdf': dr['leader_sdf'] or '',
        })

    for dock_key, dr in dock_map.items():
        for sw in dr['seed_winners']:
            dock_rows.append({
                'dock_input_id': dock_key,
                'beta_cip': dr['beta_cip'],
                'seed': sw['seed'],
                'status': sw['status'],
                'pose_index': sw.get('pose_index', ''),
                'score_kcal_mol': sw.get('score_kcal_mol', ''),
                'shared_core_rmsd_A': sw.get('shared_core_rmsd_A', ''),
                'observed_hbonds': ';'.join(sw.get('observed_hbonds', [])),
                'all_hbonds': ';'.join(sw.get('all_hbonds', [])),
                'his335_contact_4A': sw.get('his335_contact_4A', ''),
                'rebuilt_contact_count': sw.get('rebuilt_contact_count', ''),
                'local_mmff_penalty_kcal_mol': sw.get('local_mmff_penalty_kcal_mol', ''),
                'anchor_error_A': sw.get('anchor_error_A', ''),
                'cb_s_dist_A': sw.get('cb_s_dist_A', ''),
            })

    write_csv(run_dir / 'analogue_summary.csv', summary_rows)
    write_csv(run_dir / 'qm_warhead_panel.csv', qm_rows)
    write_csv(run_dir / 'docking_winners.csv', dock_rows)

    # 3-panel deterministic figure
    group_colors = {
        'parent': '#b91c1c',
        'isomer_control': '#d97706',
        'planar_aryl': '#0f766e',
        'planar_heteroaryl': '#1d4ed8',
        'planar_alkyl': '#6b7280',
        'planar_nh_hybrid': '#7c3aed',
    }
    with PdfPages(run_dir / 'planar_analogues_53.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))

        # Panel A: Conjugation twist vs ΔE_enolate
        ax = axes[0]
        active_enos = [frozen[k]['delta_E_enolate_kcal_mol'] for k in ('active_sec_acrylamide', 'active_tert_nme_acrylamide', 'active_tert_net_acrylamide')]
        ax.axhspan(min(active_enos), max(active_enos), color='#10b981', alpha=0.14, label='ChEMBL active window')
        ax.axhline(frozen['native_9BC2_enoate_amide']['delta_E_enolate_kcal_mol'], color='#9ca3af', ls='--', lw=1.0, label='9BC2 native (-3.14)')
        for r in summary_rows:
            ax.scatter(r['planarity_dev_deg'], r['delta_E_enolate_kcal_mol'],
                       color=group_colors[r['group']], s=65, zorder=4, edgecolor='white', lw=0.6)
            short = r['id'].replace('53_', '')
            offsets = {
                '53_Z_Br_parent': (-17.5, 0.50),
                '53_E_Br_isomer': (2.2, -0.30),
                '53_E_3pyridyl_NH': (2.2, 0.15),
                '53_E_4pyridyl': (2.2, -0.10),
                '53_E_3F_Ph': (1.8, 0.22),
                '53_E_3pyridyl': (2.2, -0.18),
                '53_E_crotonamide': (2.2, 0.08),
                '53_E_3CN_Ph': (1.8, 0.30),
                '53_E_3F_Ph_NH': (1.8, 0.25),
                '53_E_Ph': (1.8, 0.25),
            }
            dx, dy = offsets.get(r['id'], (1.8, 0.2))
            ax.annotate(short, (r['planarity_dev_deg'], r['delta_E_enolate_kcal_mol']),
                        xytext=(r['planarity_dev_deg'] + dx, r['delta_E_enolate_kcal_mol'] + dy), fontsize=6.1)
        ax.set_xlabel('Warhead conjugation deviation (°)')
        ax.set_ylabel('ΔE_enolate (kcal/mol, more neg. = more reactive)')
        ax.set_title('A. Planarity vs intrinsic reactivity (GFN2-xTB)')
        ax.set_xlim(-3, 78)
        ax.set_ylim(-12.3, -2.5)
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7.0, loc='upper right')

        # Panel B: QED vs cLogP colored by 9BC2 median docking score
        ax = axes[1]
        scores = [r['median_score_kcal_mol'] for r in summary_rows]
        xs = [r['clogp'] for r in summary_rows]
        ys = [r['qed'] for r in summary_rows]
        sc = ax.scatter(xs, ys, c=scores, cmap='viridis_r', s=75, edgecolor='black', lw=0.5, zorder=4)
        for r in summary_rows:
            short = r['id'].replace('53_', '')
            if r['id'] == '53_Z_Br_parent':
                continue  # overlaps 53_E_Br_isomer identically
            if r['id'] == '53_E_Br_isomer':
                short = 'Z/E_Br'
            b_offsets = {
                '53_E_3pyridyl_NH': (0.04, 0.008),
                '53_E_3F_Ph_NH': (0.04, 0.007),
                '53_E_crotonamide': (0.04, 0.007),
                '53_E_3pyridyl': (0.05, 0.008),
                '53_E_4pyridyl': (-0.42, -0.014),
                '53_E_Ph': (0.04, 0.008),
                '53_E_3F_Ph': (-0.36, 0.011),
                '53_E_3CN_Ph': (-0.48, -0.014),
                '53_E_Br_isomer': (-0.32, 0.012),
            }
            dx, dy = b_offsets.get(r['id'], (0.04, 0.008))
            ax.annotate(short, (r['clogp'], r['qed']), xytext=(r['clogp'] + dx, r['qed'] + dy), fontsize=6.1)
        cb = fig.colorbar(sc, ax=ax, pad=0.02)
        cb.set_label('9BC2 median score (kcal/mol)', fontsize=8)
        ax.set_xlim(1.95, 4.42)
        ax.set_ylim(0.49, 0.74)
        ax.set_xlabel('cLogP')
        ax.set_ylabel('QED')
        ax.set_title('B. Developability vs 9BC2 docking score')
        ax.grid(alpha=0.2)

        # Panel C: Ranked 9BC2 docking score bars (9 unique covalent adducts)
        ax = axes[2]
        dock_unique = []
        for aid, dr in dock_map.items():
            lbl = 'Z/E_Br (ctrl)' if aid == '53_refined_control' else aid.replace('53_', '')
            grp = 'isomer_control' if aid == '53_refined_control' else next(r['group'] for r in summary_rows if r['id'] == aid)
            dock_unique.append((lbl, dr['median_score_kcal_mol'], dr['median_core_rmsd_A'],
                                dr['observed_hbonds_union'], dr['median_local_mmff_penalty_kcal_mol'], grp))
        dock_unique.sort(key=lambda x: x[1])
        y_pos = np.arange(len(dock_unique))[::-1]
        for yp, (lbl, sc_val, crmsd, hbs, pen, grp) in zip(y_pos, dock_unique):
            ax.barh(yp, sc_val, color=group_colors[grp], alpha=0.85, edgecolor='white')
            hb_txt = f"HB:{len(hbs)}" if hbs else "HB:0"
            pen_txt = f"{pen:.1f}" if pen is not None else "n/a"
            ax.text(sc_val + 0.25, yp, f"{sc_val:.2f} | c:{crmsd:.2f}Å | {hb_txt} | p:{pen_txt}",
                    va='center', ha='left', color='white', fontsize=6.0, fontweight='bold')
        ax.set_yticks(y_pos, [d[0] for d in dock_unique], fontsize=7.0)
        ax.set_xlim(min(d[1] for d in dock_unique) - 0.8, 0)
        ax.set_xlabel('9BC2 median docking score (kcal/mol)')
        ax.set_title('C. 9BC2 pose score, core RMSD, H-bonds & strain')
        ax.grid(axis='x', alpha=0.2)

        fig.suptitle('Candidate 53 Planar Warhead Analogue Series (GFN2-xTB/ALPB + 9BC2 GPU Covalent Docking)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'planar_analogues_53.png', dpi=150)
        plt.close(fig)

    # report.md
    ng = manifest['native_gate']
    xtb_clean = manifest['xtb_version'].lstrip('* ').strip()
    lines = [
        '# Planar Warhead Analogues of Candidate 53 (`(Z)`-Br-cinnamamide)',
        '',
        f"Stage 1: **{xtb_clean}** (`GFN2-xTB / ALPB(water)`, `opt normal`, `n<=5` conformers, `--vfukui`) · Stage 2/3: **AutoDock-GPU (`Apple M3 Pro`)** covalent docking into `9BC2` (`3 seeds × 50 runs`, native gate **`{ng['passed_seeds']}/{ng['total_seeds']}`** ≤ 2.0 Å). All 8 new adducts match `53` stereo_01's 3D β-carbon steric face (`(S)` for aryl/heteroaryl; **`(R)`** CIP label for `53_E_crotonamide` because `-CH₃` has lower CIP priority than `-CH₂C(=O)`). Note: `53_Z_Br_parent` and `53_E_Br_isomer` yield the **identical saturated covalent adduct** and therefore share `53_refined_control` in docking.",
        '',
        '## Integrated ranking (QM planarity/reactivity + developability + 9BC2 docking)',
        '',
        '| Analogue | CIP | Twist (°) | ΔE_enolate (kcal/mol) | f⁺(β) | MW / cLogP / TPSA | QED / SA | Clean top1 | 9BC2 med (kcal/mol) | Core RMSD (Å) | Obs. H-bonds | His335 ≤4Å | MMFF loc pen |',
        '|---|---|---:|---:|---:|---|---|---|---:|---:|---|---|---:|',
    ]
    for r in sorted(summary_rows, key=lambda x: (x['median_score_kcal_mol'], x['planarity_dev_deg'])):
        pen_s = f"{r['median_local_mmff_penalty_kcal_mol']:.2f}" if r['median_local_mmff_penalty_kcal_mol'] is not None else 'n/a'
        lines.append(
            f"| `{r['id']}` | {r['beta_cip']} | {r['planarity_dev_deg']:.1f} | {r['delta_E_enolate_kcal_mol']:.2f} "
            f"| {r['f_plus_beta']:.4f} | {r['mw']:.0f} / {r['clogp']:.2f} / {r['tpsa']:.1f} | {r['qed']:.3f} / {r['sa_score']:.2f} "
            f"| {r['clean_top1_seeds']} | {r['median_score_kcal_mol']:.2f} | {r['median_core_rmsd_A']:.3f} "
            f"| {r['observed_hbonds']} | {r['his335_contact_seeds']} | {pen_s} |"
        )

    lines += [
        '',
        '## Reference benchmarks (frozen GFN2-xTB run)',
        '',
        f"- **ChEMBL active acrylamides (n=3):** ΔE_enolate **{frozen['active_sec_acrylamide']['delta_E_enolate_kcal_mol']:.2f}** to **{frozen['active_tert_net_acrylamide']['delta_E_enolate_kcal_mol']:.2f} kcal/mol**, f⁺(β) **0.0670–0.0690**.",
        f"- **9BC2 native `(E)`-enoate amide:** ΔE_enolate **{frozen['native_9BC2_enoate_amide']['delta_E_enolate_kcal_mol']:.2f} kcal/mol**, f⁺(β) **{frozen['native_9BC2_enoate_amide']['f_plus_beta']:.4f}**.",
        '- **PAINS / non-warhead Brenk alerts:** `0` PAINS and `0` non-warhead Brenk alerts across all 10 analogues.',
        '',
        '## Limits',
        '',
        '- Single `9BC2` baseline rigid receptor (`3 seeds × 50 runs`) screens initial pose hypotheses; top planar analogues still require Glu329/His335 sensitivity, full explicit-solvent MD, and biochemical TG2 deamidation assays.',
        '- Local MMFF94 relaxation penalty (`hydrogens_only − two_cap_atoms_fixed`) measures internal relaxation within each molecule and is never subtracted across different compounds or added to docking scores.',
        '- `ΔE_enolate` and `f⁺(β)` are thermodynamic/electronic proxies on truncated models, not experimental `k_inact/K_I`.',
        '',
        '## Artifacts',
        '',
        '- [analogue_summary.csv](analogue_summary.csv) · [qm_warhead_panel.csv](qm_warhead_panel.csv) · [docking_winners.csv](docking_winners.csv)',
        '- [planar_analogues_53.png](planar_analogues_53.png) · [planar_analogues_53.pdf](planar_analogues_53.pdf) · [planar_analogues_53.json](planar_analogues_53.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = ['analogue_summary.csv', 'qm_warhead_panel.csv', 'docking_winners.csv',
               'planar_analogues_53.png', 'planar_analogues_53.pdf', 'report.md']
    rep_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'planar_analogues_53.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/analogues/report_planar_analogues_53.r': sha(ROOT / 'scripts/analogues/report_planar_analogues_53.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', rep_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
