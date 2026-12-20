"""Assemble Deliverable #2 (deliverable_02) from frozen verified upstream runs."""
import argparse
import csv
import hashlib
import json
import shutil
import tomllib
from datetime import datetime, timezone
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


def write_csv(path, rows, fieldnames):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in fieldnames})


def read_csv_map(path, key_col):
    with open(path, newline='') as fh:
        return {r[key_col]: r for r in csv.DictReader(fh)}


def _occ(hbonds, kind, residue_prefix):
    hits = [h['occupancy_pct'] for h in hbonds if h['kind'] == kind and residue_prefix in h['signature']]
    return max(hits) if hits else 0.0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/deliverable_02.toml')
    parser.add_argument('--output', default=None, help='Optional existing project-relative output dir for deterministic reruns')
    args = parser.parse_args()

    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())

    d1_dir = ROOT / cfg['deliverable_01_dir']
    rx_dir = ROOT / cfg['reactivity_dir']
    md_base_dir = ROOT / cfg['md_baseline_dir']
    pa_dir = ROOT / cfg['planar_analogues_dir']
    md_an_dir = ROOT / cfg['md_analogues_dir']
    sens_3f_dir = ROOT / cfg['sensitivity_3f_dir']

    # Verify all 6 upstream manifests are complete.
    d1 = json.loads((d1_dir / 'deliverable.json').read_text())
    rx = json.loads((rx_dir / 'reactivity_developability.json').read_text())
    md_base = json.loads((md_base_dir / 'md_stability.json').read_text())
    pa = json.loads((pa_dir / 'planar_analogues_53.json').read_text())
    md_an = json.loads((md_an_dir / 'md_analogues_53.json').read_text())
    sens_3f = json.loads((sens_3f_dir / 'sensitivity.json').read_text())

    for label, m in [
        ('deliverable_01', d1), ('reactivity', rx), ('md_baseline', md_base),
        ('planar_analogues', pa), ('md_analogues', md_an), ('sensitivity_3f', sens_3f),
    ]:
        if m.get('status') != 'complete':
            raise ValueError(f'Upstream run {label} is not complete: {m.get("status")}')

    if args.output:
        out_dir = ROOT / args.output
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)
    pose_dir = out_dir / 'poses'
    pose_dir.mkdir(exist_ok=True)

    # Copy exact verified SDF/PDB pose files into Deliverable #2 poses/.
    pose_copies = {
        'priority1_53_E_3F_Ph_baseline_leader.sdf': pa_dir / 'poses/53_E_3F_Ph_baseline_leader.sdf',
        'priority1_53_E_3F_Ph_md_final_dry.pdb': md_an_dir / 'systems/53_E_3F_Ph/final_complex_dry.pdb',
        'priority2_53_stereo01_core01_refined_baseline_leader.sdf': d1_dir / 'poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf',
        'priority2_53_md_final_dry.pdb': md_base_dir / 'systems/lead_53_refined/final_complex_dry.pdb',
        'priority3_6_39_stereo01_core02_refined_baseline_leader.sdf': d1_dir / 'poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf',
        'priority3_6_39_md_final_dry.pdb': md_base_dir / 'systems/lead_6_39_refined/final_complex_dry.pdb',
    }
    for dst_name, src_path in pose_copies.items():
        shutil.copyfile(src_path, pose_dir / dst_name)

    # Load upstream tables and metrics dynamically.
    d1_leads = {}
    with open(d1_dir / 'deliverable_leads.csv', newline='') as fh:
        for r in csv.DictReader(fh):
            d1_leads[int(r['candidate_index'])] = r
    rx_wh = read_csv_map(rx_dir / 'warhead_reactivity.csv', 'id')
    rx_dev = read_csv_map(rx_dir / 'developability_profile.csv', 'entity_id')
    pa_qm = {q['id']: q for q in pa['qm_results']}
    pa_dock = pa['docking_results']

    m_native = json.loads((md_base_dir / md_base['systems']['9BC2_native']['metrics_json']).read_text())
    m_53 = json.loads((md_base_dir / md_base['systems']['lead_53_refined']['metrics_json']).read_text())
    m_6 = json.loads((md_base_dir / md_base['systems']['lead_6_39_refined']['metrics_json']).read_text())
    m_3f = json.loads((md_an_dir / md_an['systems']['53_E_3F_Ph']['metrics_json']).read_text())
    m_3cn = json.loads((md_an_dir / md_an['systems']['53_E_3CN_Ph']['metrics_json']).read_text())
    m_py3 = json.loads((md_an_dir / md_an['systems']['53_E_3pyridyl_NH']['metrics_json']).read_text())

    vr_3f = sens_3f['variant_results']
    glu_3f = f"{vr_3f['baseline_HIP']['strict_clean_target_top1_seeds']}/5 / {vr_3f['glu329_mm_30']['strict_clean_target_top1_seeds']}/5 / {vr_3f['glu329_mp0']['strict_clean_target_top1_seeds']}/5"
    his_3f = f"{vr_3f['baseline_HIP']['strict_clean_target_top1_seeds']}/5 / {vr_3f['his335_HID']['strict_clean_target_top1_seeds']}/5 / {vr_3f['his335_HIE']['strict_clean_target_top1_seeds']}/5"

    def md_fields(m_obj, is_analogue=False):
        if is_analogue:
            vals = [s['delta_local_min_vs_docked_kcal_mol'] for s in m_obj['md_strain'] if s['status'] == 'complete']
            strain_note = f'ΔE_loc MD−dock {float(np.median(vals)):+.2f} kcal/mol (n={len(vals)})'
        else:
            vals = [s['local_min_excess_kcal_mol'] for s in m_obj['md_strain'] if s['status'] == 'complete' and 'local_min_excess_kcal_mol' in s]
            strain_note = f'MD local-min excess {float(np.median(vals)):.2f} kcal/mol (n={len(vals)})'
        return {
            'md_ligand_rmsd_med_A': m_obj['ligand_rmsd_median_A'],
            'md_ligand_rmsd_2nd_half_med_A': m_obj['ligand_rmsd_second_half_median_A'],
            'md_pct_lt_2p5A': m_obj['ligand_rmsd_pct_lt_2p5A'],
            'md_pocket_ca_rmsd_med_A': m_obj['pocket_ca_rmsd_median_A'],
            'md_trp241_direct_pct': _occ(m_obj['hbonds'], 'direct', 'TRP241:'),
            'md_asn333_direct_pct': _occ(m_obj['hbonds'], 'direct', 'ASN333:'),
            'md_gln276_h2o_bridge_pct': _occ(m_obj['hbonds'], 'water_bridge', 'GLN276'),
            'md_strain_note': strain_note,
        }

    did = cfg['deliverable_id']
    r53 = d1_leads[53]
    r6 = d1_leads[6]
    r39 = d1_leads[39]

    def row_from_pa(aid, priority, origin, is_shared, role, glu, his, dock_sc, dock_hb, dock_exc, md_obj, is_an_md, pose_sdf, md_pdb):
        q = pa_qm[aid]
        d = q['descriptors']
        dev = q['developability']
        return {
            'deliverable_id': did,
            'priority': priority,
            'entry_id': aid,
            'candidate_index': None,
            'origin': origin,
            'is_shared_covalent_adduct': is_shared,
            'decision_role': role,
            'parent_molecule_chembl_id': 'CHEMBL6160356',
            'parent_ki_nm': 19000.0,
            'canonical_smiles': q['full_smiles'],
            'warhead_twist_deg': d['planarity_deviation_deg'],
            'delta_E_add_kcal_mol': round(q['delta_E_add_kcal_mol'], 2),
            'delta_E_enolate_kcal_mol': round(q['delta_E_enolate_kcal_mol'], 2),
            'f_plus_beta': d['f_plus_beta'],
            'mw': dev['mw'],
            'clogp': dev['clogp'],
            'tpsa': dev['tpsa'],
            'qed': dev['qed'],
            'sa_score': dev['sa_score'],
            'pains_count': len(dev['pains_alerts']),
            'non_warhead_brenk_count': len(dev['brenk_non_warhead_alerts']),
            'glu329_clean_top1': glu,
            'his335_clean_top1': his,
            'docking_score_baseline_med_kcal_mol': dock_sc,
            'docking_observed_hbonds': dock_hb,
            'docking_rebuilt_exceptions': dock_exc,
            **md_fields(md_obj, is_analogue=is_an_md),
            'pose_sdf': pose_sdf,
            'md_final_pdb': md_pdb,
        }

    def row_from_d1(idx, priority, entry_id, is_shared, role, wh_id, dev_id, twist_override, dE_add_override, dE_eno_override, fp_override, md_obj, pose_sdf, md_pdb):
        rl = d1_leads[idx]
        dw = rx_wh[wh_id]
        dd = rx_dev[dev_id]
        return {
            'deliverable_id': did,
            'priority': priority,
            'entry_id': entry_id,
            'candidate_index': idx,
            'origin': 'mol2mol_generated',
            'is_shared_covalent_adduct': is_shared,
            'decision_role': role,
            'parent_molecule_chembl_id': rl['parent_molecule_chembl_id'],
            'parent_ki_nm': float(rl['parent_standard_value']),
            'canonical_smiles': rl['canonical_smiles'],
            'warhead_twist_deg': twist_override if twist_override is not None else float(dw['planarity_deviation_deg']),
            'delta_E_add_kcal_mol': dE_add_override if dE_add_override is not None else round(float(dw['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': dE_eno_override if dE_eno_override is not None else round(float(dw['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': fp_override if fp_override is not None else float(dw['f_plus_beta']),
            'mw': float(dd['mw']),
            'clogp': float(dd['clogp']),
            'tpsa': float(dd['tpsa']),
            'qed': float(dd['qed']),
            'sa_score': float(dd['sa_score']),
            'pains_count': 0 if not dd['pains_alerts'] else len(dd['pains_alerts'].split('; ')),
            'non_warhead_brenk_count': 0 if not dd['brenk_non_warhead_alerts'] else len(dd['brenk_non_warhead_alerts'].split('; ')),
            'glu329_clean_top1': rl['glu329_clean_top1'],
            'his335_clean_top1': rl['his335_clean_top1'],
            'docking_score_baseline_med_kcal_mol': round(float(rl['baseline_docking_score_median_kcal_mol']), 3),
            'docking_observed_hbonds': rl['observed_hbonds'],
            'docking_rebuilt_exceptions': rl['ranking_exceptions'],
            **md_fields(md_obj, is_analogue=False),
            'pose_sdf': pose_sdf,
            'md_final_pdb': md_pdb,
        }

    q53_z = pa_qm['53_Z_Br_parent']
    rows = [
        # Priority 1: 53_E_3F_Ph (full parity, tightest MD)
        row_from_pa(
            '53_E_3F_Ph', 1, 'rational_planar_analogue', False, 'primary_lead_planar_analogue',
            glu_3f, his_3f, vr_3f['baseline_HIP']['median_score_kcal_mol'],
            'ASN333:ND2 (25/25 seeds)', 'None', m_3f, True,
            'poses/priority1_53_E_3F_Ph_baseline_leader.sdf',
            'poses/priority1_53_E_3F_Ph_md_final_dry.pdb',
        ),
        # Priority 2: 53_E_Br_isomer (rational isomer flip; shares covalent adduct with 53)
        row_from_pa(
            '53_E_Br_isomer', 2, 'rational_isomer_flip', True, 'co_lead_planar_isomer',
            r53['glu329_clean_top1'], r53['his335_clean_top1'],
            round(float(r53['baseline_docking_score_median_kcal_mol']), 3),
            r53['observed_hbonds'], r53['ranking_exceptions'], m_53, False,
            'poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf',
            'poses/priority2_53_md_final_dry.pdb',
        ),
        # Priority 2: candidate_053_site_01_stereo_01 (original Mol2Mol parent)
        row_from_d1(
            53, 2, 'candidate_053_site_01_stereo_01', True, 'co_lead_mol2mol_parent',
            'lead2_cand53_Z_brcinnamamide', 'cand_053',
            q53_z['descriptors']['planarity_deviation_deg'],
            round(q53_z['delta_E_add_kcal_mol'], 2),
            round(q53_z['delta_E_enolate_kcal_mol'], 2),
            q53_z['descriptors']['f_plus_beta'],
            m_53,
            'poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf',
            'poses/priority2_53_md_final_dry.pdb',
        ),
        # Priority 3: candidate_006 / 039 (demoted after MD drift)
        row_from_d1(
            6, 3, 'candidate_006_site_01_stereo_01', False, 'watchlist_md_drift_demoted',
            'lead1_cand6_E_crotonamide', 'cand_006', None, None, None, None, m_6,
            'poses/priority3_6_39_stereo01_core02_refined_baseline_leader.sdf',
            'poses/priority3_6_39_md_final_dry.pdb',
        ),
        row_from_d1(
            39, 3, 'candidate_006_site_01_stereo_01', True, 'watchlist_md_drift_demoted_alias',
            'lead1_cand39_Z_crotonamide', 'cand_039', None, None, None, None, m_6,
            'poses/priority3_6_39_stereo01_core02_refined_baseline_leader.sdf',
            'poses/priority3_6_39_md_final_dry.pdb',
        ),
        # Backups (MD-evaluated; sensitivity not yet run)
        row_from_pa(
            '53_E_3CN_Ph', None, 'rational_planar_analogue', False, 'md_evaluated_backup',
            'pending', 'pending', pa_dock['53_E_3CN_Ph']['median_score_kcal_mol'],
            'none (3-seed screen)', 'not_run', m_3cn, True,
            '', '',
        ),
        row_from_pa(
            '53_E_3pyridyl_NH', None, 'rational_planar_analogue', False, 'md_evaluated_backup',
            'pending', 'pending', pa_dock['53_E_3pyridyl_NH']['median_score_kcal_mol'],
            'ASN333:OD1 (3-seed screen)', 'not_run', m_py3, True,
            '', '',
        ),
    ]

    fieldnames = list(rows[0].keys())
    leads_rows = [r for r in rows if r['priority'] is not None]
    write_csv(out_dir / 'deliverable_02_candidates.csv', rows, fieldnames)
    write_csv(out_dir / 'deliverable_02_leads.csv', leads_rows, fieldnames)
    (out_dir / 'deliverable_02_leads.smi').write_text('\n'.join(r['canonical_smiles'] for r in leads_rows) + '\n')

    # Deterministic 3-panel executive summary figure
    active_enos = [float(rx_wh[k]['delta_E_enolate_kcal_mol']) for k in ('active_sec_acrylamide', 'active_tert_nme_acrylamide', 'active_tert_net_acrylamide')]
    native_eno = float(rx_wh['native_9BC2_enoate_amide']['delta_E_enolate_kcal_mol'])

    with PdfPages(out_dir / 'deliverable_02_summary.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1))

        # Panel A: Explicit-solvent MD stability across native + portfolio
        ax = axes[0]
        md_items = [
            ('9BC2 native\n(ref)', m_native['ligand_rmsd_median_A'], m_native['ligand_rmsd_second_half_median_A'], m_native['ligand_rmsd_pct_lt_2p5A'], '#c48a1a'),
            ('53_E_3F_Ph\n(P1)', m_3f['ligand_rmsd_median_A'], m_3f['ligand_rmsd_second_half_median_A'], m_3f['ligand_rmsd_pct_lt_2p5A'], '#0284c7'),
            ('53 (Z/E-Br)\n(P2)', m_53['ligand_rmsd_median_A'], m_53['ligand_rmsd_second_half_median_A'], m_53['ligand_rmsd_pct_lt_2p5A'], '#1b7f79'),
            ('53_E_3CN_Ph\n(backup)', m_3cn['ligand_rmsd_median_A'], m_3cn['ligand_rmsd_second_half_median_A'], m_3cn['ligand_rmsd_pct_lt_2p5A'], '#dc2626'),
            ('6/39\n(P3)', m_6['ligand_rmsd_median_A'], m_6['ligand_rmsd_second_half_median_A'], m_6['ligand_rmsd_pct_lt_2p5A'], '#b45309'),
            ('3pyridyl_NH\n(backup)', m_py3['ligand_rmsd_median_A'], m_py3['ligand_rmsd_second_half_median_A'], m_py3['ligand_rmsd_pct_lt_2p5A'], '#7c3aed'),
        ]
        x = np.arange(len(md_items))
        w = 0.36
        ax.bar(x - w / 2, [it[1] for it in md_items], width=w, color=[it[4] for it in md_items], alpha=0.9, label='Overall median')
        ax.bar(x + w / 2, [it[2] for it in md_items], width=w, color=[it[4] for it in md_items], alpha=0.45, hatch='//', edgecolor='white', label='2nd-half median')
        ax.axhline(2.0, color='#374151', ls='--', lw=0.9, label='2.0 Å guide')
        for xi, it in zip(x, md_items):
            ax.text(xi, max(it[1], it[2]) + 0.14, f'{it[3]:.0f}%<2.5Å', ha='center', va='bottom', fontsize=5.8, fontweight='bold')
        ax.set_xticks(x, [it[0] for it in md_items], fontsize=6.7)
        ax.set_ylim(0, 7.6)
        ax.set_ylabel('Ligand RMSD vs docked (Å)')
        ax.set_title('A. Explicit-solvent OpenMM MD (1 ns each)')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=6.8, loc='upper left')

        # Panel B: Warhead planarity vs ΔE_enolate
        ax = axes[1]
        ax.axhspan(min(active_enos), max(active_enos), color='#10b981', alpha=0.14, label='ChEMBL active window')
        ax.axhline(native_eno, color='#9ca3af', ls='--', lw=0.9, label='9BC2 native (-3.14)')
        plot_pts = [
            ('53_E_3F_Ph (P1)', rows[0]['warhead_twist_deg'], rows[0]['delta_E_enolate_kcal_mol'], '#0284c7', '*', 160, (5.5, 0.72)),
            ('53_E_Br (P2)', rows[1]['warhead_twist_deg'], rows[1]['delta_E_enolate_kcal_mol'], '#1b7f79', '*', 125, (3.2, -0.55)),
            ('53_Z_Br (P2)', rows[2]['warhead_twist_deg'], rows[2]['delta_E_enolate_kcal_mol'], '#1b7f79', 'o', 75, (-16.0, 0.45)),
            ('cand_006 (P3)', rows[3]['warhead_twist_deg'], rows[3]['delta_E_enolate_kcal_mol'], '#b45309', 'o', 68, (5.5, -0.18)),
            ('cand_039 (P3)', rows[4]['warhead_twist_deg'], rows[4]['delta_E_enolate_kcal_mol'], '#b45309', 'o', 75, (2.2, 0.12)),
            ('3CN_Ph (bk)', rows[5]['warhead_twist_deg'], rows[5]['delta_E_enolate_kcal_mol'], '#dc2626', '*', 110, (1.8, 0.25)),
            ('3pyridyl_NH (bk)', rows[6]['warhead_twist_deg'], rows[6]['delta_E_enolate_kcal_mol'], '#7c3aed', '*', 110, (3.0, 0.15)),
        ]
        for lbl, tx, ty, col, mk, sz, (dx, dy) in plot_pts:
            ax.scatter(tx, ty, color=col, marker=mk, s=sz, edgecolor='white', lw=0.6, zorder=4)
            ax.annotate(
                lbl, (tx, ty), xytext=(tx + dx, ty + dy), fontsize=6.1,
                arrowprops=dict(arrowstyle='-', color='#6b7280', lw=0.5) if lbl in ('53_E_3F_Ph (P1)', 'cand_006 (P3)') else None,
            )
        ax.set_xlabel('Warhead conjugation deviation (°)')
        ax.set_ylabel('ΔE_enolate (kcal/mol)')
        ax.set_title('B. Warhead planarity & reactivity (GFN2-xTB)')
        ax.set_xlim(-3, 60)
        ax.set_ylim(-12.3, -2.5)
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.8, loc='upper right')

        # Panel C: Developability (QED vs cLogP) with provenance marker
        ax = axes[2]
        dev_pts = [
            ('53_E_3F_Ph (P1)\n25/25 sens.', rows[0]['clogp'], rows[0]['qed'], '#0284c7', '*', 140, (-0.52, 0.012)),
            ('53 (Z/E-Br, P2)\n30/30 sens.', rows[2]['clogp'], rows[2]['qed'], '#1b7f79', 'o', 85, (-0.65, 0.014)),
            ('6/39 (P3)\n29/30 sens.', rows[3]['clogp'], rows[3]['qed'], '#b45309', 'o', 85, (0.06, -0.022)),
            ('3CN_Ph (bk)', rows[5]['clogp'], rows[5]['qed'], '#dc2626', '*', 110, (-0.38, -0.018)),
            ('3pyridyl_NH (bk)', rows[6]['clogp'], rows[6]['qed'], '#7c3aed', '*', 110, (0.06, 0.004)),
        ]
        for lbl, cx, cy, col, mk, sz, (dx, dy) in dev_pts:
            ax.scatter(cx, cy, color=col, marker=mk, s=sz, edgecolor='black', lw=0.5, zorder=4)
            ax.annotate(lbl, (cx, cy), xytext=(cx + dx, cy + dy), fontsize=6.0)
        ax.scatter([], [], color='#374151', marker='*', s=95, label='Rational analogue')
        ax.scatter([], [], color='#374151', marker='o', s=65, label='Mol2Mol generated')
        ax.set_xlabel('cLogP')
        ax.set_ylabel('QED')
        ax.set_title('C. Developability & provenance')
        ax.set_xlim(1.9, 4.45)
        ax.set_ylim(0.48, 0.75)
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.8, loc='lower left')

        fig.suptitle('TG2Scout Deliverable #2 — Integrated Lead Portfolio (QM + Developability + Explicit-Solvent MD + Sensitivity Docking)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(out_dir / 'deliverable_02_summary.png', dpi=150)
        plt.close(fig)

    # report.md
    lines = [
        f'# TG2Scout Deliverable #2 — Integrated Portfolio Package (`{did}`)',
        '',
        'Reproducible, hash-verified portfolio checkpoint uniting all post-Deliverable #1 evidence in **separate columns** (no composite scores; zero new docking, QM, or MD performed). **Deliverable #1 (`runs/active_deliverable.json` / `portfolio_candidates`) remains frozen and untouched.**',
        '',
        '## Updated portfolio ranking (5 lead rows across Priorities 1–3 + 2 MD-evaluated backups)',
        '',
        '| Priority | Entry (idx) | Origin | Parent ChEMBL (Ki) | Twist (°) | ΔE_eno | MW / cLogP / TPSA | QED / SA | Glu329 top-1 | His335 top-1 | MD RMSD med (2nd-half, %<2.5Å) | TRP241 / GLN276-H₂O |',
        '|---:|---|---|---|---:|---:|---|---|---|---|---|---|',
    ]
    for r in rows:
        p_str = str(r['priority']) if r['priority'] is not None else 'backup'
        idx_str = f" (idx {r['candidate_index']})" if r['candidate_index'] is not None else ''
        lines.append(
            f"| {p_str} | `{r['entry_id']}`{idx_str} | `{r['origin']}` | {r['parent_molecule_chembl_id']} ({r['parent_ki_nm']:.0f} nM) "
            f"| {r['warhead_twist_deg']:.1f} | {r['delta_E_enolate_kcal_mol']:.2f} "
            f"| {r['mw']:.0f} / {r['clogp']:.2f} / {r['tpsa']:.1f} | {r['qed']:.3f} / {r['sa_score']:.2f} "
            f"| {r['glu329_clean_top1']} | {r['his335_clean_top1']} "
            f"| {r['md_ligand_rmsd_med_A']:.3f} Å ({r['md_ligand_rmsd_2nd_half_med_A']:.3f}, {r['md_pct_lt_2p5A']:.0f}%) "
            f"| {r['md_trp241_direct_pct']:.0f}% / {r['md_gln276_h2o_bridge_pct']:.0f}% |"
        )

    lines += [
        '',
        '## Provenance & decision highlights',
        '',
        '- **Priority 1 — `53_E_3F_Ph` (`rational_planar_analogue`):** designed after `53` MD & QM showed a twisted `(Z)`-Br-cinnamamide. Achieves **full evidence parity** (`Glu329 5/5 / 5/5 / 5/5`, `His335 5/5 / 5/5 / 5/5`, `ASN333:ND2` `25/25`, `0` rebuilt exceptions), dead-flat **`0.1°` conjugation**, **`−61 Da` / `−0.62 cLogP`** vs `53`, and the **tightest explicit-solvent MD pose (`2.216 Å`, `96% < 2.5 Å`, `−3.98 kcal/mol` strain drop)**. Exported: [docked SDF](poses/priority1_53_E_3F_Ph_baseline_leader.sdf) · [MD final PDB](poses/priority1_53_E_3F_Ph_md_final_dry.pdb).',
        '- **Priority 2 — `53_E_Br_isomer` (`rational_isomer_flip`) & `candidate_053_site_01_stereo_01` (`mol2mol_generated`, idx 53):** share the identical saturated covalent adduct (`Glu329` `5/5`, `His335` `5/5`, `MD 2.603 Å`, `TRP241 99%`, `ASN333 36%`, `GLN276-H₂O 74%`). The `(E)` isomer restores planar conjugation (`5.3°` vs `50.6°`). Exported: [docked SDF](poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf) · [MD final PDB](poses/priority2_53_md_final_dry.pdb).',
        '- **Priority 3 — `candidate_006_site_01_stereo_01` (`mol2mol_generated`, idx 6 & 39 alias):** demoted from Deliverable #1 Priority 1 because explicit-solvent MD drifted at `0.22 ns` to **`5.376 Å`** (`6.225 Å` 2nd-half, losing direct `GLN276`, `7%` water-bridged) and carried one `mp0` Glu329 seed 5101 exception. Note: `cand_039` has an unspecified alkene (`(Z)` QM row `2.7°`, `−8.93`). Exported: [docked SDF](poses/priority3_6_39_stereo01_core02_refined_baseline_leader.sdf) · [MD final PDB](poses/priority3_6_39_md_final_dry.pdb).',
        '- **Backups (`53_E_3CN_Ph`, `53_E_3pyridyl_NH`):** evaluated by QM, developability, 3-seed docking, and `1 ns` MD (`4.055 Å` / `100% TRP241` / `79% GLN276-H₂O` and `6.074 Å` / `82% GLN276-H₂O`); full Glu329/His335 sensitivity pending.',
        '- **Safety flags:** `0` PAINS and `0` non-warhead Brenk alerts across all 7 portfolio rows; all sit below TPSA `120–131.6 Å²` (Egan GI-absorbable).',
        '',
        '## Query in DuckDB',
        '',
        '```sql',
        'SELECT priority, entry_id, candidate_index, origin, parent_molecule_chembl_id,',
        '       generation_nll, warhead_twist_deg, delta_E_enolate_kcal_mol,',
        '       glu329_clean_top1, his335_clean_top1, md_ligand_rmsd_med_A, md_pct_lt_2p5A',
        'FROM portfolio_candidates_v2',
        'ORDER BY priority NULLS LAST, md_ligand_rmsd_med_A;',
        '```',
        '',
        '## Limits',
        '',
        '- **Provenance distinction:** `53_E_3F_Ph`, `53_E_Br_isomer`, `53_E_3CN_Ph`, and `53_E_3pyridyl_NH` are **rational follow-up analogues**, not raw outputs of the initial Mol2Mol run (`mol2mol_generated`).',
        '- **Computational proxies only:** `ΔE_enolate`, `1 ns` single-trajectory OpenMM MD, and rigid-receptor docking do not measure equilibrium ΔG, `k_inact/K_I`, off-target selectivity, or celiac disease efficacy. Biochemical TG2 gluten-deamidation assays are required next.',
        '- **Non-comparability:** MMFF94 strain metrics are strictly within-molecule and never subtracted across different compounds.',
        '',
        '## Package files & upstream reports',
        '',
        '- Package: [deliverable_02_candidates.csv](deliverable_02_candidates.csv) · [deliverable_02_leads.csv](deliverable_02_leads.csv) · [deliverable_02_leads.smi](deliverable_02_leads.smi) · [deliverable_02_summary.png](deliverable_02_summary.png) · [deliverable_02_summary.pdf](deliverable_02_summary.pdf) · [deliverable_02.json](deliverable_02.json)',
        f"- Upstream: [Deliverable #1](../../deliverable/{d1_dir.name}/report.md) · [Reactivity & developability](../../reactivity_developability/{rx_dir.name}/report.md) · [Baseline MD](../../md_stability/{md_base_dir.name}/report.md) · [Planar analogues 53](../../planar_analogues_53/{pa_dir.name}/report.md) · [Analogue MD](../../md_analogues_53/{md_an_dir.name}/report.md) · [53_E_3F_Ph sensitivity](../../sensitivity_53_E_3F_Ph/{sens_3f_dir.name}/report.md)",
        '',
    ]
    (out_dir / 'report.md').write_text('\n'.join(lines))

    input_paths = [
        cfg_path,
        Path(__file__),
        ROOT / 'scripts/deliverable/export_deliverable_02.r',
        d1_dir / 'deliverable.json',
        d1_dir / 'deliverable_leads.csv',
        rx_dir / 'reactivity_developability.json',
        rx_dir / 'warhead_reactivity.csv',
        rx_dir / 'developability_profile.csv',
        md_base_dir / 'md_stability.json',
        md_base_dir / md_base['systems']['9BC2_native']['metrics_json'],
        md_base_dir / md_base['systems']['lead_53_refined']['metrics_json'],
        md_base_dir / md_base['systems']['lead_6_39_refined']['metrics_json'],
        pa_dir / 'planar_analogues_53.json',
        md_an_dir / 'md_analogues_53.json',
        md_an_dir / md_an['systems']['53_E_3F_Ph']['metrics_json'],
        md_an_dir / md_an['systems']['53_E_3CN_Ph']['metrics_json'],
        md_an_dir / md_an['systems']['53_E_3pyridyl_NH']['metrics_json'],
        sens_3f_dir / 'sensitivity.json',
        *pose_copies.values(),
    ]
    output_files = [
        'deliverable_02_candidates.csv',
        'deliverable_02_leads.csv',
        'deliverable_02_leads.smi',
        'deliverable_02_summary.png',
        'deliverable_02_summary.pdf',
        'report.md',
        *[f'poses/{k}' for k in sorted(pose_copies)],
    ]
    manifest = {
        'deliverable_id': did,
        'status': 'complete',
        'new_docking_performed': False,
        'new_qm_performed': False,
        'new_md_performed': False,
        'db_table': 'deliverable_02_evidence',
        'db_view': 'portfolio_candidates_v2',
        'source_runs': {
            'deliverable_01_dir': cfg['deliverable_01_dir'],
            'reactivity_dir': cfg['reactivity_dir'],
            'md_baseline_dir': cfg['md_baseline_dir'],
            'planar_analogues_dir': cfg['planar_analogues_dir'],
            'md_analogues_dir': cfg['md_analogues_dir'],
            'sensitivity_3f_dir': cfg['sensitivity_3f_dir'],
        },
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in input_paths},
        'output_sha256': {f: sha(out_dir / f) for f in output_files},
    }
    save_json(out_dir / 'deliverable_02.json', manifest)

    pointer = {
        'deliverable_id': did,
        'manifest': str((out_dir / 'deliverable_02.json').relative_to(ROOT)),
        'manifest_sha256': sha(out_dir / 'deliverable_02.json'),
        'report': str((out_dir / 'report.md').relative_to(ROOT)),
        'candidates_csv': str((out_dir / 'deliverable_02_candidates.csv').relative_to(ROOT)),
        'leads_csv': str((out_dir / 'deliverable_02_leads.csv').relative_to(ROOT)),
        'leads_smi': str((out_dir / 'deliverable_02_leads.smi').relative_to(ROOT)),
        'db_table': 'deliverable_02_evidence',
        'db_view': 'portfolio_candidates_v2',
    }
    save_json(ROOT / cfg['pointer_path'], pointer)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'files': len(output_files), 'rows': len(rows), 'leads': len(leads_rows)}), flush=True)


if __name__ == '__main__':
    main()
