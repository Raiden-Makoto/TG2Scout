"""Generate deterministic CSVs, 3-panel figure, and report.md for 53_E_3F_Ph sensitivity docking."""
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
    manifest = json.loads((run_dir / 'sensitivity.json').read_text())
    if manifest['status'] != 'complete':
        raise ValueError(f'Sensitivity run not complete: {manifest["status"]}')

    cfg = manifest['configuration']
    variants = cfg['variants']
    base_score = manifest['variant_results']['baseline_HIP']['median_score_kcal_mol']

    summary_rows = []
    seed_rows = []
    native_rows = []

    for v in variants:
        vid = v['id']
        ng = manifest['native_gates'][vid]
        vr = manifest['variant_results'][vid]
        shift = round(vr['median_score_kcal_mol'] - base_score, 3) if vr['median_score_kcal_mol'] is not None else None
        summary_rows.append({
            'variant_id': vid,
            'panel': v['panel'],
            'label': v['label'],
            'native_passed': f"{ng['passed_seeds']}/{ng['total_seeds']}",
            'native_top1_rmsd_med_A': ng['top1_rmsd_median_A'],
            'valid_poses': vr['valid_poses'],
            'clean_poses': vr['clean_poses'],
            'clean_top1_seeds': f"{vr['clean_top1_seeds']}/{vr['total_seeds']}",
            'target_family_top1_seeds': f"{vr['target_family_top1_seeds']}/{vr['total_seeds']}",
            'strict_clean_target_top1_seeds': f"{vr['strict_clean_target_top1_seeds']}/{vr['total_seeds']}",
            'rebuilt_exception_seeds': vr['rebuilt_exception_seeds'],
            'median_score_kcal_mol': vr['median_score_kcal_mol'],
            'score_shift_vs_baseline_kcal_mol': shift,
            'target_rmsd_med_A': vr['target_rmsd_median_A'],
            'core_rmsd_med_A': vr['core_rmsd_median_A'],
            'asn333_hbond_seeds': f"{vr['asn333_nd2_hbond_seeds']}/{vr['total_seeds']}",
            'his335_contact_seeds': f"{vr['his335_contact_seeds']}/{vr['total_seeds']}",
            'observed_hbonds_union': ';'.join(vr['observed_hbonds_union']) if vr['observed_hbonds_union'] else 'none',
            'local_mmff_penalty_med_kcal_mol': vr['local_mmff_penalty_median_kcal_mol'],
            'leader_sdf': vr['leader_sdf'] or '',
        })
        for nr in ng['seeds']:
            native_rows.append(nr)
        for sw in vr['seed_winners']:
            seed_rows.append({
                'variant_id': vid,
                'seed': sw['seed'],
                'status': sw['status'],
                'pose_index': sw.get('pose_index', ''),
                'score_kcal_mol': sw.get('score_kcal_mol', ''),
                'target_rmsd_A': sw.get('target_rmsd_A', ''),
                'target_family_hit': sw.get('target_family_hit', ''),
                'shared_core_rmsd_A': sw.get('shared_core_rmsd_A', ''),
                'observed_hbonds': ';'.join(sw.get('observed_hbonds', [])),
                'asn333_nd2_hbond': sw.get('asn333_nd2_hbond', ''),
                'his335_contact_4A': sw.get('his335_contact_4A', ''),
                'rebuilt_contact_atoms': ';'.join(sw.get('rebuilt_contact_atoms', [])),
                'rebuilt_contact_exception': sw.get('rebuilt_contact_exception', ''),
                'clean_target_top1': sw.get('clean_target_top1', ''),
                'local_mmff_penalty_kcal_mol': sw.get('local_mmff_penalty_kcal_mol', ''),
                'anchor_error_A': sw.get('anchor_error_A', ''),
                'cb_s_dist_A': sw.get('cb_s_dist_A', ''),
            })

    write_csv(run_dir / 'variant_summary.csv', summary_rows)
    write_csv(run_dir / 'seed_winners.csv', seed_rows)
    write_csv(run_dir / 'native_controls.csv', native_rows)

    # 3-panel deterministic figure
    v_ids = [v['id'] for v in variants]
    short_labels = ['base /\nHIP', 'Glu329\nmm-30', 'Glu329\nmp0', 'His335\nHID', 'His335\nHIE']
    v_colors = ['#0284c7', '#0f766e', '#0d9488', '#7c3aed', '#6d28d9']

    with PdfPages(run_dir / 'sensitivity_53_E_3F_Ph.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.9))

        # Panel A: Docking score strip + median across 5 variants
        ax = axes[0]
        ax.axhline(base_score, color='#6b7280', ls='--', lw=0.9, label=f'Baseline med ({base_score:.2f})')
        for i, vid in enumerate(v_ids):
            scores = [r['score_kcal_mol'] for r in manifest['variant_results'][vid]['seed_winners'] if r['status'] == 'clean_top1']
            xs = i + np.linspace(-0.14, 0.14, len(scores))
            ax.scatter(xs, scores, color=v_colors[i], s=48, zorder=4, edgecolor='white', lw=0.5)
            med = float(np.median(scores))
            ax.plot([i - 0.24, i + 0.24], [med, med], color='#111827', lw=2.0, zorder=5)
        ax.set_xticks(range(len(v_ids)), short_labels, fontsize=8.0)
        ax.set_ylabel('9BC2 docking score (kcal/mol)')
        ax.set_title('A. Top-1 score across receptor variants')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=7.2)

        # Panel B: Target-family RMSD to 53_E_3F_Ph baseline leader
        ax = axes[1]
        ax.axhline(2.0, color='#dc2626', ls='--', lw=1.0, label='2.0 Å family gate')
        for i, vid in enumerate(v_ids):
            rmsds = [r['target_rmsd_A'] for r in manifest['variant_results'][vid]['seed_winners'] if r['status'] == 'clean_top1']
            xs = i + np.linspace(-0.14, 0.14, len(rmsds))
            ax.scatter(xs, rmsds, color=v_colors[i], s=48, zorder=4, edgecolor='white', lw=0.5)
            med = float(np.median(rmsds))
            ax.plot([i - 0.24, i + 0.24], [med, med], color='#111827', lw=2.0, zorder=5)
        ax.set_xticks(range(len(v_ids)), short_labels, fontsize=8.0)
        ax.set_ylabel('Unfitted RMSD vs baseline leader (Å)')
        ax.set_title('B. Target-family pose recovery (5 seeds/variant)')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=7.2)

        # Panel C: Persistence counts across 5 variants
        ax = axes[2]
        x = np.arange(len(v_ids))
        w = 0.20
        tgt_cnt = [manifest['variant_results'][vid]['target_family_top1_seeds'] for vid in v_ids]
        his_cnt = [manifest['variant_results'][vid]['his335_contact_seeds'] for vid in v_ids]
        asn_cnt = [manifest['variant_results'][vid]['asn333_nd2_hbond_seeds'] for vid in v_ids]
        clean_reb = [5 - manifest['variant_results'][vid]['rebuilt_exception_seeds'] for vid in v_ids]
        ax.bar(x - 1.5 * w, tgt_cnt, width=w, color='#0284c7', label='Target ≤2.0 Å')
        ax.bar(x - 0.5 * w, his_cnt, width=w, color='#0f766e', label='His335 ≤4 Å')
        ax.bar(x + 0.5 * w, asn_cnt, width=w, color='#7c3aed', label='ASN333:ND2 HB')
        ax.bar(x + 1.5 * w, clean_reb, width=w, color='#6b7280', label='0 rebuilt contacts')
        ax.set_xticks(x, short_labels, fontsize=8.0)
        ax.set_yticks([0, 1, 2, 3, 4, 5])
        ax.set_ylim(0, 5.7)
        ax.set_ylabel('Winning seeds (out of 5)')
        ax.set_title('C. Pose & contact persistence')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=6.7, ncol=2, loc='lower left' if min(tgt_cnt) > 2 else 'upper right')

        fig.suptitle('53_E_3F_Ph — Glu329 Rotamer & His335 Protonation Sensitivity Docking (2,500 GPU searches)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'sensitivity_53_E_3F_Ph.png', dpi=150)
        plt.close(fig)

    # report.md
    by_id = {r['variant_id']: r for r in summary_rows}
    glu_str = f"{by_id['baseline_HIP']['strict_clean_target_top1_seeds']} / {by_id['glu329_mm_30']['strict_clean_target_top1_seeds']} / {by_id['glu329_mp0']['strict_clean_target_top1_seeds']}"
    his_str = f"{by_id['baseline_HIP']['strict_clean_target_top1_seeds']} / {by_id['his335_HID']['strict_clean_target_top1_seeds']} / {by_id['his335_HIE']['strict_clean_target_top1_seeds']}"
    lines = [
        '# Glu329 & His335 Sensitivity Docking — `53_E_3F_Ph`',
        '',
        f"Seeds: `{cfg['seeds']}` (`50` runs/seed, `2,500` total Apple M3 Pro GPU searches across `9BC2_native` controls and `53_E_3F_Ph`). Strict clean top-1 requires `target_rmsd <= 2.0 Å`, zero severe overlaps, and zero repaired-atom contacts.",
        '',
        '| Variant | Panel | Native gate (med Å) | Valid / Clean | Target top-1 | Strict clean top-1 | Score med (Δ vs base) | Target RMSD med (Å) | Core RMSD med (Å) | ASN333:ND2 | His335 ≤4 Å | Rebuilt exc. | MMFF loc pen |',
        '|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|',
    ]
    for r in summary_rows:
        sh = f"{r['score_shift_vs_baseline_kcal_mol']:+.2f}"
        pen = f"{r['local_mmff_penalty_med_kcal_mol']:.2f}" if r['local_mmff_penalty_med_kcal_mol'] is not None else 'n/a'
        lines.append(
            f"| `{r['variant_id']}` | {r['panel']} | {r['native_passed']} ({r['native_top1_rmsd_med_A']:.2f}) "
            f"| {r['valid_poses']} / {r['clean_poses']} | {r['target_family_top1_seeds']} | {r['strict_clean_target_top1_seeds']} "
            f"| {r['median_score_kcal_mol']:.2f} ({sh}) | {r['target_rmsd_med_A']:.3f} | {r['core_rmsd_med_A']:.3f} "
            f"| {r['asn333_hbond_seeds']} | {r['his335_contact_seeds']} | {r['rebuilt_exception_seeds']} | {pen} |"
        )

    lines += [
        '',
        '## Parity comparison vs Deliverable #1 leads',
        '',
        f"- **`53_E_3F_Ph` (this run):** Glu329 strict clean top-1 **`{glu_str}`** (`base / mm_30 / mp0`) · His335 strict clean top-1 **`{his_str}`** (`HIP / HID / HIE`).",
        '- **`lead_53_refined` (Deliverable #1):** Glu329 `5/5 / 5/5 / 5/5` · His335 `5/5 / 5/5 / 5/5`.',
        '- **`lead_6_39_refined` (Deliverable #1):** Glu329 `5/5 / 5/5 / 4/5` (1 `mp0` Glu329 exception) · His335 `5/5 / 5/5 / 5/5`.',
        '',
        '## Limits',
        '',
        '- Dry, rigid-receptor docking tests sensitivity to Glu329 rotamer and His335 protonation state; it is not binding affinity (ΔG) or experimental kinetics (`k_inact/K_I`).',
        '- Local MMFF94 relaxation penalty is strictly within-molecule (`hydrogens_only − two_cap_atoms_fixed`).',
        '',
        '## Artifacts',
        '',
        '- [variant_summary.csv](variant_summary.csv) · [seed_winners.csv](seed_winners.csv) · [native_controls.csv](native_controls.csv)',
        '- [sensitivity_53_E_3F_Ph.png](sensitivity_53_E_3F_Ph.png) · [sensitivity_53_E_3F_Ph.pdf](sensitivity_53_E_3F_Ph.pdf) · [sensitivity.json](sensitivity.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = ['variant_summary.csv', 'seed_winners.csv', 'native_controls.csv',
               'sensitivity_53_E_3F_Ph.png', 'sensitivity_53_E_3F_Ph.pdf', 'report.md']
    rep_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'sensitivity.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/analogues/report_sensitivity_53_E_3F_Ph.r': sha(ROOT / 'scripts/analogues/report_sensitivity_53_E_3F_Ph.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', rep_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
