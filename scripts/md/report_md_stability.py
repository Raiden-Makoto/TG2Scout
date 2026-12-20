"""Generate deterministic CSVs, 3-panel figure, and report.md from MD metrics.json files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import median
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT = Path(__file__).resolve().parents[2]
POST_DOCK_BASELINES = {
    'lead_6_39_refined': 15.4526,
    'lead_53_refined': 20.2389,
}
POST_DOCK_LOCAL_MIN = {
    'lead_6_39_refined': 0.00,
    'lead_53_refined': 7.46,
}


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


def _med_iqr(vals):
    if not vals:
        return None, ''
    med = round(float(median(vals)), 2)
    iqr = f'{np.percentile(vals, 25):.2f}–{np.percentile(vals, 75):.2f}'
    return med, iqr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_dir')
    args = parser.parse_args()
    run_dir = ROOT / args.run_dir
    manifest = json.loads((run_dir / 'md_stability.json').read_text())
    if manifest['status'] != 'complete':
        raise ValueError(f'MD run not complete: {manifest["status"]}')

    systems = {}
    summary_rows = []
    ts_rows = []
    hb_rows = []
    strain_rows = []

    for sys_id in ('9BC2_native', 'lead_6_39_refined', 'lead_53_refined'):
        mpath = run_dir / manifest['systems'][sys_id]['metrics_json']
        m = json.loads(mpath.read_text())
        systems[sys_id] = m

        top_dir = next((h for h in m['hbonds'] if h['kind'] == 'direct'), None)
        top_wat = next((h for h in m['hbonds'] if h['kind'] == 'water_bridge'), None)

        complete_strain = [s for s in m['md_strain'] if s['status'] == 'complete']
        md_pen_med, md_pen_iqr = _med_iqr([s['penalty_kcal_mol'] for s in complete_strain])
        loc_med, loc_iqr = _med_iqr([s['local_min_excess_kcal_mol'] for s in complete_strain if 'local_min_excess_kcal_mol' in s])
        rmsd_relax_med = round(float(median([s['relax_heavy_rmsd_A'] for s in complete_strain if 'relax_heavy_rmsd_A' in s])), 3) if any('relax_heavy_rmsd_A' in s for s in complete_strain) else None
        amide_dev_med = round(float(median([s['amide_max_dev_deg'] for s in complete_strain if 'amide_max_dev_deg' in s])), 1) if any('amide_max_dev_deg' in s for s in complete_strain) else None

        dock_pen = POST_DOCK_BASELINES.get(sys_id)
        dock_loc = POST_DOCK_LOCAL_MIN.get(sys_id)
        strain_delta = round(md_pen_med - dock_pen, 2) if (md_pen_med is not None and dock_pen is not None) else None
        loc_delta = round(loc_med - dock_pen, 2) if (loc_med is not None and dock_pen is not None) else None

        summary_rows.append({
            'system_id': sys_id,
            'ns_per_day': m['run_stats']['ns_per_day'],
            'n_atoms': m['n_atoms'],
            'n_waters': m['n_waters'],
            'net_charge': m['net_charge'],
            'pocket_ca_rmsd_median_A': m['pocket_ca_rmsd_median_A'],
            'docked_to_prod0_ligand_rmsd_A': m.get('docked_to_prod0_ligand_rmsd_A', ''),
            'ligand_rmsd_median_A': m['ligand_rmsd_median_A'],
            'ligand_rmsd_iqr_A': f"{m['ligand_rmsd_iqr_A'][0]:.3f}-{m['ligand_rmsd_iqr_A'][1]:.3f}",
            'ligand_rmsd_second_half_median_A': m['ligand_rmsd_second_half_median_A'],
            'ligand_rmsd_pct_lt_2A': m['ligand_rmsd_pct_lt_2A'],
            'ligand_rmsd_pct_lt_2p5A': m['ligand_rmsd_pct_lt_2p5A'],
            'cb_s_range_A': f"{m['cb_s_min_A']:.3f}-{m['cb_s_max_A']:.3f}",
            'top_direct_hbond': f"{top_dir['signature']} ({top_dir['occupancy_pct']:.1f}%)" if top_dir else 'None >=5%',
            'top_water_bridge': f"{top_wat['signature']} ({top_wat['occupancy_pct']:.1f}%)" if top_wat else 'None >=5%',
            'post_dock_penalty_kcal_mol': dock_pen,
            'post_dock_local_min_excess_kcal_mol': dock_loc,
            'md_second_half_penalty_median_kcal_mol': md_pen_med,
            'md_second_half_penalty_iqr_kcal_mol': md_pen_iqr,
            'strain_delta_md_minus_dock_kcal_mol': strain_delta,
            'md_local_min_excess_median_kcal_mol': loc_med,
            'md_local_min_excess_iqr_kcal_mol': loc_iqr,
            'local_min_delta_vs_post_dock_kcal_mol': loc_delta,
            'md_relax_heavy_rmsd_median_A': rmsd_relax_med,
            'md_amide_max_dev_median_deg': amide_dev_med,
        })

        for r in m['timeseries']:
            ts_rows.append({'system_id': sys_id, **r})
        for h in m['hbonds']:
            hb_rows.append({'system_id': sys_id, **h})
        for s in complete_strain:
            e = s['energy_kcal_mol']
            el = s.get('local_min_energy_kcal_mol')
            loc_ex = s.get('local_min_excess_kcal_mol')
            strain_rows.append({
                'system_id': sys_id,
                'frame': s['frame'],
                'time_ns': s['time_ns'],
                'total_kcal_mol': round(e['total'], 4),
                'penalty_kcal_mol': round(s['penalty_kcal_mol'], 4),
                'delta_vs_post_dock_kcal_mol': round(s['penalty_kcal_mol'] - dock_pen, 4) if dock_pen is not None else '',
                'local_min_total_kcal_mol': round(el['total'], 4) if el is not None else '',
                'local_min_excess_kcal_mol': round(loc_ex, 4) if loc_ex is not None else '',
                'delta_local_min_vs_post_dock_kcal_mol': round(loc_ex - dock_pen, 4) if (loc_ex is not None and dock_pen is not None) else '',
                'relax_heavy_rmsd_A': s.get('relax_heavy_rmsd_A', ''),
                'amide_max_dev_deg': s.get('amide_max_dev_deg', ''),
            })

    write_csv(run_dir / 'md_summary.csv', summary_rows)
    write_csv(run_dir / 'rmsd_timeseries.csv', ts_rows)
    write_csv(run_dir / 'hbond_persistence.csv', hb_rows)
    write_csv(run_dir / 'md_strain_relief.csv', strain_rows)

    # 3-panel deterministic figure
    colors = {'9BC2_native': '#c48a1a', 'lead_6_39_refined': '#c93b2b', 'lead_53_refined': '#1b7f79'}
    labels = {'9BC2_native': '9BC2 native', 'lead_6_39_refined': 'Lead 1: 6/39', 'lead_53_refined': 'Lead 2: 53'}
    prod_ns = float(manifest['configuration']['production_ns'])
    half_win = f'{prod_ns / 2.0:g}–{prod_ns:g} ns'
    with PdfPages(run_dir / 'md_stability.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

        # Panel A: Ligand heavy-atom RMSD vs time
        ax = axes[0]
        for sys_id in ('9BC2_native', 'lead_6_39_refined', 'lead_53_refined'):
            ts = systems[sys_id]['timeseries']
            ax.plot([r['time_ns'] for r in ts], [r['ligand_rmsd_A'] for r in ts],
                    color=colors[sys_id], lw=1.3, alpha=0.9, label=labels[sys_id])
        ax.axhline(2.0, color='#6b7280', linestyle='--', lw=0.8, label='2.0 Å guide')
        ax.set_xlabel('Production time (ns)')
        ax.set_ylabel('Ligand heavy-atom RMSD vs docked (Å)')
        ax.set_title('A. Pose stability vs docked (pocket-Cα aligned)')
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7.5)

        # Panel B: Top H-bonds & water bridges for the two leads
        ax = axes[1]
        bar_items = []
        for sys_id in ('lead_6_39_refined', 'lead_53_refined'):
            top_hb = systems[sys_id]['hbonds'][:4]
            for h in top_hb:
                short_sig = h['signature'].replace(' ~ H2O ~ ', ' ~W~ ')
                prefix = '6/39' if sys_id == 'lead_6_39_refined' else '53'
                bar_items.append((f"[{prefix}] {short_sig}", h['occupancy_pct'], colors[sys_id], h['kind']))
        if bar_items:
            y_pos = np.arange(len(bar_items))[::-1]
            for yp, (lbl, occ, col, kind) in zip(y_pos, bar_items):
                ax.barh(yp, occ, color=col, alpha=0.85 if kind == 'direct' else 0.45,
                        hatch='' if kind == 'direct' else '//', edgecolor='white')
            ax.set_yticks(y_pos, [b[0] for b in bar_items], fontsize=6.5)
        ax.set_xlim(0, 105)
        ax.set_xlabel('Occupancy (%)')
        ax.set_title('B. Top direct (solid) & water-bridge (hatched) H-bonds')
        ax.grid(axis='x', alpha=0.2)

        # Panel C: Post-docking baseline vs thermal-stripped MD local-min MMFF94 excess
        ax = axes[2]
        positions = [1, 2]
        data_boxes = [
            [s['local_min_excess_kcal_mol'] for s in systems['lead_6_39_refined']['md_strain'] if s['status'] == 'complete' and 'local_min_excess_kcal_mol' in s],
            [s['local_min_excess_kcal_mol'] for s in systems['lead_53_refined']['md_strain'] if s['status'] == 'complete' and 'local_min_excess_kcal_mol' in s],
        ]
        if any(data_boxes):
            bp = ax.boxplot(
                [d if d else [np.nan] for d in data_boxes],
                positions=positions, widths=0.45, patch_artist=True,
            )
            for patch, col in zip(bp['boxes'], [colors['lead_6_39_refined'], colors['lead_53_refined']]):
                patch.set_facecolor(col)
                patch.set_alpha(0.35)
        ax.scatter([1], [POST_DOCK_BASELINES['lead_6_39_refined']], c='black', marker='D', s=55, zorder=5, label='Post-docking H-only baseline')
        ax.scatter([2], [POST_DOCK_BASELINES['lead_53_refined']], c='black', marker='D', s=55, zorder=5)
        ax.scatter([1, 2], [POST_DOCK_LOCAL_MIN['lead_6_39_refined'], POST_DOCK_LOCAL_MIN['lead_53_refined']],
                   c='#374151', marker='s', s=42, zorder=5, label='Frozen docking local-min excess')
        ax.set_xticks(positions, ['Lead 1: 6/39\n(ref 34.98)', 'Lead 2: 53\n(ref 88.06)'])
        ax.set_ylabel('Within-product MMFF94 excess (kcal/mol)')
        ax.set_title(f'C. Local-min strain: docking vs MD ({half_win})')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=7.0)

        fig.suptitle(f'TG2Scout Explicit-Solvent OpenMM MD ({prod_ns:g} ns × 3 systems, 300 K, 0.15 M NaCl)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'md_stability.png', dpi=150)
        plt.close(fig)

    # report.md
    bench = manifest['benchmark']
    cfg = manifest['configuration']
    precision = bench.get('precision', 'single')
    cutoff_nm = bench.get('cutoff_nm', cfg.get('nonbonded_cutoff_nm', 0.9))
    box_type = bench.get('box_type', 'PCA-aligned rectangular TIP3P box')
    lines = [
        f"# Explicit-Solvent OpenMM MD Stress-Test (`{prod_ns:g} ns × 3`)",
        '',
        f"Engine: **OpenMM {manifest['openmm_version']}** (`{bench['platform']}`, `{precision}` precision, PME cutoff `{cutoff_nm} nm`, HMR `3.0 amu`, 4 fs step) · Parameterization: **AmberTools ff14SB + GAFF2/AM1-BCC** (`C9B`, `C06`, `C53` covalent Cys277 adducts, `Cys370–Cys371` disulfide, `His335=HIP`, neutral `ACE`/`NME` caps at the 5 chain breaks) · Solvent: **{box_type}, 0.15 M NaCl**. RMSDs are measured against the docked starting pose after `pocket-Cα` alignment with periodic unwrapping; residue numbers match `9BC2` crystal numbering.",
        '',
        '| System | ns/day | Pocket Cα RMSD med (Å) | Ligand RMSD med [IQR] (Å) | 2nd-half med (Å) | % < 2.0 / 2.5 Å | Cβ–S range (Å) | Top direct H-bond | Top water bridge |',
        '|---|---:|---:|---|---:|---|---|---|---|',
    ]
    for r in summary_rows:
        lines.append(
            f"| `{r['system_id']}` | {r['ns_per_day']:.1f} | {r['pocket_ca_rmsd_median_A']:.3f} "
            f"| {r['ligand_rmsd_median_A']:.3f} [{r['ligand_rmsd_iqr_A']}] | {r['ligand_rmsd_second_half_median_A']:.3f} "
            f"| {r['ligand_rmsd_pct_lt_2A']:.1f}% / {r['ligand_rmsd_pct_lt_2p5A']:.1f}% | {r['cb_s_range_A']} "
            f"| {r['top_direct_hbond']} | {r['top_water_bridge']} |"
        )
    lines += [
        '',
        f'## Post-MD MMFF94 conformational strain (25 frames from {half_win})',
        '',
        'Panel C compares the **thermal-stripped MD local-min excess** (`two_cap_atoms_fixed − ref_e`, removing 300 K thermal `Bond+Angle` jitter and GAFF2/MMFF94 equilibrium bond mismatch while preserving the MD basin) against the 0 K post-docking H-only baseline and frozen docking local-min excess. Raw 300 K fixed-heavy-atom H-only penalties are reported separately for full transparency.',
        '',
        '| Lead | Post-docking H-only (kcal/mol) | Frozen dock local-min (kcal/mol) | MD local-min excess med [IQR] | Raw 300 K H-only med [IQR] | Relax RMSD med (Å) | Amide max dev med (°) |',
        '|---|---:|---:|---|---|---:|---:|',
    ]
    for r in summary_rows:
        if r['post_dock_penalty_kcal_mol'] is not None:
            loc_str = f"{r['md_local_min_excess_median_kcal_mol']:.2f} [{r['md_local_min_excess_iqr_kcal_mol']}]" if r['md_local_min_excess_median_kcal_mol'] is not None else 'n/a'
            raw_str = f"{r['md_second_half_penalty_median_kcal_mol']:.2f} [{r['md_second_half_penalty_iqr_kcal_mol']}]" if r['md_second_half_penalty_median_kcal_mol'] is not None else 'n/a'
            rel_str = f"{r['md_relax_heavy_rmsd_median_A']:.3f}" if r['md_relax_heavy_rmsd_median_A'] is not None else 'n/a'
            dev_str = f"{r['md_amide_max_dev_median_deg']:.1f}" if r['md_amide_max_dev_median_deg'] is not None else 'n/a'
            lines.append(
                f"| `{r['system_id']}` | {r['post_dock_penalty_kcal_mol']:.2f} | {r['post_dock_local_min_excess_kcal_mol']:.2f} "
                f"| {loc_str} | {raw_str} | {rel_str} | {dev_str} |"
            )

    lines += [
        '',
        '## Limits',
        '',
        f'- Single {prod_ns:g} ns trajectory per complex tests short-timescale solvated relaxation, local water bridging, and initial pose drift—it does not establish equilibrium binding free energies (ΔG), k_inact/K_I, or long-timescale (>100 ns) conformational switching.',
        '- Separate product-specific MMFF94 references (`34.98` vs `88.06 kcal/mol`) are never subtracted across compounds.',
        '- The 5 missing crystal loops are neutral-capped with gentle `1.0 kcal/mol/Å²` break-flanking Cα restraints rather than fabricated.',
        '',
        '## Artifacts',
        '',
        '- [md_summary.csv](md_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_relief.csv](md_strain_relief.csv)',
        '- [md_stability.png](md_stability.png) · [md_stability.pdf](md_stability.pdf) · [md_stability.json](md_stability.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = ['md_summary.csv', 'rmsd_timeseries.csv', 'hbond_persistence.csv', 'md_strain_relief.csv', 'md_stability.png', 'md_stability.pdf', 'report.md']
    rep_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'md_stability.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/md/report_md_stability.r': sha(ROOT / 'scripts/md/report_md_stability.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', rep_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
