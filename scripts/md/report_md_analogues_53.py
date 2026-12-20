"""Generate deterministic comparison CSVs, 3-panel figure, and report.md for planar analogue MD."""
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


def _occ_for(hbonds, kind, residue_prefix):
    hits = [h['occupancy_pct'] for h in hbonds if h['kind'] == kind and residue_prefix in h['signature']]
    return max(hits) if hits else 0.0


def _med_iqr(vals):
    if not vals:
        return None, ''
    return round(float(median(vals)), 2), f'{np.percentile(vals, 25):.2f}–{np.percentile(vals, 75):.2f}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_dir')
    args = parser.parse_args()
    run_dir = ROOT / args.run_dir
    manifest = json.loads((run_dir / 'md_analogues_53.json').read_text())
    if manifest['status'] != 'complete':
        raise ValueError(f'MD analogue run not complete: {manifest["status"]}')

    cfg = manifest['configuration']
    base_dir = ROOT / cfg['baseline_md_dir']
    base_manifest = json.loads((base_dir / 'md_stability.json').read_text())

    # Verify frozen baseline metrics SHA-256 before loading.
    systems = {}
    sources = {}
    for ref_id in ('9BC2_native', 'lead_53_refined'):
        mpath = base_dir / base_manifest['systems'][ref_id]['metrics_json']
        exp_sha = base_manifest['systems'][ref_id]['metrics_sha256']
        if sha(mpath) != exp_sha:
            raise ValueError(f'Frozen baseline MD metrics changed for {ref_id}')
        systems[ref_id] = json.loads(mpath.read_text())
        sources[ref_id] = 'baseline_md'

    new_ids = [s['id'] for s in cfg['systems']]
    for sid in new_ids:
        mpath = run_dir / manifest['systems'][sid]['metrics_json']
        systems[sid] = json.loads(mpath.read_text())
        sources[sid] = 'new_md'

    all_ids = ['9BC2_native', 'lead_53_refined', *new_ids]
    summary_rows = []
    ts_rows = []
    hb_rows = []
    strain_rows = []

    for sid in all_ids:
        m = systems[sid]
        src = sources[sid]
        top_dir = next((h for h in m['hbonds'] if h['kind'] == 'direct'), None)
        top_wat = next((h for h in m['hbonds'] if h['kind'] == 'water_bridge'), None)
        trp_pct = _occ_for(m['hbonds'], 'direct', 'TRP241:')
        asn_pct = _occ_for(m['hbonds'], 'direct', 'ASN333:')
        gln_wat_pct = _occ_for(m['hbonds'], 'water_bridge', 'GLN276')

        delta_loc_med = None
        delta_loc_iqr = ''
        rel_rmsd_med = None
        if src == 'new_md':
            complete = [s for s in m['md_strain'] if s['status'] == 'complete']
            delta_loc_med, delta_loc_iqr = _med_iqr([s['delta_local_min_vs_docked_kcal_mol'] for s in complete])
            if complete:
                rel_rmsd_med = round(float(median([s['relax_heavy_rmsd_A'] for s in complete])), 3)
            for s in complete:
                strain_rows.append({
                    'system_id': sid,
                    'frame': s['frame'],
                    'time_ns': s['time_ns'],
                    'total_kcal_mol': round(s['energy_kcal_mol']['total'], 4),
                    'local_min_total_kcal_mol': round(s['local_min_energy_kcal_mol']['total'], 4),
                    'docked_local_min_kcal_mol': round(m['docked_local_min_kcal_mol'], 4),
                    'delta_local_min_vs_docked_kcal_mol': round(s['delta_local_min_vs_docked_kcal_mol'], 4),
                    'delta_honly_vs_docked_kcal_mol': round(s['delta_honly_vs_docked_kcal_mol'], 4),
                    'relax_heavy_rmsd_A': s['relax_heavy_rmsd_A'],
                })

        summary_rows.append({
            'system_id': sid,
            'source': src,
            'ns_per_day': m['run_stats']['ns_per_day'],
            'n_atoms': m['n_atoms'],
            'pocket_ca_rmsd_median_A': m['pocket_ca_rmsd_median_A'],
            'ligand_rmsd_median_A': m['ligand_rmsd_median_A'],
            'ligand_rmsd_iqr_A': f"{m['ligand_rmsd_iqr_A'][0]:.3f}-{m['ligand_rmsd_iqr_A'][1]:.3f}",
            'ligand_rmsd_second_half_median_A': m['ligand_rmsd_second_half_median_A'],
            'pct_lt_2A': m['ligand_rmsd_pct_lt_2A'],
            'pct_lt_2p5A': m['ligand_rmsd_pct_lt_2p5A'],
            'cb_s_range_A': f"{m['cb_s_min_A']:.3f}-{m['cb_s_max_A']:.3f}",
            'trp241_direct_pct': trp_pct,
            'asn333_direct_pct': asn_pct,
            'gln276_water_bridge_pct': gln_wat_pct,
            'top_direct_hbond': f"{top_dir['signature']} ({top_dir['occupancy_pct']:.1f}%)" if top_dir else 'None >=5%',
            'top_water_bridge': f"{top_wat['signature']} ({top_wat['occupancy_pct']:.1f}%)" if top_wat else 'None >=5%',
            'md_vs_dock_local_min_delta_median_kcal_mol': delta_loc_med,
            'md_vs_dock_local_min_delta_iqr_kcal_mol': delta_loc_iqr,
            'relax_heavy_rmsd_median_A': rel_rmsd_med,
        })

        for r in m['timeseries']:
            ts_rows.append({'system_id': sid, 'source': src, **r})
        if sid != '9BC2_native':
            for h in m['hbonds']:
                hb_rows.append({'system_id': sid, 'source': src, **h})

    write_csv(run_dir / 'md_analogues_summary.csv', summary_rows)
    write_csv(run_dir / 'rmsd_timeseries.csv', ts_rows)
    write_csv(run_dir / 'hbond_persistence.csv', hb_rows)
    write_csv(run_dir / 'md_strain_shift.csv', strain_rows)

    # 3-panel deterministic figure
    colors = {
        '9BC2_native': '#c48a1a',
        'lead_53_refined': '#1b7f79',
        '53_E_3pyridyl_NH': '#7c3aed',
        '53_E_3F_Ph': '#0284c7',
        '53_E_3CN_Ph': '#dc2626',
    }
    labels = {
        '9BC2_native': '9BC2 native (ref)',
        'lead_53_refined': '53 parent (ref)',
        '53_E_3pyridyl_NH': '53_E_3pyridyl_NH',
        '53_E_3F_Ph': '53_E_3F_Ph',
        '53_E_3CN_Ph': '53_E_3CN_Ph',
    }
    prod_ns = float(cfg['production_ns'])
    half_win = f'{prod_ns / 2.0:g}–{prod_ns:g} ns'
    with PdfPages(run_dir / 'md_analogues_53.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0))

        # Panel A: 5-curve ligand heavy-atom RMSD vs docked pose
        ax = axes[0]
        for sid in all_ids:
            ts = systems[sid]['timeseries']
            ls = '--' if sources[sid] == 'baseline_md' else '-'
            alpha = 0.85 if sources[sid] == 'baseline_md' else 0.95
            ax.plot([r['time_ns'] for r in ts], [r['ligand_rmsd_A'] for r in ts],
                    color=colors[sid], lw=1.35, ls=ls, alpha=alpha, label=labels[sid])
        ax.axhline(2.0, color='#6b7280', ls=':', lw=0.9, label='2.0 Å guide')
        ax.set_xlabel('Production time (ns)')
        ax.set_ylabel('Ligand heavy-atom RMSD vs docked (Å)')
        ax.set_title('A. Pose stability vs docked (pocket-Cα aligned)')
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.8)

        # Panel B: Key H-bond / water-bridge occupancies (53 ref + 3 analogues)
        ax = axes[1]
        comp_ids = ['lead_53_refined', *new_ids]
        metrics_keys = [
            ('TRP241\n(direct)', 'trp241_direct_pct'),
            ('ASN333\n(direct)', 'asn333_direct_pct'),
            ('GLN276\n(H₂O bridge)', 'gln276_water_bridge_pct'),
        ]
        x = np.arange(len(metrics_keys))
        w = 0.19
        by_id = {r['system_id']: r for r in summary_rows}
        for i, sid in enumerate(comp_ids):
            vals = [by_id[sid][k] for _, k in metrics_keys]
            ax.bar(x + (i - 1.5) * w, vals, width=w, color=colors[sid], alpha=0.88, label=labels[sid])
        ax.set_xticks(x, [lbl for lbl, _ in metrics_keys], fontsize=8.0)
        ax.set_ylim(0, 108)
        ax.set_ylabel('Occupancy (%)')
        ax.set_title('B. Key active-site H-bonds & GLN276 water bridge')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=6.8)

        # Panel C: Within-compound ΔE_local_min (MD - docked)
        ax = axes[2]
        box_data = []
        for sid in new_ids:
            vals = [s['delta_local_min_vs_docked_kcal_mol'] for s in systems[sid]['md_strain'] if s['status'] == 'complete']
            box_data.append(vals if vals else [np.nan])
        bp = ax.boxplot(box_data, positions=[1, 2, 3], widths=0.5, patch_artist=True)
        for patch, sid in zip(bp['boxes'], new_ids):
            patch.set_facecolor(colors[sid])
            patch.set_alpha(0.38)
        ax.axhline(0.0, color='#374151', ls='--', lw=0.9, label='Docked local-min (0)')
        ax.set_xticks([1, 2, 3], ['3pyridyl_NH', '3F_Ph', '3CN_Ph'], fontsize=8.0)
        ax.set_ylabel('ΔE_local_min (MD − docked, kcal/mol)')
        ax.set_title(f'C. Within-compound strain shift ({half_win})')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=7.0)

        fig.suptitle(f'Planar Candidate 53 Analogues — Explicit-Solvent OpenMM MD ({prod_ns:g} ns each, 300 K, 0.15 M NaCl)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'md_analogues_53.png', dpi=150)
        plt.close(fig)

    # report.md
    bench = manifest['benchmark']
    ref53 = by_id['lead_53_refined']
    lines = [
        f"# Explicit-Solvent OpenMM MD — Top 3 Planar Candidate 53 Analogues (`{prod_ns:g} ns × 3`)",
        '',
        f"Engine: **OpenMM {manifest['openmm_version']}** (`{bench['platform']}`, `{bench.get('precision', 'single')}` precision, PME cutoff `{bench.get('cutoff_nm', cfg['nonbonded_cutoff_nm'])} nm`, HMR `3.0 amu`, 4 fs step) · Parameterization: **AmberTools ff14SB + GAFF2/AM1-BCC** (`PY3`, `F3P`, `CN3` with SYBYL `N.1` nitrile typing, `Cys370–Cys371` disulfide, `His335=HIP`, neutral `ACE`/`NME` caps at the 5 chain breaks) · Solvent: **PCA-aligned rectangular TIP3P box, 0.15 M NaCl**. Benchmarked directly against frozen `9BC2_native` and `lead_53_refined` trajectories from `{cfg['baseline_md_dir']}`.",
        '',
        '| System | Source | Pocket Cα med (Å) | Ligand RMSD med [IQR] (Å) | 2nd-half med (Å) | % < 2.0 / 2.5 Å | Cβ–S (Å) | TRP241 dir | ASN333 dir | GLN276 H₂O | ΔE_loc MD−dock med [IQR] |',
        '|---|---|---:|---|---:|---|---|---:|---:|---:|---|',
    ]
    for r in summary_rows:
        d_str = f"{r['md_vs_dock_local_min_delta_median_kcal_mol']:+.2f} [{r['md_vs_dock_local_min_delta_iqr_kcal_mol']}]" if r['md_vs_dock_local_min_delta_median_kcal_mol'] is not None else 'ref'
        lines.append(
            f"| `{r['system_id']}` | {r['source']} | {r['pocket_ca_rmsd_median_A']:.3f} "
            f"| {r['ligand_rmsd_median_A']:.3f} [{r['ligand_rmsd_iqr_A']}] | {r['ligand_rmsd_second_half_median_A']:.3f} "
            f"| {r['pct_lt_2A']:.1f}% / {r['pct_lt_2p5A']:.1f}% | {r['cb_s_range_A']} "
            f"| {r['trp241_direct_pct']:.0f}% | {r['asn333_direct_pct']:.0f}% | {r['gln276_water_bridge_pct']:.0f}% | {d_str} |"
        )

    lines += ['', '## Verdict vs `lead_53_refined` (`2.603 Å`, `TRP241 99%`, `ASN333 36%`, `GLN276-H₂O 74%`)', '']
    for sid in new_ids:
        r = by_id[sid]
        rmsd_cmp = 'lower (tighter)' if r['ligand_rmsd_median_A'] < ref53['ligand_rmsd_median_A'] else 'higher (more drift)'
        gln_cmp = 'matches/beats' if r['gln276_water_bridge_pct'] >= ref53['gln276_water_bridge_pct'] else 'below'
        lines.append(
            f"- **`{sid}`:** median RMSD **{r['ligand_rmsd_median_A']:.3f} Å** ({rmsd_cmp} than `53`'s `2.603 Å`), "
            f"`TRP241` **{r['trp241_direct_pct']:.0f}%**, `ASN333` **{r['asn333_direct_pct']:.0f}%**, "
            f"`GLN276` water bridge **{r['gln276_water_bridge_pct']:.0f}%** ({gln_cmp} `74%`); "
            f"top direct `{r['top_direct_hbond']}`, top water bridge `{r['top_water_bridge']}`."
        )

    lines += [
        '',
        '## Limits',
        '',
        f'- Single {prod_ns:g} ns trajectory per analogue tests short-timescale hydration, local water bridging, and initial pose drift—not equilibrium binding free energies (ΔG), k_inact/K_I, or long-timescale (>100 ns) conformational switching.',
        '- Within-compound `ΔE_local_min (MD − docked)` compares each molecule strictly against its own docked local minimum (never subtracted across different analogues).',
        '- The 5 missing crystal loops are neutral-capped with gentle `1.0 kcal/mol/Å²` break-flanking Cα restraints rather than fabricated.',
        '',
        '## Artifacts',
        '',
        '- [md_analogues_summary.csv](md_analogues_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_shift.csv](md_strain_shift.csv)',
        '- [md_analogues_53.png](md_analogues_53.png) · [md_analogues_53.pdf](md_analogues_53.pdf) · [md_analogues_53.json](md_analogues_53.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = ['md_analogues_summary.csv', 'rmsd_timeseries.csv', 'hbond_persistence.csv',
               'md_strain_shift.csv', 'md_analogues_53.png', 'md_analogues_53.pdf', 'report.md']
    rep_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'md_analogues_53.json'),
        'baseline_manifest_sha256': sha(base_dir / 'md_stability.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/md/report_md_analogues_53.r': sha(ROOT / 'scripts/md/report_md_analogues_53.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', rep_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
