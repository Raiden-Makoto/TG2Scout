"""Generate deterministic replicate comparison CSVs, 3-panel figure, and report.md."""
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


def _occ(hbonds, kind, residue_prefix):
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
    manifest = json.loads((run_dir / 'md_replicates_53.json').read_text())
    if manifest['status'] != 'complete':
        raise ValueError(f'Replicate MD run not complete: {manifest["status"]}')

    cfg = manifest['configuration']
    s1_base_dir = ROOT / cfg['seed1_baseline_md_dir']
    s1_an_dir = ROOT / cfg['seed1_analogues_md_dir']
    s1_base_m = json.loads((s1_base_dir / 'md_stability.json').read_text())
    s1_an_m = json.loads((s1_an_dir / 'md_analogues_53.json').read_text())

    def load_verified(base_dir, man, key):
        mp = base_dir / man['systems'][key]['metrics_json']
        if sha(mp) != man['systems'][key]['metrics_sha256']:
            raise ValueError(f'Frozen Seed 1 metrics hash mismatch for {key}')
        return json.loads(mp.read_text())

    entries = [
        ('9BC2_native_s1', '9BC2_native', 'seed1_ref', 1.0, load_verified(s1_base_dir, s1_base_m, '9BC2_native')),
        ('53_E_3F_Ph_s1', '53_E_3F_Ph', 'seed1_ref', 1.0, load_verified(s1_an_dir, s1_an_m, '53_E_3F_Ph')),
        ('53_E_3F_Ph_rep2', '53_E_3F_Ph', 'seed2_new', 2.0, json.loads((run_dir / manifest['systems']['53_E_3F_Ph_rep2']['metrics_json']).read_text())),
        ('53_E_Br_s1', '53_E_Br', 'seed1_ref', 1.0, load_verified(s1_base_dir, s1_base_m, 'lead_53_refined')),
        ('53_E_Br_rep2', '53_E_Br', 'seed2_new', 2.0, json.loads((run_dir / manifest['systems']['53_E_Br_rep2']['metrics_json']).read_text())),
    ]

    summary_rows = []
    ts_rows = []
    hb_rows = []
    strain_rows = []

    for eid, lig, src, dur_ns, m in entries:
        top_dir = next((h for h in m['hbonds'] if h['kind'] == 'direct'), None)
        top_wat = next((h for h in m['hbonds'] if h['kind'] == 'water_bridge'), None)
        trp_pct = _occ(m['hbonds'], 'direct', 'TRP241:')
        asn_pct = _occ(m['hbonds'], 'direct', 'ASN333:')
        gln_wat_pct = _occ(m['hbonds'], 'water_bridge', 'GLN276')

        delta_loc_med, delta_loc_iqr = None, ''
        if src == 'seed2_new':
            complete = [s for s in m['md_strain'] if s['status'] == 'complete']
            delta_loc_med, delta_loc_iqr = _med_iqr([s['delta_local_min_vs_docked_kcal_mol'] for s in complete])
            for s in complete:
                strain_rows.append({
                    'system_id': eid,
                    'ligand': lig,
                    'frame': s['frame'],
                    'time_ns': s['time_ns'],
                    'total_kcal_mol': round(s['energy_kcal_mol']['total'], 4),
                    'local_min_total_kcal_mol': round(s['local_min_energy_kcal_mol']['total'], 4),
                    'docked_local_min_kcal_mol': round(m['docked_local_min_kcal_mol'], 4),
                    'delta_local_min_vs_docked_kcal_mol': round(s['delta_local_min_vs_docked_kcal_mol'], 4),
                    'relax_heavy_rmsd_A': s['relax_heavy_rmsd_A'],
                })

        summary_rows.append({
            'trajectory_id': eid,
            'ligand': lig,
            'source': src,
            'duration_ns': dur_ns,
            'ns_per_day': m['run_stats']['ns_per_day'],
            'pocket_ca_rmsd_med_A': m['pocket_ca_rmsd_median_A'],
            'ligand_rmsd_med_A': m['ligand_rmsd_median_A'],
            'ligand_rmsd_iqr_A': f"{m['ligand_rmsd_iqr_A'][0]:.3f}-{m['ligand_rmsd_iqr_A'][1]:.3f}",
            'first_ns_med_A': m.get('first_ns_ligand_rmsd_median_A', m['ligand_rmsd_median_A']),
            'second_ns_med_A': m.get('second_ns_ligand_rmsd_median_A', ''),
            'pct_lt_2p5A': m['ligand_rmsd_pct_lt_2p5A'],
            'first_ns_pct_lt_2p5A': m.get('first_ns_pct_lt_2p5A', m['ligand_rmsd_pct_lt_2p5A']),
            'second_ns_pct_lt_2p5A': m.get('second_ns_pct_lt_2p5A', ''),
            'cb_s_range_A': f"{m['cb_s_min_A']:.3f}-{m['cb_s_max_A']:.3f}",
            'trp241_direct_pct': trp_pct,
            'asn333_direct_pct': asn_pct,
            'gln276_water_bridge_pct': gln_wat_pct,
            'top_direct_hbond': f"{top_dir['signature']} ({top_dir['occupancy_pct']:.1f}%)" if top_dir else 'None >=5%',
            'top_water_bridge': f"{top_wat['signature']} ({top_wat['occupancy_pct']:.1f}%)" if top_wat else 'None >=5%',
            'md_vs_dock_local_min_delta_med_kcal_mol': delta_loc_med,
            'md_vs_dock_local_min_delta_iqr_kcal_mol': delta_loc_iqr,
        })

        for r in m['timeseries']:
            ts_rows.append({'trajectory_id': eid, 'ligand': lig, 'source': src, **r})
        if lig != '9BC2_native':
            for h in m['hbonds']:
                hb_rows.append({'trajectory_id': eid, 'ligand': lig, 'source': src, **h})

    write_csv(run_dir / 'replicate_summary.csv', summary_rows)
    write_csv(run_dir / 'rmsd_timeseries.csv', ts_rows)
    write_csv(run_dir / 'hbond_persistence.csv', hb_rows)
    write_csv(run_dir / 'md_strain_shift.csv', strain_rows)

    by_id = {r['trajectory_id']: r for r in summary_rows}
    m_map = {eid: m for eid, _, _, _, m in entries}

    # 3-panel deterministic figure
    with PdfPages(run_dir / 'md_replicates_53.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0))

        # Panel A: RMSD vs time (0-2.0 ns) overlaying Seed 1 + Seed 2
        ax = axes[0]
        styles = [
            ('9BC2_native_s1', '#c48a1a', ':', 1.2, '9BC2 native (s1, 1 ns)'),
            ('53_E_3F_Ph_s1', '#0284c7', '--', 1.2, '53_E_3F_Ph (s1, 1 ns)'),
            ('53_E_3F_Ph_rep2', '#0369a1', '-', 1.5, '53_E_3F_Ph (s2, 2 ns)'),
            ('53_E_Br_s1', '#1b7f79', '--', 1.2, '53-(E)/53 (s1, 1 ns)'),
            ('53_E_Br_rep2', '#0f766e', '-', 1.5, '53-(E)/53 (s2, 2 ns)'),
        ]
        for eid, col, ls, lw, lbl in styles:
            ts = m_map[eid]['timeseries']
            ax.plot([r['time_ns'] for r in ts], [r['ligand_rmsd_A'] for r in ts], color=col, ls=ls, lw=lw, alpha=0.92, label=lbl)
        ax.axhline(2.0, color='#6b7280', ls=':', lw=0.8)
        ax.axvline(1.0, color='#9ca3af', ls='--', lw=0.8, alpha=0.7)
        ax.set_xlabel('Production time (ns)')
        ax.set_ylabel('Ligand heavy-atom RMSD vs docked (Å)')
        ax.set_title('A. Replicate pose stability (0–2.0 ns)')
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.5, loc='upper left')

        # Panel B: Window-split median RMSD + % < 2.5 Å
        ax = axes[1]
        bars = [
            ('3F_Ph\ns1 0–1', by_id['53_E_3F_Ph_s1']['ligand_rmsd_med_A'], by_id['53_E_3F_Ph_s1']['pct_lt_2p5A'], '#38bdf8'),
            ('3F_Ph\ns2 0–1', by_id['53_E_3F_Ph_rep2']['first_ns_med_A'], by_id['53_E_3F_Ph_rep2']['first_ns_pct_lt_2p5A'], '#0284c7'),
            ('3F_Ph\ns2 1–2', by_id['53_E_3F_Ph_rep2']['second_ns_med_A'], by_id['53_E_3F_Ph_rep2']['second_ns_pct_lt_2p5A'], '#0369a1'),
            ('53-(E)\ns1 0–1', by_id['53_E_Br_s1']['ligand_rmsd_med_A'], by_id['53_E_Br_s1']['pct_lt_2p5A'], '#5eead4'),
            ('53-(E)\ns2 0–1', by_id['53_E_Br_rep2']['first_ns_med_A'], by_id['53_E_Br_rep2']['first_ns_pct_lt_2p5A'], '#14b8a6'),
            ('53-(E)\ns2 1–2', by_id['53_E_Br_rep2']['second_ns_med_A'], by_id['53_E_Br_rep2']['second_ns_pct_lt_2p5A'], '#0f766e'),
        ]
        xb = np.arange(len(bars))
        ax.bar(xb, [b[1] for b in bars], color=[b[3] for b in bars], width=0.62, edgecolor='white')
        ax.axhline(2.0, color='#374151', ls='--', lw=0.8, label='2.0 Å guide')
        ax.axhline(2.5, color='#dc2626', ls=':', lw=0.8, label='2.5 Å guide')
        for xi, (_, val, pct, _) in zip(xb, bars):
            ax.text(xi, val + 0.08, f'{val:.2f}Å\n({pct:.0f}%)', ha='center', va='bottom', fontsize=6.0, fontweight='bold')
        ax.set_xticks(xb, [b[0] for b in bars], fontsize=7.0)
        ax.set_ylim(0, max(b[1] for b in bars) + 1.15)
        ax.set_ylabel('Median ligand RMSD vs docked (Å)')
        ax.set_title('B. Window-split RMSD (% < 2.5 Å)')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=6.8, loc='upper left')

        # Panel C: Active-site contact persistence (Seed 1 vs Seed 2)
        ax = axes[2]
        keys = [('TRP241\n(direct)', 'trp241_direct_pct'), ('ASN333\n(direct)', 'asn333_direct_pct'), ('GLN276\n(H₂O bridge)', 'gln276_water_bridge_pct')]
        xc = np.arange(len(keys))
        wc = 0.19
        comp = [
            ('53_E_3F_Ph_s1', '#38bdf8', '3F_Ph s1 (1 ns)'),
            ('53_E_3F_Ph_rep2', '#0369a1', '3F_Ph s2 (2 ns)'),
            ('53_E_Br_s1', '#5eead4', '53-(E) s1 (1 ns)'),
            ('53_E_Br_rep2', '#0f766e', '53-(E) s2 (2 ns)'),
        ]
        for i, (eid, col, lbl) in enumerate(comp):
            ax.bar(xc + (i - 1.5) * wc, [by_id[eid][k] for _, k in keys], width=wc, color=col, label=lbl)
        ax.set_xticks(xc, [lbl for lbl, _ in keys], fontsize=8.0)
        ax.set_ylim(0, 110)
        ax.set_ylabel('Occupancy (%)')
        ax.set_title('C. Active-site H-bonds & GLN276 water bridge')
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize=6.5)

        fig.suptitle('Replicate & Time-Extension OpenMM MD — 53_E_3F_Ph vs 53-(E) (3.0 ns aggregate each, 300 K, 0.15 M NaCl)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        fig.savefig(run_dir / 'md_replicates_53.png', dpi=150)
        plt.close(fig)

    # report.md
    f1, f2 = by_id['53_E_3F_Ph_s1'], by_id['53_E_3F_Ph_rep2']
    b1, b2 = by_id['53_E_Br_s1'], by_id['53_E_Br_rep2']
    lines = [
        '# Replicate & Time-Extension OpenMM MD — `53_E_3F_Ph` vs `53-(E)` (`2 × 2.0 ns` + Seed 1 `1.0 ns`)',
        '',
        f"Engine: **OpenMM {manifest['openmm_version']}** (`{manifest['benchmark']['platform']}`, `single` precision, `0.9 nm` PME, HMR `3.0 amu`, `4 fs` step, PCA-aligned rectangular TIP3P box, `0.15 M NaCl`, `His335=HIP`). Combines frozen `1.0 ns` Seed 1 runs with fresh independent `2.0 ns` Seed 2 trajectories (`3.0 ns` aggregate per ligand; `53-(E)` and `53` share the identical saturated Cys277 covalent adduct).",
        '',
        '| Trajectory | Duration | Pocket Cα med (Å) | RMSD med [IQR] (Å) | 0–1 ns med | 1–2 ns med | % < 2.5 Å | Cβ–S (Å) | TRP241 dir | ASN333 dir | GLN276 H₂O | ΔE_loc MD−dock |',
        '|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---|',
    ]
    for r in summary_rows:
        s2_str = f"{r['second_ns_med_A']:.3f}" if r['second_ns_med_A'] != '' else '—'
        d_str = f"{r['md_vs_dock_local_min_delta_med_kcal_mol']:+.2f} [{r['md_vs_dock_local_min_delta_iqr_kcal_mol']}]" if r['md_vs_dock_local_min_delta_med_kcal_mol'] is not None else 'ref'
        lines.append(
            f"| `{r['trajectory_id']}` | {r['duration_ns']:.1f} ns | {r['pocket_ca_rmsd_med_A']:.3f} "
            f"| {r['ligand_rmsd_med_A']:.3f} [{r['ligand_rmsd_iqr_A']}] | {r['first_ns_med_A']:.3f} | {s2_str} "
            f"| {r['pct_lt_2p5A']:.1f}% | {r['cb_s_range_A']} "
            f"| {r['trp241_direct_pct']:.0f}% | {r['asn333_direct_pct']:.0f}% | {r['gln276_water_bridge_pct']:.0f}% | {d_str} |"
        )

    lines += [
        '',
        '## Replicate consistency takeaway',
        '',
        f"- **`53_E_3F_Ph` (3.0 ns aggregate):** Seed 1 **`{f1['ligand_rmsd_med_A']:.3f} Å`** (`{f1['pct_lt_2p5A']:.0f}% < 2.5 Å`) · Seed 2 **`{f2['ligand_rmsd_med_A']:.3f} Å`** (`0–1 ns: {f2['first_ns_med_A']:.3f}`, `1–2 ns: {f2['second_ns_med_A']:.3f}`, `{f2['pct_lt_2p5A']:.0f}% < 2.5 Å`) · `TRP241` **`{f1['trp241_direct_pct']:.0f}% / {f2['trp241_direct_pct']:.0f}%`** · `GLN276-H₂O` **`{f1['gln276_water_bridge_pct']:.0f}% / {f2['gln276_water_bridge_pct']:.0f}%`**.",
        f"- **`53-(E)/53` (3.0 ns aggregate):** Seed 1 **`{b1['ligand_rmsd_med_A']:.3f} Å`** (`{b1['pct_lt_2p5A']:.0f}% < 2.5 Å`) · Seed 2 **`{b2['ligand_rmsd_med_A']:.3f} Å`** (`0–1 ns: {b2['first_ns_med_A']:.3f}`, `1–2 ns: {b2['second_ns_med_A']:.3f}`, `{b2['pct_lt_2p5A']:.0f}% < 2.5 Å`) · `TRP241` **`{b1['trp241_direct_pct']:.0f}% / {b2['trp241_direct_pct']:.0f}%`** · `GLN276-H₂O` **`{b1['gln276_water_bridge_pct']:.0f}% / {b2['gln276_water_bridge_pct']:.0f}%`**.",
        '',
        '## Limits',
        '',
        '- Two independent trajectories (`1.0 ns` + `2.0 ns`) per ligand test short-timescale reproducibility and initial pose retention—not equilibrium free energies (ΔG), `k_inact/K_I`, or long-timescale (>100 ns) conformational switching.',
        '- Within-compound `ΔE_local_min (MD − docked)` compares each ligand strictly against its own docked local minimum.',
        '- Experimental TG2 gluten-deamidation assays remain required to measure potency, kinetics, and selectivity.',
        '',
        '## Artifacts',
        '',
        '- [replicate_summary.csv](replicate_summary.csv) · [rmsd_timeseries.csv](rmsd_timeseries.csv) · [hbond_persistence.csv](hbond_persistence.csv) · [md_strain_shift.csv](md_strain_shift.csv)',
        '- [md_replicates_53.png](md_replicates_53.png) · [md_replicates_53.pdf](md_replicates_53.pdf) · [md_replicates_53.json](md_replicates_53.json)',
        '',
    ]
    (run_dir / 'report.md').write_text('\n'.join(lines))

    derived = ['replicate_summary.csv', 'rmsd_timeseries.csv', 'hbond_persistence.csv',
               'md_strain_shift.csv', 'md_replicates_53.png', 'md_replicates_53.pdf', 'report.md']
    rep_manifest = {
        'status': 'complete',
        'source_manifest_sha256': sha(run_dir / 'md_replicates_53.json'),
        'seed1_baseline_manifest_sha256': sha(s1_base_dir / 'md_stability.json'),
        'seed1_analogues_manifest_sha256': sha(s1_an_dir / 'md_analogues_53.json'),
        'input_sha256': {
            str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
            'scripts/md/report_md_replicates_53.r': sha(ROOT / 'scripts/md/report_md_replicates_53.r'),
        },
        'output_sha256': {f: sha(run_dir / f) for f in derived},
    }
    save_json(run_dir / 'report.json', rep_manifest)
    print(json.dumps({'output': str(run_dir.relative_to(ROOT)), 'derived_files': len(derived)}), flush=True)


if __name__ == '__main__':
    main()
