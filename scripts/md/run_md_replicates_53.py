"""Fresh-seed 2 x 2.0 ns replicate OpenMM MD for 53_E_3F_Ph vs 53-(E)."""
import argparse
import hashlib
import json
import re
import sys
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import parmed as pmd
import openmm
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/md'))
import run_md_stability as mds
from run_md_analogues_53 import compute_analogue_mmff_strain


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def run_benchmark_two(sys_info, cfg):
    prmtop = app.AmberPrmtopFile(str(sys_info['prmtop']))
    inpcrd = app.AmberInpcrdFile(str(sys_info['inpcrd']))
    cutoff_nm = cfg['nonbonded_cutoff_nm']
    system = prmtop.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=cutoff_nm * unit.nanometers,
        constraints=app.HBonds,
    )
    integrator = openmm.LangevinMiddleIntegrator(
        cfg['temperature_kelvin'] * unit.kelvin, 1.0 / unit.picosecond, 4.0 * unit.femtoseconds
    )
    plat, props, precision = mds._make_platform()
    sim = app.Simulation(prmtop.topology, system, integrator, plat, props)
    sim.context.setPositions(inpcrd.positions)
    if inpcrd.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
    sim.minimizeEnergy(maxIterations=500)
    sim.step(250)
    t0 = time.monotonic()
    sim.step(2500)
    elapsed = time.monotonic() - t0
    ns_per_day = (0.010 / elapsed) * 86400.0
    equil_steps = (
        (cfg['equil_nvt_ps'] * 1000.0 / 2.0)
        + (cfg['equil_npt_restraint_ps'] * 1000.0 / 2.0)
        + (cfg['equil_npt_free_pocket_ps'] * 1000.0 / 4.0)
    )
    prod_steps = cfg['production_ns'] * 1e6 / 4.0
    proj_min = 2.0 * (equil_steps + prod_steps) * (elapsed / 2500.0) / 60.0 + 3.0
    return {
        'platform': plat.getName(),
        'precision': precision,
        'cutoff_nm': cutoff_nm,
        'box_type': 'PCA-aligned rectangular TIP3P box',
        'ns_per_day': round(ns_per_day, 2),
        'projected_total_minutes': round(proj_min, 1),
    }


def add_window_splits(metrics):
    ts = metrics['timeseries']
    first = np.array([r['ligand_rmsd_A'] for r in ts if r['time_ns'] <= 1.0001], dtype=float)
    second = np.array([r['ligand_rmsd_A'] for r in ts if r['time_ns'] > 1.0001], dtype=float)
    metrics['first_ns_ligand_rmsd_median_A'] = round(float(np.median(first)), 3) if len(first) else None
    metrics['second_ns_ligand_rmsd_median_A'] = round(float(np.median(second)), 3) if len(second) else None
    metrics['first_ns_pct_lt_2p5A'] = round(float(100.0 * np.mean(first < 2.5)), 1) if len(first) else None
    metrics['second_ns_pct_lt_2p5A'] = round(float(100.0 * np.mean(second < 2.5)), 1) if len(second) else None
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/md_replicates_53.toml')
    parser.add_argument('--resume-dir', default=None)
    parser.add_argument('--reanalyze', action='store_true')
    args = parser.parse_args()
    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())
    systems_cfg = cfg['systems']

    if args.resume_dir:
        out_dir = ROOT / args.resume_dir
        manifest = json.loads((out_dir / 'md_replicates_53.json').read_text())
        manifest['input_sha256'][str(Path(__file__).relative_to(ROOT))] = sha(Path(__file__))
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)
        input_files = [
            cfg_path,
            Path(__file__),
            ROOT / 'scripts/md/run_md.sh',
            ROOT / 'scripts/md/run_md_stability.py',
            ROOT / 'scripts/md/run_md_analogues_53.py',
            ROOT / 'scripts/md/run_md_replicates_53.r',
            ROOT / cfg['base_receptor_pdb'],
            ROOT / cfg['seed1_baseline_md_dir'] / 'md_stability.json',
            ROOT / cfg['seed1_analogues_md_dir'] / 'md_analogues_53.json',
            *[ROOT / s['pose_sdf'] for s in systems_cfg],
        ]
        manifest = {
            'status': 'preparing',
            'configuration': cfg,
            'openmm_version': openmm.__version__,
            'parmed_version': pmd.__version__,
            'systems': {},
            'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in input_files},
        }
    protein_res = mds.parse_protein_pdb(ROOT / cfg['base_receptor_pdb'])
    save_json(out_dir / 'md_replicates_53.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'systems': [s['id'] for s in systems_cfg], 'production_ns_each': cfg['production_ns'], 'resumed': bool(args.resume_dir)}), flush=True)

    built = {}
    for s in systems_cfg:
        sys_id = s['id']
        resname = s['resname']
        n_lig = int(s['n_ligand_heavy'])
        sys_dir = out_dir / 'systems' / sys_id
        sys_dir.mkdir(parents=True, exist_ok=True)
        tleap_dir = sys_dir / 'raw' / 'tleap'
        param_dir = sys_dir / 'raw' / 'param'
        if args.resume_dir and (tleap_dir / 'complex_hmr.prmtop').exists() and (tleap_dir / 'complex.inpcrd').exists():
            print(f'Reusing existing parameterized Amber system for {sys_id} ({resname})...', flush=True)
            cov = mds._reload_covalent_info(param_dir, ROOT / s['pose_sdf'], n_lig, resname)
            struct_obj = pmd.load_file(str(tleap_dir / 'complex_hmr.prmtop'), str(tleap_dir / 'complex.inpcrd'))
            net_charge = sum(a.charge for a in struct_obj.atoms)
            probe_out = (tleap_dir / 'tleap_probe.log').read_text() if (tleap_dir / 'tleap_probe.log').exists() else ''
            m_wat = re.search(r'Added\s+(\d+)\s+residues', probe_out)
            n_wat = int(m_wat.group(1)) if m_wat else sum(1 for r in struct_obj.residues if r.name in ('WAT', 'HOH', 'SOL', 'TIP3'))
            build_txt = (tleap_dir / 'build.leap').read_text() if (tleap_dir / 'build.leap').exists() else ''
            m_na = re.search(r'addIonsRand mol Na\+\s+(\d+)', build_txt)
            m_cl = re.search(r'addIonsRand mol Cl-\s+(\d+)', build_txt)
            n_na = int(m_na.group(1)) if m_na else sum(1 for r in struct_obj.residues if r.name in ('Na+', 'NA'))
            n_cl = int(m_cl.group(1)) if m_cl else sum(1 for r in struct_obj.residues if r.name in ('Cl-', 'CL'))
            info = {
                'prmtop': tleap_dir / 'complex_hmr.prmtop',
                'inpcrd': tleap_dir / 'complex.inpcrd',
                'start_pdb': tleap_dir / 'complex_start.pdb',
                'n_atoms': len(struct_obj.atoms),
                'n_waters': n_wat,
                'n_na': n_na,
                'n_cl': n_cl,
                'net_charge': float(round(net_charge, 6)),
                'orig_to_tleap': mds._orig_to_tleap_map(protein_res, cfg),
                'tleap_dir': tleap_dir,
            }
        else:
            print(f'Building covalent Amber system for {sys_id} ({resname})...', flush=True)
            cov = mds.build_covalent_residue(sys_dir, ROOT / s['pose_sdf'], n_lig, resname, protein_res)
            if cov['attn_lines']:
                print(f'  [{sys_id}] parmchk2 ATTN count: {len(cov["attn_lines"])}', flush=True)
            info = mds.build_solvated_system(sys_dir, protein_res, cov, cfg)
        built[sys_id] = (sys_dir, cov, info, s)
        print(f'  [{sys_id}] atoms={info["n_atoms"]}, waters={info["n_waters"]}, Na={info["n_na"]}, Cl={info["n_cl"]}, netQ={info["net_charge"]:.4f}, ATTN={len(cov["attn_lines"])}', flush=True)

    if args.resume_dir and 'benchmark' in manifest:
        bench = manifest['benchmark']
        print(f'Reusing benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day', flush=True)
    else:
        bench = run_benchmark_two(built[systems_cfg[0]['id']][2], cfg)
        manifest['benchmark'] = bench
        print(f'Benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day -> projected total {bench["projected_total_minutes"]} min', flush=True)
        if bench['projected_total_minutes'] > cfg['max_projected_total_minutes']:
            manifest['status'] = 'paused_benchmark_budget'
            save_json(out_dir / 'md_replicates_53.json', manifest)
            print('Paused at benchmark gate: projected time exceeds max_projected_total_minutes.', flush=True)
            return

    for s in systems_cfg:
        sys_id = s['id']
        sys_dir, cov, info, scfg = built[sys_id]
        metrics_path = sys_dir / 'metrics.json'
        if args.resume_dir and sys_id in manifest['systems'] and metrics_path.exists() and not args.reanalyze:
            print(f'  [{sys_id}] already complete, skipping.', flush=True)
            continue
        dcd_path = sys_dir / 'raw' / 'prod_solvated.dcd'
        csv_path = sys_dir / 'raw' / 'prod_state.csv'
        if args.resume_dir and dcd_path.exists() and csv_path.exists() and dcd_path.stat().st_size > 1_000_000:
            print(f'  [{sys_id}] reusing completed trajectory ({dcd_path.stat().st_size / 1e6:.1f} MB)...', flush=True)
            run_stats = json.loads(metrics_path.read_text()).get('run_stats', {}) if metrics_path.exists() else {}
            if not run_stats:
                ns_per_day = 0.0
                rows = [l for l in csv_path.read_text().splitlines() if l.strip() and not l.startswith('#')]
                if rows:
                    try:
                        ns_per_day = float(rows[-1].split(',')[-1])
                    except ValueError:
                        ns_per_day = 0.0
                run_stats = {
                    'platform': bench['platform'],
                    'precision': bench.get('precision', 'single'),
                    'ns_per_day': round(ns_per_day, 2),
                    'resumed_from_saved_dcd': True,
                }
        else:
            run_stats = mds.run_simulation(sys_id, sys_dir, info, cfg, int(scfg['seed']))

        metrics = mds.analyze_trajectory(sys_id, sys_dir, info, cov, cfg)
        add_window_splits(metrics)
        print(f'  [{sys_id}] Computing within-compound post-MD MMFF94 strain on {len(metrics["strain_snapshots"])} frames...', flush=True)
        strain_out = compute_analogue_mmff_strain(sys_id, scfg['pose_sdf'], int(scfg['n_ligand_heavy']), metrics['strain_snapshots'], cfg)
        metrics.pop('strain_snapshots', None)
        metrics.update(
            run_stats=run_stats,
            ligand=scfg['ligand'],
            seed=int(scfg['seed']),
            resname=scfg['resname'],
            attn_count=len(cov['attn_lines']),
            n_waters=info['n_waters'],
            n_na=info['n_na'],
            n_cl=info['n_cl'],
            docked_honly_kcal_mol=strain_out['docked_honly_kcal_mol'],
            docked_local_min_kcal_mol=strain_out['docked_local_min_kcal_mol'],
            docked_relax_heavy_rmsd_A=strain_out['docked_relax_heavy_rmsd_A'],
            md_strain=strain_out['frames'],
        )
        save_json(metrics_path, metrics)
        manifest['systems'][sys_id] = {
            'metrics_json': str(metrics_path.relative_to(out_dir)),
            'metrics_sha256': sha(metrics_path),
            'final_pdb': str((sys_dir / 'final_complex_dry.pdb').relative_to(out_dir)),
            'ligand_rmsd_median_A': metrics['ligand_rmsd_median_A'],
            'first_ns_ligand_rmsd_median_A': metrics['first_ns_ligand_rmsd_median_A'],
            'second_ns_ligand_rmsd_median_A': metrics['second_ns_ligand_rmsd_median_A'],
            'ns_per_day': run_stats['ns_per_day'],
        }
        save_json(out_dir / 'md_replicates_53.json', manifest)
        print(
            f'  [{sys_id}] done: med={metrics["ligand_rmsd_median_A"]:.3f} A '
            f'(0-1ns={metrics["first_ns_ligand_rmsd_median_A"]:.3f}, 1-2ns={metrics["second_ns_ligand_rmsd_median_A"]:.3f}), '
            f'{run_stats["ns_per_day"]} ns/day',
            flush=True,
        )

    manifest['status'] = 'complete'
    save_json(out_dir / 'md_replicates_53.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'status': 'complete'}), flush=True)


if __name__ == '__main__':
    main()
