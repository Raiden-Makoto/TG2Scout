"""Explicit-solvent OpenMM MD (1 ns each) for the top 3 planar Candidate 53 analogues."""
import argparse
import hashlib
import json
import re
import subprocess
import sys
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import parmed as pmd
import openmm
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/md'))
import run_md_stability as mds


def _write_mol2_nitrile_safe(mol, atom_names, resname, path):
    """Write SYBYL mol2 including N.1 for SP-hybridized nitrile nitrogens."""
    conf = mol.GetConformer()
    bo_map = {
        Chem.BondType.SINGLE: '1',
        Chem.BondType.DOUBLE: '2',
        Chem.BondType.TRIPLE: '3',
        Chem.BondType.AROMATIC: 'ar',
    }
    lines = [
        '@<TRIPOS>MOLECULE',
        resname,
        f'{mol.GetNumAtoms()} {mol.GetNumBonds()} 1 0 0',
        'SMALL',
        'NO_CHARGES',
        '',
        '@<TRIPOS>ATOM',
    ]
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        p = conf.GetAtomPosition(i)
        sym = atom.GetSymbol()
        if sym == 'C' and atom.GetIsAromatic():
            syb = 'C.ar'
        elif sym == 'C':
            hyb = atom.GetHybridization()
            syb = 'C.2' if hyb == Chem.HybridizationType.SP2 else ('C.1' if hyb == Chem.HybridizationType.SP else 'C.3')
        elif sym == 'N':
            hyb = atom.GetHybridization()
            if atom.GetIsAromatic():
                syb = 'N.ar'
            elif hyb == Chem.HybridizationType.SP:
                syb = 'N.1'
            elif any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetSymbol() == 'O' for b in atom.GetBonds()):
                syb = 'N.am'
            elif any(nb.GetSymbol() == 'C' and any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetSymbol() == 'O' for b in nb.GetBonds()) for nb in atom.GetNeighbors()):
                syb = 'N.am'
            else:
                syb = 'N.3'
        elif sym == 'O':
            syb = 'O.2' if any(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()) else 'O.3'
        elif sym == 'S':
            syb = 'S.3'
        else:
            syb = sym
        lines.append(f'{i+1:7d} {atom_names[i]:<6s} {p.x:10.4f} {p.y:10.4f} {p.z:10.4f} {syb:<6s} 1 {resname:<4s} 0.0000')
    lines.append('@<TRIPOS>BOND')
    for bi, bond in enumerate(mol.GetBonds(), 1):
        lines.append(f'{bi:6d} {bond.GetBeginAtomIdx()+1:5d} {bond.GetEndAtomIdx()+1:5d} {bo_map[bond.GetBondType()]}')
    Path(path).write_text('\n'.join(lines) + '\n')


# Patch in-process only so frozen run_md_stability.py remains untouched.
mds._write_mol2 = _write_mol2_nitrile_safe


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def compute_analogue_mmff_strain(sys_id, pose_sdf_rel, n_lig, snapshots, cfg):
    """Within-compound MMFF94 H-only and two-cap-fixed local-min energies in .conda/docking."""
    helper = """import json
import sys
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

sys.path.insert(0, 'scripts/docking')
from audit_strain_contacts import properties, energies
from prepare_candidate_adducts import plain_smiles

payload = json.loads(Path(sys.argv[1]).read_text())
base_mol = Chem.SDMolSupplier(payload['pose_sdf'], removeHs=True)[0]
if base_mol is None:
    raise ValueError('Could not read pose SDF: ' + payload['pose_sdf'])
n = payload['n_lig']
heavy_count = n + 3
if base_mol.GetNumAtoms() != heavy_count:
    raise ValueError(f'Expected {heavy_count} heavy atoms, got {base_mol.GetNumAtoms()}')
ref_smi = plain_smiles(base_mol)
fixed_two = [n, n + 1]

def eval_xyz(xyz):
    m = Chem.Mol(base_mol)
    m.RemoveAllConformers()
    conf = Chem.Conformer(heavy_count)
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, [float(p[0]), float(p[1]), float(p[2])])
    m.AddConformer(conf)

    hmol = Chem.AddHs(m, addCoords=True)
    h_init = hmol.GetConformer().GetPositions()[:heavy_count].copy()
    h_ff = AllChem.MMFFGetMoleculeForceField(hmol, properties(hmol))
    for i in range(heavy_count):
        h_ff.AddFixedPoint(i)
    st_h = 1
    for _ in range(5):
        st_h = h_ff.Minimize(maxIts=2000, forceTol=1e-4, energyTol=1e-6)
        if st_h == 0:
            break
    if st_h != 0:
        raise ValueError('MMFF hydrogens_only did not converge')
    heavy_h = Chem.RemoveHs(hmol)
    Chem.AssignStereochemistryFrom3D(heavy_h, replaceExistingTags=True)
    if plain_smiles(heavy_h) != ref_smi:
        raise ValueError('MMFF hydrogens_only changed graph or stereochemistry')
    h_xyz = heavy_h.GetConformer().GetPositions()
    if float(np.max(np.linalg.norm(h_xyz - h_init, axis=1))) > 1e-7:
        raise ValueError('Fixed heavy atoms moved during hydrogens_only relaxation')
    e_h = energies(hmol)

    lmol = Chem.Mol(hmol)
    l_ff = AllChem.MMFFGetMoleculeForceField(lmol, properties(lmol))
    for i in fixed_two:
        l_ff.AddFixedPoint(i)
    st_l = 1
    for _ in range(5):
        st_l = l_ff.Minimize(maxIts=2000, forceTol=1e-4, energyTol=1e-6)
        if st_l == 0:
            break
    if st_l != 0:
        raise ValueError('MMFF two_cap_atoms_fixed did not converge')
    heavy_l = Chem.RemoveHs(lmol)
    Chem.AssignStereochemistryFrom3D(heavy_l, replaceExistingTags=True)
    if plain_smiles(heavy_l) != ref_smi:
        raise ValueError('MMFF two_cap_atoms_fixed changed graph or stereochemistry')
    l_xyz = heavy_l.GetConformer().GetPositions()
    relax_rmsd = float(np.sqrt(np.mean(np.sum((l_xyz - h_xyz) ** 2, axis=1))))
    e_loc = energies(lmol)
    return e_h, e_loc, relax_rmsd

dock_xyz = base_mol.GetConformer().GetPositions()
dock_eh, dock_eloc, dock_relax = eval_xyz(dock_xyz)
frames_out = []
for s in payload['snapshots']:
    try:
        eh, eloc, r_rmsd = eval_xyz(np.asarray(s['heavy_xyz'], dtype=float))
        frames_out.append({
            'frame': s['frame'],
            'time_ns': s['time_ns'],
            'status': 'complete',
            'energy_kcal_mol': eh,
            'local_min_energy_kcal_mol': eloc,
            'delta_honly_vs_docked_kcal_mol': eh['total'] - dock_eh['total'],
            'delta_local_min_vs_docked_kcal_mol': eloc['total'] - dock_eloc['total'],
            'relax_heavy_rmsd_A': round(r_rmsd, 4),
        })
    except Exception as ex:
        frames_out.append({'frame': s['frame'], 'time_ns': s['time_ns'], 'status': 'held', 'error': str(ex)})

result = {
    'docked_honly_kcal_mol': dock_eh['total'],
    'docked_local_min_kcal_mol': dock_eloc['total'],
    'docked_relax_heavy_rmsd_A': round(dock_relax, 4),
    'frames': frames_out,
}
Path(sys.argv[2]).write_text(json.dumps(result))
"""
    helper_p = ROOT / cfg['output_base'] / f'.tmp_strain_helper_{sys_id}.py'
    in_p = ROOT / cfg['output_base'] / f'.tmp_strain_in_{sys_id}.json'
    out_p = ROOT / cfg['output_base'] / f'.tmp_strain_out_{sys_id}.json'
    try:
        helper_p.parent.mkdir(parents=True, exist_ok=True)
        helper_p.write_text(helper)
        in_p.write_text(json.dumps({
            'pose_sdf': pose_sdf_rel,
            'n_lig': n_lig,
            'snapshots': snapshots,
        }))
        proc = subprocess.run(
            ['bash', str(ROOT / 'scripts/docking/run.sh'), 'python', str(helper_p), str(in_p), str(out_p)],
            cwd=ROOT, capture_output=True, text=True, timeout=300,
        )
        if proc.returncode != 0 or not out_p.exists():
            raise RuntimeError(f'MMFF94 strain calculation failed for {sys_id}: {proc.stdout + proc.stderr}')
        return json.loads(out_p.read_text())
    finally:
        for p in (helper_p, in_p, out_p):
            if p.exists():
                p.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/md_analogues_53.toml')
    parser.add_argument('--resume-dir', default=None, help='Resume an existing partial run directory (project-relative)')
    parser.add_argument('--reanalyze', action='store_true', help='With --resume-dir, re-run trajectory analysis and strain on saved DCDs')
    args = parser.parse_args()
    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())
    systems_cfg = cfg['systems']

    if args.resume_dir:
        out_dir = ROOT / args.resume_dir
        manifest = json.loads((out_dir / 'md_analogues_53.json').read_text())
        manifest['input_sha256'][str(Path(__file__).relative_to(ROOT))] = sha(Path(__file__))
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)
        input_files = [
            cfg_path,
            Path(__file__),
            ROOT / 'scripts/md/run_md.sh',
            ROOT / 'scripts/md/run_md_stability.py',
            ROOT / 'scripts/md/run_md_analogues_53.r',
            ROOT / cfg['base_receptor_pdb'],
            ROOT / cfg['baseline_md_dir'] / 'md_stability.json',
            ROOT / cfg['source_analogues_manifest'],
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
    save_json(out_dir / 'md_analogues_53.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'systems': [s['id'] for s in systems_cfg], 'resumed': bool(args.resume_dir)}), flush=True)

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
                for line in cov['attn_lines']:
                    print(f'    ATTN: {line}', flush=True)
            info = mds.build_solvated_system(sys_dir, protein_res, cov, cfg)
        built[sys_id] = (sys_dir, cov, info, s)
        print(f'  [{sys_id}] atoms={info["n_atoms"]}, waters={info["n_waters"]}, Na={info["n_na"]}, Cl={info["n_cl"]}, netQ={info["net_charge"]:.4f}, ATTN={len(cov["attn_lines"])}', flush=True)

    # Benchmark gate on first analogue before production.
    if args.resume_dir and 'benchmark' in manifest:
        bench = manifest['benchmark']
        print(f'Reusing benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day', flush=True)
    else:
        first_id = systems_cfg[0]['id']
        bench = mds.run_benchmark(built[first_id][2], cfg)
        manifest['benchmark'] = bench
        print(f'Benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day -> projected total {bench["projected_total_minutes"]} min', flush=True)
        if bench['projected_total_minutes'] > cfg['max_projected_total_minutes']:
            manifest['status'] = 'paused_benchmark_budget'
            save_json(out_dir / 'md_analogues_53.json', manifest)
            print('Paused at benchmark gate: projected time exceeds max_projected_total_minutes.', flush=True)
            return

    for idx, s in enumerate(systems_cfg):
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
            run_stats = mds.run_simulation(sys_id, sys_dir, info, cfg, cfg['random_seed'] + idx * 100)

        metrics = mds.analyze_trajectory(sys_id, sys_dir, info, cov, cfg)
        print(f'  [{sys_id}] Computing within-compound post-MD MMFF94 strain on {len(metrics["strain_snapshots"])} frames...', flush=True)
        strain_out = compute_analogue_mmff_strain(sys_id, scfg['pose_sdf'], int(scfg['n_ligand_heavy']), metrics['strain_snapshots'], cfg)
        metrics.pop('strain_snapshots', None)
        metrics.update(
            run_stats=run_stats,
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
            'ns_per_day': run_stats['ns_per_day'],
        }
        save_json(out_dir / 'md_analogues_53.json', manifest)
        print(f'  [{sys_id}] done: median lig RMSD={metrics["ligand_rmsd_median_A"]:.3f} A, {run_stats["ns_per_day"]} ns/day', flush=True)

    manifest['status'] = 'complete'
    save_json(out_dir / 'md_analogues_53.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'status': 'complete'}), flush=True)


if __name__ == '__main__':
    main()
