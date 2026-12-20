"""Glu329 rotamer + His335 protonation sensitivity docking for 53_E_3F_Ph."""
import argparse
import json
import math
import subprocess
import sys
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
sys.path.insert(0, str(ROOT / 'scripts/analogues'))

from run_redocking import save_json, symmetry_rmsd, redact_paths
from dock_candidates import sha, receptor_data, grid_box, geometry_checks, launch_command
from prepare_candidate_adducts import plain_smiles, amide_dihedrals
from report_shortlist_followup import comparison_context
from analyze_ranking import read_atoms
from inspect_candidate_poses import receptor_context, inspect_one
from audit_strain_contacts import canonical_pose
from run_planar_analogues_53 import shared_core_rmsd, local_mmff_penalty


def run_variant_job(out_dir, variant, member_id, input_dir, seed, run_cfg, role):
    job_id = f"{variant['id']}__{member_id}__seed_{seed}"
    directory = out_dir / 'variants' / variant['id']
    raw = directory / member_id / 'raw'
    raw.mkdir(parents=True, exist_ok=True)
    cmd = launch_command({'product_id': member_id, 'input_dir': input_dir}, seed, directory, run_cfg)
    t0 = time.monotonic()
    rec = {
        'job_id': job_id,
        'variant_id': variant['id'],
        'member_id': member_id,
        'seed': seed,
        'runs': run_cfg['search']['runs_per_seed'],
        'role': role,
        'command': redact_paths(' '.join(cmd)),
    }
    try:
        proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=run_cfg['per_job_timeout_seconds'])
        rec['exit_code'] = proc.returncode
        log = redact_paths(proc.stdout + proc.stderr)
        (raw / f'seed_{seed}.log').write_text(log)
        if proc.returncode == 0 and 'Apple M3 Pro' not in log:
            rec.update(exit_code=-2, error='Expected Apple M3 Pro GPU')
    except subprocess.TimeoutExpired:
        rec.update(exit_code=-1, error='Per-job timeout exceeded')
    rec['elapsed_seconds'] = round(time.monotonic() - t0, 3)
    rec['raw_sha256'] = {}
    for path in raw.glob(f'seed_{seed}.*'):
        if path.suffix in ('.xml', '.dlg', '.log'):
            path.write_text(redact_paths(path.read_text()))
            rec['raw_sha256'][str(path.relative_to(out_dir))] = sha(path)
    if rec['exit_code'] == 0 and not (raw / f'seed_{seed}.dlg').exists():
        rec.update(exit_code=-3, error='Missing DLG')
    return rec


def eval_native_gate(out_dir, variant, prep_dir, seeds, cutoff_rmsd, min_passed):
    bound = Chem.SDMolSupplier(str(prep_dir / 'native_adduct_bound.sdf'))[0]
    ref_xyz = bound.GetConformer().GetPositions()
    n_lig = bound.GetNumAtoms() - 3
    perms = np.asarray(bound.GetSubstructMatches(bound, uniquify=False, useChirality=True, maxMatches=10001), dtype=int)
    rows = []
    for seed in seeds:
        dlg = out_dir / 'variants' / variant['id'] / '9BC2_native' / 'raw' / f'seed_{seed}.dlg'
        parsed = PDBQTMolecule.from_file(str(dlg), is_dlg=True)
        mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        match = mol.GetSubstructMatch(bound, useChirality=True)
        energies_list = list(parsed._pose_data['free_energies'])
        confs = list(mol.GetConformers())
        order = sorted(range(len(energies_list)), key=lambda i: energies_list[i])[:5]
        rmsds = [float(symmetry_rmsd(confs[i].GetPositions()[list(match)], ref_xyz, perms, np.arange(n_lig))) for i in order]
        rows.append({
            'variant_id': variant['id'],
            'seed': seed,
            'top1_rmsd_A': round(rmsds[0], 3),
            'top5_min_rmsd_A': round(min(rmsds), 3),
            'passed': min(rmsds) <= cutoff_rmsd,
        })
    passed_count = sum(r['passed'] for r in rows)
    return {
        'passed_seeds': passed_count,
        'total_seeds': len(rows),
        'passed': passed_count >= min_passed,
        'top1_rmsd_median_A': round(float(np.median([r['top1_rmsd_A'] for r in rows])), 3),
        'seeds': rows,
    }


def audit_variant(out_dir, variant, spec, context, template, target_xyz, ref53_mol, ref53_xyz, eval_cfg, cfg):
    prep_dir = ROOT / variant['preparation_dir']
    receptor_eval = receptor_data(prep_dir)
    box = grid_box(prep_dir)
    rich_rec = receptor_context(prep_dir)
    ref_graph = plain_smiles(context['molecule'])
    n = context['n']
    target_cutoff = cfg['target_family_rmsd_cutoff_angstrom']

    seed_rows = []
    valid_total = 0
    clean_total = 0
    for seed in cfg['seeds']:
        dlg = out_dir / 'variants' / variant['id'] / '53_E_3F_Ph' / 'raw' / f'seed_{seed}.dlg'
        parsed = PDBQTMolecule.from_file(str(dlg), is_dlg=True)
        reconstructed = RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0]
        mol_no_h = Chem.RemoveHs(reconstructed)
        match = mol_no_h.GetSubstructMatch(context['molecule'], useChirality=True)
        energies_list = list(parsed._pose_data['free_energies'])
        confs = list(mol_no_h.GetConformers())

        valid_poses = []
        for idx, (conf, energy) in enumerate(zip(confs, energies_list), 1):
            xyz = conf.GetPositions()[list(match)]
            aligned = canonical_pose(context, xyz)
            Chem.AssignStereochemistryFrom3D(aligned, replaceExistingTags=True)
            issues, checks = geometry_checks(context, xyz, eval_cfg, receptor_eval, box, aligned.GetConformer())
            if plain_smiles(aligned) != ref_graph:
                issues.append('3D_stereo_changed')
            if not math.isfinite(float(energy)):
                issues.append('nonfinite_energy')
            if not issues:
                valid_poses.append({'pose_index': idx, 'score': float(energy), 'xyz': xyz, 'checks': checks})
        valid_total += len(valid_poses)
        clean_poses = [p for p in valid_poses if p['checks']['no_severe_overlap']]
        clean_total += len(clean_poses)
        if not clean_poses:
            seed_rows.append({'variant_id': variant['id'], 'seed': seed, 'status': 'no_clean_pose'})
            continue
        top = min(clean_poses, key=lambda p: (p['score'], p['pose_index']))
        pose_mol = canonical_pose(context, top['xyz'])
        _, contacts, hbs, _ = inspect_one(spec, context, seed, top['pose_index'], parsed, reconstructed, match, rich_rec, template)
        obs_hb = sorted({f"{h['receptor_resname']}{h['receptor_residue'].lstrip('A')}:{h['receptor_atom']}" for h in hbs if h['receptor_origin'] == 'observed_position'})
        all_hb = sorted({f"{h['receptor_resname']}{h['receptor_residue'].lstrip('A')}:{h['receptor_atom']}" for h in hbs})
        rebuilt_atoms = sorted({f"{c['receptor_resname']}{c['receptor_residue'].lstrip('A')}:{c['receptor_atom']}" for c in contacts if c['receptor_origin'] != 'observed_position'})
        his335_contact = any(c['receptor_residue'] == 'A335' for c in contacts)
        target_rmsd = float(symmetry_rmsd(top['xyz'], target_xyz, context['permutations'], context['ligand_indices']))
        core_rmsd = float(shared_core_rmsd(context['molecule'], top['xyz'], ref53_mol, ref53_xyz))
        mmff_loc = local_mmff_penalty(pose_mol, context, cfg)
        target_hit = target_rmsd <= target_cutoff
        rebuilt_exc = len(rebuilt_atoms) > 0
        seed_rows.append({
            'variant_id': variant['id'],
            'seed': seed,
            'status': 'clean_top1',
            'pose_index': top['pose_index'],
            'score_kcal_mol': round(top['score'], 3),
            'target_rmsd_A': round(target_rmsd, 3),
            'target_family_hit': target_hit,
            'shared_core_rmsd_A': round(core_rmsd, 3),
            'observed_hbonds': obs_hb,
            'all_hbonds': all_hb,
            'asn333_nd2_hbond': 'ASN333:ND2' in obs_hb,
            'his335_contact_4A': his335_contact,
            'rebuilt_contact_atoms': rebuilt_atoms,
            'rebuilt_contact_exception': rebuilt_exc,
            'clean_target_top1': bool(target_hit and not rebuilt_exc),
            'local_mmff_penalty_kcal_mol': mmff_loc,
            'anchor_error_A': round(top['checks']['max_anchor_movement_angstrom'], 5),
            'cb_s_dist_A': round(top['checks']['sulfur_beta_distance_angstrom'], 4),
            'xyz': top['xyz'].tolist(),
        })

    clean_rows = [r for r in seed_rows if r['status'] == 'clean_top1']
    leader = min(clean_rows, key=lambda r: (r['score_kcal_mol'], r['seed'])) if clean_rows else None
    leader_rel = None
    if leader is not None:
        pose_dir = out_dir / 'poses'
        pose_dir.mkdir(exist_ok=True)
        leader_sdf = pose_dir / f"{variant['id']}_leader.sdf"
        m_out = canonical_pose(context, np.asarray(leader['xyz']))
        m_out.SetProp('_Name', f"53_E_3F_Ph_{variant['id']}_seed_{leader['seed']}_pose_{leader['pose_index']}")
        m_out.SetProp('docking_score_kcal_mol', str(leader['score_kcal_mol']))
        m_out.SetProp('target_rmsd_A', str(leader['target_rmsd_A']))
        m_out.SetProp('shared_core_rmsd_A', str(leader['shared_core_rmsd_A']))
        w = Chem.SDWriter(str(leader_sdf))
        w.write(m_out)
        w.close()
        leader_rel = str(leader_sdf.relative_to(out_dir))
    for r in seed_rows:
        r.pop('xyz', None)

    return {
        'variant_id': variant['id'],
        'panel': variant['panel'],
        'label': variant['label'],
        'valid_poses': valid_total,
        'clean_poses': clean_total,
        'total_seeds': len(cfg['seeds']),
        'clean_top1_seeds': len(clean_rows),
        'target_family_top1_seeds': sum(r['target_family_hit'] for r in clean_rows),
        'strict_clean_target_top1_seeds': sum(r['clean_target_top1'] for r in clean_rows),
        'rebuilt_exception_seeds': sum(r['rebuilt_contact_exception'] for r in clean_rows),
        'asn333_nd2_hbond_seeds': sum(r['asn333_nd2_hbond'] for r in clean_rows),
        'his335_contact_seeds': sum(r['his335_contact_4A'] for r in clean_rows),
        'median_score_kcal_mol': round(float(np.median([r['score_kcal_mol'] for r in clean_rows])), 3) if clean_rows else None,
        'target_rmsd_median_A': round(float(np.median([r['target_rmsd_A'] for r in clean_rows])), 3) if clean_rows else None,
        'core_rmsd_median_A': round(float(np.median([r['shared_core_rmsd_A'] for r in clean_rows])), 3) if clean_rows else None,
        'local_mmff_penalty_median_kcal_mol': round(float(np.median([r['local_mmff_penalty_kcal_mol'] for r in clean_rows if r['local_mmff_penalty_kcal_mol'] is not None])), 3) if any(r['local_mmff_penalty_kcal_mol'] is not None for r in clean_rows) else None,
        'observed_hbonds_union': sorted({h for r in clean_rows for h in r['observed_hbonds']}),
        'leader_sdf': leader_rel,
        'leader_sha256': sha(out_dir / leader_rel) if leader_rel else None,
        'seed_winners': seed_rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/sensitivity_53_E_3F_Ph.toml')
    parser.add_argument('--resume-dir', default=None)
    args = parser.parse_args()

    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())
    search_cfg = tomllib.loads((ROOT / cfg['search_config']).read_text())
    eval_cfg = tomllib.loads((ROOT / cfg['evaluation_config']).read_text())['evaluation']

    src_manifest = json.loads((ROOT / cfg['source_analogues_manifest']).read_text())
    if src_manifest['status'] != 'complete':
        raise ValueError('Source planar analogues manifest is not complete')
    spec = src_manifest['prepared_inputs']['53_E_3F_Ph']

    in_dir = ROOT / cfg['candidate_input_dir']
    if args.resume_dir:
        out_dir = ROOT / args.resume_dir
        manifest = json.loads((out_dir / 'sensitivity.json').read_text())
        manifest['input_sha256'][str(Path(__file__).relative_to(ROOT))] = sha(Path(__file__))
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)
        input_files = [
            cfg_path,
            Path(__file__),
            ROOT / 'scripts/analogues/run_sensitivity_53_E_3F_Ph.r',
            ROOT / cfg['search_config'],
            ROOT / cfg['evaluation_config'],
            ROOT / cfg['source_analogues_manifest'],
            in_dir / 'adduct_start.sdf',
            in_dir / 'adduct_flex.pdbqt',
            ROOT / cfg['target_leader_sdf'],
            ROOT / cfg['lead53_core_sdf'],
        ]
        for v in cfg['variants']:
            pd = ROOT / v['preparation_dir']
            for fn in ('receptor_rigid.pdbqt', 'repair_atoms.csv', 'native_adduct_bound.sdf', 'adduct_flex.pdbqt'):
                input_files.append(pd / fn)
        manifest = {
            'status': 'running',
            'configuration': cfg,
            'rdkit_version': rdBase.rdkitVersion,
            'native_gates': {},
            'executions': [],
            'variant_results': {},
            'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in input_files},
        }
    save_json(out_dir / 'sensitivity.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'variants': [v['id'] for v in cfg['variants']]}), flush=True)

    done_jobs = {e['job_id']: e for e in manifest['executions'] if e.get('exit_code') == 0}
    total_jobs = len(cfg['variants']) * len(cfg['seeds']) * 2
    job_count = len(done_jobs)

    for v in cfg['variants']:
        vid = v['id']
        prep_dir = ROOT / v['preparation_dir']
        run_cfg = {
            'reference_preparation': v['preparation_dir'],
            'search': {**search_cfg['search'], 'runs_per_seed': cfg['runs_per_seed']},
            'per_job_timeout_seconds': cfg['per_job_timeout_seconds'],
        }
        print(f'Variant {vid}: native controls ({len(cfg["seeds"])} x 50 runs)...', flush=True)
        for seed in cfg['seeds']:
            jid = f'{vid}__9BC2_native__seed_{seed}'
            if jid in done_jobs:
                continue
            job_count += 1
            print(f'  Job {job_count}/{total_jobs}: {jid}', flush=True)
            rec = run_variant_job(out_dir, v, '9BC2_native', v['preparation_dir'], seed, run_cfg, 'native_control')
            manifest['executions'] = [e for e in manifest['executions'] if e['job_id'] != jid] + [rec]
            done_jobs[jid] = rec
            save_json(out_dir / 'sensitivity.json', manifest)
            if rec['exit_code'] != 0:
                manifest['status'] = 'paused_execution_error'
                save_json(out_dir / 'sensitivity.json', manifest)
                raise RuntimeError(f'Native job failed: {rec}')

        ng = eval_native_gate(out_dir, v, prep_dir, cfg['seeds'], cfg['native_rmsd_cutoff_angstrom'], cfg['native_min_passed_seeds'])
        manifest['native_gates'][vid] = ng
        save_json(out_dir / 'sensitivity.json', manifest)
        print(f'  [{vid}] native gate: {ng["passed_seeds"]}/{ng["total_seeds"]} passed (med top1={ng["top1_rmsd_median_A"]} A)', flush=True)
        if not ng['passed']:
            manifest['status'] = f'stopped_native_gate_{vid}'
            save_json(out_dir / 'sensitivity.json', manifest)
            raise RuntimeError(f'Native gate failed for {vid}')

        print(f'Variant {vid}: 53_E_3F_Ph ({len(cfg["seeds"])} x 50 runs)...', flush=True)
        for seed in cfg['seeds']:
            jid = f'{vid}__53_E_3F_Ph__seed_{seed}'
            if jid in done_jobs:
                continue
            job_count += 1
            print(f'  Job {job_count}/{total_jobs}: {jid}', flush=True)
            rec = run_variant_job(out_dir, v, '53_E_3F_Ph', cfg['candidate_input_dir'], seed, run_cfg, 'candidate')
            manifest['executions'] = [e for e in manifest['executions'] if e['job_id'] != jid] + [rec]
            done_jobs[jid] = rec
            save_json(out_dir / 'sensitivity.json', manifest)
            if rec['exit_code'] != 0:
                manifest['status'] = 'paused_execution_error'
                save_json(out_dir / 'sensitivity.json', manifest)
                raise RuntimeError(f'Candidate job failed: {rec}')

    # Audit all 5 variants
    print('Auditing all 5 variants (1,250 candidate poses)...', flush=True)
    base_mol = comparison_context({'molecule': Chem.SDMolSupplier(str(in_dir / 'adduct_start.sdf'))[0]})['molecule']
    n = int(spec['ligand_heavy_atoms'])
    init_xyz = base_mol.GetConformer().GetPositions()
    perms = np.asarray(base_mol.GetSubstructMatches(base_mol, uniquify=False, useChirality=True, maxMatches=10001), dtype=int)
    amides = amide_dihedrals(base_mol)
    context = {
        'molecule': base_mol,
        'initial': init_xyz,
        'ligand_indices': np.arange(n),
        'permutations': perms,
        'n': n,
        'sg': n + 2,
        'beta': spec['site_atom_indices'][0],
        'amides': amides,
        'amide_angles': [GetDihedralDeg(base_mol.GetConformer(), *ids) for ids in amides],
        'bond_length': float(np.linalg.norm(init_xyz[n + 2] - init_xyz[spec['site_atom_indices'][0]])),
    }
    template = read_atoms(in_dir / 'adduct_flex.pdbqt')
    target_mol = comparison_context({'molecule': Chem.SDMolSupplier(str(ROOT / cfg['target_leader_sdf']), removeHs=True)[0]})['molecule']
    target_xyz = target_mol.GetConformer().GetPositions()
    ref53_mol = comparison_context({'molecule': Chem.SDMolSupplier(str(ROOT / cfg['lead53_core_sdf']), removeHs=True)[0]})['molecule']
    ref53_xyz = ref53_mol.GetConformer().GetPositions()

    for v in cfg['variants']:
        vid = v['id']
        res = audit_variant(out_dir, v, spec, context, template, target_xyz, ref53_mol, ref53_xyz, eval_cfg, cfg)
        manifest['variant_results'][vid] = res
        print(
            f'  [{vid}] target_top1={res["target_family_top1_seeds"]}/{res["total_seeds"]}, '
            f'strict={res["strict_clean_target_top1_seeds"]}/{res["total_seeds"]}, '
            f'score={res["median_score_kcal_mol"]}, target_rmsd={res["target_rmsd_median_A"]} A, '
            f'core_rmsd={res["core_rmsd_median_A"]} A, ASN333={res["asn333_nd2_hbond_seeds"]}/5, '
            f'HIS335={res["his335_contact_seeds"]}/5, rebuilt_exc={res["rebuilt_exception_seeds"]}/5',
            flush=True,
        )

    manifest['status'] = 'complete'
    save_json(out_dir / 'sensitivity.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'status': 'complete'}), flush=True)


if __name__ == '__main__':
    main()
