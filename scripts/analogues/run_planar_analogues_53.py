"""Two-stage exploration of planar warhead analogues of Candidate 53."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
import time
import tomllib
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig, rdBase
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolAlign, rdMolDescriptors
from rdkit.Chem.rdMolTransforms import GetDihedralDeg, SetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
sys.path.insert(0, str(ROOT / 'scripts/reactivity'))
sys.path.insert(0, str(ROOT / 'scripts/common'))
sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer

from run_redocking import save_json, symmetry_rmsd, verify_benchmark_inputs, redact_paths
from dock_candidates import sha, verify_hashes, receptor_data, grid_box, geometry_checks, cluster_poses, launch_command
from prepare_candidate_adducts import plain_smiles, amide_dihedrals
from prepare_ligand_ensemble import amide_model, prepare_input
from report_shortlist_followup import comparison_context
from analyze_ranking import read_atoms, write_pose
from inspect_candidate_poses import receptor_context, inspect_one
from audit_strain_contacts import canonical_pose, properties, energies, bits_for
from redock_refined_pair import rigid_fit, match_frame
from peptide_geometry import rotatable_amides
from assess_reactivity_developability import (
    HARTREE_TO_KCAL,
    MICHAEL_SMARTS,
    build_species_mols,
    optimize_species,
    calc_planarity_deg,
    parse_vfukui,
    run_xtb,
)

SHARED_CORE_SMARTS = Chem.MolFromSmarts('N-C-C(=O)-N1-C-C-N(-C(=O)-C23-C-C4-C-C(-C-C(-C4)-C2)-C3)-C-C1')
WARHEAD_KEYWORDS = ('michael', 'alpha', 'unsaturated', 'acrylic', 'acrylamide', 'enyne', 'vinyl')


def beta_face_sign(mol, beta_idx, sg_idx):
    conf = mol.GetConformer()
    atom = mol.GetAtomWithIdx(beta_idx)
    nbs = [nb.GetIdx() for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1]
    if sg_idx not in nbs or len(nbs) != 3:
        raise ValueError(f'Expected 3 heavy neighbors including SG at beta C {beta_idx}, got {nbs}')
    others = [i for i in nbs if i != sg_idx]
    # Identify C_alpha as the neighbor bonded to a carbonyl C(=O) carbon.
    ca_cand = [i for i in others if any(
        nb.GetAtomicNum() == 6 and any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetAtomicNum() == 8 for b in nb.GetBonds())
        for nb in mol.GetAtomWithIdx(i).GetNeighbors()
    )]
    if len(ca_cand) != 1:
        raise ValueError(f'Ambiguous C_alpha among {others}: {ca_cand}')
    calpha_idx = ca_cand[0]
    r_idx = next(i for i in others if i != calpha_idx)
    p0 = np.asarray(conf.GetAtomPosition(beta_idx), dtype=float)
    v_sg = np.asarray(conf.GetAtomPosition(sg_idx), dtype=float) - p0
    v_r = np.asarray(conf.GetAtomPosition(r_idx), dtype=float) - p0
    v_ca = np.asarray(conf.GetAtomPosition(calpha_idx), dtype=float) - p0
    det = float(np.linalg.det(np.vstack([v_sg, v_r, v_ca])))
    if abs(det) < 1e-4:
        raise ValueError(f'Degenerate beta-carbon geometry det={det}')
    return 1 if det > 0 else -1, calpha_idx, r_idx


def compute_analogue_developability(entries):
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    out = {}
    for entry in entries:
        mol = Chem.MolFromSmiles(entry['full_smiles'])
        if mol is None:
            raise ValueError(f'Invalid full_smiles for {entry["id"]}')
        mw = float(Descriptors.MolWt(mol))
        clogp = float(Crippen.MolLogP(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        qed_val = float(QED.qed(mol))
        sa_val = float(sascorer.calculateScore(mol))
        pains = sorted({e.GetDescription() for e in pains_cat.GetMatches(mol)})
        brenk = sorted({e.GetDescription() for e in brenk_cat.GetMatches(mol)})
        brenk_wh = [b for b in brenk if any(k in b.lower() for k in WARHEAD_KEYWORDS)]
        brenk_other = [b for b in brenk if b not in brenk_wh]
        out[entry['id']] = {
            'mw': round(mw, 3),
            'clogp': round(clogp, 3),
            'tpsa': round(tpsa, 2),
            'hbd': hbd,
            'hba': hba,
            'rotatable_bonds': rotb,
            'fraction_csp3': round(fsp3, 3),
            'qed': round(qed_val, 4),
            'sa_score': round(sa_val, 3),
            'lipinski_violations': int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10),
            'egan_gi_pass': bool(tpsa <= 131.6 and clogp <= 5.88),
            'veber_pass': bool(tpsa <= 140.0 and rotb <= 10),
            'bbb_risk_heuristic': bool(tpsa <= 90.0 and clogp <= 5.0),
            'pains_alerts': pains,
            'brenk_warhead_alerts': brenk_wh,
            'brenk_non_warhead_alerts': brenk_other,
        }
    return out


def run_stage1_qm(out_dir, cfg):
    _, ver_out = run_xtb(['--version'], cwd=out_dir / 'raw', timeout=30)
    xtb_ver = next((l.strip() for l in ver_out.splitlines() if 'xtb version' in l.lower()), ver_out.splitlines()[0].strip())
    print(f'Stage 1 QM: {xtb_ver}', flush=True)

    ref_nuc = {}
    for name, smi, chrg in (('MeSH', 'CS', 0), ('MeS_minus', 'C[S-]', -1)):
        best, attempts = optimize_species(out_dir / 'raw' / f'ref_{name}', Chem.MolFromSmiles(smi), chrg, 1, cfg['embedding_seed'], cfg)
        if best is None:
            raise RuntimeError(f'Reference optimization failed for {name}: {attempts}')
        ref_nuc[name] = {'smiles': smi, 'charge': chrg, 'energy_eh': best['energy_eh'], 'attempts': attempts}
        print(f'  ref {name}: E={best["energy_eh"]:.8f} Eh', flush=True)
    e_mesh = ref_nuc['MeSH']['energy_eh']
    e_mesm = ref_nuc['MeS_minus']['energy_eh']

    # Read frozen ChEMBL active & 9BC2 native windows for context.
    frozen_rows = {}
    with open(ROOT / cfg['frozen_reactivity_csv']) as fh:
        for row in csv.DictReader(fh):
            frozen_rows[row['id']] = {
                'delta_E_add_kcal_mol': float(row['delta_E_add_kcal_mol']),
                'delta_E_enolate_kcal_mol': float(row['delta_E_enolate_kcal_mol']),
                'f_plus_beta': float(row['f_plus_beta']),
                'omega_beta_ev': float(row['omega_beta_ev']),
                'planarity_deviation_deg': float(row['planarity_deviation_deg']),
            }

    dev_map = compute_analogue_developability(cfg['analogues'])
    qm_results = []
    for entry in cfg['analogues']:
        aid = entry['id']
        print(f'  xTB panel: {aid}...', flush=True)
        species = build_species_mols(entry['warhead_smiles'])
        sp_out = {}
        desc = None
        for kind in ('warhead', 'adduct', 'enolate'):
            info = species[kind]
            best, attempts = optimize_species(
                out_dir / 'raw' / 'qm' / aid / kind, info['mol'], info['charge'],
                cfg['n_conformers'], cfg['embedding_seed'], cfg, cb_s=info['cb_s'],
            )
            if best is None:
                raise RuntimeError(f'All xTB conformers failed for {aid}/{kind}: {attempts}')
            sp_out[kind] = {
                'charge': info['charge'],
                'energy_eh': best['energy_eh'],
                'homo_ev': best['homo_ev'],
                'lumo_ev': best['lumo_ev'],
                'gap_ev': best['gap_ev'],
                'cb_s_dist_A': best['cb_s_dist_A'],
                'n_valid_confs': sum(a['ok'] for a in attempts),
                'n_attempts': len(attempts),
            }
            if kind == 'warhead':
                beta_idx, alpha_idx, c_idx, o_idx, _ = info['indices']
                dih_deg, plan_dev = calc_planarity_deg(best['coords'], info['indices'])
                fdir = out_dir / 'raw' / 'qm' / aid / 'vfukui'
                fdir.mkdir(parents=True, exist_ok=True)
                (fdir / 'opt.xyz').write_text(best['opt_xyz'].read_text())
                rc, fout = run_xtb(
                    ['opt.xyz', '--gfn', str(cfg['gfn_level']), '--alpb', cfg['alpb_solvent'], '--vfukui', '--chrg', '0'],
                    cwd=fdir, timeout=cfg['per_xtb_timeout_seconds'],
                )
                (fdir / 'vfukui.log').write_text(fout)
                if rc != 0:
                    raise RuntimeError(f'vfukui failed for {aid}: rc={rc}')
                fukui = parse_vfukui(fout)
                fp_beta = fukui[beta_idx]['f_plus']
                fp_alpha = fukui[alpha_idx]['f_plus']
                fp_o = fukui[o_idx]['f_plus']
                homo, lumo = best['homo_ev'], best['lumo_ev']
                mu = 0.5 * (homo + lumo)
                eta = lumo - homo
                omega = (mu ** 2) / (2.0 * eta) if eta > 0 else None
                omega_beta = (omega * fp_beta) if omega is not None else None
                desc = {
                    'conjugation_dihedral_deg': round(dih_deg, 2),
                    'planarity_deviation_deg': round(plan_dev, 2),
                    'f_plus_beta': round(fp_beta, 5),
                    'f_plus_alpha': round(fp_alpha, 5),
                    'f_plus_o': round(fp_o, 5),
                    'omega_ev': round(omega, 4) if omega is not None else None,
                    'omega_beta_ev': round(omega_beta, 5) if omega_beta is not None else None,
                }
        dE_add = (sp_out['adduct']['energy_eh'] - sp_out['warhead']['energy_eh'] - e_mesh) * HARTREE_TO_KCAL
        dE_eno = (sp_out['enolate']['energy_eh'] - sp_out['warhead']['energy_eh'] - e_mesm) * HARTREE_TO_KCAL
        qm_results.append({
            **entry,
            'developability': dev_map[aid],
            'descriptors': desc,
            'species': sp_out,
            'delta_E_add_kcal_mol': dE_add,
            'delta_E_enolate_kcal_mol': dE_eno,
        })
        print(
            f'    {aid}: twist={desc["planarity_deviation_deg"]:.1f} deg, '
            f'dE_add={dE_add:+.2f}, dE_eno={dE_eno:+.2f}, f+={desc["f_plus_beta"]:.4f}, '
            f'QED={dev_map[aid]["qed"]:.3f}, cLogP={dev_map[aid]["clogp"]:.2f}',
            flush=True,
        )
    return xtb_ver, ref_nuc, frozen_rows, qm_results


def read_cys277_anchors(protein_pdb):
    pts = {}
    for line in Path(protein_pdb).read_text().splitlines():
        if line.startswith('ATOM  ') and line[21] == 'A' and int(line[22:26]) == 277:
            name = line[12:16].strip()
            if name in ('CA', 'CB', 'SG'):
                pts[name] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
    return pts


def build_adduct_input(aid, full_smiles, folder, ref_sign, cys_pts, protein_pdb, cfg):
    base = Chem.MolFromSmiles(full_smiles)
    if base is None:
        raise ValueError(f'Invalid full_smiles for {aid}')
    matches = base.GetSubstructMatches(MICHAEL_SMARTS)
    if len(matches) != 1:
        raise ValueError(f'Expected 1 Michael acceptor match in {aid}, got {len(matches)}')
    beta_idx, alpha_idx, c_idx, o_idx, _ = matches[0]
    n = base.GetNumAtoms()

    rw = Chem.RWMol(base)
    rw.GetBondBetweenAtoms(beta_idx, alpha_idx).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(beta_idx, alpha_idx).SetStereo(Chem.BondStereo.STEREONONE)
    ca_i = rw.AddAtom(Chem.Atom('C'))
    cb_i = rw.AddAtom(Chem.Atom('C'))
    sg_i = rw.AddAtom(Chem.Atom('S'))
    rw.AddBond(ca_i, cb_i, Chem.BondType.SINGLE)
    rw.AddBond(cb_i, sg_i, Chem.BondType.SINGLE)
    rw.AddBond(sg_i, beta_idx, Chem.BondType.SINGLE)
    adduct_base = rw.GetMol()
    Chem.SanitizeMol(adduct_base)

    # Dummy template molecule with exact 9BC2 Cys277 CA, CB, SG coordinates for alignment.
    anchor_ref = Chem.Mol(adduct_base)
    dummy_conf = Chem.Conformer(anchor_ref.GetNumAtoms())
    for k, idx in enumerate((ca_i, cb_i, sg_i)):
        dummy_conf.SetAtomPosition(idx, cys_pts[('CA', 'CB', 'SG')[k]].tolist())
    anchor_ref.AddConformer(dummy_conf)

    # Evaluate both tetrahedral tags on C_beta and pick the one matching 53's 3D steric face.
    best_mol = None
    best_energy = None
    chosen_cip = None
    for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        cand_base = Chem.Mol(adduct_base)
        cand_base.GetAtomWithIdx(beta_idx).SetChiralTag(tag)
        Chem.AssignStereochemistry(cand_base, force=True, cleanIt=True)
        # Strip any spurious non-beta tags; enforce beta stereo only.
        centers = Chem.FindMolChiralCenters(cand_base, includeUnassigned=True)
        beta_cip = next((c for i, c in centers if i == beta_idx), None)
        if beta_cip not in ('R', 'S'):
            continue

        # Normalize for amide model (use one representative conformer to detect rotatable amides).
        tmp = Chem.Mol(cand_base)
        tmp.AddConformer(Chem.Conformer(tmp.GetNumAtoms()))
        perms_tmp = cand_base.GetSubstructMatches(cand_base, uniquify=False, useChirality=True, maxMatches=10001)
        ctx_tmp = {
            'molecule': cand_base,
            'initial': np.zeros((cand_base.GetNumAtoms(), 3)),
            'permutations': np.asarray(perms_tmp, dtype=int),
            'n': n,
            'sg': sg_i,
            'beta': beta_idx,
            'amides': amide_dihedrals(cand_base),
        }
        model = amide_model(ctx_tmp)

        # Build trans targets for secondary amides; iterate tertiary amide orientations (keep <= 8).
        var_specs = model['variable_spec_indices']
        bit_options = list(itertools.product([0, 1], repeat=len(var_specs)))
        if len(bit_options) > 8:
            bit_options = bit_options[:8]

        for seed_off in range(cfg['max_reference_conformers']):
            seed = cfg['embedding_seed'] + seed_off * 17
            mol_h = Chem.AddHs(cand_base)
            params = AllChem.ETKDGv3()
            params.randomSeed = seed
            params.useRandomCoords = True
            params.useSmallRingTorsions = True
            params.maxIterations = cfg['embedding_max_iterations']
            if AllChem.EmbedMolecule(mol_h, params) != 0:
                continue
            for bits in bit_options:
                m_try = Chem.Mol(mol_h)
                bit_map = dict(zip(var_specs, bits))
                targets = []
                for si, spec in enumerate(model['specs']):
                    t = 0.0 if (si in bit_map and bit_map[si] == 1) else 180.0
                    targets.append(t)
                    SetDihedralDeg(m_try.GetConformer(), *spec['indices'], t)
                rdMolAlign.AlignMol(m_try, anchor_ref, atomMap=[(ca_i, ca_i), (cb_i, cb_i), (sg_i, sg_i)])
                for nm, idx in (('CA', ca_i), ('CB', cb_i)):
                    m_try.GetConformer().SetAtomPosition(idx, cys_pts[nm].tolist())
                props = properties(m_try)
                ff = AllChem.MMFFGetMoleculeForceField(m_try, props)
                if ff is None:
                    continue
                for idx in (ca_i, cb_i):
                    ff.AddFixedPoint(idx)
                for spec, t in zip(model['specs'], targets):
                    ff.MMFFAddTorsionConstraint(
                        *spec['indices'], False,
                        t - cfg['amide_window_degrees'], t + cfg['amide_window_degrees'],
                        cfg['amide_force_constant'],
                    )
                if ff.Minimize(maxIts=cfg['minimization_iterations']) != 0:
                    continue
                heavy = Chem.RemoveHs(m_try)
                Chem.AssignStereochemistryFrom3D(heavy, replaceExistingTags=True)
                # Confirm exact 3D steric face matches 53 stereo 01.
                try:
                    sign, _, _ = beta_face_sign(heavy, beta_idx, sg_i)
                except ValueError:
                    continue
                if sign != ref_sign:
                    continue
                actual_angles = [GetDihedralDeg(heavy.GetConformer(), *sp['indices']) for sp in model['specs']]
                if any(min(abs(a), 180.0 - abs(a)) > 12.0 for a in actual_angles):
                    continue
                if any(abs(a) < 168.0 for a, sp in zip(actual_angles, model['specs']) if not sp['tertiary']):
                    continue
                # Severe intraligand overlap check.
                xyz = heavy.GetConformer().GetPositions()
                dmat = Chem.GetDistanceMatrix(heavy)
                pt = Chem.GetPeriodicTable()
                bad_ov = False
                for ii in range(n):
                    for jj in range(ii):
                        if dmat[ii, jj] <= 3:
                            continue
                        ov = pt.GetRvdw(heavy.GetAtomWithIdx(ii).GetAtomicNum()) + pt.GetRvdw(heavy.GetAtomWithIdx(jj).GetAtomicNum()) - float(np.linalg.norm(xyz[ii] - xyz[jj]))
                        if ov > 1.0:
                            bad_ov = True
                            break
                    if bad_ov:
                        break
                if bad_ov:
                    continue
                e_val = float(energies(m_try)['total'])
                if best_energy is None or e_val < best_energy:
                    best_energy = e_val
                    best_mol = m_try
                    chosen_cip = next(c for i, c in Chem.FindMolChiralCenters(heavy, includeUnassigned=True) if i == beta_idx)

    if best_mol is None:
        raise RuntimeError(f'Failed to build valid 3D adduct matching 53 steric face for {aid}')

    heavy_best = Chem.RemoveHs(best_mol)
    Chem.AssignStereochemistryFrom3D(heavy_best, replaceExistingTags=True)
    heavy_best = comparison_context({'molecule': heavy_best})['molecule']
    canon_smi = plain_smiles(heavy_best)
    # Normalize chiral tags on best_mol (heavy atoms come first in RDKit AddHs).
    for i in range(n + 3):
        best_mol.GetAtomWithIdx(i).SetChiralTag(heavy_best.GetAtomWithIdx(i).GetChiralTag())

    product_spec = {
        'product_id': aid,
        'canonical_product_smiles': canon_smi,
        'ligand_heavy_atoms': n,
        'site_atom_indices': [beta_idx, alpha_idx, c_idx, o_idx],
        'beta_cip': chosen_cip,
        'beta_face_sign': ref_sign,
    }
    checks = prepare_input({'molecule': best_mol}, folder, product_spec, protein_pdb)

    # Restore exact receptor frame if Meeko rotated the ligand during tether alignment.
    pdbqt = folder / 'adduct_flex.pdbqt'
    parsed = PDBQTMolecule.from_file(str(pdbqt))
    rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
    perms = heavy_best.GetSubstructMatches(heavy_best, uniquify=False, useChirality=True, maxMatches=10001)
    ctx_fit = {
        'molecule': heavy_best,
        'permutations': np.asarray(perms, dtype=int),
    }
    reference_xyz = heavy_best.GetConformer().GetPositions()
    mapping, xyz, err = match_frame(rebuilt, ctx_fit, reference_xyz)
    if err > cfg['max_preparation_frame_error_angstrom']:
        base_match = rebuilt.GetSubstructMatch(heavy_best, useChirality=True)
        base_xyz = rebuilt.GetConformer().GetPositions()[list(base_match)]
        rotations = []
        for perm in ctx_fit['permutations']:
            rot, trans, resid = rigid_fit(base_xyz[perm], reference_xyz)
            rotations.append((resid, rot, trans))
        resid, rot, trans = min(rotations, key=lambda v: v[0])
        if resid > cfg['max_preparation_frame_error_angstrom']:
            raise ValueError(f'Meeko distorted internal geometry for {aid}: {resid:.4f} A')
        positions = np.asarray([a['xyz'] for a in read_atoms(pdbqt)])
        write_pose(pdbqt, positions @ rot + trans, folder / 'adduct_restored.pdbqt')
        (folder / 'adduct_restored.pdbqt').replace(pdbqt)
        parsed = PDBQTMolecule.from_file(str(pdbqt))
        rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        mapping, xyz, err = match_frame(rebuilt, ctx_fit, reference_xyz)
    if err > cfg['max_preparation_frame_error_angstrom']:
        raise ValueError(f'Receptor-frame mismatch for {aid}: {err:.4f} A')
    anchor_err = float(np.max(np.linalg.norm(xyz[[ca_i, cb_i]] - reference_xyz[[ca_i, cb_i]], axis=1)))
    if anchor_err > 0.01:
        raise ValueError(f'Cap anchor error >0.01 A for {aid}: {anchor_err:.4f}')
    sign_chk, _, _ = beta_face_sign(canonical_pose(ctx_fit, xyz), beta_idx, sg_i)
    if sign_chk != ref_sign:
        raise ValueError(f'Meeko inverted beta-carbon 3D face for {aid}')
    return {
        **product_spec,
        'input_dir': str(folder.relative_to(ROOT)),
        'prep_checks': checks,
        'frame_error_A': round(float(err), 5),
        'anchor_error_A': round(anchor_err, 5),
        'prepared_mmff_kcal_mol': round(float(best_energy), 3),
    }


def prepare_lead53_control(source_sdf, folder, ref_sign, protein_pdb, cfg):
    mol = Chem.SDMolSupplier(str(source_sdf), removeHs=False)[0]
    heavy = Chem.RemoveHs(mol)
    heavy = comparison_context({'molecule': heavy})['molecule']
    n = heavy.GetNumAtoms() - 3
    sg_i = n + 2
    beta_idx = next(nb.GetIdx() for nb in heavy.GetAtomWithIdx(sg_i).GetNeighbors() if nb.GetAtomicNum() == 6 and nb.GetIdx() < n)
    _, calpha_idx, _ = beta_face_sign(heavy, beta_idx, sg_i)
    c_idx = next(
        nb.GetIdx() for nb in heavy.GetAtomWithIdx(calpha_idx).GetNeighbors()
        if nb.GetAtomicNum() == 6 and any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetAtomicNum() == 8 for b in nb.GetBonds())
    )
    c_atom = heavy.GetAtomWithIdx(c_idx)
    o_idx = next(
        b.GetOtherAtomIdx(c_idx) for b in c_atom.GetBonds()
        if b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(c_atom).GetAtomicNum() == 8
    )
    for i in range(heavy.GetNumAtoms()):
        mol.GetAtomWithIdx(i).SetChiralTag(heavy.GetAtomWithIdx(i).GetChiralTag())
    canon_smi = plain_smiles(heavy)
    cip = next(c for i, c in Chem.FindMolChiralCenters(heavy, includeUnassigned=True) if i == beta_idx)
    mol_h = Chem.AddHs(heavy, addCoords=True)
    h_ff = AllChem.MMFFGetMoleculeForceField(mol_h, properties(mol_h))
    if h_ff is not None:
        for i in range(heavy.GetNumAtoms()):
            h_ff.AddFixedPoint(i)
        h_ff.Minimize(maxIts=500, forceTol=1e-4, energyTol=1e-6)
    product_spec = {
        'product_id': '53_refined_control',
        'canonical_product_smiles': canon_smi,
        'ligand_heavy_atoms': n,
        'site_atom_indices': [beta_idx, calpha_idx, c_idx, o_idx],
        'beta_cip': cip,
        'beta_face_sign': ref_sign,
    }
    checks = prepare_input({'molecule': mol_h}, folder, product_spec, protein_pdb)

    pdbqt = folder / 'adduct_flex.pdbqt'
    parsed = PDBQTMolecule.from_file(str(pdbqt))
    rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
    perms = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True, maxMatches=10001)
    ctx_fit = {'molecule': heavy, 'permutations': np.asarray(perms, dtype=int)}
    ref_xyz = heavy.GetConformer().GetPositions()
    _, xyz, err = match_frame(rebuilt, ctx_fit, ref_xyz)
    if err > cfg['max_preparation_frame_error_angstrom']:
        base_match = rebuilt.GetSubstructMatch(heavy, useChirality=True)
        base_xyz = rebuilt.GetConformer().GetPositions()[list(base_match)]
        resid, rot, trans = min(
            ((resid, rot, trans) for perm in ctx_fit['permutations'] for rot, trans, resid in [rigid_fit(base_xyz[perm], ref_xyz)]),
            key=lambda v: v[0],
        )
        if resid > cfg['max_preparation_frame_error_angstrom']:
            raise ValueError(f'Meeko distorted control geometry: {resid:.4f} A')
        positions = np.asarray([a['xyz'] for a in read_atoms(pdbqt)])
        write_pose(pdbqt, positions @ rot + trans, folder / 'adduct_restored.pdbqt')
        (folder / 'adduct_restored.pdbqt').replace(pdbqt)
        parsed = PDBQTMolecule.from_file(str(pdbqt))
        rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        _, xyz, err = match_frame(rebuilt, ctx_fit, ref_xyz)
    anchor_err = float(np.max(np.linalg.norm(xyz[[n, n + 1]] - ref_xyz[[n, n + 1]], axis=1)))
    if anchor_err > 0.01:
        raise ValueError(f'Control cap anchor error >0.01 A: {anchor_err:.4f}')
    return {
        **product_spec,
        'input_dir': str(folder.relative_to(ROOT)),
        'prep_checks': checks,
        'frame_error_A': round(float(err), 5),
        'anchor_error_A': round(anchor_err, 5),
        'prepared_mmff_kcal_mol': None,
    }


def run_gpu_job(out_dir, job_id, member_id, input_dir, seed, run_cfg, role):
    directory = out_dir / 'variants' / 'baseline'
    raw = directory / member_id / 'raw'
    raw.mkdir(parents=True, exist_ok=True)
    cmd = launch_command({'product_id': member_id, 'input_dir': input_dir}, seed, directory, run_cfg)
    t0 = time.monotonic()
    rec = {'job_id': job_id, 'member_id': member_id, 'seed': seed, 'runs': run_cfg['search']['runs_per_seed'], 'role': role, 'command': redact_paths(' '.join(cmd))}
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


def check_native_gate(out_dir, prep_dir, seeds, cutoff_rmsd=2.0):
    bound = Chem.SDMolSupplier(str(prep_dir / 'native_adduct_bound.sdf'))[0]
    ref_xyz = bound.GetConformer().GetPositions()
    n_lig = bound.GetNumAtoms() - 3
    perms = np.asarray(bound.GetSubstructMatches(bound, uniquify=False, useChirality=True, maxMatches=10001), dtype=int)
    results = []
    for seed in seeds:
        dlg = out_dir / 'variants' / 'baseline' / '9BC2_native' / 'raw' / f'seed_{seed}.dlg'
        parsed = PDBQTMolecule.from_file(str(dlg), is_dlg=True)
        mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        match = mol.GetSubstructMatch(bound, useChirality=True)
        energies_list = list(parsed._pose_data['free_energies'])
        confs = list(mol.GetConformers())
        order = sorted(range(len(energies_list)), key=lambda i: energies_list[i])[:5]
        rmsds = [float(symmetry_rmsd(confs[i].GetPositions()[list(match)], ref_xyz, perms, np.arange(n_lig))) for i in order]
        top1_rmsd = rmsds[0]
        top5_min = min(rmsds)
        results.append({'seed': seed, 'top1_rmsd_A': round(top1_rmsd, 3), 'top5_min_rmsd_A': round(top5_min, 3), 'passed': top5_min <= cutoff_rmsd})
    return {'passed_seeds': sum(r['passed'] for r in results), 'total_seeds': len(results), 'passed': all(r['passed'] for r in results), 'seeds': results}


def shared_core_rmsd(pose_mol, pose_xyz, ref_mol, ref_xyz):
    pm = pose_mol.GetSubstructMatches(SHARED_CORE_SMARTS, uniquify=False)
    rm = ref_mol.GetSubstructMatches(SHARED_CORE_SMARTS, uniquify=False)
    if not pm or not rm:
        raise ValueError('Shared core SMARTS did not match pose or reference')
    best = None
    for p_idx in pm:
        p_pts = pose_xyz[list(p_idx)]
        for r_idx in rm:
            r_pts = ref_xyz[list(r_idx)]
            d = float(np.sqrt(np.mean(np.sum((p_pts - r_pts) ** 2, axis=1))))
            if best is None or d < best:
                best = d
    return best


def local_mmff_penalty(heavy_pose, context, settings):
    n = context['n']
    hmol = Chem.AddHs(Chem.Mol(heavy_pose), addCoords=True)
    h_ff = AllChem.MMFFGetMoleculeForceField(hmol, properties(hmol))
    for i in range(n + 3):
        h_ff.AddFixedPoint(i)
    for _ in range(5):
        if h_ff.Minimize(maxIts=settings['minimization_iterations'], forceTol=1e-4, energyTol=1e-6) == 0:
            break
    e_h = float(energies(hmol)['total'])

    lmol = Chem.Mol(hmol)
    l_ff = AllChem.MMFFGetMoleculeForceField(lmol, properties(lmol))
    for i in (n, n + 1):
        l_ff.AddFixedPoint(i)
    for _ in range(5):
        if l_ff.Minimize(maxIts=settings['minimization_iterations'], forceTol=1e-4, energyTol=1e-6) == 0:
            break
    heavy_l = Chem.RemoveHs(lmol)
    Chem.AssignStereochemistryFrom3D(heavy_l, replaceExistingTags=True)
    if plain_smiles(heavy_l) != plain_smiles(context['molecule']):
        return None
    e_loc = float(energies(lmol)['total'])
    return round(e_h - e_loc, 3)


def analyze_candidate(spec, out_dir, ref_mol, ref_xyz, receptor_eval, box, rich_rec, eval_cfg, run_cfg, cfg):
    aid = spec['product_id']
    in_dir = ROOT / spec['input_dir']
    base_mol = Chem.SDMolSupplier(str(in_dir / 'adduct_start.sdf'))[0]
    base_mol = comparison_context({'molecule': base_mol})['molecule']
    n = spec['ligand_heavy_atoms']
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
    ref_graph = plain_smiles(base_mol)

    seed_winners = []
    total_valid = 0
    total_clean = 0
    for seed in cfg['seeds']:
        dlg = out_dir / 'variants' / 'baseline' / aid / 'raw' / f'seed_{seed}.dlg'
        parsed = PDBQTMolecule.from_file(str(dlg), is_dlg=True)
        reconstructed = RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0]
        mol_no_h = Chem.RemoveHs(reconstructed)
        match = mol_no_h.GetSubstructMatch(base_mol, useChirality=True)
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
        total_valid += len(valid_poses)
        total_clean += sum(p['checks']['no_severe_overlap'] for p in valid_poses)
        clean_poses = [p for p in valid_poses if p['checks']['no_severe_overlap']]
        if not clean_poses:
            seed_winners.append({'seed': seed, 'status': 'no_clean_pose'})
            continue
        top = min(clean_poses, key=lambda p: (p['score'], p['pose_index']))
        pose_mol = canonical_pose(context, top['xyz'])
        prof, contacts, hbs, _ = inspect_one(spec, context, seed, top['pose_index'], parsed, reconstructed, match, rich_rec, template)
        obs_hb = sorted({f"{h['receptor_resname']}{h['receptor_residue'].lstrip('A')}:{h['receptor_atom']}" for h in hbs if h['receptor_origin'] == 'observed_position'})
        all_hb = sorted({f"{h['receptor_resname']}{h['receptor_residue'].lstrip('A')}:{h['receptor_atom']}" for h in hbs})
        rebuilt_contacts = sorted({f"{c['receptor_resname']}{c['receptor_residue'].lstrip('A')}:{c['receptor_atom']}" for c in contacts if c['receptor_origin'] != 'observed_position'})
        his335_contact = any(c['receptor_residue'] == 'A335' for c in contacts)
        core_rmsd_val = shared_core_rmsd(base_mol, top['xyz'], ref_mol, ref_xyz)
        mmff_loc = local_mmff_penalty(pose_mol, context, cfg)
        seed_winners.append({
            'seed': seed,
            'status': 'clean_top1',
            'pose_index': top['pose_index'],
            'score_kcal_mol': round(top['score'], 3),
            'shared_core_rmsd_A': round(core_rmsd_val, 3),
            'observed_hbonds': obs_hb,
            'all_hbonds': all_hb,
            'his335_contact_4A': his335_contact,
            'rebuilt_contact_count': len(rebuilt_contacts),
            'local_mmff_penalty_kcal_mol': mmff_loc,
            'anchor_error_A': round(top['checks']['max_anchor_movement_angstrom'], 5),
            'cb_s_dist_A': round(top['checks']['sulfur_beta_distance_angstrom'], 4),
            'xyz': top['xyz'].tolist(),
        })

    clean_rows = [r for r in seed_winners if r['status'] == 'clean_top1']
    leader = min(clean_rows, key=lambda r: (r['score_kcal_mol'], r['seed'])) if clean_rows else None
    leader_rel = None
    if leader is not None:
        pose_dir = out_dir / 'poses'
        pose_dir.mkdir(exist_ok=True)
        leader_sdf = pose_dir / f'{aid}_baseline_leader.sdf'
        m_out = canonical_pose(context, np.asarray(leader['xyz']))
        m_out.SetProp('_Name', f'{aid}_seed_{leader["seed"]}_pose_{leader["pose_index"]}')
        m_out.SetProp('docking_score_kcal_mol', str(leader['score_kcal_mol']))
        m_out.SetProp('shared_core_rmsd_A', str(leader['shared_core_rmsd_A']))
        m_out.SetProp('beta_cip', spec['beta_cip'])
        w = Chem.SDWriter(str(leader_sdf))
        w.write(m_out)
        w.close()
        leader_rel = str(leader_sdf.relative_to(out_dir))
    for r in seed_winners:
        r.pop('xyz', None)
    return {
        'product_id': aid,
        'beta_cip': spec['beta_cip'],
        'beta_face_sign': spec['beta_face_sign'],
        'clean_top1_seeds': len(clean_rows),
        'total_seeds': len(cfg['seeds']),
        'valid_poses': total_valid,
        'clean_poses': total_clean,
        'median_score_kcal_mol': round(float(np.median([r['score_kcal_mol'] for r in clean_rows])), 3) if clean_rows else None,
        'best_score_kcal_mol': leader['score_kcal_mol'] if leader else None,
        'median_core_rmsd_A': round(float(np.median([r['shared_core_rmsd_A'] for r in clean_rows])), 3) if clean_rows else None,
        'median_local_mmff_penalty_kcal_mol': round(float(np.median([r['local_mmff_penalty_kcal_mol'] for r in clean_rows if r['local_mmff_penalty_kcal_mol'] is not None])), 3) if any(r['local_mmff_penalty_kcal_mol'] is not None for r in clean_rows) else None,
        'his335_contact_seeds': sum(r['his335_contact_4A'] for r in clean_rows),
        'observed_hbonds_union': sorted({h for r in clean_rows for h in r['observed_hbonds']}),
        'leader_sdf': leader_rel,
        'leader_sha256': sha(out_dir / leader_rel) if leader_rel else None,
        'seed_winners': seed_winners,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/planar_analogues_53.toml')
    parser.add_argument('--resume-dir', default=None, help='Reuse Stage 1 QM results from an existing run directory')
    args = parser.parse_args()
    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())
    search_cfg = tomllib.loads((ROOT / cfg['search_config']).read_text())
    eval_cfg = tomllib.loads((ROOT / cfg['evaluation_config']).read_text())['evaluation']
    prep_dir = ROOT / cfg['reference_preparation']

    if args.resume_dir:
        out_dir = ROOT / args.resume_dir
        manifest = json.loads((out_dir / 'planar_analogues_53.json').read_text())
        manifest['input_sha256'][str(Path(__file__).relative_to(ROOT))] = sha(Path(__file__))
        print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'resumed_stage1': True}), flush=True)
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        (out_dir / 'raw').mkdir(parents=True, exist_ok=True)
        print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'analogues': len(cfg['analogues'])}), flush=True)

        # Stage 1: QM warhead planarity & reactivity + developability.
        xtb_ver, ref_nuc, frozen_rows, qm_results = run_stage1_qm(out_dir, cfg)

        manifest = {
            'status': 'stage1_complete',
            'configuration': cfg,
            'xtb_version': xtb_ver,
            'rdkit_version': rdBase.rdkitVersion,
            'reference_nucleophiles': ref_nuc,
            'frozen_references': frozen_rows,
            'qm_results': qm_results,
            'input_sha256': {
                str(p.relative_to(ROOT)): sha(p)
                for p in (
                    cfg_path, Path(__file__),
                    ROOT / 'scripts/analogues/run_planar_analogues_53.r',
                    ROOT / cfg['lead53_reference_sdf'],
                    ROOT / cfg['frozen_reactivity_csv'],
                    ROOT / cfg['search_config'],
                    ROOT / cfg['evaluation_config'],
                    prep_dir / 'protein_H.pdb',
                    prep_dir / 'receptor_rigid.pdbqt',
                    prep_dir / 'native_adduct_bound.sdf',
                )
            },
        }
        save_json(out_dir / 'planar_analogues_53.json', manifest)

    # Stage 2: Build & Meeko-prepare covalent adducts matching 53 stereo_01 3D face (reuse on resume).
    ref_mol = Chem.SDMolSupplier(str(ROOT / cfg['lead53_reference_sdf']), removeHs=True)[0]
    ref_mol = comparison_context({'molecule': ref_mol})['molecule']
    ref_xyz = ref_mol.GetConformer().GetPositions()
    if args.resume_dir and 'prepared_inputs' in manifest:
        prepared = manifest['prepared_inputs']
        print(f'Stage 2: Reusing {len(prepared)} prepared covalent adducts.', flush=True)
    else:
        print('Stage 2: Preparing 9BC2 covalent adducts...', flush=True)
        n_ref = ref_mol.GetNumAtoms() - 3
        ref_beta = next(nb.GetIdx() for nb in ref_mol.GetAtomWithIdx(n_ref + 2).GetNeighbors() if nb.GetAtomicNum() == 6 and nb.GetIdx() < n_ref)
        ref_sign, _, _ = beta_face_sign(ref_mol, ref_beta, n_ref + 2)
        cys_pts = read_cys277_anchors(prep_dir / 'protein_H.pdb')
        print(f'  53 stereo_01 beta idx={ref_beta}, 3D face sign={ref_sign}', flush=True)

        prepared = {}
        ctrl_spec = prepare_lead53_control(
            ROOT / cfg['lead53_reference_sdf'],
            out_dir / 'inputs' / '53_refined_control',
            ref_sign,
            prep_dir / 'protein_H.pdb',
            cfg,
        )
        prepared['53_refined_control'] = ctrl_spec
        print(f'  prepared 53_refined_control (CIP={ctrl_spec["beta_cip"]}, frame_err={ctrl_spec["frame_error_A"]} A)', flush=True)

        for entry in cfg['analogues']:
            if not entry['dock_new_adduct']:
                continue
            aid = entry['id']
            spec = build_adduct_input(
                aid, entry['full_smiles'],
                out_dir / 'inputs' / aid,
                ref_sign, cys_pts, prep_dir / 'protein_H.pdb', cfg,
            )
            prepared[aid] = spec
            print(f'  prepared {aid} (CIP={spec["beta_cip"]}, face={spec["beta_face_sign"]}, frame_err={spec["frame_error_A"]} A)', flush=True)

        manifest['prepared_inputs'] = prepared
        manifest['status'] = 'stage2_complete'
        save_json(out_dir / 'planar_analogues_53.json', manifest)

    # Stage 3: Native gate + Apple M3 Pro GPU AutoDock-GPU searches (reuse completed jobs on resume).
    run_cfg = {
        'reference_preparation': cfg['reference_preparation'],
        'search': {**search_cfg['search'], 'runs_per_seed': cfg['runs_per_seed']},
        'per_job_timeout_seconds': cfg['per_job_timeout_seconds'],
    }
    dock_order = ['53_refined_control'] + [e['id'] for e in cfg['analogues'] if e['dock_new_adduct']]
    executions = list(manifest.get('executions', []))
    done_jobs = {e['job_id']: e for e in executions if e.get('exit_code') == 0}

    if args.resume_dir and 'native_gate' in manifest and manifest['native_gate'].get('passed'):
        native_gate = manifest['native_gate']
        print(f'Stage 3a: Reusing passed native gate ({native_gate["passed_seeds"]}/{native_gate["total_seeds"]}).', flush=True)
    else:
        print('Stage 3a: Running 9BC2 native gate (3 seeds x 50 runs)...', flush=True)
        for seed in cfg['seeds']:
            jid = f'native_seed_{seed}'
            if jid in done_jobs:
                continue
            rec = run_gpu_job(out_dir, jid, '9BC2_native', cfg['reference_preparation'], seed, run_cfg, 'native_control')
            executions.append(rec)
            done_jobs[jid] = rec
            if rec['exit_code'] != 0:
                raise RuntimeError(f'Native job failed: {rec}')
        native_gate = check_native_gate(out_dir, prep_dir, cfg['seeds'])
        manifest['native_gate'] = native_gate
        manifest['executions'] = executions
        save_json(out_dir / 'planar_analogues_53.json', manifest)
        print(f'  Native gate: {native_gate["passed_seeds"]}/{native_gate["total_seeds"]} passed -> {native_gate["seeds"]}', flush=True)
        if not native_gate['passed']:
            manifest['status'] = 'stopped_native_gate'
            save_json(out_dir / 'planar_analogues_53.json', manifest)
            raise RuntimeError('9BC2 native gate failed')

    total_jobs = len(dock_order) * len(cfg['seeds'])
    print(f'Stage 3b: Running/verifying {len(dock_order)} x {len(cfg["seeds"])} GPU docking jobs...', flush=True)
    job_num = 0
    for aid in dock_order:
        spec = prepared[aid]
        for seed in cfg['seeds']:
            job_num += 1
            jid = f'{aid}_seed_{seed}'
            if jid in done_jobs:
                continue
            print(f'  Job {job_num}/{total_jobs}: {aid} seed {seed} (50 runs)', flush=True)
            rec = run_gpu_job(out_dir, jid, aid, spec['input_dir'], seed, run_cfg, 'candidate')
            executions.append(rec)
            done_jobs[jid] = rec
            manifest['executions'] = executions
            save_json(out_dir / 'planar_analogues_53.json', manifest)
            if rec['exit_code'] != 0:
                raise RuntimeError(f'Candidate job failed: {rec}')

    # Stage 3c: Full QC, shared core RMSD, observed H-bonds, His335 contact, MMFF94 local penalty.
    print('Stage 3c: Auditing docked poses, core RMSDs, contacts, and MMFF94 strain...', flush=True)
    receptor_eval = receptor_data(prep_dir)
    box = grid_box(prep_dir)
    rich_rec = receptor_context(prep_dir)
    docking_results = {}
    for aid in dock_order:
        res = analyze_candidate(prepared[aid], out_dir, ref_mol, ref_xyz, receptor_eval, box, rich_rec, eval_cfg, run_cfg, cfg)
        docking_results[aid] = res
        print(
            f'  {aid}: {res["clean_top1_seeds"]}/{res["total_seeds"]} clean top1, '
            f'score med={res["median_score_kcal_mol"]}, core_rmsd={res["median_core_rmsd_A"]} A, '
            f'hbonds={res["observed_hbonds_union"]}, mmff_loc={res["median_local_mmff_penalty_kcal_mol"]}',
            flush=True,
        )

    manifest['docking_results'] = docking_results
    manifest['status'] = 'complete'
    save_json(out_dir / 'planar_analogues_53.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'status': 'complete'}), flush=True)


if __name__ == '__main__':
    main()
