"""Explicit-solvent OpenMM MD stress-test for 9BC2 native and both validated leads."""
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import time
import tomllib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import parmed as pmd
import openmm
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[2]
BACKBONE_TYPES = {'N': 'N', 'H': 'H', 'CA': 'CX', 'HA': 'H1', 'C': 'C', 'O': 'O'}
SYSTEM_SPECS = [
    ('9BC2_native', 'C9B', 'native_bound_sdf', 50, None),
    ('lead_6_39_refined', 'C06', 'lead1_pose_sdf', 31, 34.98117339641606),
    ('lead_53_refined', 'C53', 'lead2_pose_sdf', 35, 88.05510735267008),
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def run_cmd(cmd, cwd, log_path, timeout=900):
    env = os.environ.copy()
    env['PATH'] = str(ROOT / '.conda/md/bin') + ':' + env.get('PATH', '')
    env['AMBERHOME'] = str(ROOT / '.conda/md')
    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)
    out = proc.stdout + proc.stderr
    Path(log_path).write_text(out)
    if proc.returncode != 0:
        raise RuntimeError(f'Command failed ({proc.returncode}): {" ".join(cmd[:4])}... see {log_path}')
    return out


def parse_protein_pdb(pdb_path):
    residues = {}
    for line in Path(pdb_path).read_text().splitlines():
        if not line.startswith('ATOM  '):
            continue
        resno = int(line[22:26])
        resname = line[17:20].strip()
        name = line[12:16].strip()
        elem = line[76:78].strip()
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        residues.setdefault(resno, {'resname': resname, 'atoms': {}, 'elems': {}})
        residues[resno]['atoms'][name] = xyz
        residues[resno]['elems'][name] = elem
    return residues


def _unit_vec(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-8 else np.array([1.0, 0.0, 0.0])


def _write_mol2(mol, atom_names, resname, path):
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


def _patch_prepin_backbone(prepin_path):
    text = Path(prepin_path).read_text().splitlines()
    out = []
    in_atoms = False
    for line in text:
        if 'DUMM  DU    M' in line:
            in_atoms = True
            out.append(line)
            continue
        if in_atoms and line.strip() == '':
            in_atoms = False
            out.append(line)
            continue
        if in_atoms:
            parts = line.split()
            if len(parts) >= 11 and parts[1] in BACKBONE_TYPES:
                old_t = parts[2]
                new_t = BACKBONE_TYPES[parts[1]]
                # Replace atom type field cleanly in column 12-16 area (after atom name).
                pattern = re.compile(r'^(\s*\d+\s+' + re.escape(parts[1]) + r'\s+)' + re.escape(old_t) + r'(\s+)')
                line = pattern.sub(rf'\g<1>{new_t:<2s}\g<2>', line, count=1)
        out.append(line)
    Path(prepin_path).write_text('\n'.join(out) + '\n')


def build_covalent_residue(sys_dir, sdf_path, n_ligand_heavy, resname, protein_res):
    raw = sys_dir / 'raw' / 'param'
    raw.mkdir(parents=True, exist_ok=True)
    sdf_mol = Chem.SDMolSupplier(str(sdf_path), removeHs=True)[0]
    if sdf_mol is None:
        raise ValueError(f'Failed to read SDF: {sdf_path}')
    if sdf_mol.GetNumAtoms() != n_ligand_heavy + 3:
        raise ValueError(f'Expected {n_ligand_heavy + 3} heavy atoms in {sdf_path}, got {sdf_mol.GetNumAtoms()}')

    r276 = protein_res[276]['atoms']
    r277 = protein_res[277]['atoms']
    r278 = protein_res[278]['atoms']
    sdf_pos = sdf_mol.GetConformer().GetPositions()
    ca_idx, cb_idx, sg_idx = n_ligand_heavy, n_ligand_heavy + 1, n_ligand_heavy + 2

    # Build capped ACE-CYS(ligand)-NME molecule preserving all heavy coordinates.
    rw = Chem.RWMol(sdf_mol)
    n_idx = rw.AddAtom(Chem.Atom('N'))
    c_idx = rw.AddAtom(Chem.Atom('C'))
    o_idx = rw.AddAtom(Chem.Atom('O'))
    rw.AddBond(n_idx, ca_idx, Chem.BondType.SINGLE)
    rw.AddBond(ca_idx, c_idx, Chem.BondType.SINGLE)
    rw.AddBond(c_idx, o_idx, Chem.BondType.DOUBLE)

    # ACE cap from Gln276 C, O, CA
    ace_c = rw.AddAtom(Chem.Atom('C'))
    ace_o = rw.AddAtom(Chem.Atom('O'))
    ace_ch3 = rw.AddAtom(Chem.Atom('C'))
    rw.AddBond(ace_c, n_idx, Chem.BondType.SINGLE)
    rw.AddBond(ace_c, ace_o, Chem.BondType.DOUBLE)
    rw.AddBond(ace_c, ace_ch3, Chem.BondType.SINGLE)

    # NME cap from Trp278 N, CA
    nme_n = rw.AddAtom(Chem.Atom('N'))
    nme_ch3 = rw.AddAtom(Chem.Atom('C'))
    rw.AddBond(c_idx, nme_n, Chem.BondType.SINGLE)
    rw.AddBond(nme_n, nme_ch3, Chem.BondType.SINGLE)

    mol_heavy = rw.GetMol()
    mol_heavy.RemoveAllConformers()
    conf = Chem.Conformer(mol_heavy.GetNumAtoms())
    for i in range(sdf_mol.GetNumAtoms()):
        conf.SetAtomPosition(i, sdf_pos[i].tolist())
    # Keep CA, CB, SG from SDF (they match 9BC2 frame within 0.002 A).
    conf.SetAtomPosition(n_idx, r277['N'].tolist())
    conf.SetAtomPosition(c_idx, r277['C'].tolist())
    conf.SetAtomPosition(o_idx, r277['O'].tolist())
    conf.SetAtomPosition(ace_c, r276['C'].tolist())
    conf.SetAtomPosition(ace_o, r276['O'].tolist())
    conf.SetAtomPosition(ace_ch3, r276['CA'].tolist())
    conf.SetAtomPosition(nme_n, r278['N'].tolist())
    conf.SetAtomPosition(nme_ch3, r278['CA'].tolist())
    mol_heavy.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol_heavy)

    mol_h = Chem.AddHs(mol_heavy, addCoords=True)
    if Chem.GetFormalCharge(mol_h) != 0 or len(Chem.GetMolFrags(mol_h)) != 1:
        raise ValueError(f'Capped covalent residue {resname} is not a neutral single fragment')

    # Ensure no newly added H sits at (0,0,0) or far from its parent atom.
    conf_fix = mol_h.GetConformer()
    rng_h = np.random.default_rng(42)
    h_by_parent = defaultdict(list)
    for atom in mol_h.GetAtoms():
        if atom.GetAtomicNum() == 1:
            p_idx = atom.GetNeighbors()[0].GetIdx()
            h_by_parent[p_idx].append(atom.GetIdx())
    for p_idx, hs in h_by_parent.items():
        p_pos = np.array(conf_fix.GetAtomPosition(p_idx))
        bad = [hi for hi in hs if abs(np.linalg.norm(np.array(conf_fix.GetAtomPosition(hi)) - p_pos) - 1.09) > 0.35]
        if bad:
            heavy_nbs = [np.array(conf_fix.GetAtomPosition(nb.GetIdx())) for nb in mol_h.GetAtomWithIdx(p_idx).GetNeighbors() if nb.GetAtomicNum() > 1]
            axis = _unit_vec(sum(_unit_vec(p_pos - nb) for nb in heavy_nbs)) if heavy_nbs else np.array([1.0, 0.0, 0.0])
            ref = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            u = _unit_vec(np.cross(axis, ref))
            v = _unit_vec(np.cross(axis, u))
            k = len(bad)
            for j, hi in enumerate(bad):
                if k == 1:
                    dvec = axis
                else:
                    ang = 2.0 * math.pi * j / k + 0.1
                    dvec = _unit_vec(0.5 * axis + 0.866 * (math.cos(ang) * u + math.sin(ang) * v))
                conf_fix.SetAtomPosition(hi, (p_pos + 1.09 * dvec).tolist())

    # Relax ONLY added hydrogens while fixing every heavy atom (fall back cleanly if BFGS stalls).
    props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant='MMFF94')
    if props is not None:
        ff = AllChem.MMFFGetMoleculeForceField(mol_h, props)
        if ff is not None:
            for i in range(mol_heavy.GetNumAtoms()):
                ff.AddFixedPoint(i)
            try:
                ff.Minimize(maxIts=500, forceTol=1e-3, energyTol=1e-4)
            except RuntimeError:
                pass

    # Assign unique, Amber-safe, element-prefixed atom names (<=4 chars).
    names = {}
    omit_names = []
    elem_counter = Counter()
    lig_heavy_names = []
    for i in range(n_ligand_heavy):
        sym = mol_h.GetAtomWithIdx(i).GetSymbol()
        elem_counter[sym] += 1
        if len(sym) == 1:
            nm = f'{sym}{elem_counter[sym]:02d}'
        else:
            nm = f'{sym}{elem_counter[sym]}'
        names[i] = nm
        lig_heavy_names.append(nm)
    lig_heavy_set = set(lig_heavy_names)
    names[ca_idx] = 'CA'
    names[cb_idx] = 'CB'
    names[sg_idx] = 'SG'
    names[n_idx] = 'N'
    names[c_idx] = 'C'
    names[o_idx] = 'O'
    names[ace_c] = 'CA1'
    names[ace_o] = 'OA1'
    names[ace_ch3] = 'CH1'
    names[nme_n] = 'NM1'
    names[nme_ch3] = 'CM1'
    omit_names.extend(['CA1', 'OA1', 'CH1', 'NM1', 'CM1'])

    h_counter = Counter()
    lig_h_idx = 1
    for atom in mol_h.GetAtoms():
        i = atom.GetIdx()
        if i in names:
            continue
        parent = atom.GetNeighbors()[0].GetIdx()
        pname = names[parent]
        if parent == n_idx:
            names[i] = 'H'
        elif parent == ca_idx:
            names[i] = 'HA'
        elif parent == cb_idx:
            h_counter['HB'] += 1
            names[i] = f'HB{h_counter["HB"]+1}'  # HB2, HB3
        elif parent == ace_ch3:
            h_counter['AH'] += 1
            nm = f'HA{h_counter["AH"]}'
            names[i] = nm
            omit_names.append(nm)
        elif parent == nme_n:
            names[i] = 'HM'
            omit_names.append('HM')
        elif parent == nme_ch3:
            h_counter['MH'] += 1
            nm = f'HC{h_counter["MH"]}'
            names[i] = nm
            omit_names.append(nm)
        else:
            # Start with H so antechamber recognizes hydrogen unambiguously.
            nm = f'H{lig_h_idx:03d}' if lig_h_idx < 1000 else f'H{lig_h_idx}'
            while nm in ('H', 'HA', 'HB2', 'HB3'):
                lig_h_idx += 1
                nm = f'H{lig_h_idx:03d}'
            names[i] = nm
            lig_h_idx += 1

    atom_names = [names[i] for i in range(mol_h.GetNumAtoms())]
    if len(set(atom_names)) != len(atom_names):
        raise ValueError(f'Duplicate atom names in {resname}')

    mol2_path = raw / 'capped.mol2'
    _write_mol2(mol_h, atom_names, resname, mol2_path)

    run_cmd(
        ['antechamber', '-i', 'capped.mol2', '-fi', 'mol2', '-o', 'capped.ac', '-fo', 'ac',
         '-c', 'bcc', '-nc', '0', '-at', 'gaff2', '-pf', 'y',
         '-ek', "qm_theory='AM1', scfconv=1.d-8, ndiis_attempts=700, maxcyc=0"],
        cwd=raw, log_path=raw / 'antechamber.log', timeout=180,
    )

    mc_lines = [
        'HEAD_NAME N',
        'TAIL_NAME C',
        'MAIN_CHAIN CA',
        *[f'OMIT_NAME {nm}' for nm in omit_names],
        'PRE_HEAD_TYPE C',
        'POST_TAIL_TYPE N',
        'CHARGE 0.0',
    ]
    (raw / 'mainchain.mc').write_text('\n'.join(mc_lines) + '\n')

    prepin = raw / f'{resname}.prepin'
    run_cmd(
        ['prepgen', '-i', 'capped.ac', '-o', str(prepin.name), '-f', 'prepi',
         '-m', 'mainchain.mc', '-rn', resname, '-rf', f'{resname}.res'],
        cwd=raw, log_path=raw / 'prepgen.log', timeout=120,
    )
    _patch_prepin_backbone(prepin)

    frcmod = raw / f'{resname}.frcmod'
    run_cmd(
        ['parmchk2', '-i', str(prepin.name), '-f', 'prepi', '-o', str(frcmod.name), '-a', 'Y', '-s', 'gaff2'],
        cwd=raw, log_path=raw / 'parmchk2.log', timeout=120,
    )
    frc_txt = frcmod.read_text()
    attn_lines = [l for l in frc_txt.splitlines() if 'ATTN' in l or 'need revision' in l.lower()]

    # Build clean non-cap PDB block for Cys277 residue (used by tleap).
    keep_indices = [i for i in range(mol_h.GetNumAtoms()) if atom_names[i] not in omit_names]
    conf_h = mol_h.GetConformer()
    res_pdb_lines = []
    for serial, i in enumerate(keep_indices, 1):
        p = conf_h.GetAtomPosition(i)
        elem = mol_h.GetAtomWithIdx(i).GetSymbol()
        res_pdb_lines.append(
            f'ATOM  {serial:5d} {atom_names[i]:<4s} {resname:>3s} A 277    '
            f'{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {elem:>2s}'
        )

    # Identify ligand polar atoms & Cys277 SG/CB indices for analysis.
    lig_polar = []
    for i in range(n_ligand_heavy):
        a = mol_h.GetAtomWithIdx(i)
        if a.GetAtomicNum() in (7, 8):
            hs = [atom_names[nb.GetIdx()] for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1]
            lig_polar.append({'atom_name': atom_names[i], 'sdf_idx': i, 'elem': a.GetSymbol(), 'h_names': hs})

    return {
        'resname': resname,
        'prepin': prepin,
        'frcmod': frcmod,
        'res_pdb_lines': res_pdb_lines,
        'ligand_heavy_names': lig_heavy_names,
        'ligand_polar': lig_polar,
        'beta_atom_name': _find_beta_name(mol_h, sg_idx, atom_names, lig_heavy_set),
        'attn_lines': attn_lines,
        'param_dir': raw,
    }


def _find_beta_name(mol_h, sg_idx, atom_names, lig_heavy_set):
    for nb in mol_h.GetAtomWithIdx(sg_idx).GetNeighbors():
        if atom_names[nb.GetIdx()] in lig_heavy_set:
            return atom_names[nb.GetIdx()]
    raise ValueError('Could not identify ligand beta carbon attached to SG')


def _cap_nme_lines(prev_res, serial_start, resno):
    c, o, ca = prev_res['atoms']['C'], prev_res['atoms']['O'], prev_res['atoms']['CA']
    d_n = _unit_vec(0.55 * _unit_vec(c - ca) + 0.45 * _unit_vec(c - o))
    n_pos = c + 1.33 * d_n
    ch3_pos = n_pos + 1.45 * _unit_vec(n_pos - c + 0.35 * (c - o))
    return [
        f'ATOM  {serial_start:5d} N    NME A{resno:4d}    {n_pos[0]:8.3f}{n_pos[1]:8.3f}{n_pos[2]:8.3f}  1.00  0.00           N',
        f'ATOM  {serial_start+1:5d} C    NME A{resno:4d}    {ch3_pos[0]:8.3f}{ch3_pos[1]:8.3f}{ch3_pos[2]:8.3f}  1.00  0.00           C',
    ]


def _cap_ace_lines(next_res, serial_start, resno):
    n, ca = next_res['atoms']['N'], next_res['atoms']['CA']
    d_c = _unit_vec(n - ca)
    c_pos = n + 1.33 * d_c
    ch3_pos = c_pos + 1.50 * _unit_vec(c_pos - n)
    return [
        f'ATOM  {serial_start:5d} C    ACE A{resno:4d}    {c_pos[0]:8.3f}{c_pos[1]:8.3f}{c_pos[2]:8.3f}  1.00  0.00           C',
        f'ATOM  {serial_start+1:5d} CH3  ACE A{resno:4d}    {ch3_pos[0]:8.3f}{ch3_pos[1]:8.3f}{ch3_pos[2]:8.3f}  1.00  0.00           C',
    ]


def _his_state(resno, rdata, force_his335='HIP'):
    if resno == 335:
        return force_his335
    names = set(rdata['atoms'].keys())
    has_hd1 = 'HD1' in names
    has_he2 = 'HE2' in names
    if has_hd1 and has_he2:
        return 'HIP'
    if has_hd1:
        return 'HID'
    if has_he2:
        return 'HIE'
    return 'HIE'


def build_solvated_system(sys_dir, protein_res, cov_info, cfg):
    raw = sys_dir / 'raw' / 'tleap'
    raw.mkdir(parents=True, exist_ok=True)
    resnos = sorted(protein_res)
    disulfide_set = {r for pair in cfg['disulfide_pairs'] for r in pair}
    break_after = {306, 318, 361, 406, 461}
    break_before = {309, 328, 367, 414, 472}

    pdb_lines = []
    serial = 1
    tleap_idx = 0
    orig_to_tleap = {}
    cap_resno = 900
    for resno in resnos:
        if resno in break_before:
            cap_resno += 1
            for l in _cap_ace_lines(protein_res[resno], serial, cap_resno):
                pdb_lines.append(l)
                serial += 1
            tleap_idx += 1

        if resno == 277:
            tleap_idx += 1
            orig_to_tleap[277] = tleap_idx
            for l in cov_info['res_pdb_lines']:
                pdb_lines.append(f'ATOM  {serial:5d}{l[11:]}')
                serial += 1
        else:
            rd = protein_res[resno]
            rn = rd['resname']
            if rn == 'HIS':
                rn = _his_state(resno, rd, cfg['his335_state'])
            elif rn == 'CYS' and resno in disulfide_set:
                rn = 'CYX'
            tleap_idx += 1
            orig_to_tleap[resno] = tleap_idx
            for aname, xyz in rd['atoms'].items():
                if aname.startswith('H'):
                    continue  # Let tleap place standard Amber ff14SB hydrogens cleanly.
                if rn == 'CYX' and aname == 'HG':
                    continue
                elem = rd['elems'][aname]
                pdb_lines.append(
                    f'ATOM  {serial:5d} {aname:<4s} {rn:>3s} A{resno:4d}    '
                    f'{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {elem:>2s}'
                )
                serial += 1

        if resno in break_after:
            cap_resno += 1
            for l in _cap_nme_lines(protein_res[resno], serial, cap_resno):
                pdb_lines.append(l)
                serial += 1
            tleap_idx += 1
            pdb_lines.append('TER')
    pdb_lines.append('END')
    # PCA-align solute coordinates to principal axes (proper rotation, det = +1)
    # so the rectangular TIP3P box tightly wraps elongated TG2 without altering chirality.
    atom_coords = np.array(
        [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in pdb_lines if l.startswith('ATOM  ')],
        dtype=np.float64,
    )
    center = atom_coords.mean(axis=0)
    _, _, vt = np.linalg.svd(atom_coords - center, full_matrices=False)
    rot = vt.copy()
    if np.linalg.det(rot) < 0:
        rot[2] *= -1.0
    assert abs(np.linalg.det(rot) - 1.0) < 1e-6, f'Non-proper PCA rotation det={np.linalg.det(rot)}'
    aligned = (atom_coords - center) @ rot.T
    aligned_lines = []
    ci = 0
    for l in pdb_lines:
        if l.startswith('ATOM  '):
            p = aligned[ci]
            ci += 1
            aligned_lines.append(f'{l[:30]}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{l[54:]}')
        else:
            aligned_lines.append(l)
    (raw / 'complex_in.pdb').write_text('\n'.join(aligned_lines) + '\n')

    # Stage 1 tleap: solvate to measure exact water count & net charge.
    shutil.copyfile(cov_info['prepin'], raw / f'{cov_info["resname"]}.prepin')
    shutil.copyfile(cov_info['frcmod'], raw / f'{cov_info["resname"]}.frcmod')

    bond_cmds = [
        f'bond mol.{orig_to_tleap[a]}.SG mol.{orig_to_tleap[b]}.SG'
        for a, b in cfg['disulfide_pairs']
    ]
    base_leap = [
        'source leaprc.protein.ff14SB',
        'source leaprc.gaff2',
        'source leaprc.water.tip3p',
        'loadamberparams frcmod.ionsjc_tip3p',
        f'loadamberprep {cov_info["resname"]}.prepin',
        f'loadamberparams {cov_info["resname"]}.frcmod',
        'mol = loadpdb complex_in.pdb',
        *bond_cmds,
        'charge mol',
        f'solvateBox mol TIP3PBOX {cfg["solvent_padding_angstrom"]}',
        'quit',
    ]
    (raw / 'probe.leap').write_text('\n'.join(base_leap) + '\n')
    probe_out = run_cmd(['tleap', '-f', 'probe.leap'], cwd=raw, log_path=raw / 'tleap_probe.log')
    m_wat = re.search(r'Added\s+(\d+)\s+residues', probe_out)
    n_wat = int(m_wat.group(1)) if m_wat else 0
    m_q = re.search(r'Total perturbed charge:\s*(-?\d+\.\d+)', probe_out)
    net_q_prot = round(float(m_q.group(1))) if m_q else 0
    n_salt = round(cfg['ionic_strength_molar'] * n_wat / 55.5)

    n_na = n_salt + (max(0, -net_q_prot))
    n_cl = n_salt + (max(0, net_q_prot))
    final_leap = [
        'source leaprc.protein.ff14SB',
        'source leaprc.gaff2',
        'source leaprc.water.tip3p',
        'loadamberparams frcmod.ionsjc_tip3p',
        f'loadamberprep {cov_info["resname"]}.prepin',
        f'loadamberparams {cov_info["resname"]}.frcmod',
        'mol = loadpdb complex_in.pdb',
        *bond_cmds,
        f'solvateBox mol TIP3PBOX {cfg["solvent_padding_angstrom"]}',
        f'addIonsRand mol Na+ {n_na}',
        f'addIonsRand mol Cl- {n_cl}',
        'charge mol',
        'check mol',
        'saveamberparm mol complex.prmtop complex.inpcrd',
        'savepdb mol complex_tleap.pdb',
        'quit',
    ]
    (raw / 'build.leap').write_text('\n'.join(final_leap) + '\n')
    build_out = run_cmd(['tleap', '-f', 'build.leap'], cwd=raw, log_path=raw / 'tleap_build.log')
    if 'FATAL:' in build_out:
        raise RuntimeError(f'tleap reported FATAL error; see {raw / "tleap_build.log"}')

    # Apply Hydrogen Mass Repartitioning (3.0 amu) via ParmEd.
    struct_obj = pmd.load_file(str(raw / 'complex.prmtop'), str(raw / 'complex.inpcrd'))
    net_charge = sum(a.charge for a in struct_obj.atoms)
    if abs(net_charge) > 1e-3:
        raise RuntimeError(f'Non-zero net charge after solvation: {net_charge:.6f}')
    pmd.tools.HMassRepartition(struct_obj, cfg['hmr_hydrogen_mass_amu']).execute()
    hmr_prmtop = raw / 'complex_hmr.prmtop'
    struct_obj.save(str(hmr_prmtop), overwrite=True)
    struct_obj.save(str(raw / 'complex_start.pdb'), overwrite=True)

    return {
        'prmtop': hmr_prmtop,
        'inpcrd': raw / 'complex.inpcrd',
        'start_pdb': raw / 'complex_start.pdb',
        'n_atoms': len(struct_obj.atoms),
        'n_waters': n_wat,
        'n_na': n_na,
        'n_cl': n_cl,
        'net_charge': float(round(net_charge, 6)),
        'orig_to_tleap': orig_to_tleap,
        'tleap_dir': raw,
    }


def _restraint_force(topology, positions, atom_indices, k_kcal_mol_a2):
    force = openmm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    force.addGlobalParameter('k', k_kcal_mol_a2 * unit.kilocalories_per_mole / unit.angstroms**2)
    force.addPerParticleParameter('x0')
    force.addPerParticleParameter('y0')
    force.addPerParticleParameter('z0')
    for idx in atom_indices:
        p = positions[idx].value_in_unit(unit.nanometers)
        force.addParticle(idx, [p[0], p[1], p[2]])
    return force


def _make_platform():
    for name in ('OpenCL', 'CPU'):
        try:
            plat = openmm.Platform.getPlatformByName(name)
            if name == 'OpenCL':
                return plat, {'Precision': 'single'}, 'single'
            return plat, {}, 'cpu'
        except Exception:
            continue
    raise RuntimeError('No usable OpenMM platform found')


def run_benchmark(sys_info, cfg):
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
    plat, props, precision = _make_platform()
    sim = app.Simulation(prmtop.topology, system, integrator, plat, props)
    sim.context.setPositions(inpcrd.positions)
    if inpcrd.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
    sim.minimizeEnergy(maxIterations=500)
    # Warm up 250 steps then time 2500 steps (10 ps).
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
    proj_min = 3.0 * (equil_steps + prod_steps) * (elapsed / 2500.0) / 60.0 + 4.0
    return {
        'platform': plat.getName(),
        'precision': precision,
        'cutoff_nm': cutoff_nm,
        'box_type': 'PCA-aligned rectangular TIP3P box',
        'ns_per_day': round(ns_per_day, 2),
        'projected_total_minutes': round(proj_min, 1),
    }


def _kabsch_align(mobile, target):
    cm = mobile.mean(axis=0)
    ct = target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - cm).T @ (target - ct))
    d = np.linalg.det(vt.T @ u.T)
    s = np.diag([1.0, 1.0, np.sign(d) if d != 0 else 1.0])
    r = vt.T @ s @ u.T
    return (mobile - cm) @ r.T + ct, r, cm, ct


def _apply_align(coords, r, cm, ct):
    return (coords - cm) @ r.T + ct


def _read_dcd_frames(dcd_path):
    """Minimal pure-NumPy reader for standard CHARMM/OpenMM binary DCD files."""
    with open(dcd_path, 'rb') as fh:
        def read_rec():
            hdr = fh.read(4)
            if not hdr:
                return None
            n = struct.unpack('<I', hdr)[0]
            data = fh.read(n)
            tail = struct.unpack('<I', fh.read(4))[0]
            assert n == tail
            return data

        main_hdr = read_rec()
        assert main_hdr[:4] == b'CORD'
        nset = struct.unpack('<I', main_hdr[4:8])[0]
        extra = struct.unpack('<I', main_hdr[44:48])[0]
        _title = read_rec()
        natoms = struct.unpack('<I', read_rec())[0]
        frames = []
        boxes = []
        while True:
            if extra:
                b = read_rec()
                if b is None:
                    break
                vals = struct.unpack('<6d', b)
                boxes.append(np.array([vals[0], vals[2], vals[5]], dtype=np.float64))
            else:
                boxes.append(None)
            rx = read_rec()
            if rx is None:
                if boxes:
                    boxes.pop()
                break
            ry = read_rec()
            rz = read_rec()
            x = np.frombuffer(rx, dtype='<f4')
            y = np.frombuffer(ry, dtype='<f4')
            z = np.frombuffer(rz, dtype='<f4')
            frames.append(np.column_stack([x, y, z]).astype(np.float64))
        return frames, boxes, natoms


def _hbond_ok(donor, h, acceptor):
    da = float(np.linalg.norm(donor - acceptor))
    if da > 3.5:
        return False
    v1 = donor - h
    v2 = acceptor - h
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 < 1e-6 or n2 < 1e-6:
        return False
    cos_a = np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)
    return float(np.degrees(np.arccos(cos_a))) >= 120.0


def analyze_trajectory(sys_id, sys_dir, sys_info, cov_info, cfg):
    prmtop = app.AmberPrmtopFile(str(sys_info['prmtop']))
    top = prmtop.topology
    atoms = list(top.atoms())
    bonds = list(top.bonds())
    adj = defaultdict(list)
    for b in bonds:
        adj[b.atom1.index].append(b.atom2.index)
        adj[b.atom2.index].append(b.atom1.index)

    resname = cov_info['resname']
    lig_names = set(cov_info['ligand_heavy_names'])
    lig_indices = [a.index for a in atoms if a.residue.name == resname and a.name in lig_names]
    lig_idx_by_name = {a.name: a.index for a in atoms if a.residue.name == resname}
    sg_idx = lig_idx_by_name['SG']
    cb_lig_idx = lig_idx_by_name[cov_info['beta_atom_name']]
    cap_ca_idx = lig_idx_by_name['CA']
    cap_cb_idx = lig_idx_by_name['CB']

    frames, boxes, natoms = _read_dcd_frames(sys_dir / 'raw' / 'prod_solvated.dcd')
    assert natoms == len(atoms)
    inpcrd = app.AmberInpcrdFile(str(sys_info['inpcrd']))
    dock_init = np.array(inpcrd.positions.value_in_unit(unit.angstroms), dtype=np.float64)
    assert dock_init.shape == (len(atoms), 3)

    tleap_to_orig = {v: k for k, v in sys_info['orig_to_tleap'].items()}

    # Protein CA and 6 A pocket CA (exclude water/ions), defined on docked starting structure.
    water_resnames = {'HOH', 'WAT', 'SOL', 'TIP3'}
    ion_resnames = {'Na+', 'Cl-', 'NA', 'CL'}
    solute_set = {a.index for a in atoms if a.residue.name not in (water_resnames | ion_resnames)}
    # Connected covalent solute chains (6 chains due to 5 TER chain breaks) for PBC unwrapping.
    visited = set()
    solute_chains = []
    for start in sorted(solute_set):
        if start in visited:
            continue
        stack = [start]
        comp = []
        visited.add(start)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb in solute_set and nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        solute_chains.append(np.array(comp, dtype=int))

    prot_ca = [a.index for a in atoms if a.name == 'CA' and a.residue.name not in (water_resnames | ion_resnames | {'ACE', 'NME'})]
    lig_init = dock_init[lig_indices]
    pocket_ca = [i for i in prot_ca if float(np.min(np.linalg.norm(lig_init - dock_init[i], axis=1))) <= 6.0]
    if len(pocket_ca) < 5:
        pocket_ca = [i for i in prot_ca if float(np.min(np.linalg.norm(lig_init - dock_init[i], axis=1))) <= 8.0]

    # Identify protein polar atoms (donors with H, acceptors N/O) within 10 A of docked ligand,
    # labeled with crystal PDB residue numbers.
    prot_donors = []
    prot_acceptors = []
    for a in atoms:
        if a.residue.name in (water_resnames | ion_resnames | {resname, 'ACE', 'NME'}):
            continue
        if a.element is not None and a.element.symbol in ('N', 'O'):
            if float(np.min(np.linalg.norm(lig_init - dock_init[a.index], axis=1))) <= 10.0:
                orig_no = tleap_to_orig.get(a.residue.index + 1, a.residue.id)
                label = f'{a.residue.name}{orig_no}:{a.name}'
                prot_acceptors.append((a.index, label))
                for nb in adj[a.index]:
                    if atoms[nb].element is not None and atoms[nb].element.symbol == 'H':
                        prot_donors.append((a.index, nb, label))

    lig_donors = []
    lig_acceptors = []
    for pinfo in cov_info['ligand_polar']:
        ai = lig_idx_by_name[pinfo['atom_name']]
        lig_acceptors.append((ai, pinfo['atom_name']))
        for hn in pinfo['h_names']:
            lig_donors.append((ai, lig_idx_by_name[hn], pinfo['atom_name']))

    # Water molecules (oxygen index, [h1, h2]).
    waters = []
    for res in top.residues():
        if res.name in water_resnames:
            ra = list(res.atoms())
            o = next((x.index for x in ra if x.element is not None and x.element.symbol == 'O'), None)
            hs = [x.index for x in ra if x.element is not None and x.element.symbol == 'H']
            if o is not None and len(hs) == 2:
                waters.append((o, hs))
    wat_o_idx = np.array([w[0] for w in waters], dtype=int)
    wat_h1_idx = np.array([w[1][0] for w in waters], dtype=int)
    wat_h2_idx = np.array([w[1][1] for w in waters], dtype=int)

    ref_pocket = dock_init[pocket_ca]
    ref_prot_ca = dock_init[prot_ca]
    ref_lig = dock_init[lig_indices]

    timeseries = []
    direct_counts = Counter()
    bridge_counts = Counter()
    dt_ns = cfg['save_interval_ps'] / 1000.0

    # Sample 25 evenly spaced second-half frames for post-MD MMFF94 strain (leads only).
    n_frames = len(frames)
    half_start = n_frames // 2
    strain_frame_indices = set(np.linspace(half_start, n_frames - 1, min(25, n_frames - half_start), dtype=int).tolist())
    strain_snapshots = []

    for fi, raw_coords in enumerate(frames):
        coords = raw_coords.copy()
        box = boxes[fi] if fi < len(boxes) else None
        if box is not None and np.all(box > 0):
            lig_c = coords[lig_indices].mean(axis=0)
            for chain_idx in solute_chains:
                chain_com = coords[chain_idx].mean(axis=0)
                shift = -np.round((chain_com - lig_c) / box) * box
                if np.any(shift != 0):
                    coords[chain_idx] += shift
            if len(wat_o_idx) > 0:
                w_shift = -np.round((coords[wat_o_idx] - lig_c) / box) * box
                coords[wat_o_idx] += w_shift
                coords[wat_h1_idx] += w_shift
                coords[wat_h2_idx] += w_shift
        _, r, cm, ct = _kabsch_align(coords[pocket_ca], ref_pocket)
        aligned_ca = _apply_align(coords[prot_ca], r, cm, ct)
        aligned_pocket = _apply_align(coords[pocket_ca], r, cm, ct)
        aligned_lig = _apply_align(coords[lig_indices], r, cm, ct)

        prot_rmsd = float(np.sqrt(np.mean(np.sum((aligned_ca - ref_prot_ca) ** 2, axis=1))))
        pocket_rmsd = float(np.sqrt(np.mean(np.sum((aligned_pocket - ref_pocket) ** 2, axis=1))))
        lig_rmsd = float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))
        cb_s_dist = float(np.linalg.norm(coords[cb_lig_idx] - coords[sg_idx]))

        timeseries.append({
            'frame': fi,
            'time_ns': round((fi + 1) * dt_ns, 4),
            'protein_ca_rmsd_A': round(prot_rmsd, 4),
            'pocket_ca_rmsd_A': round(pocket_rmsd, 4),
            'ligand_rmsd_A': round(lig_rmsd, 4),
            'cb_s_dist_A': round(cb_s_dist, 4),
        })

        # Direct H-bonds this frame.
        frame_direct = set()
        for di, hi, dlbl in lig_donors:
            for ai, albl in prot_acceptors:
                if _hbond_ok(coords[di], coords[hi], coords[ai]):
                    frame_direct.add(f'{dlbl} -> {albl}')
        for di, hi, dlbl in prot_donors:
            for ai, albl in lig_acceptors:
                if _hbond_ok(coords[di], coords[hi], coords[ai]):
                    frame_direct.add(f'{dlbl} -> {albl}')
        for k in frame_direct:
            direct_counts[k] += 1

        # Water bridges this frame (filter waters within 4.0 A of any ligand polar atom first for speed).
        if len(wat_o_idx) > 0 and lig_acceptors:
            lig_polar_xyz = coords[[ai for ai, _ in lig_acceptors]]
            w_o_xyz = coords[wat_o_idx]
            dists = np.linalg.norm(w_o_xyz[:, None, :] - lig_polar_xyz[None, :, :], axis=2)
            near_mask = np.min(dists, axis=1) <= 3.6
            near_pos = np.where(near_mask)[0]
            frame_bridges = set()
            for wp in near_pos:
                wo = wat_o_idx[wp]
                wh1 = wat_h1_idx[wp]
                wh2 = wat_h2_idx[wp]
                w_ox = coords[wo]
                # Does water H-bond to ligand?
                lig_hits = set()
                for di, hi, dlbl in lig_donors:
                    if _hbond_ok(coords[di], coords[hi], w_ox):
                        lig_hits.add(dlbl)
                for ai, albl in lig_acceptors:
                    if _hbond_ok(w_ox, coords[wh1], coords[ai]) or _hbond_ok(w_ox, coords[wh2], coords[ai]):
                        lig_hits.add(albl)
                if not lig_hits:
                    continue
                # Does the same water H-bond to any protein polar residue?
                prot_hits = set()
                for di, hi, dlbl in prot_donors:
                    if np.linalg.norm(coords[di] - w_ox) <= 3.5 and _hbond_ok(coords[di], coords[hi], w_ox):
                        prot_hits.add(dlbl.split(':')[0])
                for ai, albl in prot_acceptors:
                    if np.linalg.norm(coords[ai] - w_ox) <= 3.5 and (_hbond_ok(w_ox, coords[wh1], coords[ai]) or _hbond_ok(w_ox, coords[wh2], coords[ai])):
                        prot_hits.add(albl.split(':')[0])
                for lh in lig_hits:
                    for ph in prot_hits:
                        frame_bridges.add(f'{lh} ~ H2O ~ {ph}')
            for k in frame_bridges:
                bridge_counts[k] += 1

        if fi in strain_frame_indices:
            ordered = [lig_idx_by_name[nm] for nm in cov_info['ligand_heavy_names']] + [cap_ca_idx, cap_cb_idx, sg_idx]
            strain_snapshots.append({
                'frame': fi,
                'time_ns': round((fi + 1) * dt_ns, 4),
                'heavy_xyz': coords[ordered].tolist(),
            })

    # Convert counts to % occupancy (keep >= 5%).
    hbonds = []
    for sig, cnt in direct_counts.most_common():
        occ = 100.0 * cnt / n_frames
        if occ >= 5.0:
            hbonds.append({'kind': 'direct', 'signature': sig, 'frames': cnt, 'occupancy_pct': round(occ, 2)})
    for sig, cnt in bridge_counts.most_common():
        occ = 100.0 * cnt / n_frames
        if occ >= 5.0:
            hbonds.append({'kind': 'water_bridge', 'signature': sig, 'frames': cnt, 'occupancy_pct': round(occ, 2)})

    # Compute summary stats.
    lig_all = np.array([r['ligand_rmsd_A'] for r in timeseries])
    lig_half = lig_all[half_start:]
    pock_all = np.array([r['pocket_ca_rmsd_A'] for r in timeseries])
    cbs_all = np.array([r['cb_s_dist_A'] for r in timeseries])

    return {
        'system_id': sys_id,
        'n_frames': n_frames,
        'n_atoms': natoms,
        'n_waters': sys_info['n_waters'],
        'net_charge': sys_info['net_charge'],
        'pocket_ca_rmsd_median_A': round(float(np.median(pock_all)), 3),
        'docked_to_prod0_ligand_rmsd_A': round(float(lig_all[0]), 3),
        'ligand_rmsd_median_A': round(float(np.median(lig_all)), 3),
        'ligand_rmsd_iqr_A': [round(float(np.percentile(lig_all, 25)), 3), round(float(np.percentile(lig_all, 75)), 3)],
        'ligand_rmsd_second_half_median_A': round(float(np.median(lig_half)), 3),
        'ligand_rmsd_pct_lt_2A': round(float(100.0 * np.mean(lig_all < 2.0)), 1),
        'ligand_rmsd_pct_lt_2p5A': round(float(100.0 * np.mean(lig_all < 2.5)), 1),
        'cb_s_min_A': round(float(np.min(cbs_all)), 4),
        'cb_s_max_A': round(float(np.max(cbs_all)), 4),
        'cb_s_median_A': round(float(np.median(cbs_all)), 4),
        'timeseries': timeseries,
        'hbonds': hbonds,
        'strain_snapshots': strain_snapshots,
    }


def run_simulation(sys_id, sys_dir, sys_info, cfg, seed):
    prmtop = app.AmberPrmtopFile(str(sys_info['prmtop']))
    inpcrd = app.AmberInpcrdFile(str(sys_info['inpcrd']))
    top = prmtop.topology
    atoms = list(top.atoms())

    water_ion = {'HOH', 'WAT', 'SOL', 'TIP3', 'Na+', 'Cl-', 'NA', 'CL'}
    heavy_solute = [a.index for a in atoms if a.residue.name not in water_ion and (a.element is not None and a.element.symbol != 'H')]
    backbone_atoms = [a.index for a in atoms if a.residue.name not in water_ion and a.name in ('N', 'CA', 'C', 'O')]

    # Map original break-flank CA atoms to Amber atom indices.
    flank_tleap = {sys_info['orig_to_tleap'][r] for r in cfg['chain_break_flanks']}
    flank_ca = [a.index for a in atoms if a.name == 'CA' and (a.residue.index + 1) in flank_tleap]

    plat, props, precision = _make_platform()
    cutoff_nm = cfg['nonbonded_cutoff_nm']

    def build_sys(use_restraint, restraint_idx, k_val, add_barostat):
        s = prmtop.createSystem(
            nonbondedMethod=app.PME,
            nonbondedCutoff=cutoff_nm * unit.nanometers,
            constraints=app.HBonds,
        )
        if use_restraint:
            s.addForce(_restraint_force(top, inpcrd.positions, restraint_idx, k_val))
        if add_barostat:
            s.addForce(openmm.MonteCarloBarostat(cfg['pressure_bar'] * unit.bar, cfg['temperature_kelvin'] * unit.kelvin, 25))
        return s

    # Stage 1 & 2: Minimization + 100 ps NVT heating (50 -> 300 K, 2 fs, heavy restraint 5.0).
    print(f'  [{sys_id}] Stage 1-2: Minimization + {cfg["equil_nvt_ps"]} ps NVT heating...', flush=True)
    sys_nvt = build_sys(True, heavy_solute, 5.0, False)
    int_nvt = openmm.LangevinMiddleIntegrator(50.0 * unit.kelvin, 1.0 / unit.picosecond, 2.0 * unit.femtoseconds)
    int_nvt.setRandomNumberSeed(seed)
    sim = app.Simulation(top, sys_nvt, int_nvt, plat, props)
    sim.context.setPositions(inpcrd.positions)
    if inpcrd.boxVectors is not None:
        sim.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
    sim.minimizeEnergy(maxIterations=5000)
    init_state = sim.context.getState(getEnergy=True)
    init_pe = float(init_state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
    if not math.isfinite(init_pe):
        raise RuntimeError(f'Non-finite energy after minimization for {sys_id}: {init_pe}')

    n_nvt_steps = int(round(cfg['equil_nvt_ps'] * 1000.0 / 2.0))
    chunks = 5
    for c in range(chunks):
        temp = 50.0 + (cfg['temperature_kelvin'] - 50.0) * ((c + 1) / chunks)
        int_nvt.setTemperature(temp * unit.kelvin)
        sim.step(n_nvt_steps // chunks)
    st = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
    pos, vel, box = st.getPositions(), st.getVelocities(), st.getPeriodicBoxVectors()

    # Stage 3: 250 ps NPT equilibration (2 fs, backbone restraint 1.0).
    print(f'  [{sys_id}] Stage 3: {cfg["equil_npt_restraint_ps"]} ps NPT backbone-restrained...', flush=True)
    sys_npt1 = build_sys(True, backbone_atoms, 1.0, True)
    int_npt1 = openmm.LangevinMiddleIntegrator(cfg['temperature_kelvin'] * unit.kelvin, 1.0 / unit.picosecond, 2.0 * unit.femtoseconds)
    int_npt1.setRandomNumberSeed(seed + 1)
    sim = app.Simulation(top, sys_npt1, int_npt1, plat, props)
    sim.context.setPositions(pos)
    sim.context.setVelocities(vel)
    sim.context.setPeriodicBoxVectors(*box)
    sim.step(int(round(cfg['equil_npt_restraint_ps'] * 1000.0 / 2.0)))
    st = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
    pos, vel, box = st.getPositions(), st.getVelocities(), st.getPeriodicBoxVectors()

    # Stage 4: 250 ps NPT free-pocket equilibration (4 fs HMR, only break flanks restrained).
    print(f'  [{sys_id}] Stage 4: {cfg["equil_npt_free_pocket_ps"]} ps NPT free-pocket (HMR 4 fs)...', flush=True)
    sys_prod = build_sys(True, flank_ca, cfg['break_flank_restraint_kcal_mol_a2'], True)
    int_prod = openmm.LangevinMiddleIntegrator(cfg['temperature_kelvin'] * unit.kelvin, 1.0 / unit.picosecond, 4.0 * unit.femtoseconds)
    int_prod.setRandomNumberSeed(seed + 2)
    sim = app.Simulation(top, sys_prod, int_prod, plat, props)
    sim.context.setPositions(pos)
    sim.context.setVelocities(vel)
    sim.context.setPeriodicBoxVectors(*box)
    sim.step(int(round(cfg['equil_npt_free_pocket_ps'] * 1000.0 / 4.0)))

    # Stage 5: Production NPT (4 fs HMR).
    prod_steps = int(round(cfg['production_ns'] * 1e6 / 4.0))
    save_steps = int(round(cfg['save_interval_ps'] * 1000.0 / 4.0))
    solv_dcd = sys_dir / 'raw' / 'prod_solvated.dcd'
    log_csv = sys_dir / 'raw' / 'prod_state.csv'
    print(f'  [{sys_id}] Stage 5: Production {cfg["production_ns"]} ns ({prod_steps} steps @ 4 fs)...', flush=True)
    sim.reporters.append(app.DCDReporter(str(solv_dcd), save_steps, enforcePeriodicBox=True))
    sim.reporters.append(app.StateDataReporter(str(log_csv), save_steps, step=True, potentialEnergy=True, temperature=True, density=True, speed=True))

    t0 = time.monotonic()
    sim.step(prod_steps)
    wall_sec = time.monotonic() - t0
    ns_per_day = (cfg['production_ns'] / wall_sec) * 86400.0

    final_st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    final_pdb = sys_dir / 'final_complex_dry.pdb'
    solute_idx = [a.index for a in atoms if a.residue.name not in water_ion]
    modeller = app.Modeller(top, final_st.getPositions())
    modeller.delete([r for r in modeller.topology.residues() if r.name in water_ion])
    with open(final_pdb, 'w') as fh:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, fh)

    return {
        'platform': plat.getName(),
        'precision': precision,
        'minimized_pe_kcal_mol': round(init_pe, 2),
        'production_wall_seconds': round(wall_sec, 1),
        'ns_per_day': round(ns_per_day, 2),
        'flank_ca_restraint_count': len(flank_ca),
    }


def compute_md_mmff_strain(sys_id, snapshots, ref_energy, cfg):
    """Evaluate fixed-heavy H-only and two-cap-fixed local-min MMFF94 energies using frozen docking helpers."""
    helper = """import json
import sys
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg

sys.path.insert(0, 'scripts/docking')
from dock_candidates import context_for
from report_shortlist_followup import comparison_context
from prepare_ligand_ensemble import amide_model
from prepare_candidate_adducts import plain_smiles
from audit_strain_contacts import canonical_pose, properties, energies, bits_for

payload = json.loads(Path(sys.argv[1]).read_text())
audit = json.loads(Path(payload['audit_json']).read_text())
settings = audit['configuration']
prod_entry = next(p for p in audit['products'] if p['product_id'] == payload['product_id'])
sens = json.loads((Path(settings['source_run']) / 'experiment.json').read_text())
ens = json.loads(Path(sens['source_ensemble']).read_text())
fup = json.loads(Path(ens['source_followup']).read_text())
src_prod = next(p for p in fup['source_products'] if p['product_id'] == payload['product_id'])
ctx = comparison_context(context_for(src_prod))
model = amide_model(ctx)
heavy_count = ctx['n'] + 3
ref_smi = plain_smiles(ctx['molecule'])
fixed_two = [ctx['n'], ctx['n'] + 1]

out = []
for s in payload['snapshots']:
    try:
        # Stage A: hydrogens_only (all heavy atoms fixed; do NOT reject 300 K thermal >10 deg amide vibrations).
        hmol = Chem.AddHs(canonical_pose(ctx, np.asarray(s['heavy_xyz'])), addCoords=True)
        h_init = hmol.GetConformer().GetPositions()[:heavy_count].copy()
        h_props = properties(hmol)
        h_ff = AllChem.MMFFGetMoleculeForceField(hmol, h_props)
        for i in range(heavy_count):
            h_ff.AddFixedPoint(i)
        status = 1
        for _ in range(settings['minimization_blocks']):
            status = h_ff.Minimize(maxIts=settings['max_iterations'], forceTol=1e-4, energyTol=1e-6)
            if status == 0:
                break
        if status != 0:
            raise ValueError('MMFF hydrogens_only minimization did not converge')
        heavy_h = Chem.RemoveHs(hmol)
        Chem.AssignStereochemistryFrom3D(heavy_h, replaceExistingTags=True)
        if plain_smiles(heavy_h) != ref_smi:
            raise ValueError('MMFF hydrogens_only changed graph or stereochemistry')
        h_xyz = heavy_h.GetConformer().GetPositions()
        if float(np.max(np.linalg.norm(h_xyz - h_init, axis=1))) > 1e-7:
            raise ValueError('Fixed heavy atoms moved during hydrogens_only relaxation')
        amide_angles = [float(GetDihedralDeg(heavy_h.GetConformer(), *sp['indices'])) for sp in model['specs']]
        amide_max_dev_deg = max(min(abs(a), 180.0 - abs(a)) for a in amide_angles)
        orbit = list(bits_for(heavy_h, model))
        e_h = energies(hmol)

        # Stage B: two_cap_atoms_fixed local MMFF94 minimum to strip 300 K thermal jitter & GAFF2/MMFF94 mismatch.
        lmol = Chem.Mol(hmol)
        l_props = properties(lmol)
        l_ff = AllChem.MMFFGetMoleculeForceField(lmol, l_props)
        for i in fixed_two:
            l_ff.AddFixedPoint(i)
        status_l = 1
        for _ in range(settings['minimization_blocks']):
            status_l = l_ff.Minimize(maxIts=settings['max_iterations'], forceTol=1e-4, energyTol=1e-6)
            if status_l == 0:
                break
        if status_l != 0:
            raise ValueError('MMFF two_cap_atoms_fixed minimization did not converge')
        heavy_l = Chem.RemoveHs(lmol)
        Chem.AssignStereochemistryFrom3D(heavy_l, replaceExistingTags=True)
        if plain_smiles(heavy_l) != ref_smi:
            raise ValueError('MMFF two_cap_atoms_fixed changed graph or stereochemistry')
        l_xyz = heavy_l.GetConformer().GetPositions()
        relax_heavy_rmsd_A = float(np.sqrt(np.mean(np.sum((l_xyz - h_xyz) ** 2, axis=1))))
        e_loc = energies(lmol)

        out.append({
            'frame': s['frame'],
            'time_ns': s['time_ns'],
            'status': 'complete',
            'energy_kcal_mol': e_h,
            'penalty_kcal_mol': e_h['total'] - payload['ref_energy'],
            'local_min_energy_kcal_mol': e_loc,
            'local_min_excess_kcal_mol': e_loc['total'] - payload['ref_energy'],
            'relax_heavy_rmsd_A': round(relax_heavy_rmsd_A, 4),
            'amide_max_dev_deg': round(amide_max_dev_deg, 2),
            'assignment_orbit': orbit,
        })
    except Exception as ex:
        out.append({'frame': s['frame'], 'time_ns': s['time_ns'], 'status': 'held', 'error': str(ex)})
Path(sys.argv[2]).write_text(json.dumps(out))
"""
    prod_id = 'candidate_006_site_01_stereo_01' if sys_id == 'lead_6_39_refined' else 'candidate_053_site_01_stereo_01'
    audit_json = 'runs/2026-12-12_03-20-53.983620Z/strain_contacts/2026-12-18_20-14-47.261806Z/audit.json'
    helper_p = ROOT / cfg['output_base'] / f'.tmp_strain_helper_{sys_id}.py'
    in_p = ROOT / cfg['output_base'] / f'.tmp_strain_in_{sys_id}.json'
    out_p = ROOT / cfg['output_base'] / f'.tmp_strain_out_{sys_id}.json'
    try:
        helper_p.write_text(helper)
        in_p.write_text(json.dumps({
            'product_id': prod_id,
            'audit_json': audit_json,
            'ref_energy': ref_energy,
            'snapshots': snapshots,
        }))
        proc = subprocess.run(
            ['bash', str(ROOT / 'scripts/docking/run.sh'), 'python', str(helper_p), str(in_p), str(out_p)],
            cwd=ROOT, capture_output=True, text=True, timeout=300,
        )
        if proc.returncode != 0 or not out_p.exists():
            raise RuntimeError(f'MD MMFF strain calculation failed for {sys_id}: {proc.stdout + proc.stderr}')
        return json.loads(out_p.read_text())
    finally:
        for p in (helper_p, in_p, out_p):
            if p.exists():
                p.unlink()


def _orig_to_tleap_map(protein_res, cfg):
    break_after = {306, 318, 361, 406, 461}
    break_before = {309, 328, 367, 414, 472}
    tleap_idx = 0
    orig_to_tleap = {}
    for resno in sorted(protein_res):
        if resno in break_before:
            tleap_idx += 1
        tleap_idx += 1
        orig_to_tleap[resno] = tleap_idx
        if resno in break_after:
            tleap_idx += 1
    return orig_to_tleap


def _reload_covalent_info(param_dir, sdf_path, n_ligand_heavy, resname):
    mol2_lines = (param_dir / 'capped.mol2').read_text().splitlines()
    atom_names = []
    bonds = []
    mode = None
    for line in mol2_lines:
        if line.startswith('@<TRIPOS>ATOM'):
            mode = 'atom'
            continue
        if line.startswith('@<TRIPOS>BOND'):
            mode = 'bond'
            continue
        if line.startswith('@<TRIPOS>'):
            mode = None
            continue
        parts = line.split()
        if mode == 'atom' and len(parts) >= 2:
            atom_names.append(parts[1])
        elif mode == 'bond' and len(parts) >= 3:
            bonds.append((int(parts[1]) - 1, int(parts[2]) - 1))
    adj = defaultdict(list)
    for a, b in bonds:
        adj[a].append(b)
        adj[b].append(a)
    lig_heavy_names = atom_names[:n_ligand_heavy]
    lig_heavy_set = set(lig_heavy_names)
    sg_idx = n_ligand_heavy + 2
    beta_name = next(atom_names[nb] for nb in adj[sg_idx] if atom_names[nb] in lig_heavy_set)

    sdf_mol = Chem.SDMolSupplier(str(sdf_path), removeHs=True)[0]
    lig_polar = []
    for i in range(n_ligand_heavy):
        a = sdf_mol.GetAtomWithIdx(i)
        if a.GetAtomicNum() in (7, 8):
            hs = [atom_names[nb] for nb in adj[i] if atom_names[nb].startswith('H')]
            lig_polar.append({'atom_name': atom_names[i], 'sdf_idx': i, 'elem': a.GetSymbol(), 'h_names': hs})
    frcmod = param_dir / f'{resname}.frcmod'
    frc_txt = frcmod.read_text() if frcmod.exists() else ''
    attn_lines = [l for l in frc_txt.splitlines() if 'ATTN' in l or 'need revision' in l.lower()]
    return {
        'resname': resname,
        'prepin': param_dir / f'{resname}.prepin',
        'frcmod': frcmod,
        'ligand_heavy_names': lig_heavy_names,
        'ligand_polar': lig_polar,
        'beta_atom_name': beta_name,
        'attn_lines': attn_lines,
        'param_dir': param_dir,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/md_stability.toml')
    parser.add_argument('--resume-dir', default=None, help='Resume an existing partial run directory (project-relative)')
    parser.add_argument('--reanalyze', action='store_true', help='With --resume-dir, re-analyze saved lead trajectories and post-MD MMFF94 strain')
    args = parser.parse_args()
    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())

    if args.resume_dir:
        out_dir = ROOT / args.resume_dir
        manifest = json.loads((out_dir / 'md_stability.json').read_text())
        manifest['input_sha256'][str(Path(__file__).relative_to(ROOT))] = sha(Path(__file__))
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)
        manifest = {
            'status': 'preparing',
            'configuration': cfg,
            'openmm_version': openmm.__version__,
            'parmed_version': pmd.__version__,
            'systems': {},
            'input_sha256': {
                str(p.relative_to(ROOT)): sha(p)
                for p in (cfg_path, Path(__file__), ROOT / 'scripts/md/run_md.sh', ROOT / 'scripts/md/run_md_stability.r',
                          ROOT / cfg['base_receptor_pdb'], ROOT / cfg['native_bound_sdf'],
                          ROOT / cfg['lead1_pose_sdf'], ROOT / cfg['lead2_pose_sdf'])
            },
        }
    protein_res = parse_protein_pdb(ROOT / cfg['base_receptor_pdb'])

    save_json(out_dir / 'md_stability.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'production_ns_each': cfg['production_ns'], 'resumed': bool(args.resume_dir)}), flush=True)

    built = {}
    for idx, (sys_id, resname, sdf_key, n_lig, ref_e) in enumerate(SYSTEM_SPECS):
        sys_dir = out_dir / 'systems' / sys_id
        sys_dir.mkdir(parents=True, exist_ok=True)
        tleap_dir = sys_dir / 'raw' / 'tleap'
        param_dir = sys_dir / 'raw' / 'param'
        if args.resume_dir and (tleap_dir / 'complex_hmr.prmtop').exists() and (tleap_dir / 'complex.inpcrd').exists():
            print(f'Reusing existing parameterized Amber system for {sys_id} ({resname})...', flush=True)
            cov = _reload_covalent_info(param_dir, ROOT / cfg[sdf_key], n_lig, resname)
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
            orig_to_tleap = _orig_to_tleap_map(protein_res, cfg)
            info = {
                'prmtop': tleap_dir / 'complex_hmr.prmtop',
                'inpcrd': tleap_dir / 'complex.inpcrd',
                'start_pdb': tleap_dir / 'complex_start.pdb',
                'n_atoms': len(struct_obj.atoms),
                'n_waters': n_wat,
                'n_na': n_na,
                'n_cl': n_cl,
                'net_charge': float(round(net_charge, 6)),
                'orig_to_tleap': orig_to_tleap,
                'tleap_dir': tleap_dir,
            }
        else:
            print(f'Building covalent Amber system for {sys_id} ({resname})...', flush=True)
            cov = build_covalent_residue(sys_dir, ROOT / cfg[sdf_key], n_lig, resname, protein_res)
            if cov['attn_lines']:
                print(f'  [{sys_id}] parmchk2 ATTN count: {len(cov["attn_lines"])}', flush=True)
            info = build_solvated_system(sys_dir, protein_res, cov, cfg)
        built[sys_id] = (sys_dir, cov, info, ref_e)
        print(f'  [{sys_id}] atoms={info["n_atoms"]}, waters={info["n_waters"]}, Na={info["n_na"]}, Cl={info["n_cl"]}, netQ={info["net_charge"]:.4f}', flush=True)

    # Benchmark gate on 9BC2_native before launching full production (reuse if resuming).
    if args.resume_dir and 'benchmark' in manifest:
        bench = manifest['benchmark']
        print(f'Reusing benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day', flush=True)
    else:
        bench = run_benchmark(built['9BC2_native'][2], cfg)
        manifest['benchmark'] = bench
        print(f'Benchmark ({bench["platform"]}): {bench["ns_per_day"]} ns/day -> projected total {bench["projected_total_minutes"]} min', flush=True)
        if bench['projected_total_minutes'] > cfg['max_projected_total_minutes']:
            manifest['status'] = 'paused_benchmark_budget'
            save_json(out_dir / 'md_stability.json', manifest)
            print('Paused at benchmark gate: projected time exceeds max_projected_total_minutes.', flush=True)
            return

    for idx, (sys_id, resname, sdf_key, n_lig, ref_e) in enumerate(SYSTEM_SPECS):
        metrics_path = out_dir / 'systems' / sys_id / 'metrics.json'
        need_reanalyze = bool(args.reanalyze and args.resume_dir and ref_e is not None)
        if args.resume_dir and sys_id in manifest['systems'] and metrics_path.exists() and not need_reanalyze:
            print(f'  [{sys_id}] already complete, skipping.', flush=True)
            continue
        sys_dir, cov, info, ref_e = built[sys_id]
        dcd_path = sys_dir / 'raw' / 'prod_solvated.dcd'
        csv_path = sys_dir / 'raw' / 'prod_state.csv'
        if args.resume_dir and dcd_path.exists() and csv_path.exists() and dcd_path.stat().st_size > 1_000_000:
            print(f'  [{sys_id}] reusing completed trajectory ({dcd_path.stat().st_size / 1e6:.1f} MB)...', flush=True)
            if metrics_path.exists():
                run_stats = json.loads(metrics_path.read_text()).get('run_stats', {})
            else:
                run_stats = {}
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
            run_stats = run_simulation(sys_id, sys_dir, info, cfg, cfg['random_seed'] + idx * 100)
        metrics = analyze_trajectory(sys_id, sys_dir, info, cov, cfg)
        if ref_e is not None:
            print(f'  [{sys_id}] Computing post-MD MMFF94 strain on {len(metrics["strain_snapshots"])} frames...', flush=True)
            metrics['md_strain'] = compute_md_mmff_strain(sys_id, metrics['strain_snapshots'], ref_e, cfg)
            metrics['mmff_reference_energy_kcal_mol'] = ref_e
        else:
            metrics['md_strain'] = []
            metrics['mmff_reference_energy_kcal_mol'] = None
        metrics.pop('strain_snapshots', None)
        metrics.update(run_stats=run_stats, resname=resname, attn_count=len(cov['attn_lines']),
                       n_waters=info['n_waters'], n_na=info['n_na'], n_cl=info['n_cl'])
        save_json(sys_dir / 'metrics.json', metrics)
        manifest['systems'][sys_id] = {
            'metrics_json': str((sys_dir / 'metrics.json').relative_to(out_dir)),
            'metrics_sha256': sha(sys_dir / 'metrics.json'),
            'final_pdb': str((sys_dir / 'final_complex_dry.pdb').relative_to(out_dir)),
            'ligand_rmsd_median_A': metrics['ligand_rmsd_median_A'],
            'ns_per_day': run_stats['ns_per_day'],
        }
        save_json(out_dir / 'md_stability.json', manifest)
        print(f'  [{sys_id}] done: median lig RMSD={metrics["ligand_rmsd_median_A"]:.3f} A, {run_stats["ns_per_day"]} ns/day', flush=True)

    manifest['status'] = 'complete'
    save_json(out_dir / 'md_stability.json', manifest)
    print(json.dumps({'output': str(out_dir.relative_to(ROOT)), 'status': 'complete'}), flush=True)


if __name__ == '__main__':
    main()
