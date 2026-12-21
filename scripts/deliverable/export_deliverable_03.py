"""Assemble Deliverable #3 (deliverable_03): synthesis & TG2 gluten-deamidation assay handoff.

Zero new compute (no QM, docking, or MD). Never touches celiac.duckdb, Deliverable #1,
Deliverable #2, or any frozen upstream run.
"""
import argparse
import csv
import hashlib
import io
import json
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, inchi, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parents[2]
PROTON_MASS = 1.007276
BR81_SHIFT = 1.9979535
COMMON_INT_A_SMILES = 'CCNCC(=O)N1CCN(C(=O)C23CC4CC(CC(C4)C2)C3)CC1'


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


def read_csv_list(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


ADAMANTYL_SMARTS = Chem.MolFromSmarts('[#6]12[CH2][CH]3[CH2][CH]([CH2]1)[CH2][CH]([CH2]3)[CH2]2')


def analyze_smiles(smiles, label):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f'Invalid SMILES for {label}: {smiles}')
    canon = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    # Re-parse canonical form for consistent stereo/formula checks.
    mol = Chem.MolFromSmiles(canon)
    adam_matches = mol.GetSubstructMatches(ADAMANTYL_SMARTS)
    # Only the 4 bridgehead carbons of an achiral monosubstituted adamant-1-yl cage are excluded.
    adam_bridgeheads = set()
    for match in adam_matches:
        for idx in match:
            if mol.GetAtomWithIdx(idx).GetDegree() >= 3:
                adam_bridgeheads.add(idx)
    stereo_info = list(Chem.FindPotentialStereo(mol))
    unspecified = []
    for s in stereo_info:
        if s.specified != Chem.StereoSpecified.Unspecified:
            continue
        if s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn in adam_bridgeheads:
            continue
        unspecified.append(f'{s.type}:{s.centeredOn}')
    if unspecified:
        raise ValueError(f'Unspecified stereochemistry for {label}: {unspecified}')
    formula = rdMolDescriptors.CalcMolFormula(mol)
    mw = round(Descriptors.MolWt(mol), 2)
    exact_mass = round(Descriptors.ExactMolWt(mol), 4)
    mh_plus = round(Descriptors.ExactMolWt(mol) + PROTON_MASS, 4)
    ik = inchi.MolToInchiKey(mol)
    return {
        'mol': mol,
        'canonical_smiles': canon,
        'formula': formula,
        'mw': mw,
        'exact_mass': exact_mass,
        'mh_plus': mh_plus,
        'inchikey': ik,
        'unspecified_stereo_count': len(unspecified),
    }


def render_mol_png(smiles, width=720, height=440):
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.padding = 0.08
    opts.bondLineWidth = 2.0
    opts.fixedFontSize = 18
    opts.addStereoAnnotation = True
    opts.explicitMethyl = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert('RGB')


def make_2d_sheet(panels, out_png, out_pdf):
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 9.6), dpi=180)
    fig.patch.set_facecolor('white')
    fig.suptitle(
        'Deliverable #3 — TG2 Assay Handoff Structures & Divergent Intermediate A',
        fontsize=14,
        fontweight='bold',
        y=0.975,
        color='#111827',
    )
    fig.text(
        0.5, 0.943,
        'Top: 3 test leads (all stereochemically resolved, 0 unspecified centers/double bonds)  |  '
        'Bottom: 2 matched ChEMBL active parent controls + Route A Common Intermediate A',
        ha='center', va='center', fontsize=9.2, color='#4b5563',
    )

    for ax, p in zip(axes.flat, panels):
        img = render_mol_png(p['smiles'], width=760, height=440)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_edgecolor(p['border_color'])
            spine.set_linewidth(1.5)
        ax.set_title(p['title'], fontsize=10.2, fontweight='bold', color=p['title_color'], pad=6)
        ax.text(
            0.5, -0.05, p['subtitle'],
            transform=ax.transAxes,
            ha='center', va='top', fontsize=8.0, color='#374151',
        )

    fig.subplots_adjust(left=0.025, right=0.975, top=0.895, bottom=0.06, wspace=0.08, hspace=0.19)
    fig.savefig(out_png, dpi=180, facecolor='white')
    with PdfPages(
        out_pdf,
        metadata={'Title': 'Deliverable #3 — TG2 Assay Handoff 2D Structures', 'Creator': 'TG2Scout', 'CreationDate': None, 'ModDate': None},
    ) as pdf:
        pdf.savefig(fig, facecolor='white')
    plt.close(fig)


def write_sdf(path, compound_rows):
    writer = Chem.SDWriter(str(path))
    for r in compound_rows:
        mol = Chem.MolFromSmiles(r['canonical_smiles'])
        AllChem.Compute2DCoords(mol)
        mol.SetProp('_Name', r['compound_id'])
        for key in [
            'compound_id', 'priority', 'role', 'origin', 'route',
            'parent_chembl_id', 'parent_ki_nm', 'canonical_smiles',
            'formula', 'mw', 'exact_mass', 'mh_plus', 'mh_plus_note', 'inchikey',
            'unspecified_stereo_count', 'warhead_twist_deg',
            'delta_E_add_kcal_mol', 'delta_E_enolate_kcal_mol', 'f_plus_beta',
            'clogp', 'tpsa', 'qed', 'sa_score', 'pains_count', 'non_warhead_brenk_count',
            'glu329_clean_top1', 'his335_clean_top1',
            'md_seed1_rmsd_med_A', 'md_seed2_rmsd_med_A', 'md_trp241_range_pct', 'md_gln276_h2o_range_pct',
        ]:
            val = r.get(key)
            if val is not None and val != '':
                mol.SetProp(key, str(val))
        writer.write(mol)
    writer.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/deliverable_03.toml')
    parser.add_argument('--output', default=None, help='Optional existing project-relative output dir for deterministic reruns')
    args = parser.parse_args()

    cfg_path = ROOT / args.config
    cfg = tomllib.loads(cfg_path.read_text())

    d2_dir = ROOT / cfg['deliverable_02_dir']
    rep_dir = ROOT / cfg['md_replicates_dir']
    rx_dir = ROOT / cfg['reactivity_dir']

    # Verify all 3 upstream manifests are complete.
    d2_manifest = json.loads((d2_dir / 'deliverable_02.json').read_text())
    rep_manifest = json.loads((rep_dir / 'md_replicates_53.json').read_text())
    rx_manifest = json.loads((rx_dir / 'reactivity_developability.json').read_text())
    for label, m in [
        ('deliverable_02', d2_manifest),
        ('md_replicates_53', rep_manifest),
        ('reactivity_developability', rx_manifest),
    ]:
        if m.get('status') != 'complete':
            raise ValueError(f'Upstream run {label} is not complete: {m.get("status")}')

    if args.output:
        out_dir = ROOT / args.output
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        out_dir = ROOT / cfg['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
        out_dir.mkdir(parents=True, exist_ok=True)

    # Load upstream tables dynamically.
    d2_rows = {(r['entry_id'], r['candidate_index']): r for r in read_csv_list(d2_dir / 'deliverable_02_candidates.csv')}
    rep_rows = {r['trajectory_id']: r for r in read_csv_list(rep_dir / 'replicate_summary.csv')}
    dev_rows = {r['entity_id']: r for r in read_csv_list(rx_dir / 'developability_profile.csv')}
    wh_rows = {r['id']: r for r in read_csv_list(rx_dir / 'warhead_reactivity.csv')}

    r_3f = d2_rows[('53_E_3F_Ph', '')]
    r_53e = d2_rows[('53_E_Br_isomer', '')]
    r_6 = d2_rows[('candidate_006_site_01_stereo_01', '6')]
    dev_6160 = dev_rows['CHEMBL6160356']
    dev_6149 = dev_rows['CHEMBL6149222']
    wh_tert = wh_rows['active_tert_net_acrylamide']
    wh_sec = wh_rows['active_sec_acrylamide']

    rep_3f_s1 = rep_rows['53_E_3F_Ph_s1']
    rep_3f_s2 = rep_rows['53_E_3F_Ph_rep2']
    rep_53e_s1 = rep_rows['53_E_Br_s1']
    rep_53e_s2 = rep_rows['53_E_Br_rep2']

    def pct_range(a, b):
        lo, hi = sorted([float(a), float(b)])
        if abs(lo - hi) < 1e-6:
            return f'{lo:.1f}'
        return f'{lo:.1f}-{hi:.1f}'

    specs = [
        {
            'compound_id': '53_E_3F_Ph',
            'display_name': '53_E_3F_Ph',
            'priority': 1,
            'role': 'test_lead',
            'origin': r_3f['origin'],
            'route': 'Route A (Common Int. A)',
            'parent_chembl_id': r_3f['parent_molecule_chembl_id'],
            'parent_ki_nm': float(r_3f['parent_ki_nm']),
            'smiles': r_3f['canonical_smiles'],
            'mh_plus_note': '',
            'warhead_twist_deg': float(r_3f['warhead_twist_deg']),
            'delta_E_add_kcal_mol': round(float(r_3f['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': round(float(r_3f['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': float(r_3f['f_plus_beta']),
            'clogp': float(r_3f['clogp']),
            'tpsa': float(r_3f['tpsa']),
            'qed': float(r_3f['qed']),
            'sa_score': float(r_3f['sa_score']),
            'pains_count': int(r_3f['pains_count']),
            'non_warhead_brenk_count': int(r_3f['non_warhead_brenk_count']),
            'glu329_clean_top1': r_3f['glu329_clean_top1'],
            'his335_clean_top1': r_3f['his335_clean_top1'],
            'md_seed1_rmsd_med_A': float(rep_3f_s1['ligand_rmsd_med_A']),
            'md_seed2_rmsd_med_A': float(rep_3f_s2['ligand_rmsd_med_A']),
            'md_trp241_range_pct': pct_range(rep_3f_s1['trp241_direct_pct'], rep_3f_s2['trp241_direct_pct']),
            'md_gln276_h2o_range_pct': pct_range(rep_3f_s1['gln276_water_bridge_pct'], rep_3f_s2['gln276_water_bridge_pct']),
            'md_note': f"s1 {float(rep_3f_s1['ligand_rmsd_med_A']):.3f} A (1 ns); s2 {float(rep_3f_s2['ligand_rmsd_med_A']):.3f} A (2 ns, plateau)",
            'provenance_note': 'Rational planar (E)-3-F-cinnamamide analogue of cand_053',
        },
        {
            'compound_id': '53_E_Br_isomer',
            'display_name': '53-(E) (53_E_Br_isomer)',
            'priority': 2,
            'role': 'test_lead',
            'origin': r_53e['origin'],
            'route': 'Route A (Common Int. A)',
            'parent_chembl_id': r_53e['parent_molecule_chembl_id'],
            'parent_ki_nm': float(r_53e['parent_ki_nm']),
            'smiles': r_53e['canonical_smiles'],
            'mh_plus_note': '79Br/81Br doublet',
            'warhead_twist_deg': float(r_53e['warhead_twist_deg']),
            'delta_E_add_kcal_mol': round(float(r_53e['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': round(float(r_53e['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': float(r_53e['f_plus_beta']),
            'clogp': float(r_53e['clogp']),
            'tpsa': float(r_53e['tpsa']),
            'qed': float(r_53e['qed']),
            'sa_score': float(r_53e['sa_score']),
            'pains_count': int(r_53e['pains_count']),
            'non_warhead_brenk_count': int(r_53e['non_warhead_brenk_count']),
            'glu329_clean_top1': r_53e['glu329_clean_top1'],
            'his335_clean_top1': r_53e['his335_clean_top1'],
            'md_seed1_rmsd_med_A': float(rep_53e_s1['ligand_rmsd_med_A']),
            'md_seed2_rmsd_med_A': float(rep_53e_s2['ligand_rmsd_med_A']),
            'md_trp241_range_pct': pct_range(rep_53e_s1['trp241_direct_pct'], rep_53e_s2['trp241_direct_pct']),
            'md_gln276_h2o_range_pct': pct_range(rep_53e_s1['gln276_water_bridge_pct'], rep_53e_s2['gln276_water_bridge_pct']),
            'md_note': f"s1 {float(rep_53e_s1['ligand_rmsd_med_A']):.3f} A (1 ns); s2 {float(rep_53e_s2['ligand_rmsd_med_A']):.3f} A (2 ns, drift 1-2 ns)",
            'provenance_note': 'Rational (E) isomer resolving cand_053 twisted (Z)-alkene; shares covalent adduct',
        },
        {
            'compound_id': 'cand_006_E',
            'display_name': '6/39-(E) (cand_006)',
            'priority': 3,
            'role': 'test_lead',
            'origin': r_6['origin'],
            'route': 'Route B (Spiro Int. B)',
            'parent_chembl_id': r_6['parent_molecule_chembl_id'],
            'parent_ki_nm': float(r_6['parent_ki_nm']),
            'smiles': r_6['canonical_smiles'],
            'mh_plus_note': '',
            'warhead_twist_deg': float(r_6['warhead_twist_deg']),
            'delta_E_add_kcal_mol': round(float(r_6['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': round(float(r_6['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': float(r_6['f_plus_beta']),
            'clogp': float(r_6['clogp']),
            'tpsa': float(r_6['tpsa']),
            'qed': float(r_6['qed']),
            'sa_score': float(r_6['sa_score']),
            'pains_count': int(r_6['pains_count']),
            'non_warhead_brenk_count': int(r_6['non_warhead_brenk_count']),
            'glu329_clean_top1': r_6['glu329_clean_top1'],
            'his335_clean_top1': r_6['his335_clean_top1'],
            'md_seed1_rmsd_med_A': float(r_6['md_ligand_rmsd_med_A']),
            'md_seed2_rmsd_med_A': None,
            'md_trp241_range_pct': f"{float(r_6['md_trp241_direct_pct']):.1f}",
            'md_gln276_h2o_range_pct': f"{float(r_6['md_gln276_h2o_bridge_pct']):.1f}",
            'md_note': f"s1 {float(r_6['md_ligand_rmsd_med_A']):.3f} A (1 ns, drift); s2 not run",
            'provenance_note': 'Mol2Mol-generated (cand_006); resolves cand_039 unspecified alkene',
        },
        {
            'compound_id': 'CHEMBL6160356',
            'display_name': 'CHEMBL6160356',
            'priority': None,
            'role': 'parent_active_control',
            'origin': 'chembl_active_parent',
            'route': 'Route A (Common Int. A)',
            'parent_chembl_id': 'CHEMBL6160356',
            'parent_ki_nm': float(dev_6160['parent_ki_nm']),
            'smiles': dev_6160['canonical_smiles'],
            'mh_plus_note': '',
            'warhead_twist_deg': float(wh_tert['planarity_deviation_deg']),
            'delta_E_add_kcal_mol': round(float(wh_tert['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': round(float(wh_tert['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': float(wh_tert['f_plus_beta']),
            'clogp': float(dev_6160['clogp']),
            'tpsa': float(dev_6160['tpsa']),
            'qed': float(dev_6160['qed']),
            'sa_score': float(dev_6160['sa_score']),
            'pains_count': 0 if not dev_6160['pains_alerts'] else len(dev_6160['pains_alerts'].split('; ')),
            'non_warhead_brenk_count': 0 if not dev_6160['brenk_non_warhead_alerts'] else len(dev_6160['brenk_non_warhead_alerts'].split('; ')),
            'glu329_clean_top1': 'n/a',
            'his335_clean_top1': 'n/a',
            'md_seed1_rmsd_med_A': None,
            'md_seed2_rmsd_med_A': None,
            'md_trp241_range_pct': '',
            'md_gln276_h2o_range_pct': '',
            'md_note': 'not run (reference active)',
            'provenance_note': 'Matched Route A ChEMBL parent active (Ki = 19,000 nM)',
        },
        {
            'compound_id': 'CHEMBL6149222',
            'display_name': 'CHEMBL6149222',
            'priority': None,
            'role': 'parent_active_control',
            'origin': 'chembl_active_parent',
            'route': 'Route B (Spiro Int. B)',
            'parent_chembl_id': 'CHEMBL6149222',
            'parent_ki_nm': float(dev_6149['parent_ki_nm']),
            'smiles': dev_6149['canonical_smiles'],
            'mh_plus_note': '',
            'warhead_twist_deg': float(wh_sec['planarity_deviation_deg']),
            'delta_E_add_kcal_mol': round(float(wh_sec['delta_E_add_kcal_mol']), 2),
            'delta_E_enolate_kcal_mol': round(float(wh_sec['delta_E_enolate_kcal_mol']), 2),
            'f_plus_beta': float(wh_sec['f_plus_beta']),
            'clogp': float(dev_6149['clogp']),
            'tpsa': float(dev_6149['tpsa']),
            'qed': float(dev_6149['qed']),
            'sa_score': float(dev_6149['sa_score']),
            'pains_count': 0 if not dev_6149['pains_alerts'] else len(dev_6149['pains_alerts'].split('; ')),
            'non_warhead_brenk_count': 0 if not dev_6149['brenk_non_warhead_alerts'] else len(dev_6149['brenk_non_warhead_alerts'].split('; ')),
            'glu329_clean_top1': 'n/a',
            'his335_clean_top1': 'n/a',
            'md_seed1_rmsd_med_A': None,
            'md_seed2_rmsd_med_A': None,
            'md_trp241_range_pct': '',
            'md_gln276_h2o_range_pct': '',
            'md_note': 'not run (reference active)',
            'provenance_note': 'Matched Route B ChEMBL parent active (Ki = 112,000 nM)',
        },
    ]

    compound_rows = []
    for s in specs:
        an = analyze_smiles(s['smiles'], s['compound_id'])
        raw_mh_plus = Descriptors.ExactMolWt(an['mol']) + PROTON_MASS
        mh_81 = round(raw_mh_plus + BR81_SHIFT, 4) if s['compound_id'] == '53_E_Br_isomer' else None
        row = {
            'compound_id': s['compound_id'],
            'priority': s['priority'],
            'role': s['role'],
            'origin': s['origin'],
            'route': s['route'],
            'parent_chembl_id': s['parent_chembl_id'],
            'parent_ki_nm': s['parent_ki_nm'],
            'canonical_smiles': an['canonical_smiles'],
            'formula': an['formula'],
            'mw': an['mw'],
            'exact_mass': an['exact_mass'],
            'mh_plus': an['mh_plus'],
            'mh_plus_isotope2': mh_81,
            'mh_plus_note': s['mh_plus_note'],
            'inchikey': an['inchikey'],
            'unspecified_stereo_count': an['unspecified_stereo_count'],
            'warhead_twist_deg': s['warhead_twist_deg'],
            'delta_E_add_kcal_mol': s['delta_E_add_kcal_mol'],
            'delta_E_enolate_kcal_mol': s['delta_E_enolate_kcal_mol'],
            'f_plus_beta': s['f_plus_beta'],
            'clogp': s['clogp'],
            'tpsa': s['tpsa'],
            'qed': s['qed'],
            'sa_score': s['sa_score'],
            'pains_count': s['pains_count'],
            'non_warhead_brenk_count': s['non_warhead_brenk_count'],
            'glu329_clean_top1': s['glu329_clean_top1'],
            'his335_clean_top1': s['his335_clean_top1'],
            'md_seed1_rmsd_med_A': s['md_seed1_rmsd_med_A'],
            'md_seed2_rmsd_med_A': s['md_seed2_rmsd_med_A'],
            'md_trp241_range_pct': s['md_trp241_range_pct'],
            'md_gln276_h2o_range_pct': s['md_gln276_h2o_range_pct'],
            'md_note': s['md_note'],
            'provenance_note': s['provenance_note'],
        }
        compound_rows.append(row)

    # Analyze Common Intermediate A too.
    int_a = analyze_smiles(COMMON_INT_A_SMILES, 'Common_Intermediate_A')

    fieldnames = [
        'compound_id', 'priority', 'role', 'origin', 'route',
        'parent_chembl_id', 'parent_ki_nm', 'canonical_smiles',
        'formula', 'mw', 'exact_mass', 'mh_plus', 'mh_plus_isotope2', 'mh_plus_note',
        'inchikey', 'unspecified_stereo_count', 'warhead_twist_deg',
        'delta_E_add_kcal_mol', 'delta_E_enolate_kcal_mol', 'f_plus_beta',
        'clogp', 'tpsa', 'qed', 'sa_score', 'pains_count', 'non_warhead_brenk_count',
        'glu329_clean_top1', 'his335_clean_top1',
        'md_seed1_rmsd_med_A', 'md_seed2_rmsd_med_A', 'md_trp241_range_pct', 'md_gln276_h2o_range_pct',
        'md_note', 'provenance_note',
    ]
    write_csv(out_dir / 'handoff_compounds.csv', compound_rows, fieldnames)
    (out_dir / 'handoff_compounds.smi').write_text(
        '\n'.join(f"{r['canonical_smiles']}\t{r['compound_id']}" for r in compound_rows) + '\n'
    )
    write_sdf(out_dir / 'handoff_compounds.sdf', compound_rows)

    # 2x3 structure sheet.
    by_id = {r['compound_id']: r for r in compound_rows}
    panels = [
        {
            'smiles': by_id['53_E_3F_Ph']['canonical_smiles'],
            'title': 'Priority 1 — 53_E_3F_Ph (Test Lead)',
            'title_color': '#1d4ed8',
            'border_color': '#93c5fd',
            'subtitle': f"{by_id['53_E_3F_Ph']['formula']} | MW {by_id['53_E_3F_Ph']['mw']:.2f} | [M+H]+ {by_id['53_E_3F_Ph']['mh_plus']:.4f}\nRational (E)-3-F-cinnamamide · Route A",
        },
        {
            'smiles': by_id['53_E_Br_isomer']['canonical_smiles'],
            'title': 'Priority 2 — 53-(E) (Test Lead)',
            'title_color': '#1d4ed8',
            'border_color': '#93c5fd',
            'subtitle': f"{by_id['53_E_Br_isomer']['formula']} | MW {by_id['53_E_Br_isomer']['mw']:.2f} | [M+H]+ {by_id['53_E_Br_isomer']['mh_plus']:.4f}/{by_id['53_E_Br_isomer']['mh_plus_isotope2']:.4f}\nRational (E) isomer of cand_053 · Route A",
        },
        {
            'smiles': by_id['cand_006_E']['canonical_smiles'],
            'title': 'Priority 3 — 6/39-(E) (Test Lead)',
            'title_color': '#1d4ed8',
            'border_color': '#93c5fd',
            'subtitle': f"{by_id['cand_006_E']['formula']} | MW {by_id['cand_006_E']['mw']:.2f} | [M+H]+ {by_id['cand_006_E']['mh_plus']:.4f}\nMol2Mol cand_006 (resolves cand_039) · Route B",
        },
        {
            'smiles': by_id['CHEMBL6160356']['canonical_smiles'],
            'title': 'Control A — CHEMBL6160356',
            'title_color': '#374151',
            'border_color': '#d1d5db',
            'subtitle': f"{by_id['CHEMBL6160356']['formula']} | MW {by_id['CHEMBL6160356']['mw']:.2f} | [M+H]+ {by_id['CHEMBL6160356']['mh_plus']:.4f}\nParent active (Ki = 19,000 nM) · Route A",
        },
        {
            'smiles': by_id['CHEMBL6149222']['canonical_smiles'],
            'title': 'Control B — CHEMBL6149222',
            'title_color': '#374151',
            'border_color': '#d1d5db',
            'subtitle': f"{by_id['CHEMBL6149222']['formula']} | MW {by_id['CHEMBL6149222']['mw']:.2f} | [M+H]+ {by_id['CHEMBL6149222']['mh_plus']:.4f}\nParent active (Ki = 112,000 nM) · Route B",
        },
        {
            'smiles': int_a['canonical_smiles'],
            'title': 'Common Intermediate A (Route A)',
            'title_color': '#047857',
            'border_color': '#6ee7b7',
            'subtitle': f"{int_a['formula']} | MW {int_a['mw']:.2f} | [M+H]+ {int_a['mh_plus']:.4f}\nDivergent branch point → P1, P2 & Control A",
        },
    ]
    make_2d_sheet(panels, out_dir / 'handoff_2d_structures.png', out_dir / 'handoff_2d_structures.pdf')

    # Concise lab-ready synthesis & assay handoff markdown.
    br_row = by_id['53_E_Br_isomer']
    f_row = by_id['53_E_3F_Ph']
    c6_row = by_id['cand_006_E']
    p_a = by_id['CHEMBL6160356']
    p_b = by_id['CHEMBL6149222']

    md_lines = [
        '# Deliverable #3 — Synthesis & TG2 Gluten-Deamidation Assay Handoff',
        '',
        '**Status:** Ready for CRO / wet-lab handoff (zero new compute; frozen computational inputs).  ',
        '**Scope:** **3 test leads** (`53_E_3F_Ph`, `53-(E)`, `6/39-(E)`) + **2 matched ChEMBL active parent controls** (`CHEMBL6160356`, `CHEMBL6149222`).  ',
        '**Target mechanism:** Reversible-or-irreversible covalent inhibition of active, Ca²⁺-bound human transglutaminase 2 (`TG2`, Cys277).',
        '',
        '![2D handoff structures and Common Intermediate A](handoff_2d_structures.png)',
        '',
        '---',
        '',
        '## 1. Target Panel & Analytical Specifications',
        '',
        'All 5 compounds have **0 unspecified non-cage stereocenters** and **0 unspecified alkene geometries** (RDKit `FindPotentialStereo`; the 4 symmetric bridgehead carbons of the achiral monosubstituted adamant-1-yl cage are excluded). Mass specs are monoisotopic (`[M+H]+` = ExactMass + `1.007276`).',
        '',
        '| Priority | Compound ID | Role & Origin | Formula | MW (Da) | Exact Mass | `[M+H]+` | InChIKey |',
        '|---|---|---|---|---:|---:|---:|---|',
        f"| 1 | `53_E_3F_Ph` | Test lead (`rational_planar_analogue`) | `{f_row['formula']}` | {f_row['mw']:.2f} | {f_row['exact_mass']:.4f} | `{f_row['mh_plus']:.4f}` | `{f_row['inchikey']}` |",
        f"| 2 | `53_E_Br_isomer` | Test lead (`rational_isomer_flip`) | `{br_row['formula']}` | {br_row['mw']:.2f} | {br_row['exact_mass']:.4f} | `{br_row['mh_plus']:.4f}` / `{br_row['mh_plus_isotope2']:.4f}` (`⁷⁹Br/⁸¹Br`) | `{br_row['inchikey']}` |",
        f"| 3 | `cand_006_E` | Test lead (`mol2mol_generated`) | `{c6_row['formula']}` | {c6_row['mw']:.2f} | {c6_row['exact_mass']:.4f} | `{c6_row['mh_plus']:.4f}` | `{c6_row['inchikey']}` |",
        f"| — | `CHEMBL6160356` | Parent control (`Ki = 19,000 nM`) | `{p_a['formula']}` | {p_a['mw']:.2f} | {p_a['exact_mass']:.4f} | `{p_a['mh_plus']:.4f}` | `{p_a['inchikey']}` |",
        f"| — | `CHEMBL6149222` | Parent control (`Ki = 112,000 nM`) | `{p_b['formula']}` | {p_b['mw']:.2f} | {p_b['exact_mass']:.4f} | `{p_b['mh_plus']:.4f}` | `{p_b['inchikey']}` |",
        '',
        '### Key Computational Prior & Replicate-MD Context',
        '',
        '| Compound ID | Route | Alkene Twist | `ΔE_add` / `ΔE_enolate` (kcal/mol) | cLogP / TPSA (Å²) | PAINS / Non-WH Brenk | Glu329 / His335 Clean Top-1 | Explicit-Solvent MD (`TRP241` / `GLN276-H₂O`) |',
        '|---|---|---:|---:|---:|---:|---|---|',
        f"| `53_E_3F_Ph` | Route A | {f_row['warhead_twist_deg']:.1f}° | {f_row['delta_E_add_kcal_mol']:.2f} / {f_row['delta_E_enolate_kcal_mol']:.2f} | {f_row['clogp']:.2f} / {f_row['tpsa']:.1f} | {f_row['pains_count']} / {f_row['non_warhead_brenk_count']} | `{f_row['glu329_clean_top1']}` / `{f_row['his335_clean_top1']}` | s1 `{f_row['md_seed1_rmsd_med_A']:.3f} Å` (1 ns), s2 `{f_row['md_seed2_rmsd_med_A']:.3f} Å` (2 ns) · `{f_row['md_trp241_range_pct']}%` / `{f_row['md_gln276_h2o_range_pct']}%` |",
        f"| `53_E_Br_isomer` | Route A | {br_row['warhead_twist_deg']:.1f}° | {br_row['delta_E_add_kcal_mol']:.2f} / {br_row['delta_E_enolate_kcal_mol']:.2f} | {br_row['clogp']:.2f} / {br_row['tpsa']:.1f} | {br_row['pains_count']} / {br_row['non_warhead_brenk_count']} | `{br_row['glu329_clean_top1']}` / `{br_row['his335_clean_top1']}` | s1 `{br_row['md_seed1_rmsd_med_A']:.3f} Å` (1 ns), s2 `{br_row['md_seed2_rmsd_med_A']:.3f} Å` (2 ns) · `{br_row['md_trp241_range_pct']}%` / `{br_row['md_gln276_h2o_range_pct']}%` |",
        f"| `cand_006_E` | Route B | {c6_row['warhead_twist_deg']:.1f}° | {c6_row['delta_E_add_kcal_mol']:.2f} / {c6_row['delta_E_enolate_kcal_mol']:.2f} | {c6_row['clogp']:.2f} / {c6_row['tpsa']:.1f} | {c6_row['pains_count']} / {c6_row['non_warhead_brenk_count']} | `{c6_row['glu329_clean_top1']}` / `{c6_row['his335_clean_top1']}` | s1 `{c6_row['md_seed1_rmsd_med_A']:.3f} Å` (1 ns, drift) · `{c6_row['md_trp241_range_pct']}%` / `{c6_row['md_gln276_h2o_range_pct']}%` |",
        f"| `CHEMBL6160356` | Route A | {p_a['warhead_twist_deg']:.1f}° | {p_a['delta_E_add_kcal_mol']:.2f} / {p_a['delta_E_enolate_kcal_mol']:.2f} | {p_a['clogp']:.2f} / {p_a['tpsa']:.1f} | {p_a['pains_count']} / {p_a['non_warhead_brenk_count']} | n/a | Reference active parent (not run in MD) |",
        f"| `CHEMBL6149222` | Route B | {p_b['warhead_twist_deg']:.1f}° | {p_b['delta_E_add_kcal_mol']:.2f} / {p_b['delta_E_enolate_kcal_mol']:.2f} | {p_b['clogp']:.2f} / {p_b['tpsa']:.1f} | {p_b['pains_count']} / {p_b['non_warhead_brenk_count']} | n/a | Reference active parent (not run in MD) |",
        '',
        'Replicate-MD takeaway: both `53_E_3F_Ph` and `53-(E)` keep the `TRP241:NE1` anchor (`96–99%`) and `GLN276`-water bridge (`45–78%`) across both seeds, but **neither stays locked `< 2.5 Å` in Seed 2** — `53_E_3F_Ph` plateaus at `5.52 Å` while `53-(E)` drifts after `1 ns` (`1.92 → 7.64 Å`). This reinforces testing both directly in wet lab rather than relying on further short MD.',
        '',
        '*(Exact canonical SMILES are in [handoff_compounds.smi](handoff_compounds.smi), [handoff_compounds.csv](handoff_compounds.csv), and 2D coordinates with metadata in [handoff_compounds.sdf](handoff_compounds.sdf).)*',
        '',
        '---',
        '',
        '## 2. Convergent 3-Step Synthesis Plan & QC Gates',
        '',
        'Target `5–10 mg` purified solid per compound (sufficient for Tiers 1–3 with replicates). Two convergent routes share standard commercial building blocks and amide-coupling conditions (e.g., HATU/DIPEA or T3P/DIPEA in DMF/DCM; Boc deprotection with `4 M HCl/dioxane` or `TFA/DCM`).',
        '',
        '### Route A — Divergent Piperazine Series (`53_E_3F_Ph`, `53_E_Br_isomer`, `CHEMBL6160356`)',
        '',
        '1. **Step 1 (Core acylation + deprotection):** `1-Boc-piperazine` + `adamantane-1-carbonyl chloride` (`Et3N`, DCM) → Boc deprotection (`HCl/dioxane`).',
        '2. **Step 2 (Linker installation + deprotection):** Amide coupling with `Boc-N-ethylglycine` (`Boc-N-Et-Gly-OH`, HATU/DIPEA) → Boc deprotection → **Common Intermediate A**:',
        f"   - SMILES: `{int_a['canonical_smiles']}` (`{int_a['formula']}`, MW `{int_a['mw']:.2f}`, `[M+H]+` `{int_a['mh_plus']:.4f}`)",
        '3. **Step 3 (Divergent warhead capping from Common Intermediate A):**',
        '   - `53_E_3F_Ph`: couple with **`(E)`-3-fluorocinnamic acid** (HATU/DIPEA or acid chloride; verify no `(Z)` isomerization).',
        '   - `53_E_Br_isomer`: couple with **`(E)`-3-bromocinnamic acid** (note `⁷⁹Br/⁸¹Br` isotope doublet).',
        '   - `CHEMBL6160356`: acylate with **`acryloyl chloride`** (`Et3N`, DCM, `0 °C` → rt; keep cold to minimize Michael poly-addition).',
        '',
        '### Route B — Spiro Series (`cand_006_E`, `CHEMBL6149222`)',
        '',
        '1. **Step 1 (Core acylation + deprotection):** `8-Boc-2,8-diazaspiro[4.5]decane` + `adamantane-1-carbonyl chloride` (`Et3N`, DCM) → Boc deprotection.',
        '2. **Step 2 (Linker installation + deprotection):** Amide coupling with `Boc-Gly-OH` (HATU/DIPEA) → Boc deprotection → **Spiro Intermediate B**.',
        '3. **Step 3 (Divergent warhead capping from Intermediate B):**',
        '   - `cand_006_E`: couple with **`(E)`-crotonic acid** (HATU/DIPEA or `(E)`-crotonoyl chloride).',
        '   - `CHEMBL6149222`: acylate with **`acryloyl chloride`** (`Et3N`, DCM, `0 °C` → rt).',
        '',
        '### Synthesis QC & Storage Gates',
        '',
        f"- **Purity & identity:** `≥ 95%` purity by LC-MS (`UV 214/254 nm` + ELSD if needed); HRMS `[M+H]+` within `±5 ppm` of Section 1 (confirm `{br_row['mh_plus']:.4f} / {br_row['mh_plus_isotope2']:.4f}` `1:1` `⁷⁹Br/⁸¹Br` doublet for `53_E_Br_isomer`).",
        '- **Double-bond geometry:** ¹H NMR olefinic coupling **`³J_HH ≈ 15–16 Hz`** confirming pure **`(E)`** stereochemistry for `53_E_3F_Ph`, `53_E_Br_isomer`, and `cand_006_E` (no detectable `(Z)` isomer at `³J_HH ≈ 11–12 Hz`).',
        '- **Rotamer resolution:** Route A compounds contain a tertiary cinnamamide/acrylamide (`N-Et`), so run **VT-¹H NMR (`80 °C`, DMSO-d₆)** to coalesce amide rotamer peaks before final integration and purity sign-off.',
        '- **Handling & storage:** Store solids dry under N₂/Ar at **`−20 °C`**; prepare fresh `10 mM` DMSO aliquots stored at `−80 °C` (avoid freeze–thaw cycles).',
        '',
        '---',
        '',
        '## 3. Three-Tier Biochemical Assay Plan & Go/No-Go Gates',
        '',
        '### Tier 1 — Primary TG2 Time-Dependent Inhibition (`k_inact/K_I`)',
        '',
        '- **Enzyme & buffer:** Recombinant human TG2 activated with **`2–5 mM CaCl₂`**, `pH 7.4`, `37 °C`; use **`TCEP`** as reducing agent (**do NOT use DTT or GSH**, which scavenge Michael acceptors).',
        '- **Design:** Pre-incubation timepoints **`0, 5, 15, 30, 60 min`** × **10-point concentration series (`10 nM – 100 μM`)**, **`n = 3`** independent replicates. Readout: standard fluorogenic/chromogenic TG2 transamidation/isopeptidase activity (e.g., Z-Gln-Gly + monodansylcadaverine or Abz-APE(CAD-DNP)QEA).',
        '- **Benchmarks:** Matched parent controls (`CHEMBL6160356`, `CHEMBL6149222`) + **clinical positive control `ZED1227`** + DMSO vehicle.',
        '- **Go / No-Go gate:** **`k_inact/K_I ≥ 3–5×`** over matched parent `CHEMBL6160356` (or `CHEMBL6149222` for Route B), monotonic time-dependent inactivation, and no solubility/aggregation precipitation at `≤ 30 μM`.',
        '',
        '### Tier 2 — Covalent Mechanism, Site & Chemical Stability',
        '',
        '- **Intact-protein LC-MS:** Confirm single-adduct mass shifts matching each compound MW: **`+481.6 Da`** (`53_E_3F_Ph`), **`+542.5 Da`** (`53_E_Br_isomer`), **`+427.6 Da`** (`cand_006_E`).',
        '- **Jump-dilution:** **`100×` dilution** after pre-incubation to distinguish irreversible inactivation from slowly reversible covalent engagement.',
        '- **Peptide mapping:** Tryptic digest LC-MS/MS confirming selective labeling of catalytic **`Cys277`** (check for off-site Cys labeling).',
        '- **Thiol reactivity (GSH):** Incubate with **`5 mM GSH`** at `pH 7.4`, `37 °C` (LC-MS depletion) — **gate: `t₁/₂ > 4–6 h`** (selective for TG2 over indiscriminate Michael scavenging).',
        '',
        '### Tier 3 — Disease-Relevant Gluten Deamidation, Selectivity & GI Developability',
        '',
        '- **Gliadin deamidation (LC-MS):** Active TG2 + celiac **`α2-gliadin` (`PQPQLPY`) or `33-mer` peptide**; monitor **`Q → E` deamidation (`+0.984 Da` shift)** vs compound dose (plus `ZED1227` and parent controls).',
        '- **Transglutaminase counter-screen:** **`FXIIIa`, `TG1`, `TG3`** (same Ca²⁺/TCEP buffer logic adjusted per isoform) to flag isoform selectivity liabilities.',
        '- **Early GI/ADME check:** **Caco-2 permeability** + **SGF/SIF stability** (`pH 1.2` / `pH 6.8`). *Note:* TPSA (`60.9–69.7 Å²`) predicts **GI-absorbable** rather than gut-restricted exposure (unlike `ZED1227`), so decide early whether systemic vs gut-restricted polarity optimization is required.',
        '',
        '---',
        '',
        '## 4. Evidence Boundaries & Provenance',
        '',
        '- **Computational only:** All metrics above (`ΔE_add`, `ΔE_enolate`, GPU docking, `1–2 ns` explicit-solvent OpenMM MD) are computational proxies. None measure experimental `k_inact/K_I`, equilibrium `ΔG`, isoform selectivity, or celiac efficacy.',
        '- **Provenance split:** `53_E_3F_Ph` (`rational_planar_analogue`) and `53_E_Br_isomer` (`rational_isomer_flip`) are **rational follow-up designs** derived from `cand_053`; only `cand_006_E` (`cand_006`, resolving `cand_039`’s unspecified alkene) originates directly from the initial **Mol2Mol** run.',
        '- **Frozen upstream snapshots:** [Deliverable #2](../../deliverable_02/' + d2_dir.name + '/report.md) · [Replicate MD](../../md_replicates_53/' + rep_dir.name + '/report.md) · [Reactivity & developability](../../reactivity_developability/' + rx_dir.name + '/report.md)',
        '',
        '## 5. Package Files',
        '',
        '- [handoff_compounds.csv](handoff_compounds.csv) — full analytical & computational table (5 rows)',
        '- [handoff_compounds.smi](handoff_compounds.smi) — canonical isomeric SMILES (`<smiles>\\t<compound_id>`)',
        '- [handoff_compounds.sdf](handoff_compounds.sdf) — 2D RDKit coordinates + metadata properties',
        '- [handoff_2d_structures.png](handoff_2d_structures.png) · [handoff_2d_structures.pdf](handoff_2d_structures.pdf) — 2×3 structure sheet (incl. Common Intermediate A)',
        '- [deliverable_03.json](deliverable_03.json) — hash-verified manifest (`new_compute_performed = false`)',
        '',
    ]
    (out_dir / 'synthesis_assay_handoff.md').write_text('\n'.join(md_lines))

    input_paths = [
        cfg_path,
        Path(__file__),
        ROOT / 'scripts/deliverable/export_deliverable_03.r',
        d2_dir / 'deliverable_02.json',
        d2_dir / 'deliverable_02_candidates.csv',
        rep_dir / 'md_replicates_53.json',
        rep_dir / 'replicate_summary.csv',
        rx_dir / 'reactivity_developability.json',
        rx_dir / 'developability_profile.csv',
        rx_dir / 'warhead_reactivity.csv',
    ]
    output_files = [
        'handoff_compounds.csv',
        'handoff_compounds.smi',
        'handoff_compounds.sdf',
        'handoff_2d_structures.png',
        'handoff_2d_structures.pdf',
        'synthesis_assay_handoff.md',
    ]
    manifest = {
        'deliverable_id': cfg['deliverable_id'],
        'status': 'complete',
        'new_compute_performed': False,
        'new_docking_performed': False,
        'new_qm_performed': False,
        'new_md_performed': False,
        'db_modified': False,
        'source_runs': {
            'deliverable_02_dir': cfg['deliverable_02_dir'],
            'md_replicates_dir': cfg['md_replicates_dir'],
            'reactivity_dir': cfg['reactivity_dir'],
        },
        'common_intermediate_a': {
            'smiles': int_a['canonical_smiles'],
            'formula': int_a['formula'],
            'mw': int_a['mw'],
            'exact_mass': int_a['exact_mass'],
            'mh_plus': int_a['mh_plus'],
            'inchikey': int_a['inchikey'],
        },
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in input_paths},
        'output_sha256': {f: sha(out_dir / f) for f in output_files},
    }
    save_json(out_dir / 'deliverable_03.json', manifest)

    pointer = {
        'deliverable_id': cfg['deliverable_id'],
        'manifest': str((out_dir / 'deliverable_03.json').relative_to(ROOT)),
        'manifest_sha256': sha(out_dir / 'deliverable_03.json'),
        'report': str((out_dir / 'synthesis_assay_handoff.md').relative_to(ROOT)),
        'compounds_csv': str((out_dir / 'handoff_compounds.csv').relative_to(ROOT)),
        'compounds_smi': str((out_dir / 'handoff_compounds.smi').relative_to(ROOT)),
        'compounds_sdf': str((out_dir / 'handoff_compounds.sdf').relative_to(ROOT)),
        'structures_png': str((out_dir / 'handoff_2d_structures.png').relative_to(ROOT)),
        'structures_pdf': str((out_dir / 'handoff_2d_structures.pdf').relative_to(ROOT)),
    }
    save_json(ROOT / cfg['pointer_path'], pointer)
    print(json.dumps({
        'output': str(out_dir.relative_to(ROOT)),
        'files': len(output_files),
        'compounds': len(compound_rows),
        'test_leads': sum(1 for r in compound_rows if r['role'] == 'test_lead'),
        'controls': sum(1 for r in compound_rows if r['role'] == 'parent_active_control'),
    }), flush=True)


if __name__ == '__main__':
    main()
