"""Integrity, analytical-spec, stereochemistry, and determinism tests for Deliverable #3."""
import csv
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/deliverable_03/2026-12-21_01-47-36.950952Z'
RUN = ROOT / RUN_REL


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class Deliverable03Outputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads((RUN / 'deliverable_03.json').read_text())
        cls.pointer = json.loads((ROOT / 'runs/active_deliverable_03.json').read_text())
        with open(RUN / 'handoff_compounds.csv', newline='') as fh:
            cls.compounds = list(csv.DictReader(fh))

    def test_pointer_hashes_and_no_new_compute(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.manifest['deliverable_id'], 'deliverable_03')
        self.assertEqual(self.pointer['manifest'], f'{RUN_REL}/deliverable_03.json')
        self.assertEqual(self.pointer['manifest_sha256'], sha(RUN / 'deliverable_03.json'))
        self.assertFalse(self.manifest['new_compute_performed'])
        self.assertFalse(self.manifest['new_docking_performed'])
        self.assertFalse(self.manifest['new_qm_performed'])
        self.assertFalse(self.manifest['new_md_performed'])
        self.assertFalse(self.manifest['db_modified'])
        for rel, exp in self.manifest['input_sha256'].items():
            self.assertEqual(sha(ROOT / rel), exp, f'Input mismatch: {rel}')
        for rel, exp in self.manifest['output_sha256'].items():
            self.assertEqual(sha(RUN / rel), exp, f'Output mismatch: {rel}')

    def test_five_compounds_csv_smi_and_specs(self):
        self.assertEqual(len(self.compounds), 5)
        expected_ids = ['53_E_3F_Ph', '53_E_Br_isomer', 'cand_006_E', 'CHEMBL6160356', 'CHEMBL6149222']
        self.assertEqual([r['compound_id'] for r in self.compounds], expected_ids)

        # SMI agrees row-for-row with CSV.
        smi_lines = (RUN / 'handoff_compounds.smi').read_text().splitlines()
        self.assertEqual(
            smi_lines,
            [f"{r['canonical_smiles']}\t{r['compound_id']}" for r in self.compounds],
        )

        # Verify exact formulas, [M+H]+, InChIKeys, and 0 unspecified non-cage stereocenters.
        expected = {
            '53_E_3F_Ph': ('C28H36FN3O3', '482.2813', 'UZWOAZARBLXXLH-VOTSOKGWSA-N'),
            '53_E_Br_isomer': ('C28H36BrN3O3', '542.2013', 'ICWYBXWEADJJRE-VOTSOKGWSA-N'),
            'cand_006_E': ('C25H37N3O3', '428.2908', 'MMJDTFZYNNRGEF-NSCUHMNNSA-N'),
            'CHEMBL6160356': ('C22H33N3O3', '388.2595', 'VAAMIODQYZNBPG-UHFFFAOYSA-N'),
            'CHEMBL6149222': ('C24H35N3O3', '414.2751', 'GTESYQSMYGDEPR-UHFFFAOYSA-N'),
        }
        by_id = {r['compound_id']: r for r in self.compounds}
        for cid, (formula, mh_plus, ik) in expected.items():
            row = by_id[cid]
            self.assertEqual(row['formula'], formula)
            self.assertEqual(f"{float(row['mh_plus']):.4f}", mh_plus)
            self.assertEqual(row['inchikey'], ik)
            self.assertEqual(row['unspecified_stereo_count'], '0')
        self.assertEqual(f"{float(by_id['53_E_Br_isomer']['mh_plus_isotope2']):.4f}", '544.1992')

    def test_sdf_agrees_with_csv_via_rdkit(self):
        code = (
            'import csv\n'
            'from rdkit import Chem\n'
            'from rdkit.Chem import Descriptors, inchi, rdMolDescriptors\n'
            f'rows = list(csv.DictReader(open("{RUN_REL}/handoff_compounds.csv")))\n'
            f'mols = [m for m in Chem.SDMolSupplier("{RUN_REL}/handoff_compounds.sdf", removeHs=True) if m is not None]\n'
            'assert len(mols) == 5, len(mols)\n'
            'for r, m in zip(rows, mols):\n'
            '    assert m.GetProp("_Name") == r["compound_id"]\n'
            '    assert m.GetProp("canonical_smiles") == r["canonical_smiles"]\n'
            '    assert Chem.MolToSmiles(m, isomericSmiles=True, canonical=True) == r["canonical_smiles"]\n'
            '    assert rdMolDescriptors.CalcMolFormula(m) == r["formula"]\n'
            '    assert inchi.MolToInchiKey(m) == r["inchikey"]\n'
            '    assert f"{Descriptors.ExactMolWt(m) + 1.007276:.4f}" == f"{float(r[\'mh_plus\']):.4f}"\n'
            '    assert m.GetProp("unspecified_stereo_count") == "0"\n'
            'print("SDF_OK")\n'
        )
        proc = subprocess.run(
            ['bash', 'scripts/docking/run.sh', 'python', '-c', code],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )
        self.assertIn('SDF_OK', proc.stdout)

    def test_markdown_contains_exact_br_doublet_and_no_local_paths(self):
        md = (RUN / 'synthesis_assay_handoff.md').read_text()
        manifest_txt = (RUN / 'deliverable_03.json').read_text()
        pointer_txt = (ROOT / 'runs/active_deliverable_03.json').read_text()
        self.assertIn('542.2013', md)
        self.assertIn('544.1992', md)
        self.assertNotIn('544.1993', md)
        tokens = ['/Users/', Path.home().name, '/private/var/']
        for name, txt in [
            ('synthesis_assay_handoff.md', md),
            ('deliverable_03.json', manifest_txt),
            ('active_deliverable_03.json', pointer_txt),
        ]:
            for token in tokens:
                self.assertNotIn(token, txt, f'Found {token!r} in {name}')

    def test_rerun_reproduces_byte_for_byte(self):
        files = [p.relative_to(RUN).as_posix() for p in sorted(RUN.rglob('*')) if p.is_file()]
        before = {f: sha(RUN / f) for f in files}
        subprocess.run(
            ['Rscript', 'scripts/deliverable/export_deliverable_03.r', '--output', RUN_REL],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )
        after = {f: sha(RUN / f) for f in files}
        self.assertEqual(before, after)


if __name__ == '__main__':
    unittest.main()
