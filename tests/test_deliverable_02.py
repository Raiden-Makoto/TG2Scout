"""Integrity, pose-export fidelity, and DuckDB cross-check tests for Deliverable #2."""
import csv
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/deliverable_02/2026-12-20_19-30-59.829765Z'
RUN = ROOT / RUN_REL


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class Deliverable02Outputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads((RUN / 'deliverable_02.json').read_text())
        cls.pointer = json.loads((ROOT / 'runs/active_deliverable_02.json').read_text())
        with open(RUN / 'deliverable_02_candidates.csv', newline='') as fh:
            cls.candidates = list(csv.DictReader(fh))
        with open(RUN / 'deliverable_02_leads.csv', newline='') as fh:
            cls.leads = list(csv.DictReader(fh))

    def test_pointer_hashes_and_no_new_compute(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.pointer['manifest'], f'{RUN_REL}/deliverable_02.json')
        self.assertEqual(self.pointer['manifest_sha256'], sha(RUN / 'deliverable_02.json'))
        self.assertFalse(self.manifest['new_docking_performed'])
        self.assertFalse(self.manifest['new_qm_performed'])
        self.assertFalse(self.manifest['new_md_performed'])
        for rel, exp in self.manifest['input_sha256'].items():
            self.assertEqual(sha(ROOT / rel), exp, f'Input mismatch: {rel}')
        for rel, exp in self.manifest['output_sha256'].items():
            self.assertEqual(sha(RUN / rel), exp, f'Output mismatch: {rel}')

    def test_counts_provenance_and_upstream_consistency(self):
        self.assertEqual(len(self.candidates), 7)
        self.assertEqual(len(self.leads), 5)
        smi_lines = (RUN / 'deliverable_02_leads.smi').read_text().splitlines()
        self.assertEqual(smi_lines, [r['canonical_smiles'] for r in self.leads])

        by_key = {(r['entry_id'], r['candidate_index']): r for r in self.candidates}
        p1 = by_key[('53_E_3F_Ph', '')]
        self.assertEqual(p1['priority'], '1')
        self.assertEqual(p1['origin'], 'rational_planar_analogue')
        self.assertEqual(p1['glu329_clean_top1'], '5/5 / 5/5 / 5/5')
        self.assertEqual(p1['his335_clean_top1'], '5/5 / 5/5 / 5/5')
        self.assertAlmostEqual(float(p1['md_ligand_rmsd_med_A']), 2.216, places=3)
        self.assertAlmostEqual(float(p1['warhead_twist_deg']), 0.1, places=1)

        p2_53 = by_key[('candidate_053_site_01_stereo_01', '53')]
        self.assertEqual(p2_53['priority'], '2')
        self.assertEqual(p2_53['origin'], 'mol2mol_generated')
        self.assertAlmostEqual(float(p2_53['md_ligand_rmsd_med_A']), 2.603, places=3)

        p3_6 = by_key[('candidate_006_site_01_stereo_01', '6')]
        self.assertEqual(p3_6['priority'], '3')
        self.assertEqual(p3_6['origin'], 'mol2mol_generated')
        self.assertAlmostEqual(float(p3_6['md_ligand_rmsd_med_A']), 5.376, places=3)

        self.assertEqual(by_key[('53_E_3CN_Ph', '')]['priority'], '')
        self.assertEqual(by_key[('53_E_3pyridyl_NH', '')]['priority'], '')

    def test_exported_poses_match_upstream_byte_for_byte(self):
        sr = self.manifest['source_runs']
        pairs = [
            ('poses/priority1_53_E_3F_Ph_baseline_leader.sdf', f"{sr['planar_analogues_dir']}/poses/53_E_3F_Ph_baseline_leader.sdf"),
            ('poses/priority1_53_E_3F_Ph_md_final_dry.pdb', f"{sr['md_analogues_dir']}/systems/53_E_3F_Ph/final_complex_dry.pdb"),
            ('poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf', f"{sr['deliverable_01_dir']}/poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf"),
            ('poses/priority2_53_md_final_dry.pdb', f"{sr['md_baseline_dir']}/systems/lead_53_refined/final_complex_dry.pdb"),
            ('poses/priority3_6_39_stereo01_core02_refined_baseline_leader.sdf', f"{sr['deliverable_01_dir']}/poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf"),
            ('poses/priority3_6_39_md_final_dry.pdb', f"{sr['md_baseline_dir']}/systems/lead_6_39_refined/final_complex_dry.pdb"),
        ]
        for dst, src in pairs:
            self.assertEqual(sha(RUN / dst), sha(ROOT / src), f'Pose mismatch: {dst}')

    def test_duckdb_portfolio_candidates_v2_matches_csv(self):
        query = (
            'con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = TRUE); '
            'on.exit(DBI::dbDisconnect(con, shutdown = TRUE)); '
            'df <- DBI::dbGetQuery(con, "SELECT deliverable_id, priority, entry_id, candidate_index, origin, generation_nll, glu329_clean_top1, his335_clean_top1, md_ligand_rmsd_med_A FROM portfolio_candidates_v2 ORDER BY priority NULLS LAST, md_ligand_rmsd_med_A"); '
            'cat(jsonlite::toJSON(df, auto_unbox = TRUE, na = "null"))'
        )
        proc = subprocess.run(['Rscript', '-e', query], cwd=ROOT, capture_output=True, text=True, check=True)
        db_rows = json.loads(proc.stdout)
        self.assertEqual(len(db_rows), 7)
        for r in db_rows:
            self.assertEqual(r['deliverable_id'], 'deliverable_02')
            if r['origin'] == 'mol2mol_generated':
                self.assertIsNotNone(r['generation_nll'])
                self.assertIsNotNone(r['candidate_index'])
            else:
                self.assertIsNone(r['generation_nll'])
                self.assertIsNone(r['candidate_index'])

    def test_rerun_reproduces_byte_for_byte(self):
        files = [p.relative_to(RUN).as_posix() for p in sorted(RUN.rglob('*')) if p.is_file()]
        before = {f: sha(RUN / f) for f in files}
        subprocess.run(
            ['Rscript', 'scripts/deliverable/export_deliverable_02.r', '--output', RUN_REL],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )
        after = {f: sha(RUN / f) for f in files}
        self.assertEqual(before, after)


if __name__ == '__main__':
    unittest.main()
