"""Tests for the completed Candidate 53 planar warhead analogue run."""
import csv
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/planar_analogues_53/2026-12-20_00-44-04.252634Z'
RUN_DIR = ROOT / RUN_REL
HARTREE_TO_KCAL = 627.5094740631
DERIVED_FILES = [
    'analogue_summary.csv',
    'qm_warhead_panel.csv',
    'docking_winners.csv',
    'planar_analogues_53.png',
    'planar_analogues_53.pdf',
    'report.md',
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class TestPlanarAnalogues53(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((RUN_DIR / 'planar_analogues_53.json').read_text())
        self.report = json.loads((RUN_DIR / 'report.json').read_text())

    def test_manifests_hashes_and_native_gate(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.report['status'], 'complete')
        self.assertEqual(
            self.report['source_manifest_sha256'],
            sha256(RUN_DIR / 'planar_analogues_53.json'),
        )
        for rel, expected in self.manifest['input_sha256'].items():
            self.assertEqual(sha256(ROOT / rel), expected, f'Input mismatch: {rel}')
        for fname in DERIVED_FILES:
            self.assertEqual(
                sha256(RUN_DIR / fname),
                self.report['output_sha256'][fname],
                f'Derived mismatch: {fname}',
            )
        ng = self.manifest['native_gate']
        self.assertTrue(ng['passed'])
        self.assertEqual(ng['passed_seeds'], 3)
        self.assertEqual(ng['total_seeds'], 3)
        self.assertEqual(len(self.manifest['executions']), 30)
        for ex in self.manifest['executions']:
            self.assertEqual(ex['exit_code'], 0, ex['job_id'])

    def test_qm_planarity_closure_and_developability(self):
        e_mesh = self.manifest['reference_nucleophiles']['MeSH']['energy_eh']
        e_mesm = self.manifest['reference_nucleophiles']['MeS_minus']['energy_eh']
        q_by_id = {q['id']: q for q in self.manifest['qm_results']}
        self.assertEqual(len(q_by_id), 10)
        parent_twist = q_by_id['53_Z_Br_parent']['descriptors']['planarity_deviation_deg']
        self.assertGreater(parent_twist, 40.0)
        for aid, q in q_by_id.items():
            if aid != '53_Z_Br_parent':
                self.assertLess(
                    q['descriptors']['planarity_deviation_deg'],
                    parent_twist,
                    f'{aid} should be more planar than 53_Z_Br_parent',
                )
            sp = q['species']
            self.assertLessEqual(sp['adduct']['cb_s_dist_A'], 2.2, aid)
            self.assertLessEqual(sp['enolate']['cb_s_dist_A'], 2.2, aid)
            dE_add = (sp['adduct']['energy_eh'] - sp['warhead']['energy_eh'] - e_mesh) * HARTREE_TO_KCAL
            dE_eno = (sp['enolate']['energy_eh'] - sp['warhead']['energy_eh'] - e_mesm) * HARTREE_TO_KCAL
            self.assertLess(abs(dE_add - q['delta_E_add_kcal_mol']), 1e-2, aid)
            self.assertLess(abs(dE_eno - q['delta_E_enolate_kcal_mol']), 1e-2, aid)
            dev = q['developability']
            self.assertEqual(len(dev['pains_alerts']), 0, aid)
            self.assertEqual(len(dev['brenk_non_warhead_alerts']), 0, aid)

    def test_docking_qc_stereo_and_strain(self):
        dock_map = self.manifest['docking_results']
        self.assertEqual(len(dock_map), 9)
        for aid, dr in dock_map.items():
            expected_cip = 'R' if aid == '53_E_crotonamide' else 'S'
            self.assertEqual(dr['beta_cip'], expected_cip, aid)
            self.assertEqual(dr['beta_face_sign'], 1, aid)
            self.assertEqual(dr['clean_top1_seeds'], 3, aid)
            self.assertEqual(
                sha256(RUN_DIR / dr['leader_sdf']),
                dr['leader_sha256'],
                aid,
            )
            for sw in dr['seed_winners']:
                self.assertEqual(sw['status'], 'clean_top1', aid)
                self.assertLessEqual(sw['anchor_error_A'], 0.01, aid)
                self.assertGreaterEqual(sw['local_mmff_penalty_kcal_mol'], -0.05, aid)

    def test_report_reproduces_byte_for_byte(self):
        before = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        proc = subprocess.run(
            ['Rscript', 'scripts/analogues/report_planar_analogues_53.r', RUN_REL],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertEqual(proc.returncode, 0)
        after = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        self.assertEqual(before, after)


if __name__ == '__main__':
    unittest.main()
