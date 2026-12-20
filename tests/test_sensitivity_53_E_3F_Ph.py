"""Tests for the completed Glu329 + His335 sensitivity docking run on 53_E_3F_Ph."""
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/sensitivity_53_E_3F_Ph/2026-12-20_18-39-37.608440Z'
RUN_DIR = ROOT / RUN_REL
VARIANTS = ('baseline_HIP', 'glu329_mm_30', 'glu329_mp0', 'his335_HID', 'his335_HIE')
DERIVED_FILES = [
    'variant_summary.csv',
    'seed_winners.csv',
    'native_controls.csv',
    'sensitivity_53_E_3F_Ph.png',
    'sensitivity_53_E_3F_Ph.pdf',
    'report.md',
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class TestSensitivity53E3FPh(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((RUN_DIR / 'sensitivity.json').read_text())
        self.report = json.loads((RUN_DIR / 'report.json').read_text())

    def test_manifests_hashes_and_executions(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.report['status'], 'complete')
        self.assertEqual(
            self.report['source_manifest_sha256'],
            sha256(RUN_DIR / 'sensitivity.json'),
        )
        for rel, expected in self.manifest['input_sha256'].items():
            self.assertEqual(sha256(ROOT / rel), expected, f'Input mismatch: {rel}')
        for fname in DERIVED_FILES:
            self.assertEqual(
                sha256(RUN_DIR / fname),
                self.report['output_sha256'][fname],
                f'Derived mismatch: {fname}',
            )
        self.assertEqual(len(self.manifest['executions']), 50)
        for ex in self.manifest['executions']:
            self.assertEqual(ex['exit_code'], 0, ex['job_id'])

    def test_native_gates_and_candidate_qc(self):
        total_valid = 0
        for vid in VARIANTS:
            ng = self.manifest['native_gates'][vid]
            self.assertTrue(ng['passed'], vid)
            self.assertGreaterEqual(ng['passed_seeds'], 4, vid)
            vr = self.manifest['variant_results'][vid]
            total_valid += vr['valid_poses']
            self.assertEqual(vr['strict_clean_target_top1_seeds'], 5, vid)
            self.assertEqual(vr['asn333_nd2_hbond_seeds'], 5, vid)
            self.assertEqual(vr['his335_contact_seeds'], 5, vid)
            self.assertEqual(vr['rebuilt_exception_seeds'], 0, vid)
            self.assertEqual(
                sha256(RUN_DIR / vr['leader_sdf']),
                vr['leader_sha256'],
                vid,
            )
            for sw in vr['seed_winners']:
                self.assertEqual(sw['status'], 'clean_top1', vid)
                self.assertLessEqual(sw['anchor_error_A'], 0.01, vid)
                self.assertGreaterEqual(sw['local_mmff_penalty_kcal_mol'], -0.05, vid)
                self.assertLessEqual(sw['target_rmsd_A'], 2.0, vid)
        self.assertEqual(total_valid, 1250)

    def test_report_reproduces_byte_for_byte(self):
        before = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        proc = subprocess.run(
            ['Rscript', 'scripts/analogues/report_sensitivity_53_E_3F_Ph.r', RUN_REL],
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
