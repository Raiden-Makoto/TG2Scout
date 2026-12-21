"""Tests for the completed 2 x 2.0 ns replicate OpenMM MD run on 53_E_3F_Ph vs 53-(E)."""
import csv
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/md_replicates_53/2026-12-20_23-04-58.523297Z'
RUN_DIR = ROOT / RUN_REL
SYSTEM_IDS = ('53_E_3F_Ph_rep2', '53_E_Br_rep2')
DERIVED_FILES = [
    'replicate_summary.csv',
    'rmsd_timeseries.csv',
    'hbond_persistence.csv',
    'md_strain_shift.csv',
    'md_replicates_53.png',
    'md_replicates_53.pdf',
    'report.md',
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class TestMdReplicates53(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((RUN_DIR / 'md_replicates_53.json').read_text())
        self.report = json.loads((RUN_DIR / 'report.json').read_text())

    def test_manifests_and_hashes(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.report['status'], 'complete')
        self.assertEqual(self.manifest['openmm_version'], '8.6.1')
        self.assertEqual(self.manifest['parmed_version'], '4.3.1')
        self.assertEqual(
            self.report['source_manifest_sha256'],
            sha256(RUN_DIR / 'md_replicates_53.json'),
        )
        for rel, exp in self.manifest['input_sha256'].items():
            self.assertEqual(sha256(ROOT / rel), exp, f'Input mismatch: {rel}')
        for fname in DERIVED_FILES:
            self.assertEqual(
                sha256(RUN_DIR / fname),
                self.report['output_sha256'][fname],
                f'Derived mismatch: {fname}',
            )

    def test_system_integrity(self):
        for sid in SYSTEM_IDS:
            mpath = RUN_DIR / self.manifest['systems'][sid]['metrics_json']
            self.assertEqual(sha256(mpath), self.manifest['systems'][sid]['metrics_sha256'])
            m = json.loads(mpath.read_text())
            self.assertLess(abs(m['net_charge']), 1e-3, sid)
            self.assertEqual(m['n_frames'], 200, sid)
            self.assertEqual(m['attn_count'], 0, sid)
            self.assertEqual(len(m['timeseries']), 200, sid)
            for row in m['timeseries']:
                self.assertGreaterEqual(row['cb_s_dist_A'], 1.60, sid)
                self.assertLessEqual(row['cb_s_dist_A'], 2.15, sid)

    def test_within_compound_strain_closure(self):
        by_sys = {sid: [] for sid in SYSTEM_IDS}
        with open(RUN_DIR / 'md_strain_shift.csv', newline='') as fh:
            for row in csv.DictReader(fh):
                by_sys[row['system_id']].append(row)
        for sid in SYSTEM_IDS:
            rows = by_sys[sid]
            self.assertEqual(len(rows), 25, sid)
            for r in rows:
                loc_tot = float(r['local_min_total_kcal_mol'])
                dock_loc = float(r['docked_local_min_kcal_mol'])
                delta = float(r['delta_local_min_vs_docked_kcal_mol'])
                self.assertLess(abs((loc_tot - dock_loc) - delta), 1e-3, sid)

    def test_report_reproduces_byte_for_byte(self):
        before = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        subprocess.run(
            ['Rscript', 'scripts/md/report_md_replicates_53.r', RUN_REL],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )
        after = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        self.assertEqual(before, after)


if __name__ == '__main__':
    unittest.main()
