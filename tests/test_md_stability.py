"""Tests for the completed explicit-solvent OpenMM MD stability run."""
import csv
import hashlib
import json
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_REL = 'runs/2026-12-12_03-20-53.983620Z/md_stability/2026-12-19_20-35-23.455030Z'
RUN_DIR = ROOT / RUN_REL
MMFF_REFS = {
    'lead_6_39_refined': 34.98117339641606,
    'lead_53_refined': 88.05510735267008,
}
POST_DOCK_BASELINES = {
    'lead_6_39_refined': 15.4526,
    'lead_53_refined': 20.2389,
}
DERIVED_FILES = [
    'md_summary.csv',
    'rmsd_timeseries.csv',
    'hbond_persistence.csv',
    'md_strain_relief.csv',
    'md_stability.png',
    'md_stability.pdf',
    'report.md',
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class TestMdStability(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((RUN_DIR / 'md_stability.json').read_text())
        self.report_manifest = json.loads((RUN_DIR / 'report.json').read_text())

    def test_manifests_and_hashes(self):
        self.assertEqual(self.manifest['status'], 'complete')
        self.assertEqual(self.report_manifest['status'], 'complete')
        self.assertEqual(self.manifest['openmm_version'], '8.6.1')
        self.assertEqual(self.manifest['parmed_version'], '4.3.1')
        self.assertEqual(
            self.report_manifest['source_manifest_sha256'],
            sha256(RUN_DIR / 'md_stability.json'),
        )
        for rel, expected in self.manifest['input_sha256'].items():
            self.assertEqual(sha256(ROOT / rel), expected, f'Input hash mismatch: {rel}')
        for fname in DERIVED_FILES:
            self.assertEqual(
                sha256(RUN_DIR / fname),
                self.report_manifest['output_sha256'][fname],
                f'Derived hash mismatch: {fname}',
            )

    def test_system_integrity_and_positive_control(self):
        for sys_id in ('9BC2_native', 'lead_6_39_refined', 'lead_53_refined'):
            mpath = RUN_DIR / self.manifest['systems'][sys_id]['metrics_json']
            self.assertEqual(
                sha256(mpath),
                self.manifest['systems'][sys_id]['metrics_sha256'],
            )
            m = json.loads(mpath.read_text())
            self.assertLess(abs(m['net_charge']), 1e-3, sys_id)
            self.assertEqual(m['n_frames'], 100, sys_id)
            self.assertEqual(m['attn_count'], 0, sys_id)
            self.assertEqual(len(m['timeseries']), 100, sys_id)
            for row in m['timeseries']:
                self.assertGreaterEqual(row['cb_s_dist_A'], 1.60, sys_id)
                self.assertLessEqual(row['cb_s_dist_A'], 2.15, sys_id)
            if sys_id == '9BC2_native':
                self.assertLess(m['ligand_rmsd_median_A'], 3.0)

    def test_post_md_mmff_strain_closure(self):
        rows_by_sys = {k: [] for k in MMFF_REFS}
        with open(RUN_DIR / 'md_strain_relief.csv', newline='') as fh:
            for row in csv.DictReader(fh):
                rows_by_sys[row['system_id']].append(row)
        for sys_id, ref_e in MMFF_REFS.items():
            rows = rows_by_sys[sys_id]
            self.assertEqual(len(rows), 25, f'Expected 25 strain rows for {sys_id}')
            dock_base = POST_DOCK_BASELINES[sys_id]
            for r in rows:
                tot = float(r['total_kcal_mol'])
                pen = float(r['penalty_kcal_mol'])
                d_dock = float(r['delta_vs_post_dock_kcal_mol'])
                loc_tot = float(r['local_min_total_kcal_mol'])
                loc_ex = float(r['local_min_excess_kcal_mol'])
                d_loc = float(r['delta_local_min_vs_post_dock_kcal_mol'])
                self.assertLess(abs((tot - ref_e) - pen), 1e-3)
                self.assertLess(abs((pen - dock_base) - d_dock), 1e-3)
                self.assertLess(abs((loc_tot - ref_e) - loc_ex), 1e-3)
                self.assertLess(abs((loc_ex - dock_base) - d_loc), 1e-3)

    def test_report_reproduces_byte_for_byte(self):
        before = {f: sha256(RUN_DIR / f) for f in DERIVED_FILES}
        proc = subprocess.run(
            ['Rscript', 'scripts/md/report_md_stability.r', RUN_REL],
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
