"""Integrity, chemical-connectivity, energetic-closure, and developability checks for GFN2-xTB analysis."""
import csv
import io
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/docking'))
from dock_candidates import sha, verify_hashes

RUN = ROOT / 'runs/2026-12-12_03-20-53.983620Z/reactivity_developability/2026-12-19_17-56-49.696448Z'


class ReactivityDevelopabilityOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((RUN / 'reactivity_developability.json').read_text())
        cls.report = json.loads((RUN / 'report.json').read_text())

    def test_hashes_version_and_scope(self):
        verify_hashes(self.data['input_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.data['output_sha256'].items()})
        verify_hashes(self.report['input_sha256'])
        verify_hashes({str((RUN / p).relative_to(ROOT)): h for p, h in self.report['output_sha256'].items()})
        self.assertEqual(self.report['source_manifest_sha256'], sha(RUN / 'reactivity_developability.json'))
        self.assertFalse(self.data['new_docking_performed'])
        self.assertFalse(self.data['new_refinement_performed'])
        self.assertIn('6.7.1', self.data['xtb_version'])

    def test_warhead_convergence_connectivity_and_energy_closure(self):
        hk = self.data['hartree_to_kcal']
        e_mesh = self.data['reference_nucleophiles']['MeSH']['energy_eh']
        e_mesm = self.data['reference_nucleophiles']['MeS_minus']['energy_eh']
        self.assertEqual(len(self.data['warheads']), 10)
        by_id = {}
        for w in self.data['warheads']:
            sw, sa, se = w['species']['warhead'], w['species']['adduct'], w['species']['enolate']
            self.assertGreaterEqual(sw['n_valid_confs'], 1)
            self.assertGreaterEqual(sa['n_valid_confs'], 1)
            self.assertGreaterEqual(se['n_valid_confs'], 1)
            self.assertLess(sa['cb_s_dist_A'], 2.2)
            self.assertLess(se['cb_s_dist_A'], 2.2)
            self.assertAlmostEqual(w['delta_E_add_kcal_mol'], (sa['energy_eh'] - sw['energy_eh'] - e_mesh) * hk, places=6)
            self.assertAlmostEqual(w['delta_E_enolate_kcal_mol'], (se['energy_eh'] - sw['energy_eh'] - e_mesm) * hk, places=6)
            by_id[w['id']] = w

        # Physical sanity anchors: reactive acrylamides >> beta,beta-dimethylacrylamide.
        high_ref = by_id['ref_high_N_phenylacrylamide']
        low_ref = by_id['ref_low_beta_dimethylacrylamide']
        self.assertLess(high_ref['delta_E_enolate_kcal_mol'], low_ref['delta_E_enolate_kcal_mol'] - 10.0)
        self.assertLess(high_ref['delta_E_add_kcal_mol'], low_ref['delta_E_add_kcal_mol'])
        for aid in ('active_sec_acrylamide', 'active_tert_nme_acrylamide', 'active_tert_net_acrylamide'):
            self.assertLess(by_id[aid]['delta_E_enolate_kcal_mol'], low_ref['delta_E_enolate_kcal_mol'] - 10.0)
            self.assertLess(by_id[aid]['delta_E_add_kcal_mol'], low_ref['delta_E_add_kcal_mol'])

    def test_developability_coverage_bounds_and_cand39_alkene_flag(self):
        rows = list(csv.DictReader(io.StringIO((RUN / 'developability_profile.csv').read_text())))
        self.assertEqual(len(rows), 71)
        actives = [r for r in rows if r['dataset'] == 'chembl_active']
        generated = [r for r in rows if r['dataset'] == 'generated_candidate']
        self.assertEqual(len(actives), 17)
        self.assertEqual(len(generated), 54)
        for r in rows:
            qed_v = float(r['qed'])
            sa_v = float(r['sa_score'])
            self.assertTrue(math.isfinite(qed_v) and 0.0 <= qed_v <= 1.0)
            self.assertTrue(math.isfinite(sa_v) and 1.0 <= sa_v <= 10.0)
        by_id = {r['entity_id']: r for r in rows}
        self.assertEqual(int(by_id['cand_006']['unspecified_alkene']), 0)
        self.assertEqual(int(by_id['cand_039']['unspecified_alkene']), 1)


if __name__ == '__main__':
    unittest.main()
