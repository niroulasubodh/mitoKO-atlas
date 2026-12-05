"""Statistical regression checks for the COX1 protein analysis."""
import importlib.util
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy import special, stats

spec = importlib.util.spec_from_file_location(
    'proteomics', Path(__file__).resolve().parents[1] / 'scripts/03_proteomics.py')
p = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)


class ProteomicsTests(unittest.TestCase):
    def test_bh_matches_scipy(self):
        values = np.array([0.03, 0.001, 0.8, 0.02, 0.02, 1.0])
        np.testing.assert_allclose(p.bh(values), stats.false_discovery_control(values))

    def test_inverse_trigamma(self):
        values = np.array([0.001, 0.1, 1.0, 10.0, 100.0])
        for value in values:
            self.assertAlmostEqual(float(special.polygamma(1, p.trigamma_inverse(value))) / value, 1.0)

    def test_replicate_adjustment_and_missing_reference(self):
        rng = np.random.default_rng(42)
        info = pd.DataFrame({'rep': ['r1','r2','r3','r4'] * 2,
                             'condition': ['Cneg'] * 4 + ['COX1-KD'] * 4})
        values = rng.normal(size=(100, 8)) + np.tile([0, 10, -10, 20], 2)
        values[:, 4:] += 2
        values[0, [0, 4]] = np.nan  # complete loss of the reference replicate
        values[1, :2] = np.nan  # too few controls: must not be imputed/tested
        result = p.compare(pd.DataFrame(values), info)
        self.assertIn(0, result.index)
        self.assertNotIn(1, result.index)
        expected = np.nanmean(values[:, 4:] - values[:, :4], axis=1)
        np.testing.assert_allclose(result.log2fc, expected[result.index], atol=1e-12)
        self.assertTrue(np.isfinite(result.to_numpy()).all())
        self.assertTrue(((result.padj >= result.pvalue) & (result.padj <= 1)).all())

    def test_no_moderation_matches_paired_t_test(self):
        rng = np.random.default_rng(1)
        info = pd.DataFrame({'rep': ['r1','r2','r3','r4'] * 2,
                             'condition': ['Cneg'] * 4 + ['COX1-KD'] * 4})
        values = rng.normal(size=(25, 8))
        original = p.moderate
        try:
            p.moderate = lambda s2, df: (1.0, 0.0)
            result = p.compare(pd.DataFrame(values), info)
        finally:
            p.moderate = original
        expected = stats.ttest_rel(values[:, 4:], values[:, :4], axis=1)
        np.testing.assert_allclose(result.pvalue, expected.pvalue, atol=1e-12)


if __name__ == '__main__':
    unittest.main()
