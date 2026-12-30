"""Regression tests using small synthetic, zero-centered specimen profiles."""
import unittest

import numpy as np
import pandas as pd

from gcatlas.cnv import compare_profiles, quadrants


class TestCNV(unittest.TestCase):
    def setUp(self):
        x = np.array([0.125, -0.125, 0, 0.0625, -0.0625])
        self.profiles = pd.DataFrame([x, -x, x, -x], columns=list("abcde"))
        self.profiles["sample"] = ["P1", "P2", "M1", "M2"]
        self.meta = pd.DataFrame({
            "sample": ["P1", "P2", "M1", "M2"],
            "site": ["primary", "primary", "metastasis", "metastasis"],
            "n_epi": [30, 30, 30, 90],
        })

    def test_opposite_directions_and_cell_weighting(self):
        pairs, pct = compare_profiles(self.profiles, self.meta.iloc[::-1])
        np.testing.assert_allclose(pairs["score"], [1, 0.05, 1, 0.05])
        np.testing.assert_allclose(pairs["weight"], [1, 0, 1, 0])
        np.testing.assert_allclose(pct["contribution_pct"], [25, 75])
        _, equal = compare_profiles(self.profiles, self.meta, equal_weight=True)
        np.testing.assert_allclose(equal["contribution_pct"], [50, 50])

    def test_one_based_rank_and_large_projection(self):
        self.profiles.loc[1, list("abcde")] = 2 * self.profiles.loc[0, list("abcde")]
        pairs, pct = compare_profiles(self.profiles.iloc[:3], self.meta)
        np.testing.assert_allclose(pairs["score"], [1, 0.8])
        weights = np.array([1 / np.log2(3), 0.8**2 / np.log2(4)])
        np.testing.assert_allclose(pct["contribution_pct"], 100 * weights / weights.sum())
        self.assertEqual(pairs["rank"].tolist(), [1, 2])
        self.assertAlmostEqual(pairs["projection"].iloc[1], 2)

    def test_ties_and_zero_shares_survive(self):
        self.profiles.loc[1, list("abcde")] = self.profiles.loc[0, list("abcde")]
        pairs, pct = compare_profiles(self.profiles.iloc[2::-1], self.meta, top_k=1)
        self.assertEqual(pairs["primary"].tolist(), ["P1", "P2"])
        np.testing.assert_allclose(pct["contribution_pct"], [100, 0])

    def test_strict_event_thresholds_and_asymmetry(self):
        self.profiles.loc[0, list("abcde")] = [0.03, -0.03, 0.05, -0.1, 0.1]
        self.profiles.loc[2, list("abcde")] = [0.03, -0.03, 0.05, 0.1, 0]
        pairs, _ = compare_profiles(self.profiles.iloc[[0, 2]], self.meta)
        self.assertAlmostEqual(pairs.loc[0, "jaccard"], 1 / 3)
        self.assertAlmostEqual(pairs.loc[0, "coverage"], 1 / 2)

    def test_minimum_cells(self):
        self.meta.loc[1, "n_epi"] = 29
        _, pct = compare_profiles(self.profiles, self.meta)
        self.assertEqual(pct["sample"].tolist(), ["P1"])
        self.assertAlmostEqual(pct["contribution_pct"].iloc[0], 100)
        with self.assertRaises(ValueError):
            compare_profiles(self.profiles, self.meta, min_cells=31)

    def test_invalid_inputs(self):
        for meta in [self.meta.iloc[:3], pd.concat([self.meta, self.meta]),
                     self.meta.assign(n_epi=30.5), self.meta.assign(site="normal")]:
            with self.assertRaises(ValueError):
                compare_profiles(self.profiles, meta)
        for bad in [self.profiles.assign(a=np.nan),
                    self.profiles.drop(columns="a"),
                    self.profiles.assign(a=0, b=0, c=0, d=0, e=0)]:
            with self.assertRaises(ValueError):
                compare_profiles(bad, self.meta)
        with self.assertRaises(ValueError):
            compare_profiles(self.profiles, self.meta, top_k=0)

    def test_quadrants_exclude_zeros_and_include_boundary(self):
        frame = pd.DataFrame({"remodeling_pct": [90, 50, 20, 30, 50],
                              "contribution_pct": [0, 40, 0, 40, 20]})
        result = quadrants(frame)
        self.assertEqual(result["quadrant"].tolist(), ["Q1", "Q2", "Q3", "Q4", "Q1"])
        self.assertEqual(result.attrs["remodeling_cutoff"], 50)
        self.assertEqual(result.attrs["contribution_cutoff"], 40)
        self.assertNotIn("quadrant", frame)
        with self.assertRaises(ValueError):
            quadrants(frame.assign(contribution_pct=0))
        with self.assertRaises(ValueError):
            quadrants(frame.assign(remodeling_pct=101))


if __name__ == "__main__":
    unittest.main()
