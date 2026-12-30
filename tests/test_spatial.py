"""Regression checks using synthetic score maps only."""
import unittest

import numpy as np
import pandas as pd

from gcatlas.spatial import spatial_test


def _grid(n):
    y, x = np.indices((n, n)).reshape(2, -1)
    f = np.exp(-((y - n * .35) ** 2 + (x - n * .4) ** 2) / (n ** 2 / 10))
    return pd.DataFrame(dict(section="A", x_um=x * 8., y_um=y * 8.,
                             endo=f, myeloid=f, epithelial=f))


class SpatialTest(unittest.TestCase):
    def test_complete_grid_and_known_shift_values(self):
        grid = _grid(96)
        windows, stats = spatial_test(grid, shifts=8)
        self.assertEqual(len(windows), 96 ** 2)
        self.assertEqual(windows.n_tissue.iloc[0], 9 ** 2)
        self.assertEqual(windows.n_tissue.max(), 17 ** 2)
        self.assertFalse(stats.small_grid_adjusted.any())
        self.assertTrue((stats.valid_shifts == 8).all())
        self.assertTrue((stats.enrichment > 1).all())
        np.testing.assert_allclose(windows.joint, windows.endo_pct)
        hot = windows.hotspot.to_numpy().reshape(96, 96)
        self.assertGreaterEqual(hot.sum(), 100)
        rng = np.random.default_rng(2026)
        image = windows.endo_pct.to_numpy().reshape(96, 96)
        # Independent roll-based calculation with the same random stream.
        for i in (0, 1):
            null = []
            for _ in range(8):
                offset = rng.integers(32, 64, size=2)
                rolled = np.roll(image, offset if i else -offset, axis=(0, 1))
                null.append(rolled[hot].mean() if i else np.sqrt(image * rolled).mean())
            obs = image[hot].mean() if i else image.mean()
            self.assertAlmostEqual(stats.observed[i], obs)
            self.assertAlmostEqual(stats.null_mean[i], np.mean(null))
            self.assertAlmostEqual(stats.p_value[i], (1 + np.sum(null >= obs)) / 9)

    def test_hotspots_ignore_candidate_and_input_order(self):
        data = _grid(48)
        orig, stats = spatial_test(data, shifts=21)
        self.assertTrue(stats.small_grid_adjusted.all())
        self.assertTrue((stats.unique_shifts > 1).all())
        data["epithelial"] = 1 - data.epithelial
        alt, test = spatial_test(data.sample(frac=1, random_state=5), shifts=21)
        pd.testing.assert_series_equal(orig.hotspot, alt.hotspot)
        pd.testing.assert_series_equal(stats.iloc[0], test.iloc[0])
        self.assertGreater(stats.observed[1], test.observed[1])

    def test_excludes_missing_tissue(self):
        data = _grid(64)
        windows, stats = spatial_test(data.iloc[1:], shifts=12)
        self.assertEqual(len(windows), len(data) - 1)
        self.assertEqual(windows.n_tissue.iloc[0], 9 * 10 - 1)
        self.assertTrue((stats.valid_shifts <= 12).all())

    def test_no_valid_translation(self):
        # A small occupied square and one distant, isolated point create a
        # bounding box where every allowed shift misses the valid tissue.
        data = _grid(32)
        data.loc[len(data)] = ["A", 100 * 8, 100 * 8, 1., 1., 1.]
        _, stats = spatial_test(data, shifts=10)
        self.assertTrue((stats.valid_shifts == 0).all())
        self.assertTrue(stats[["null_mean", "enrichment", "p_value"]].isna().all().all())
        with self.assertRaisesRegex(ValueError, "100 hotspots"):
            spatial_test(_grid(28), shifts=10)

    def test_rejects_bad_inputs(self):
        data = _grid(48)
        for name, item in (("section", "B"), ("epithelial", np.inf),
                           ("x_um", .1), ("x_um", 1e10), ("myeloid", -1)):
            bad = data.copy()
            bad.loc[0, name] = item
            with self.subTest(name=name, item=item), self.assertRaises(ValueError):
                spatial_test(bad, shifts=3)
        for bad in (pd.concat([data, data.iloc[:1]]), data.assign(endo=0.)):
            with self.assertRaises(ValueError):
                spatial_test(bad, shifts=3)
        for kwargs in (dict(radius_um=5), dict(shifts=0), dict(step_um=0)):
            with self.assertRaises(ValueError):
                spatial_test(data, **kwargs)


if __name__ == "__main__":
    unittest.main()
