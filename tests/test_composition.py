import unittest
import numpy as np
import pandas as pd
from gcatlas.composition import (FOUR, FIVE, HP16, correlation, hp16,
                                  sensitivity, stime_fraction, summarize)


class TestMeasures(unittest.TestCase):
    def setUp(self):
        self.c = pd.DataFrame([
            ['P1', 'epithelial', FOUR[0], 2], ['P1', 'epithelial', 'Other', 5],
            ['P1', 'epithelial', 'EMT/AP', 3], ['P2', 'epithelial', 'Inflam-SPEM', 10],
            ['P1', 'myeloid', FIVE[1], 1], ['P1', 'myeloid', 'Mono', 3],
            ['P3', 'myeloid', 'Mono', 0]], columns=['sample','lineage','state','n'])

    def test_lineage_denominators(self):
        d = summarize(self.c).set_index('sample')
        self.assertEqual(d.loc['P1','myeloid_pct'], 25)
        self.assertEqual(d.loc['P1','remodeling_pct'], 20)
        self.assertEqual(d.loc['P1','restricted_pct'], 40)
        self.assertEqual(d.loc['P2','remodeling_pct'], 0)
        self.assertEqual(d.loc['P2','six_pct'], 100)
        self.assertTrue(np.isnan(d.loc['P2','restricted_pct']))
        self.assertTrue(np.isnan(d.loc['P2','myeloid_pct']))
        self.assertTrue(np.isnan(d.loc['P3','myeloid_pct']))

    def test_input_checks(self):
        for bad in [pd.concat([self.c, self.c]), self.c.assign(n=-1), self.c.assign(n=.5),
                    self.c.assign(state='typo'), self.c.assign(lineage='unknown')]:
            with self.assertRaises(ValueError):
                summarize(bad)

    def test_hp16(self):
        c = pd.DataFrame(np.ones((20,16)), columns=HP16)
        c['sample'] = ['P1']*10 + ['P2']*10
        c['cell'] = np.arange(20)
        c['library'] = [10000]*10 + [5000]*10
        d = hp16(c, summarize(self.c))
        np.testing.assert_allclose(d.hp16_median, np.log([2,3]))
        np.testing.assert_allclose(d.Epi_HP_index, [-1, 1], atol=1e-6)
        for bad in [c.iloc[:-1], c.assign(library=6), c.drop(columns='NR0B2'), c.assign(cell='same')]:
            with self.assertRaises(ValueError):
                hp16(bad, summarize(self.c))

    def test_stime(self):
        m = pd.DataFrame([['s', 4, 1, 2, 3, 0]], columns=['sample','I','II','III','IV','V'])
        self.assertEqual(stime_fraction(m).stime_iii_v_pct.iloc[0], 50)
        with self.assertRaises(ValueError):
            stime_fraction(m.drop(columns='I'))

    def test_recovery(self):
        f = pd.DataFrame(dict(sample=list('abcdef'), n_myeloid=[30]*6, quadrant=['Q4']*3+['Q1']*3,
                              myeloid_pct=[4,5,6,1,2,3]))
        d = sensitivity(f)
        self.assertEqual(d.diff_pp.iloc[0], 3)
        self.assertTrue(np.isnan(d.q_within_example.iloc[-1]))
        self.assertAlmostEqual(d.q_within_example.iloc[0], d.p_value.iloc[0])
        self.assertTrue(np.isnan(correlation(f, 'n_myeloid','myeloid_pct')['rho']))
