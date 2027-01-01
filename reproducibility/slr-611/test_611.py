import unittest
from random import Random
from TFT_SLR_611 import C, L, bounds, calculate, kernel, margin


class Test611(unittest.TestCase):
    def test_archive(self):
        rows, pairs, envelopes = calculate()
        self.assertEqual(len(rows),12)
        for row,d in zip(pairs,[.032989853606,.163007328293,.089864965102,.237991652414]):
            self.assertAlmostEqual(row["single_transform_lower"],d,11)
            self.assertGreater(row["if_gap_is_support_floor"],d)
        self.assertAlmostEqual(envelopes[-1]["if_common_gap_is_support_floor"],.0976222037263)
        for r in envelopes:
            if r["critical_floor"]>0:
                self.assertAlmostEqual(margin(r["min_vector_lower"],r["max_scalar_upper"],
                                              r["critical_floor"]),0)

    def test_finite_measures(self):
        rng=Random(611)
        for _ in range(500):
            g=rng.uniform(0,C*.99)
            x=[g,C]+[rng.uniform(g,10) for _ in range(10)]
            weights=[rng.random() for _ in x]
            p=sum(w for w,e in zip(weights,x) if e<=C)/sum(weights)
            F=sum(w*kernel(e) for w,e in zip(weights,x))/sum(weights)
            T=sum(w/((6*e)**2+25) for w,e in zip(weights,x))/sum(weights)
            self.assertAlmostEqual(36*T,F)
            lo,hi=bounds(F-1e-12,F+1e-12,g)
            self.assertLessEqual(lo,p+1e-12)
            self.assertGreaterEqual(hi,p-1e-12)

    def test_limits(self):
        self.assertEqual(bounds(kernel(C),kernel(C)),(0.,1.))
        with self.assertRaises(ValueError):
            bounds(.1,.2,C)
        with self.assertRaises(ValueError):
            bounds(1.,1.,2.)

    def test_normalization(self):
        v,s=.4,.01
        self.assertAlmostEqual(margin(v,s),((425/36)*v-(1700/9)*s-1)/16)
