import unittest
from fractions import Fraction as Q
from random import Random
from tangent import calculate, margins


class TestTangent(unittest.TestCase):
    def test_archive(self):
        data = list(calculate())
        self.assertEqual(len(data), 4)
        for n, rho, B, direct, tangent, best in data:
            self.assertTrue(0 < direct < tangent == best < 1)

    def test_measures(self):
        rng = Random(611)
        lam = Q(5, 6)

        def sample():
            # Include cutoff equality, tangent equality and both tails.
            y = [Q(1, 4), Q(2), Q(1, 100), Q(100), Q(rng.randint(1, 500), 100)]
            w = [rng.randint(0, 20) for _ in y]
            w[-1] += 1
            def mean(f):
                return sum(a*f(t) for a, t in zip(w, y))/sum(w)
            return (mean(lambda t: t*t/(1+t*t))/lam**2,
                    mean(lambda t: Q(t >= Q(1, 4))), mean(lambda t: t)/lam)

        for _ in range(500):
            v, pv, B = sample()
            u, ps, _ = sample()
            self.assertLessEqual(max(margins(v, u, B)), pv-ps)
            self.assertLessEqual(max(margins(v-Q(1,100), u+Q(1,100), B+1)), pv-ps)
