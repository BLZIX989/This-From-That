import csv
import unittest
import numpy as np
from slr612 import HERE, LOW, Q, comm, constants, local_matrix, minors, solve


class Checks(unittest.TestCase):
    def test_sylvester(self):
        with (HERE/"results/minors.csv").open() as src:
            expected = [int(r["determinant"]) for r in csv.DictReader(src)]
        self.assertEqual([r["determinant"] for r in minors()], expected)
        self.assertEqual(len(expected), 64)
        with self.assertRaises(ArithmeticError):
            list(minors(216))

    def test_periodic_path(self):
        # Independent periodic chain of one flag. Every six-site window wraps.
        H = np.zeros((64, 64), dtype=int)
        V = np.zeros_like(H)
        total = np.zeros_like(H)
        for i in range(6):
            j = (i+1) % 6
            perm = [(b >> i) | ((b & ((1 << i)-1)) << (6-i)) for b in range(64)]
            total += local_matrix()[np.ix_(perm, perm)]
            for b in range(64):
                V[b, b] -= (-1)**i*((b >> i) & 1)
                if (b >> i ^ b >> j) & 1:
                    H[b,b] -= 2
                    H[b ^ (1 << i) ^ (1 << j),b] += 2
        k = comm(H, V)
        np.testing.assert_array_equal(2*total, -comm(k, comm(H, k)))

    def test_dimer(self):
        self.assertEqual(LOW, Q(1644, 289))
        t = Q(1, 4)
        internal = (-4-4*t-t*t)/(1+t*t)
        external = -((2+t*t)/(1+t*t))**2
        self.assertEqual(LOW, -Q(2,3)*(internal+external))

    def test_radius(self):
        for rho, radius in [(9,39), (64,95)]:
            r = constants(rho)
            self.assertEqual(r["half_mass_radius"], radius)
            self.assertGreaterEqual(r["p_lower"], Q(1,2))
            self.assertLess(r["raw_p_lower_at_10_over_3"], 0)
            self.assertLess(r["F_lower"], Q(36,425))

    def test_rings(self):
        with (HERE/"../slr-610/results/fixed_N4/fixed_responses.csv").open() as src:
            ref = {int(float(r["rho"])): r for r in csv.DictReader(src)
                   if r["channel"] == "vector_staggered"}
        with (HERE/"results/rings.csv").open() as src:
            rows = list(csv.DictReader(src))
        self.assertEqual(len(rows), 4)
        for row in rows:
            n, rho = int(row["N"]), int(row["rho"])
            actual = solve(n, rho)
            for name, value in actual.items():
                self.assertAlmostEqual(value, float(row[name]), delta=2e-6)
            if n == 4:
                self.assertAlmostEqual(actual["weighted_second"],
                    float(ref[rho]["moment2_energy_weighted"]), delta=1e-6)
                self.assertAlmostEqual(actual["M1"], float(ref[rho]["M1"]), delta=1e-7)
