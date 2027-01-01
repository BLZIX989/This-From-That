import csv
from fractions import Fraction as Q
import unittest
from slr613 import HERE, archive, electronics, rings, pair


def rows(name):
    with (HERE/'results'/name).open() as f:
        return list(csv.DictReader(f))


class Test613(unittest.TestCase):
    def test_polynomial(self):
        for e in map(Q,[0,1,2,8,50]):
            z = Q(5,6)
            for x in map(Q,[-2,0,1,7]):
                a = e*e+z*z
                r = 1-a*x
                loss = e/a-e*(2*x-a*x*x)
                self.assertEqual(loss,e*r*r/a)
                self.assertTrue(0 <= loss <= min(e*r*r/z**2,r*r/(2*z)))

    def test_archive(self):
        archived = list(archive())
        self.assertEqual(len(archived),4)
        self.assertTrue(all(r['excess']>0 for r in archived))
        with (HERE/'../slr-611/results/comparison.csv').open() as f:
            for a,b in zip(archived,csv.DictReader(f)):
                self.assertAlmostEqual(a['separation'],float(b['single_transform_lower']),14)
        self.assertAlmostEqual(pair(36/425,0)['separation'],0)

    def test_electronic(self):
        data = list(electronics())
        self.assertEqual(len(data),3)
        for r, saved in zip(data, rows('electronic.csv')):
            self.assertAlmostEqual(r['F'],r['spectral_F'],9)
            self.assertAlmostEqual(r['F'],float(saved['F']),9)
            self.assertLessEqual(r['p_lower'],r['p_direct']+1e-9)

    def test_four_sites(self):
        history = []
        data = {r['rho']:r for r in rings(history)}
        self.assertEqual(len(data),10)
        self.assertEqual(len(history),256)
        for r in archive():
            if r['N']==4:
                self.assertAlmostEqual(data[r['rho']]['excess'],r['excess'],8)
        for r in rows('ring.csv'):
            self.assertAlmostEqual(data[int(r['rho'])]['excess'],float(r['excess']),8)
        for r in history:
            target = data[r['rho']]
            self.assertLessEqual(r['v_lower'],target['v_lower']+1e-8)
            self.assertGreaterEqual(r['s_upper'],target['s_upper']-1e-8)
            if r['steps']==16:
                self.assertGreater(r['excess'],0)
