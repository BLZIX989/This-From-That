import unittest
from fractions import Fraction as Q
from itertools import product
from exact import *
class Tests(unittest.TestCase):
    def test_psd_singular(self):
        self.assertEqual(psd([[1,1],[1,1]]),{"psd":True,"rank":1})
        self.assertEqual(psd([[0,0],[0,0]]),{"psd":True,"rank":0})
    def test_exhaustive_two_by_two(self):
        for a,b,c in product(range(-3,4),repeat=3):
            r=psd([[a,b],[b,c]])
            self.assertEqual(r["psd"],a>=0 and c>=0 and a*c>=b*b)
            if not r["psd"]: self.assertLess(quad([[Q(a),Q(b)],[Q(b),Q(c)]],r["witness"]),0)
    def test_lift(self):
        a=[[4,2,1],[2,2,1],[1,1,0]]
        r=psd(a);self.assertFalse(r["psd"]);self.assertLess(quad(a,r["witness"]),0)
    def test_complex(self):
        self.assertEqual(psd(realify([[1,0],[0,1]],[[0,1],[-1,0]])),{"psd":True,"rank":2})
        self.assertFalse(psd(realify([[1,0],[0,1]],[[0,2],[-2,0]]))["psd"])
    def test_gap(self):
        h=[[0,0,0],[0,2,1],[0,1,2]]
        self.assertTrue(complete_complement_gap(h,[[1],[0],[0]],[[0,0],[2,0],[0,3]],1)["psd"])
        self.assertFalse(complete_complement_gap(h,[[1],[0],[0]],[[0,0],[1,0],[0,1]],Q(11,10))["psd"])
        with self.assertRaises(ValueError): complete_complement_gap(h,[[1],[0],[0]],[[0],[1],[0]],1)
    def test_exp(self):
        self.assertEqual(exp_bracket(0,1),(1,1))
        lo,hi=exp_bracket(1,16);self.assertLess(lo,hi)
        with self.assertRaises(ValueError): exp_bracket(2,2)
    def test_gram_three_way(self):
        self.assertEqual(gram_decay([[1]],[[Q(1,4)]],1,1,16)["status"],"certified")
        self.assertEqual(gram_decay([[1]],[[Q(1,2)]],1,1,16)["status"],"refuted")
        lo,hi=exp_bracket(1,16)
        self.assertEqual(gram_decay([[1]],[[(lo+hi)/2]],1,1,16)["status"],"inconclusive")
        self.assertEqual(gram_decay([[1]],[[Q(1,2)]],1,1,16,Q(1,4))["status"],"certified")
    def test_incomplete_source(self):
        self.assertEqual(gram_decay([[1]],[[Q(1,4)]],1,1,16)["status"],"certified")
        self.assertEqual(gram_decay([[1,0],[0,1]],[[Q(1,4),0],[0,Q(9,10)]],1,1,16)["status"],"refuted")
    def test_adaptive(self):
        # Rational target 0.36 is unresolved at n=16, certified once bracket tightens.
        r=gram_decay_adaptive([[1]],[[Q(9,25)]],1,1,16,256)
        self.assertEqual(r["status"],"certified")
        self.assertGreater(r["n"],16)
        for a,b in zip(r["attempts"],r["attempts"][1:]):
            self.assertLessEqual(a["exp_lower"],b["exp_lower"])
            self.assertGreaterEqual(a["exp_upper"],b["exp_upper"])
        self.assertEqual(gram_decay_adaptive([[1]],[[Q(9,25)]],1,1,16,16)["status"],"inconclusive")
    def test_bad_inputs(self):
        for a in ([[1,2],[3,4]],[[1,2]],[[1.0]]):
            with self.assertRaises((ValueError,TypeError)): psd(a)
        with self.assertRaises(ValueError): generalized_lower_bound([[1]],[[0]],1)
if __name__=="__main__": unittest.main()
