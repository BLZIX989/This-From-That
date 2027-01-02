import unittest
from schur import *
class Tests(unittest.TestCase):
    def test_zero_pivot(self):
        self.assertEqual(inertia([[0,2],[2,0]]),(1,0,1))
    def test_singular(self):
        self.assertEqual(inertia([[1,1],[1,1]]),(0,1,1))
    def test_exact_residual_zero(self):
        a=[[1]];b=[[2]];c=[[4]];z=[[Q(1,2)]]
        r=schur_bounds(a,b,c,z,3,5)
        self.assertEqual(r["lo"],[[0]]);self.assertEqual(r["hi"],[[0]])
    def test_unbounded(self):
        r=singular_reduce([[0]],[[0,2]],[[1,0],[0,0]],[[1],[0]],[[0],[1]])
        self.assertLess(r["linear_coefficient"],0)
    def test_wrong_C(self):
        with self.assertRaises(ValueError):schur_bounds([[1]],[[2]],[[1]],[[2]],2,3)
    def test_singular_reject(self):
        with self.assertRaises(ValueError):singular_reduce([[0]],[[0,0]],[[1,0],[0,0]],[[0],[1]],[[1],[0]])
if __name__=="__main__":unittest.main()
