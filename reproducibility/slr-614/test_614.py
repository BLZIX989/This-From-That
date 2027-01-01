import unittest
import math
from fractions import Fraction as Q
import csv
from pathlib import Path
from local_gauge import check
from slr614 import moment_bound,exp_envelope,constant_bounds,uniform_coarse,minimum_pairs

class Verification(unittest.TestCase):
    def test_local_gauge(self):
        self.assertEqual(check()["dimension"],1024)
    def test_factorial_and_exponential(self):
        for l,b in [(1,2),(2,6)]:
            for rho in [9,64]:
                a=Q(1)
                tau=Q(1,2*(16+rho))
                partial=sum(2*moment_bound(2*j+1,l,b,rho)*tau**(2*j)/math.factorial(2*j)/a for j in range(25))
                bound=exp_envelope(l,b,rho,a)
                self.assertLess(partial,bound)
                self.assertLess(bound-partial,bound/Q(10**9))
        self.assertEqual(moment_bound(1,2,6,9),6912)
    def test_exact_constant_trial(self):
        t=Q(25,36); y=[Q(1),Q(16)]; w=[Q(1,3),Q(2,3)]
        a=sum(i*j for i,j in zip(y,w)); b=sum(i*i*j for i,j in zip(y,w))
        L,U=constant_bounds(a,b,t)
        F=sum(j/(i+t) for i,j in zip(y,w))
        self.assertLessEqual(L,F);self.assertLessEqual(F,U)
        self.assertTrue(all(x["delta_lower"]<0 for x in uniform_coarse()))
    def test_archived_trials(self):
        with (Path(__file__).parent/"results/optimized_trials.csv").open() as f:
            rows=[{k:int(v) if k in ("N","rho","degree","dimension") else float(v)
                   for k,v in row.items()} for row in csv.DictReader(f)]
        pairs=minimum_pairs(rows)
        self.assertEqual([(r["rho"],r["vector_degree"],r["scalar_degree"]) for r in pairs],[(9,6,10),(64,5,8)])
        for rho in (9,64):
            rr=[r for r in rows if r["rho"]==rho]
            for a,b in zip(rr,rr[1:]):
                self.assertLessEqual(a["vector_lower"],b["vector_lower"]+1e-9)
                self.assertGreaterEqual(a["scalar_upper"],b["scalar_upper"]-1e-9)
            self.assertGreater(max(r["delta"] for r in rr),0)

if __name__=="__main__":unittest.main()
