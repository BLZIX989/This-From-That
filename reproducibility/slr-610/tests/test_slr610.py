import csv
import math
import tempfile
import unittest
from pathlib import Path
import numpy as np
from slr610.bounds import (weight_bounds,response_interval,convert_608_interval,
    retarget,uniform_moment_criterion,shrinking_window_bounds,inverse_moment_obstruction,
    moment_bounds,recover_608_probe_norm,concentration_lower)
from slr610.analysis import DATA,analyze_archive
from slr610.solver import identities

class TestBounds(unittest.TestCase):
    def test_distribution_bounds(self):
        rng=np.random.default_rng(610)
        for _ in range(300):
            x=rng.uniform(.001,30,12)
            w=rng.random(len(x));w/=sum(w)
            old,new,c=np.exp(rng.uniform(-2,3,3))
            t=float(w@(1/(x*x+old*old)))
            tnew=float(w@(1/(x*x+new*new)))
            p=float(sum(w[x<=c]))
            l,u=weight_bounds(t,t,old,c)
            self.assertLessEqual(l-1e-12,p)
            self.assertLessEqual(p,u+1e-12)
            l,u=retarget(t,t,old,new)
            self.assertLessEqual(l-1e-12,tnew)
            self.assertLessEqual(tnew,u+1e-12)
            B=float(w@(1/x))
            for r in (1,2):
                l,u=moment_bounds(c,vector_moment=float(w@(x**r)),order=r,scalar_inverse1=B)
                self.assertLessEqual(l-1e-12,p)
                self.assertLessEqual(p,u+1e-12)
            N=6;alpha=1.;J=N*alpha;Lambda=J*old;C=J*c
            obs=inverse_moment_obstruction(N,alpha,Lambda,C,B)
            self.assertLessEqual(t/J**2,obs["response_upper"]+1e-12)
            self.assertLessEqual(p,obs["weight_upper"]+1e-12)
            eta=(w/x)/B
            true_mass=float(sum(eta[(x>=old/2)&(x<=2*old)]))
            predicted=concentration_lower(t/J**2,B,J,Lambda)
            self.assertLessEqual(predicted,true_mass+1e-12)

    def test_recover_norm(self):
        M1, norm, J, L, residual=12.,1.7,2.,5.,1e-14
        error=norm*residual/(J*L*M1)
        self.assertAlmostEqual(recover_608_probe_norm(M1,error,residual,J,L),norm)
        self.assertEqual(concentration_lower(1/(2*J*L),1.,J,L),1.)
        with self.assertRaises(ValueError): recover_608_probe_norm(M1,0,0,J,L)

    def test_source_normalization(self):
        N,alpha,L=6,1.,5.
        x=np.array([1.,3.,8.]);w=np.array([.3,.2,.5])
        J=N*alpha
        t=float(w@(1/(J**2*x*x+L*L)))
        u,lo,hi=convert_608_interval(t,0.,N,alpha,L)
        expected=float(w@(1/(x*x+u*u)))
        self.assertAlmostEqual(lo,expected)
        self.assertAlmostEqual(hi,expected)
        self.assertAlmostEqual(u,L/J)

    def test_obstruction(self):
        for N in (10,100,1000):
            g=2.
            t,p=shrinking_window_bounds(N,1.,5.,20.,g)
            self.assertEqual(p,0. if N>10 else 1.)
            self.assertAlmostEqual(t,1/(4*N*N+25))
            obs=inverse_moment_obstruction(N,1.,5.,20.,.1)
            self.assertAlmostEqual(obs["weight_upper"],2/N)
            self.assertLessEqual(obs["response_upper"],.01/N+1e-15)

    def test_uniform(self):
        for r,A,B in [(1,.1,.2),(2,1.,.1)]:
            u=uniform_moment_criterion(A,B,r)
            self.assertTrue(u["positive_under_hypotheses"])
            self.assertFalse(u["unconditional_model_theorem"])
            self.assertAlmostEqual(r*A/u["cutoff"]**(r+1),B)
            self.assertAlmostEqual(u["delta"],u["raw_margin"])
        self.assertFalse(uniform_moment_criterion(1,1,2)["positive_under_hypotheses"])

    def test_bad_inputs(self):
        with self.assertRaises(ValueError): weight_bounds(1,2,1,1)
        with self.assertRaises(ValueError): response_interval(.1,0,5)
        with self.assertRaises(ValueError): retarget(.1,.2,5,6)
        with self.assertRaises(ValueError): uniform_moment_criterion(-1,1)

    def test_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            records,rows=analyze_archive(sorted(DATA.glob("TFT_SLR_608_*.csv")),tmp,1.,20.,5/6,20/6)
            self.assertEqual(len(records),13)
            index={(r["N"],r["rho"]):r for r in rows}
            self.assertAlmostEqual(index[4,9.]["shrinking_window_separation_lower"],.017741041297045568)
            self.assertAlmostEqual(index[6,9.]["shrinking_window_separation_lower"],.08986496510153091)
            self.assertAlmostEqual(index[6,64.]["shrinking_window_separation_lower"],.23799165241430126)
            self.assertAlmostEqual(index[4,9.]["fixed_window_separation_lower"],.14955187924097732)
            self.assertEqual(index[2,9.]["fixed_window_separation_lower"],"")
            self.assertNotIn((4,64.),index)
            with (Path(tmp)/"archive_obstruction.csv").open() as f:
                diag={(int(r["N"]),float(r["rho"]),r["channel"]):r for r in csv.DictReader(f)}
            self.assertAlmostEqual(float(diag[6,64.,"vector_staggered"]["unweighted_mass_factor2_lower"]),.9441167298724259)
            # Check recovered probe norms against independently dense-solved N=2 example.
            with (DATA/"slr-610"/"examples/fixed_N2/fixed_responses.csv").open() as f:
                for r in csv.DictReader(f):
                    if r["channel"]=="scalar": continue
                    key=2,float(r["rho"]),r["channel"]
                    self.assertAlmostEqual(float(r["probe_norm"]),float(diag[key]["recovered_probe_norm"]),places=8)
            for f in ("archive_bounds.csv","archive_separation.csv","archive_obstruction.csv"):
                self.assertTrue((Path(tmp)/f).exists())


class TestSource(unittest.TestCase):
    def test_all_columns_N2(self):
        report=identities()
        self.assertEqual(report["dimension"],88)
        self.assertLess(report["scalar_operator_column_max_norm"],1e-10)
        self.assertEqual(report["vector_alias_column_max_error"],0.)

if __name__=="__main__":
    unittest.main()
