import unittest
from fractions import Fraction as Q
from worldsheet import (Sym2, action, stress, density, inverse_variation,
    covariant_variation, independent_covariant_derivative,
    independent_inverse_derivative, triangle, experiment, nonconformal_experiment,
    quadrilateral_directions, switch_delta)
from polyakov_discrete import energy, laplacian

class WorldsheetTests(unittest.TestCase):
    def test_exact_variations_and_trace(self):
        for signature,h in (("euclidean",Sym2(2,1,5)),("lorentzian",Sym2(-1,1,3))):
            for gamma in (Sym2(7,2,4), Sym2(-4,1,2), h):
                self.assertEqual(h.inverse().contract(stress(h,gamma,Q(3,2))),0)
                for delta in (Sym2(1,0,0),Sym2(0,1,0),Sym2(0,0,1),Sym2(3,-2,7)):
                    args=(h,gamma,delta,Q(5,7),Q(3,2),signature)
                    self.assertEqual(covariant_variation(*args),independent_covariant_derivative(*args))
                    self.assertEqual(inverse_variation(*args),independent_inverse_derivative(*args))

    def test_weyl_and_stationarity(self):
        for signature,h in (("euclidean",Sym2(2,1,5)),("lorentzian",Sym2(-1,1,3))):
            gamma=Sym2(7,2,4)
            self.assertNotEqual(stress(h,gamma),Sym2(0,0,0))
            for scale in (Q(1,13),Q(1),Q(9,2)):
                k=h.scale(scale)
                self.assertEqual(action(h,gamma,signature=signature),action(k,gamma,signature=signature))
                self.assertEqual(stress(h,gamma),stress(k,gamma))
                self.assertEqual(stress(k,h),Sym2(0,0,0))
                self.assertEqual(action(k,h,signature=signature),
                                 (1 if signature=="euclidean" else -1)*density(h,signature))
            self.assertEqual(covariant_variation(h,gamma,h,signature=signature),0)

    def test_triangle(self):
        chart=((0,0),(2,0),(0,3))
        embedding=((1,1),(5,1),(4,7))
        self.assertEqual(triangle(chart,embedding,(1,1)),(Q(3),Sym2(4,2,5)))
        self.assertEqual(triangle(chart[::-1],embedding[::-1],(1,1)),(Q(3),Sym2(4,2,5)))
        self.assertEqual(triangle(chart,embedding,(-1,1)),(Q(3),Sym2(-4,-2,3)))

    def test_manufactured_continuum(self):
        for n in (2,4,8,16):
            for sig,expected,affine in (
                ("euclidean",Q(4,3)-Q(1,3*n*n),Q(1)),
                ("lorentzian",-Q(7,6)+Q(1,6*n*n),-Q(1))):
                self.assertEqual(experiment(n,sig),expected)
                self.assertEqual(experiment(n,sig,variable=False),expected)
                self.assertEqual(experiment(n,sig,affine=True),affine)

    def test_nonconformal_refinement(self):
        for n in (2,4,8,16):
            self.assertEqual(nonconformal_experiment(n),Q(7,4)-Q(1,4*n*n))

    def test_historical_stencil_and_switch(self):
        chart=((0,0),(2,0),(0,3),(2,3))
        X=tuple((2*x+y,2*y) for x,y in chart)
        self.assertEqual(quadrilateral_directions(X,Q(2),Q(3)),((2,0),(1,2)))
        old=[(0,1,Q(1)),(1,2,Q(1)),(2,3,Q(1))]
        new=[(0,2,Q(1)),(1,2,Q(1)),(1,3,Q(1))]
        t,a=Q(7,3),Q(2,5)
        self.assertEqual(energy(X,new,t/a)-energy(X,old,t/a),switch_delta(X,t,a))
        L,K=laplacian(4,old),laplacian(4,new)
        u,v=(1,0,0,-1),(0,-1,1,0)
        for i in range(4):
            for j in range(4):
                self.assertEqual(K[i][j]-L[i][j],-u[i]*v[j]-v[i]*u[j])

    def test_invalid_metrics(self):
        for h,sig in ((Sym2(0,0,1),"euclidean"),(Sym2(-1,0,-1),"euclidean"),
                      (Sym2(1,0,1),"lorentzian"),(Sym2(1,0,2),"euclidean")):
            with self.assertRaises(ValueError):
                density(h,sig)

if __name__=="__main__":
    unittest.main()
