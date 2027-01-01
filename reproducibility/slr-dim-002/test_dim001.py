import unittest,math,itertools
from fractions import Fraction as Q
from dim001 import vector_floor,vector_ceiling,moment_bound,heat,spectrum
class TestDim(unittest.TestCase):
    def test_coefficients(self):
        self.assertEqual(vector_floor(3,Q(1,10)),Q(164364,10201))
        self.assertEqual(vector_ceiling(3),Q(64,3))
        self.assertEqual(moment_bound(3,2,6,1,9),38016)
        for rho,r in [(9,4580),(64,14655)]:
            self.assertEqual(moment_bound(3,1,2,3,rho),270336*(16+rho)**2)
            self.assertGreaterEqual(vector_floor(3,Q(1,10))*r*r,2*moment_bound(3,1,2,3,rho))
    def test_product(self):
        n=6;tau=.01
        p,d=heat(n,tau)
        vals=[spectrum(n,j) for j in itertools.product(range(n),repeat=3)]
        w=[math.exp(-tau*x) for x in vals]
        self.assertAlmostEqual(sum(w)/n**3,p**3,13)
        self.assertAlmostEqual(2*tau*sum(x*y for x,y in zip(vals,w))/sum(w),3*d,12)
    def test_scaling(self):
        errors=[]
        for n in (16,32,64,128,256,512,1024):
            k=(2*math.pi,)*3;err=sum(x*x for x in k)-spectrum(n,(1,1,1))
            self.assertTrue(0<=err<=sum(x**4 for x in k)/(12*n*n))
            errors.append(abs(3*heat(n,1/(8*n))[1]-3))
        self.assertTrue(all(a>b for a,b in zip(errors,errors[1:])))
        self.assertLess(errors[-1],.003)
if __name__=='__main__':unittest.main()
