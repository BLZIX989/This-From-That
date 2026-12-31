"""Exact rational reference controls for TFT-UG-001; no microscopic data or fitted constants."""
from fractions import Fraction as Q
import json

def moments(E, w):
    return tuple(sum((v/e**k for e,v in zip(E,w)),Q(0)) for k in (1,3,5))

def residual(E,w):
    m1,m3,m5=moments(E,w)
    p=[v/e/m1 for e,v in zip(E,w)]
    x=[1/e**2 for e in E]
    mean=sum((v*a for v,a in zip(p,x)),Q(0))
    var=sum((v*(a-mean)**2 for v,a in zip(p,x)),Q(0))
    assert m1*m5-m3*m3 == m1*m1*var
    assert m1*m5/(m3*m3)-1 == var/mean**2
    return m1*m5/(m3*m3)-1

def main():
    exact = residual([Q(1),Q(4)],[Q(3,5),Q(2,5)])
    assert exact>0
    floors = []
    for n in [2,10,100,1000]:
        # choose positive excitation energies and nonzero equal original weights
        d=residual([Q(1),1+Q(1,n)],[Q(1,2),Q(1,2)])
        assert d>0
        floors.append(str(d))
    assert all(Q(a)>Q(b) for a,b in zip(floors,floors[1:]))
    I=[Q(1),Q(2)]
    C=[Q(1),Q(2)]
    assert [c/i for c,i in zip(C,I)] == [Q(1),Q(1)]
    Ibad=[Q(1),Q(1)]
    Cbad=[Q(1),Q(4)]
    assert [c/i for c,i in zip(Cbad,Ibad)] == [Q(1),Q(4)]
    q=Q(1,6);u=-4*q;d=2*q;l=-3*q;e=6*q
    assert 2*q+u+d == 3*q+l == 6*q+3*u+3*d+2*l+e == 6*q**3+3*u**3+3*d**3+2*l**3+e**3 == 0
    data={'scope':'Exact reference benchmarks only; no FM.18 physical identification',
          'normalized_residual':str(exact),'strict_residuals_approach_zero':floors,
          'matching_ratios':['1','1'],'nonmatching_ratios':['1','4'],
          'hypercharges':[str(x) for x in (q,u,d,l,e)]}
    print(json.dumps(data,indent=2))

if __name__=='__main__':main()
