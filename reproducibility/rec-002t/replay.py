#!/usr/bin/env python3
"""Exact rational checks of REC-T finite spectral transfer and scalar inequalities.
Not an interacting TFT ground-state diagonalization or a causal-limit proof.
"""
from fractions import Fraction as Q
import itertools as it
import json

def rat(x): return str(Q(x))
def mat(n, f): return [[Q(f(i,j)) for j in range(n)] for i in range(n)]
def add(a,b): return [[x+y for x,y in zip(ar,br)] for ar,br in zip(a,b)]
def mul(a,b):
    return [[sum(x*y for x,y in zip(ar,bc)) for bc in zip(*b)] for ar in a]
def lor(E,L,q): return (1+(E/L)**2)**(-q)
def transfer(x,E,L,q): return mat(len(E),lambda i,j: lor(E[i]-E[j],L,q)*x[i][j])
def bracket_diagonal(x,E): return mat(len(E),lambda i,j:(E[i]-E[j])*x[i][j])
def band_measure(x,y,E,weights,window):
    return sum(weights[i]*x[i][j]*y[j][i]
             for i,j in it.product(range(len(E)),repeat=2)
             if E[j] in window)
def weighted_comb(x,y,a,b):
    return [[a*u+b*v for u,v in zip(ar,br)] for ar,br in zip(x,y)]

def main():
    # Two-dimensional ground space. The finite rational sources are illustrative.
    E=list(map(Q,[0,0,1,3,7]))
    n=len(E)
    x=mat(n,lambda i,j:Q((i+j)%5-2,1+abs(i-j)))
    y=mat(n,lambda i,j:Q((i*j+i+j)%7-3,2+abs(i-j)))
    assert x==list(map(list,zip(*x))) and y==list(map(list,zip(*y)))
    filters=0; algebra_checks=0; cross_checks=0; gram_checks=0; tail_checks=0
    for L,q in it.product(map(Q,[1,2,5]),[1,2,3]):
        fx,fy=transfer(x,E,L,q),transfer(y,E,L,q)
        assert fx==list(map(list,zip(*fx)))
        assert transfer(bracket_diagonal(x,E),E,L,q)==bracket_diagonal(fx,E)
        # d(x)+two artificial antisymmetric flux components = 0; the omitted i/hbar
        # factor is common to all terms of the continuity identity.
        dx=bracket_diagonal(x,E)
        j1=mat(n,lambda i,j: dx[i][j]/3)
        j2=mat(n,lambda i,j: -4*dx[i][j]/3)
        zeros=mat(n,lambda i,j:0)
        assert add(add(dx,j1),j2)==zeros
        assert add(add(bracket_diagonal(fx,E),transfer(j1,E,L,q)),transfer(j2,E,L,q))==zeros
        conserved=mat(n,lambda i,j: Q(i+j+1) if E[i]==E[j] else 0)
        assert transfer(conserved,E,L,q)==conserved
        algebra_checks+=5; filters+=1
        for w0 in map(Q,[0,Q(1,3),Q(1,2),1]):
            # Ground-space mixtures, including each pure coordinate ground state.
            weights=[w0,1-w0,0,0,0]
            for e in sorted(set(E)):
                for a,b,fa,fb in [(x,x,fx,fx),(x,y,fx,fy),(y,y,fy,fy)]:
                    m=band_measure(a,b,E,weights,{e})
                    mf=band_measure(fa,fb,E,weights,{e})
                    assert mf==lor(e,L,q)**2*m
                    cross_checks+=1
                for u,v in it.product(range(-3,4),repeat=2):
                    z=weighted_comb(x,y,Q(u),Q(v))
                    fz=weighted_comb(fx,fy,Q(u),Q(v))
                    mass=band_measure(z,z,E,weights,{e})
                    filtered=band_measure(fz,fz,E,weights,{e})
                    assert 0<=filtered<=mass
                    gram_checks+=1
            mass=band_measure(x,x,E,weights,set(E))
            for R in map(Q,[1,2,3,4,7,8]):
                window={e for e in E if e>=R}
                raw=band_measure(x,x,E,weights,window)
                filt=band_measure(fx,fx,E,weights,window)
                assert filt<=lor(R,L,q)**2*raw<=lor(R,L,q)**2*mass
                tail_checks+=1
            for low,high in [(1,3),(2,7),(3,7)]:
                window={e for e in E if low<=e<=high}
                raw=band_measure(x,x,E,weights,window)
                filt=band_measure(fx,fx,E,weights,window)
                assert lor(Q(high),L,q)**2*raw<=filt<=raw
                tail_checks+=1
    moment_checks=0; gaussian_checks=0; psd_checks=0; locality_checks=0
    for q in range(1,5):
        for p,z in it.product(range(4*q+1),[Q(0),Q(1,9),Q(1,2),Q(1),Q(3,2),Q(5),Q(10)]):
            assert z**p/(1+z*z)**(2*q)<=1
            moment_checks+=1
    for a,z in it.product([Q(i,3) for i in range(-12,13)],[Q(i,4) for i in range(25)]):
        assert a*z-2*z*z==a*a/8-2*(z-a/4)**2<=a*a/8
        gaussian_checks+=1
    for b,u,v in it.product(range(-5,6),repeat=3):
        a=abs(b)
        assert a*(u*u+v*v)+2*b*u*v>=0
        psd_checks+=1
    for a,gap in it.product(range(1,10),range(1,10)):
        for b in range(-10,a-gap+1):
            assert -a+b<=-gap
            locality_checks+=1
    B8=2*3**8-1; Lstar=31234; d=Q(1,2304); r=2304*Lstar**2
    CF=432*B8*Lstar; Cgamma=CF/d
    # An illustrative high-scale band estimate in candidate units, not a spectrum.
    illustrative=[]
    for A in [1,2304,23040,230400]:
        upper=432*lor(d*A,Q(1),1)**2
        illustrative.append({"A_over_Lambda":A,"upper":rat(upper)})
    assert all(Q(a["upper"])>Q(b["upper"]) for a,b in zip(illustrative,illustrative[1:]))
    result={
      "constants":{"current_mass_cap":3*12**2,"d":rat(d),"r":r,"C_F":CF,"C_Gamma":rat(Cgamma)},
      "finite_illustrative_model":{"energies":[rat(e) for e in E],"ground_dimension":2,
        "filters":filters,"algebra_checks":algebra_checks,"cross_measure_checks":cross_checks,
        "positive_gram_checks":gram_checks,"window_tail_checks":tail_checks},
      "scalar_checks":{"lorentz_polynomial_moments":moment_checks,
        "gaussian_completion_and_bound":gaussian_checks,"two_source_positivity":psd_checks,
        "locality_budget":locality_checks},
      "illustrative_lorentz_band_upper":illustrative,
      "scope":"Exact rational surrogate matrix and scalar inequalities only. Analytical Gaussian transform, analytic-strip theorem, abstract delayed continuum example and actual interacting geometry/ground response not numerically solved."
    }
    print(json.dumps(result,indent=2))
if __name__=="__main__":main()
