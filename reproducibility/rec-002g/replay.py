#!/usr/bin/env python3
"""REC-002G exact local fermionic, matching and moment-window certificate.

Checks the identity-spin two-site trial with all projectivities and link
characters, plus integer matching replay on REC-E meshes. The theorem for
arbitrary prescribed unitary spin links and the interacting ground-state
sum rules are analytical, not many-body diagonalization.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from fractions import Fraction as F
from pathlib import Path
import json, sys
ROOT = Path(__file__).resolve().parents[2]
import importlib.util
spec=importlib.util.spec_from_file_location('rec002f_replay',ROOT/'reproducibility/rec-002f/replay.py')
fmodule=importlib.util.module_from_spec(spec)
spec.loader.exec_module(fmodule)
mesh,regular,comp,V4,S4,ip=(getattr(fmodule,k) for k in ('mesh','regular','comp','V4','S4','ip'))

def apply_hop(state,i,j):
    """c_i^dag c_j in ordered Fock basis."""
    if not state>>j&1 or state>>i&1: return None
    s=(-1)**((state&((1<<j)-1)).bit_count()%2)
    z=state^(1<<j)
    s*=(-1)**((z&((1<<i)-1)).bit_count()%2)
    return z|(1<<i),s

def mode(x,f,s):return 48*x+2*f+s

def number(z,x):return ((z>>(48*x))&((1<<48)-1)).bit_count()

def defects(z):
    return sum(((z>>(2*i)&3).bit_count()-1)**2 for i in range(48))

def add(out,z,c):out[z]+=c

def norm(v):return sum(c*c for c in v.values())

def applyT(p,h,z):
    w=comp(h,p); out=defaultdict(int)
    for f,r in enumerate(S4):
        y=S4.index(comp(w,r))
        for s in range(2):
            i,j=mode(1,y,s),mode(0,f,s)
            for a,b in ((i,j),(j,i)):
                v=apply_hop(z,a,b)
                if v:add(out,*v)
    return dict(out)

def local():
    z=sum(1<<mode(0,f,0) for f in range(24)) + sum(1<<mode(1,f,1) for f in range(24))
    assert z.bit_count()==48 and defects(z)==0
    for g in V4:
        p=[S4.index(comp(g,f)) for f in S4]
        assert sum(p[i]>p[j] for i,j in combinations(range(24),2))%2==0
    checks=0
    for p in S4:
        vectors=[applyT(p,h,z) for h in V4]
        assert all(len(v)==norm(v)==48 for v in vectors)
        assert len(set.union(*(set(v) for v in vectors)))==192
        assert all(defects(u)==2 and number(u,0) in (23,25) and number(u,1)==48-number(u,0)
                   for v in vectors for u in v)
        # Exact unnormalized Fourier transform of T|z,lambda=0>: coefficient
        # chi_mu(h)/4; each vector has disjoint support in matter basis.
        for mu in range(4):
            out=defaultdict(F)
            for h,v in enumerate(vectors):
                for u,c in v.items():out[u]+=F((-1)**ip(mu,h)*c,4)
            assert norm(out)==12
            checks+=1
        # n_x double commutator: every hopping matrix element has
        # occupation difference ±1, so [n,[T,n]]=-T.
        for v in vectors:
            for u,c in v.items():
                d=number(u,0)-number(z,0)
                assert -d*d*c==-c
                checks+=1
    return {"projectivities":len(S4),"hopping_norm_squared":48,
            "fourier_weight_each_of_four_characters":12,
            "electric_nonzero_fraction":"3/4","hubbard_cost_over_U":1,
            "exact_local_checks":checks}

def matmul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]

def star():
    # Scalar one-body current star; arbitrary unitary 48-mode links can
    # be gauged into identical independent stars for this local norm.
    # Signed real matrix represents the Hermitian current after phases.
    A=[[int((i==0)!=(j==0)) for j in range(5)] for i in range(5)]
    A2=matmul(A,A); A3=matmul(A2,A)
    assert A3==[[4*v for v in row] for row in A]
    assert sum(A2[i][i] for i in range(5))==8
    return {"one_body_star_eigenvalues":[-2,0,0,0,2],"positive_mode_multiplicity":48,
            "many_body_current_norm":96}

def matching(tets,m):
    fine,E,adj,A,amp=mesh(tets,m)
    N=len(fine)
    pairs={(4*k,4*k+1) for k in range(N//4)}|{(4*k+2,4*k+3) for k in range(N//4)}
    assert pairs<=set(E)
    assert sorted(v for e in pairs for v in e)==list(range(N))
    return {"fine_cells":N,"matching_edges":len(pairs),"fraction":"1/2"}

def trial_values():
    # Exact nonoptimal rational Ritz witness with v=P - (a/D) T_e P.
    # Does not set or fit physical couplings; these are replay examples.
    out=[]
    for U,k,a in [(F(1),F(1),F(1,8)),(F(2),F(3),F(1,2)),(F(1),F(2),F(-1,3))]:
        D=U+F(3,4)*k
        e=-(48*a*a/D)/(1+48*a*a/D**2)
        c=-e/2; M0=F(576); M2=9216*a*a
        delta=c/(4*M0); R=4*M2/c; w=c/(2*R)
        assert e<0 and 0<delta<R and delta*M0+M2/R==c/2
        out.append({"U":str(U),"kappa":str(k),"a":str(a),"pair_Ritz_energy_upper":str(e),
                    "first_moment_lower":str(c),"window_delta":str(delta),"window_R":str(R),"window_mass_lower":str(w)})
    return out

def main():
    bases={"5-cell":list(combinations(range(5),4)),
           "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           "600-cell":regular()}
    cases={}
    for name,t in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=matching(t,m)
    print(json.dumps({"scope":"Exact identity-spin local Fock hopping and electric Fourier coefficients; perfect matching replay; rational moment-window example certificates. Actual ground-state positivity theorem is analytical.", "local":local(),"star":star(),"cases":cases,"rational_trials":trial_values()},sort_keys=True,indent=2))
if __name__=="__main__":main()
