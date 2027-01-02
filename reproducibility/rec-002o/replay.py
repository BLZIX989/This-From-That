#!/usr/bin/env python3
"""Exact clock/scale algebra, occupation projection and cell-corrector replay.
No interacting vacuum eigensolver or numerical propagation claim.
"""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002g/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.fmodule

def occupation_checks():
    # Exact on-site count algebra for every possible empty/double count.
    states=[(e,d) for e in range(25) for d in range(25-e)]
    for e,d in states:
        assert (d-e)**2<=24*(d+e)
    for (e,d),(f,h) in product(states,repeat=2):
        assert int(e+d+f+h>0)<=e+d+f+h
    # Occupation support, all projectivities and link labels, both spin
    # indices including off-diagonal spin support, and both hop directions.
    patterns=[]
    for mode in range(7):
        bits=0
        for x in range(2):
            for i in range(24):
                s=(((i>>(mode-2))+x+mode)%2) if mode>=2 else (mode+x)%2
                bits|=1<<(48*x+2*i+s)
        patterns.append(bits)
    assert len(set(patterns))==7
    checks=nonzero=0
    for p,h in product(g.S4,g.V4):
        perm=[g.S4.index(g.comp(h,g.comp(p,f))) for f in g.S4]
        assert len(set(perm))==24
        for bits in patterns:
            assert all(((bits>>(2*i))&3) in (1,2) for i in range(48))
            for i,s,t in product(range(24),range(2),range(2)):
                x=2*i+s;y=48+2*perm[i]+t
                for dst,src in ((y,x),(x,y)):
                    hop=prior.apply_hop(bits,dst,src)
                    checks+=1
                    if hop is None:continue
                    z=hop[0]
                    # Both endpoint site numbers change from 24; the
                    # singly-occupied endpoint block cannot retain it.
                    assert (z&((1<<48)-1)).bit_count()!=24
                    assert (z>>48).bit_count()!=24
                    assert any(((z>>(2*j))&3) not in (1,2) for j in range(48))
                    nonzero+=1
    return {"site_count_pairs":len(states),"endpoint_count_pairs":len(states)**2,
            "hop_support_checks":checks,"nonzero_hop_checks":nonzero,
            "spin_scope":"arbitrary matrix-entry support; no matrix amplitudes or full Fock solve"}

def geometry_cases():
    base={"5-cell":list(combinations(range(5),4)),
          "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
          "600-cell":g.regular()}
    cases={}
    for name,b in base.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            fine,E,adj,_,_=g.mesh(b,m);N=len(fine)
            assert len(E)==2*N and all(len(row)==4 for row in adj)
            defects=[(7*x+3)%25 for x in range(N)]
            assert sum(defects[x]+defects[y] for x,y in E)==4*sum(defects)
            cases[f"{name}/m={m}"]={"cells":N,"edges":len(E),"defect_incidence_checks":1}
    return cases

def clock_cases():
    out=[]
    for m in (1,2,4,8,16,32):
        eps=F(1,m);A=F(m*m);b=F(1)
        assert A*eps**2==1 and 3*b==3 and b/(A*eps**2)==1
        for ratio in (F(1,100),F(1,16),F(1,4),F(1),F(2),F(3),F(1,m)):
            c=A*ratio;D=24*A*A/c-2*c;u=D-3*b/4
            assert u>0 and c*c+D*c/2==12*A*A
            assert (4*c+D)**2==D*D+192*A*A
            # Rational illustrative positive measures satisfying the bounds.
            W=min(F(576),48*c/u,7077888*(A/u)**2)
            E=c/W;M2=W*E*E
            assert c<=147456*A*A/u
            assert W<=576 and u*c<=48*M2 and c*c<=576*M2
            smooth_bound=73728*A*A*eps*eps/u
            assert smooth_bound==73728*A/u
            assert A*A/64<=M2<=9216*A*A
            assert 12*A*A<=600*M2+F(3,8)*b*c # retains c rather than introducing sqrt
            tail=M2 if E>=A/384 else F(0)
            assert tail>=3*A*A/256
            z=1/A;j=z*z*M2
            cut=F(5)
            small=z*z*M2 if E<=cut else F(0)
            assert small<=36864*j*cut*cut/(A*A)
            assert (A*c/8)**2/(432*A**4)==(c/A)**2/27648
            out.append({"m":m,"electric":str(b),"hopping":str(A),"hubbard":str(u),
                        "c_over_A":str(c/A),"illustrative_density_mass":str(W),
                        "illustrative_density_energy":str(E),"illustrative_current_total_divided_by_A_squared":str(j)})
    return out

def periodic():
    P=g.periodic_reference()
    D=[[F(v) for v in row] for row in P["bloch_quadratic_tensor"]]
    assert D==[[F(2 if i==j else 1,72) for j in range(3)] for i in range(3)]
    def q(x):return sum(x[i]*D[i][j]*x[j] for i,j in product(range(3),repeat=2))
    vecs=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,1,1),(2,-3,5)]
    for x in vecs:assert q(x)>0 and q(tuple(2*v for v in x))==4*q(x)
    return {"periodic_cells":P["cell_vertices"],"periodic_edges":P["undirected_periodic_edges"],
            "corrector_equations":3*P["cell_vertices"],"quadratic_tensor":P["bloch_quadratic_tensor"],
            "determinant":P["determinant"],"exact_direction_checks":len(vecs)}

def homogeneous():
    rows=[]
    for s in (F(1,5),F(1),F(2),F(9)):
        E=F(3,2);J=F(5,7);B=F(3,4)
        Q=E*J;Xi=B/E
        assert (s*E)*(s**4*J)==s**5*Q
        assert B/(s*E)==Xi/s
        assert (s**5*Q)*(Xi/s)==s**4*Q*Xi
        rows.append(str(s))
    return rows

def main():
    print(json.dumps({"scope":"Exact occupation support, defect incidence, rational illustrative moment algebra, exact affine corrector replay and homogeneous scaling. No interacting spectrum or physical normalization computed.",
                      "occupation":occupation_checks(),"geometries":geometry_cases(),"clock_cases":clock_cases(),
                      "periodic":periodic(),"homogeneous_scale_checks":homogeneous()},indent=2,sort_keys=True))
if __name__=="__main__":main()
