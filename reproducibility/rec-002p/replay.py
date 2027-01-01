#!/usr/bin/env python3
"""Exact rational filter/compression and source-budget replay, not a ground solver."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002g/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.fmodule

def mm(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def sub(A,B):return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def comm(A,B):return sub(mm(A,B),mm(B,A))
def diag(xs):return [[F(x) if i==j else F(0) for j in range(len(xs))] for i,x in enumerate(xs)]
def outer(u):return [[F(x*y) for y in u] for x in u]
def proj(P,A):return mm(mm(P,A),P)
def gfun(l,e):return l*l/(l*l+e*e)

def matrix_case():
    E=[F(0),F(1),F(4)]
    H=diag(E);P=diag([1,1,0]);Q=diag([0,0,1])
    O=outer([1,1,1]);V=outer([1,-2,1])
    assert comm(O,V)==diag([0,0,0])
    OP,VP,HP=(proj(P,X) for X in (O,V,H))
    defect=comm(OP,VP)
    rhs=add(sub(proj(P,comm(O,V)),mm(mm(mm(mm(P,O),Q),V),P)),mm(mm(mm(mm(P,V),Q),O),P))
    assert defect==rhs and defect!=diag([0,0,0])
    assert comm(HP,OP)==proj(P,comm(H,O))
    M1=comm(O,comm(H,O))[0][0]/2
    M1p=comm(OP,comm(HP,OP))[0][0]/2
    assert M1-M1p==E[2]*O[2][0]**2==4
    checks=0
    for l in (F(1,3),F(1),F(2),F(5)):
        def fil(X):return [[v*gfun(l,E[i]-E[j]) for j,v in enumerate(row)] for i,row in enumerate(X)]
        OF=fil(O);JF=fil(comm(H,O))
        assert JF==comm(H,OF)
        assert fil(H)==H
        for i in (1,2):
            assert OF[i][0]**2==O[i][0]**2*gfun(l,E[i])**2
            assert JF[i][0]**2==E[i]**2*OF[i][0]**2
            checks+=2
    return {"compressed_commutator_nonzero":True,"compressed_commutator_01":str(defect[0][1]),
            "full_first_moment":str(M1),"compressed_first_moment":str(M1p),"discarded_contact":str(M1-M1p),
            "filtered_transition_checks":checks,"scope":"finite illustrative matrices; commutator without i/hbar for rational replay"}

def filters():
    out=[];nchecks=0
    for l,e in product((F(1,8),F(1),F(2),F(8)),(F(1,64),F(1,4),F(1),F(2),F(16),F(128))):
        v=gfun(l,e);assert 0<v<=1
        assert e*v*v<=l/2 and e*v*v<=e and e*v*v<=l**4/e**3
        assert e*e*v*v<=l*l/4 and e*e*v*v<=l**4/e**2
        nchecks+=6
    for m in (1,2,4,16,64,256):
        vals={}
        for key,e in (("soft",F(1,m)),("interior",F(1)),("UV",F(m))):
            mass=1/e
            assert e*mass==1
            filtered=e*e*mass*gfun(F(1),e)**2
            assert filtered<=F(1,2)
            vals[key]={"energy":str(e),"density_mass":str(mass),"first_moment":"1","filtered_current_mass":str(filtered)}
        out.append({"m":m,**vals})
    return {"exact_filter_inequalities":nchecks,"equal_first_moment_examples":out}

def moment_cases():
    def stat(points):
        s0=sum(w for e,w in points);s1=sum(e*w for e,w in points);s2=sum(e*e*w for e,w in points)
        mean=s1/s0;var=s2/s0-mean*mean
        for r in (F(1,4),F(1),F(3)):
            tail=sum(w for e,w in points if abs(e-mean)>r)
            assert r*r*tail<=s0*var
        return mean,var
    a=stat([(F(1),F(1,2)),(F(3),F(1,2))])
    b=stat([(F(2),F(1,2)),(F(6),F(1,2))])
    assert b[0]/a[0]==2 and a[1]==1 and b[1]==4
    c=stat([(F(3),F(1))]);assert c==(3,0)
    # Finite-time target scalar rearrangement (illustrative).
    F0,T,U,h=F(2),F(5),F(1920),F(1)
    q=h*F0**2/(8*T*U)
    assert (F0/2)**2*h==2*T*U*q
    return {"mean_ratio":str(b[0]/a[0]),"variances":[str(a[1]),str(b[1])],
            "one_atom_variance":str(c[1]),"concentration_checks":9,
            "finite_time_constant":str(q)}

def geometries():
    bases={"5-cell":list(combinations(range(5),4)),
           "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           "600-cell":g.regular()}
    out={}
    for name,b in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            fine,E,adj,_,amp=g.mesh(b,m);N=len(fine)
            assert len(E)==2*N and all(len(row)==4 for row in adj)
            # Exact sampled barycentric probe and illustrative bounded bond
            # weights; not actual ground-state hopping expectations.
            eps=F(1,m);A=F(m*m)
            L=F(max(abs(amp[x]-amp[y]) for x,y in E),16)
            # |w|<=24A; use nonuniform exact positive weights for example.
            moment=F(sum(((i*7)%25)*(amp[x]-amp[y])**2 for i,(x,y) in enumerate(E)),256*N)
            assert moment<=48*A*eps**2*L*L
            out[f"{name}/m={m}"]={"cells":N,"links":len(E),"sample_edge_L":str(L),"illustrative_first_moment":str(moment)}
    return out

def main():
    print(json.dumps({"scope":"Exact illustrative spectral/compression matrices, rational low/high filter bounds, moment concentration and sampled geometry; no actual interacting spectra, physical projection or dispersion computed.",
                      "matrix":matrix_case(),"filters":filters(),"moment_cases":moment_cases(),"geometries":geometries()},indent=2,sort_keys=True))
if __name__=="__main__":main()
