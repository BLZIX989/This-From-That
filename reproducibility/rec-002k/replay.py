#!/usr/bin/env python3
"""REC-K exact geometry, two-link identity-spin CAR trial and rational residual checks."""
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
from pathlib import Path
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('previous',ROOT/'reproducibility/rec-002j/replay.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
g=prev.g

def graph_case(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    nbr=[{y for y,_ in row} for row in adj]
    outer={}
    between=set()
    for x in range(N):
        out=[y for y in nbr[x] if y//4!=x//4]
        assert len(out)==1 and len(nbr[x])==4
        assert {y for y in nbr[x] if y//4==x//4}==set(range(4*(x//4),4*(x//4)+4))-{x}
        outer[x]=out[0]
        if x<out[0]:
            p=tuple(sorted((x//4,out[0]//4)))
            assert p not in between
            between.add(p)
    mixed=set()
    for y,z in outer.items():
        for x in nbr[y]-{z}:
            assert x//4==y//4 and z not in nbr[x] and nbr[x]&nbr[z]=={y}
            p=tuple(sorted((x,z)))
            assert p not in mixed
            mixed.add(p)
    assert len(mixed)==3*N and len(between)==N//2
    return {"cells":N,"exterior_links":len(between),"unique_mixed_pairs":len(mixed)}
def add(out,z,c):
    out[z]+=c
    if out[z]==0:del out[z]
def hop(state,i,j):
    return g.apply_hop(state,i,j)
def apply_matrix(vec,x,y,p,skew=False):
    out=defaultdict(int)
    for z,c in vec.items():
        for f,r in enumerate(g.S4):
            v=g.S4.index(g.comp(p,r))
            for s in range(2):
                i,j=g.mode(y,v,s),g.mode(x,f,s)
                for a,b,sign in ((i,j,-1 if skew else 1),(j,i,1)):
                    q=hop(z,a,b)
                    if q:add(out,q[0],c*sign*q[1])
    return dict(out)
def local():
    # Identity-spin three-site trial, first and middle site spin up, last down.
    z=sum(1<<g.mode(x,f,int(x==2)) for x in range(3) for f in range(24))
    u={z:1}
    assert z.bit_count()==72
    # All composed endpoint projectivities (no spin assumption in analytic proof).
    endpoint=0
    for p in g.S4:
        v=apply_matrix(u,0,2,p,skew=True)
        assert len(v)==48 and sum(c*c for c in v.values())==48
        assert all(g.number(q,1)==24 for q in v)
        endpoint+=len(v)
    # Two-link flag permutation pairs; compositions represent link-coordinate products.
    # Verify the exact CAR commutator on a representative set covering every first
    # and every second permutation, while keeping replay small.
    cases=set()
    for i,p in enumerate(g.S4):
        cases.add((p,g.S4[(7*i+3)%24]))
        cases.add((g.S4[0],p))
        cases.add((p,g.S4[0]))
    for p,q in sorted(cases):
        ab=apply_matrix(apply_matrix(u,1,2,q),0,1,p)
        ba=apply_matrix(apply_matrix(u,0,1,p),1,2,q)
        out=defaultdict(int,ab)
        for v,c in ba.items():add(out,v,-c)
        target=apply_matrix(u,0,2,g.comp(q,p),skew=True)
        assert dict(out)==target
    return {"composed_projectivities":24,"endpoint_state_coefficients":endpoint,
            "three_site_exact_CAR_cases":len(cases),"unscaled_squared_norm":48,
            "current_trial_squared_norm":"3*a^4/hbar^2"}
def residuals():
    # Real vector pairs indexed by exact rational positive energies; Gram entries.
    result=[]
    for kind,atoms in [
        ("parallel",[(F(1),F(3),F(1)),(F(2),F(6),F(2))]),
        ("independent",[(F(1),F(3),F(1)),(F(2),F(1),F(2))]),
        ("soft_independent",[(F(1),F(3),F(1)),(F(1,64),F(1),F(0))])]:
        def gram(order,s=F(0),win=None):
            q=[(t,e+s*n,n) for t,e,n in atoms if win is None or win[0]<=t<=win[1]]
            E=sum(t**order*e*e for t,e,n in q)
            N=sum(t**order*n*n for t,e,n in q)
            B=sum(t**order*e*n for t,e,n in q)
            return E,N,B,E-B*B/N if N else E
        for order in (0,1,2):
            G=gram(order);E,N,B,r=G
            assert r>=0
            for s in [F(-5,3),F(1),F(7,2)]:
                Es,Ns,Bs,rs=gram(order,s)
                assert Ns==N and Bs==B+s*N and Es==E+2*s*B+s*s*N and rs==r
                assert (gram(order,s)[0]+gram(order,-s)[0])/2==E+s*s*N
            result.append({"kind":kind,"moment":order,"gram":list(map(str,G)),
                           "window_residual_at_1_to_2":str(gram(order,win=(F(1),F(2)))[3])})
    return result
def main():
    bases={"5-cell":list(combinations(range(5),4)),
           "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           "600-cell":g.regular()}
    cases={}
    for name,base in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(base,m)
    print(json.dumps({"scope":"Exact graph counts, identity-spin trial CAR checks and toy rational spectral Gram comparisons; no true many-body ground spectrum computed.","cases":cases,"local":local(),"residuals":residuals()},sort_keys=True,indent=2))
if __name__=="__main__":main()
