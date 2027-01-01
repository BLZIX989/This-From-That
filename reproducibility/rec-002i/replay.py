#!/usr/bin/env python3
"""Exact certificate of distance-two partner budget, current cancellation and common-scale comparison."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('previous',ROOT/'reproducibility/rec-002h/replay.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
g=prev.g

def graph_case(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    partners=[]
    for x in range(N):
        one={y for y,_ in adj[x]}
        assert len(one)==4
        two=one.union(y for z in one for y,_ in adj[z])-{x}
        assert len(two)<=16
        partners.append(two)
    pairs=[(x,y) for x in range(N) for y in sorted(partners[x]) if x<y]
    assert all(x in partners[y] for x in range(N) for y in partners[x])
    assert len(pairs)<=8*N
    # Exact antisymmetric trial scalar current, NOT actual many-body matrix elements.
    f=[F(x%11-5,7) for x in range(N)]
    div=[F(0)]*N;total=F(0)
    for i,(x,y) in enumerate(pairs):
        J=F((i%9)-4,5)
        div[x]-=J;div[y]+=J;total+=(f[y]-f[x])*J
    assert sum(div)==0 and sum(a*b for a,b in zip(f,div))==total
    return {"cells":N,"pairs_within_two":len(pairs),"max_partners":max(map(len,partners)),"weighted_continuity_identity":"passed"}

def scales():
    out=[]
    for m in [1,2,4,8,16,32,64,128]:
        for p in [0,1,2]:
            s=F(m**p);a=F(1,3);k=F(2,5)
            Q=s*a/m**2;B=3*s*k
            assert Q/B==a/(3*k*m**2)
            out.append({"m":m,"common_scale_exponent":p,"quadratic_coefficient":str(Q),"flux_energy":str(B),"ratio":str(Q/B)})
    return out

def main():
    bases={"5-cell":list(combinations(range(5),4)),
           "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           "600-cell":g.regular()}
    cases={}
    for name,b in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(b,m)
    print(json.dumps({"scope":"Exact finite graph partner counts, antisymmetric scalar trial-current identities and rational common-scale comparison. No interacting current matrix elements or propagation simulated.","cases":cases,"scales":scales()},sort_keys=True,indent=2))
if __name__=="__main__":main()
