#!/usr/bin/env python3
"""Exact graph budget and finite positive measure certificates, not interacting spectra."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('previous',ROOT/'reproducibility/rec-002i/replay.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
g=prev.g
def ball(adj,x,r):
    seen={x};front={x}
    for _ in range(r):
        front={v for u in front for v,_ in adj[u]}-seen
        seen|=front
    return seen
def graph_case(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    assert all(len(row)==4 for row in adj)
    p=0;maxpart=0
    for x in range(N):
        v=ball(adj,x,2)-{x}
        p+=sum(y>x for y in v)
        maxpart=max(maxpart,len(v))
    assert p<=8*N and maxpart<=16
    sampled=[]
    for x in sorted({0,N//2,N-1}):
        b=[ball(adj,x,r) for r in range(9)]
        assert all(len(v)<=2*3**r-1 for r,v in enumerate(b))
        # A pair current anchored at x uses the union of the endpoint stars.
        # Verify support bounds on each candidate pair at the sampled anchors.
        for y in b[2]-{x}:
            support=ball(adj,x,1)|ball(adj,y,1)
            assert support<=b[3]
            centers={z for u in support for z in ball(adj,u,1)}
            assert centers<=b[4]
            enlarged={v for z in centers for v in ball(adj,z,1)}
            assert enlarged<=b[5]
        sampled.append([len(v) for v in b])
    return {"cells":N,"distance_two_pairs":p,"max_partners":maxpart,"sampled_ball_sizes":sampled}
def spectra():
    cases=[]
    for h in (F(1,2),F(1,4),F(1,8),F(1,16)):
        for name,atoms in (("vanishing_source_fixed_energy",[(F(1),h*h)]),
                           ("same_variance_soft_energy",[(h*h,h*h)]),
                           ("mixed",[(h*h,F(1,3)),(F(2),h*h/4)])):
            moments=[sum(w*e**k for e,w in atoms) for k in range(4)]
            M0,M1,M2,M3=moments
            cur=[(e,w*e*e) for e,w in atoms] # hbar=1
            assert sum(w for e,w in cur)==M2
            assert sum(w*e for e,w in cur)==M3
            assert M2*M2<=M1*M3
            eta=F(1,2)
            tail=sum(w for e,w in atoms if e>=eta)/M0
            assert tail<=M1/(eta*M0)
            assert M1<=h*h
            if name.startswith("vanishing"): assert tail==1
            if name.startswith("same_variance"): assert tail==0
            cases.append({"h":str(h),"measure":name,"moments":list(map(str,moments)),"unit_normalized_tail":str(tail),"current_weight":str(M2)})
    return cases
def main():
    base={"5-cell":list(combinations(range(5),4)),
          "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
          "600-cell":g.regular()}
    cases={}
    for name,b in base.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(b,m)
    print(json.dumps({"scope":"Exact graph support and rational spectral examples; no actual many-body ground state or propagation computed.","ball_bounds":[2*3**r-1 for r in range(9)],"cases":cases,"spectra":spectra()},sort_keys=True,indent=2))
if __name__=="__main__":main()
