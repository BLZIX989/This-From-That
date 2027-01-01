#!/usr/bin/env python3
"""REC-002H exact spatial sum-rule, bounded chain and response certificate."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import importlib.util, json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('rec002g_replay',ROOT/'reproducibility/rec-002g/replay.py')
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)

def commutator():
    z=sum(1<<g.mode(0,f,0) for f in range(24))+sum(1<<g.mode(1,f,1) for f in range(24))
    checks=0
    for p,h in product(g.S4,g.V4):
        for u,c in g.applyT(p,h,z).items():
            dx=g.number(u,0)-g.number(z,0)
            dy=g.number(u,1)-g.number(z,1)
            # [n_x,[T,n_y]]_{u,z}=-dx*dy*T_{u,z}.
            assert (-dx*dx*c,-dx*dy*c,-dy*dx*c,-dy*dy*c)==(-c,c,c,-c)
            checks+=4
    return {"exact_matrix_element_sign_checks":checks,"diagonal":"-T_e","neighbor_offdiagonal":"+T_e","nonincident":"0"}

def graph_case(coarse,m,max_n=8):
    fine,E,adj,A,amp=g.mesh(coarse,m);N=len(fine)
    incident=[[] for _ in range(N)]
    for i,(u,v) in enumerate(E):
        incident[u].append(i);incident[v].append(i)
    assert all(len(x)==4 for x in incident)
    touch=[]
    for i,(u,v) in enumerate(E):
        r=set(incident[u]+incident[v])
        assert len(r)==7 and i in r
        touch.append(r)
    # Distances from root: chain starting at a root edge, ending at edge
    # touching target. Repeating edges allowed (time-ordered LR bound).
    root=0;dist=[-1]*N;dist[root]=0;todo=deque([root])
    while todo:
        x=todo.popleft()
        for y,p in adj[x]:
            if dist[y]<0:dist[y]=dist[x]+1;todo.append(y)
    assert all(x>=0 for x in dist)
    chain={i:1 for i in incident[root]}
    counts=[]
    for n in range(1,max_n+1):
        assert sum(chain.values())==4*7**(n-1)
        assert all(min(dist[E[i][0]],dist[E[i][1]])<=n-1 for i in chain)
        # Every target touched by chain length n satisfies graph distance <= n.
        target=defaultdict(int)
        for i,w in chain.items():
            for x in E[i]:target[x]+=w
        assert all(dist[x]<=n for x in target)
        counts.append({"length":n,"total_chains":sum(chain.values()),"touched_sites":len(target),"max_touched_distance":max(dist[x] for x in target)})
        nxt=defaultdict(int)
        for i,w in chain.items():
            for j in touch[i]:nxt[j]+=w
        chain=nxt
    # Signed Laplacian first-moment identity verified on a deterministic
    # rational signed-weight example; this is algebra, not ground data.
    w=[F((i%5)-2,3) for i in range(len(E))]
    v=[F((i%11)-5,7) for i in range(N)]
    L=[F(0)]*N
    energy=F(0)
    for (x,y),q in zip(E,w):
        L[x]+=q*(v[x]-v[y]);L[y]+=q*(v[y]-v[x]);energy+=q*(v[x]-v[y])**2
    assert sum(L)==0 and sum(x*y for x,y in zip(v,L))==energy
    return {"fine_cells":N,"edges":len(E),"max_root_graph_distance":max(dist),"edge_chain_branching":7,"chain_counts":counts,"signed_form_identity":"passed"}

def bounds():
    out=[]
    for U,k,a in [(F(1),F(1),F(1,8)),(F(2),F(3),F(1,2)),(F(1),F(2),F(-1,3))]:
        D=U+F(3,4)*k
        c=(48*a*a/D)/(1+48*a*a/D**2)/2 # conservative rational alternative
        M0=F(576);M2=9216*a*a
        edge=c/8;delta=c/(32*M0);R=32*M2/c
        w=c/(16*R);t=c/(8*M2) # units hbar=1
        assert delta*M0+M2/R==c/16
        assert 2*edge*t-M2*t*t==c*t/8
        assert c/(192*abs(a))>0
        out.append({"U":str(U),"kappa":str(k),"a":str(a),"c_rational":str(c),"edge_w_threshold":str(edge),
          "fraction_lower":str(c/(192*abs(a))),"window":[str(delta),str(R)],"cross_variation_lower":str(w),
          "short_time_upper_in_hbar_units":str(t),"retarded_response_lower_at_time":str(c*t/8)})
    return out
def main():
    bases={"5-cell":list(combinations(range(5),4)),
           "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           "600-cell":g.regular()}
    cases={}
    for name,t in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(t,m)
    print(json.dumps({"scope":"Exact neighbor commutator matrix elements, finite edge-chain combinatorics, signed Laplacian identities and rational response/window comparisons. Not a numerical many-body propagator.", "local":commutator(),"cases":cases,"rational_bound_examples":bounds()},sort_keys=True,indent=2))
if __name__=="__main__":main()
