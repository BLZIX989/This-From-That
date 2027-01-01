#!/usr/bin/env python3
"""Exact abstract octahedral flips, central-switch factorization and flag diagnostics."""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict, deque
from pathlib import Path
import json, sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'computational/bridge-003'))
from geometry_base import regular
from twisted_certificate import projectivity, comp, inv, action

def edge(u,v): return tuple(sorted((u,v)))
def faces(t): return set(combinations(sorted(t),3))
def face_map(tets):
    D=defaultdict(list)
    for i,t in enumerate(tets):
        for f in faces(t): D[f].append(i)
    return D
def graph(tets):
    D=face_map(tets)
    assert len(set(tets))==len(tets) and all(len(v)==2 for v in D.values())
    E=frozenset(edge(*v) for v in D.values())
    assert len(E)==2*len(tets) and len(E)==len(D)
    return E
def stars(tets):
    D=defaultdict(list)
    for i,t in enumerate(tets):
        for e in combinations(t,2): D[e].append(i)
    return D
def boundary(tets):
    C=Counter(f for t in tets for f in faces(t))
    assert all(v in (1,2) for v in C.values())
    return {f for f,v in C.items() if v==1}
def moves(E):
    A=defaultdict(set)
    for u,v in E: A[u].add(v);A[v].add(u)
    for b,c in sorted(E):
        for a in sorted(A[b]-{c}):
            for d in sorted(A[c]-{b,a}):
                if c not in A[a] and d not in A[b]:
                    R={edge(a,b),edge(c,d)}; S={edge(a,c),edge(b,d)}
                    yield (a,b,c,d),(E-R)|S
def two_switch(E,F):
    # Four removed edges force any two-switch factorization to use disjoint
    # removed/added edges, so this restriction omits no length-two path.
    for a,G in moves(E):
        if E-G <= E-F and G-E <= F-E:
            for b,H in moves(G):
                if H==F: yield [a,b]

def flags(tets,E):
    return {(u,v):projectivity(tets[u],tets[v]) for x,y in E for u,v in ((x,y),(y,x))}
def update(P,s):
    a,b,c,d=s
    A,B,C=P[a,b],P[b,c],P[c,d]
    P=P.copy()
    for i,j in ((a,b),(c,d)):
        del P[i,j];del P[j,i]
    for i,j,q in ((a,c,comp(B,A)),(b,d,comp(C,B))):
        P[i,j]=q; P[j,i]=inv(q)
    return P
def gauge_test(P,Q,ids,typ):
    # P'_{uv}=g_v P_{uv} g_u^{-1}, g outside = identity.
    if typ=='S3':
        P={k:action(p) for k,p in P.items()}
        Q={k:action(p) for k,p in Q.items()}
    I=tuple(range(len(next(iter(P.values())))))
    G={i:I for i in set(u for u,v in P)-set(ids)}
    queue=deque(sorted(G))
    nbr=defaultdict(list)
    for u,v in sorted(P):nbr[u].append(v)
    while queue:
        u=queue.popleft()
        for v in nbr[u]:
            g=comp(comp(Q[u,v],G[u]),inv(P[u,v]))
            if v in G:
                if G[v]!=g: return False,{'edge':[u,v],'existing':G[v],'required':g}
            else: G[v]=g;queue.append(v)
    assert len(G)==len(nbr)
    return True,None

def run():
    t5=list(combinations(range(5),4))
    t16=[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)]
    t600=regular()
    vals={name:dict(sorted(Counter(map(len,stars(T).values())).items())) for name,T in [('5-cell',t5),('16-cell',t16),('600-cell',t600)]}
    E=graph(t16); P=flags(t16,E)
    count=Counter(); costs=Counter(); witness=None
    for e,ids in sorted(stars(t16).items()):
        old=[t16[i] for i in ids]
        B=boundary(old);assert len(B)==8
        outside=set(range(16))-set(ids)
        F0=face_map(t16)
        assert len({next(i for i in F0[f] if i in outside) for f in B})==8
        ring=set().union(*map(set,old))-set(e)
        diag=[p for p in combinations(sorted(ring),2) if p not in stars(t16)]
        assert len(diag)==2
        for d in diag:
            other=ring-set(d)
            new=[tuple(sorted((*d,u,v))) for u in e for v in sorted(other)]
            assert boundary(new)==B
            # Every new tetrahedron contains an antipodal pair in original
            # signed-coordinate realization, hence determinant zero.
            assert d[0]//2==d[1]//2 and d[0]%2!=d[1]%2
            assert all(set(d)<=set(t) for t in new)
            assert all(len(faces(a)&faces(b)&B)<=1 for a in old for b in new)
            count['abstract_flips']+=1
            count['degenerate_fixed_coordinate_flips']+=1
            best=100
            for perm in permutations(new):
                T=t16.copy()
                for i,t in zip(ids,perm):T[i]=t
                F=graph(T);cost=len(E-F);costs[cost]+=1;best=min(cost,best)
                assert cost>=4
                if cost!=4: continue
                seqs=list(two_switch(E,F));assert seqs
                count['minimal_labelings_two_switches']+=1
                for seq in seqs:
                    count["shortest_factorizations"]+=1
                    Q=P
                    for s in seq: Q=update(Q,s)
                    R=flags(T,F); assert Q.keys()==R.keys()
                    flag4,fail4=gauge_test(Q,R,ids,'S4')
                    flag3,fail3=gauge_test(Q,R,ids,'S3')
                    count['S4_gauge_compatible' if flag4 else 'S4_gauge_obstructed']+=1
                    count['S3_gauge_compatible' if flag3 else 'S3_gauge_obstructed']+=1
                    if witness is None:
                        witness={'old_edge':e,'new_edge':d,'patch_labels':ids,'old_cells':old,'new_cells':perm,'switches':seq,
                                 'removed_dual_edges':sorted(E-F),'added_dual_edges':sorted(F-E),
                                 'boundary_constraints':[{'edge':[u,v],'path_flag':Q[u,v],'geometry_flag':R[u,v],'S4_required':comp(R[u,v],inv(Q[u,v])),'S3_required':comp(action(R[u,v]),inv(action(Q[u,v])))} for u,v in sorted(Q) if u in outside and v==ids[0]],
                                 'S4_gauge_test':flag4,'S4_conflict':fail4,'S3_gauge_test':flag3,'S3_conflict':fail3}
            assert best==4
    return {'scope':'degree-four edge-star 4-4 moves; 16-cell fixed exterior; abstract PL vs original spherical embedding; flag tests conditional on REC-002B path comparison and all length-two factorizations modulo path reversal, fixed exterior frames','edge_valence_histograms':vals,'counts':dict(count),'removed_edge_cost_histogram':dict(costs),'first_witness':witness}
if __name__=='__main__': print(json.dumps(run(),indent=2,sort_keys=True))
