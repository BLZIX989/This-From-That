#!/usr/bin/env python3
"""Exact frozen-environment tetrahedron obstruction and path/chord comparison."""
from collections import Counter
from itertools import combinations,permutations,product
from functools import reduce
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'computational/bridge-003'))
from geometry_base import regular,graph,even,sign,dot
from twisted_certificate import projectivity,comp,inv
sys.path.insert(0,str(ROOT/'computational/bridge-008'))
from holonomy_axes import Z,ONE,ad,ng,mu,qmul,qcon,qsub,compress

def faces(t):return {frozenset(f) for f in combinations(t,3)}
def local_options(A,D):
    F=faces(A)^faces(D); threshold=3 if len(A&D)==3 else 4
    return {frozenset(t) for t in combinations(sorted(A|D),4) if len(faces(t)&F)>=threshold}
def dual(tets):
    a,_,_=graph(tets)
    return a
def moves(adj):
    for b,nb in enumerate(adj):
        for c in sorted(nb):
            for a in sorted(adj[b]-{c}):
                for d in sorted(adj[c]-{b,a}):
                    if (a,b,c,d)<(d,c,b,a) and c not in adj[a] and d not in adj[b]:
                        yield a,b,c,d
def verts600():
    vs=set()
    for i in range(4):
        for sg in [-1,1]:
            v=[Z]*4;v[i]=(2*sg,0);vs.add(tuple(v))
    vs.update(tuple((sg,0) for sg in ss) for ss in product([-1,1],repeat=4))
    for ss in product([-1,1],repeat=3):
        v=(sign((0,1),ss[0]),sign(ONE,ss[1]),sign((-1,1),ss[2]),Z)
        for p in permutations(range(4)):
            if even(p):vs.add(tuple(v[i] for i in p))
    return sorted(vs)
def centers(tets,verts):
    cs=[tuple(reduce(ad,(verts[i][k] for i in t),Z) for k in range(4)) for t in tets]
    assert len({dot(x,x) for x in cs})==1
    return cs
def wedge_zero(p,q):
    return all(ad(mu(p[i],q[j]),ng(mu(p[j],q[i])))==Z for i,j in combinations(range(4),2))
def run_case(tets,verts=None):
    adj=dual(tets); counts=Counter();overlap=Counter();witness=None
    T=[frozenset(t) for t in tets]
    if verts is not None:
        cs=centers(tets,verts)
        def spin(x,y):return compress(qmul(qcon(cs[y]),qsub(cs[x],cs[y])))
        # The chord at a nonedge is a formal extrapolation only.
    for a,b,c,d in moves(adj):
        counts['admissible']+=1;k=len(T[a]&T[d]);overlap[k]+=1
        assert local_options(T[a],T[d])=={T[a],T[d]}
        # With all other tetrahedra fixed, keeping labels cannot implement switch.
        # Swapping the two labels would require 3 other common neighbors
        # when a,d nonadjacent, or 2 when adjacent.
        target_a=(adj[a]-{b})|{c}
        swap_a=(adj[d]-{a})|({d} if a in adj[d] else set())
        if target_a==swap_a:counts['relabel_only']+=1
        else:counts['no_frozen_lift']+=1
        # Both new edges are non-face adjacencies in the unchanged geometry.
        assert len(T[a]&T[c])<3 and len(T[b]&T[d])<3
        A=projectivity(tets[a],tets[b]);B=projectivity(tets[b],tets[c]);C=projectivity(tets[c],tets[d])
        AC=comp(B,A);BD=comp(C,B)
        assert comp(inv(B),AC)==A and comp(BD,inv(B))==C
        if verts is not None:
            qAB,qBC,qCD=spin(a,b),spin(b,c),spin(c,d)
            qAC=compress(qmul(qBC,qAB));qBD=compress(qmul(qCD,qBC))
            chordAC,chordBD=spin(a,c),spin(b,d)
            assert qAC!= (Z,)*4 and qBD!=(Z,)*4
            sameAC=wedge_zero(qAC,chordAC);sameBD=wedge_zero(qBD,chordBD)
            counts['path_chord_agree_edges']+=int(sameAC)+int(sameBD)
            counts['path_chord_differ_edges']+=int(not sameAC)+int(not sameBD)
            if witness is None and not sameAC:
                witness={'switch':[a,b,c,d],'tetrahedra':[list(tets[i]) for i in (a,b,c,d)],'q_ac_path':qAC,'q_ac_chord':chordAC,
                         'p_ac_path':AC,'new_ac_shared_vertices':len(T[a]&T[c])}
    return {'vertices_dual':len(tets),'counts':dict(counts),'removed_tet_intersection_hist':dict(overlap),'first_quaternion_mismatch':witness}
def run():
    local=[]
    for k in range(4):
        A=frozenset(range(4));D=frozenset(list(range(k))+list(range(4,8-k)))
        assert local_options(A,D)=={A,D}
        local.append({'intersection':k,'boundary_faces':len(faces(A)^faces(D)),'candidate_tetrahedra':2})
    t5=list(combinations(range(5),4))
    t16=[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)]
    v16=[tuple((1 if s==0 else -1,0) if j==i else Z for j in range(4)) for i in range(4) for s in range(2)]
    return {'scope':'closed simplicial tetrahedral dual; all cells except a,d frozen; path/chord comparison in fixed original geometry is diagnostic only',
            'local_rigidity':local,'5-cell':run_case(t5),'16-cell':run_case(t16,v16),'600-cell':run_case(regular(),verts600())}
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
