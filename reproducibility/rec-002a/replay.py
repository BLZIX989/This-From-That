#!/usr/bin/env python3
"""Exact REC-002A benchmark, using integers only (Python standard library)."""
from collections import Counter
from itertools import combinations, permutations
import json

V = tuple(range(7))
K = frozenset(combinations(V, 2))
def edge(a,b): return tuple(sorted((a,b)))
def cycle(v): return frozenset(edge(v[i],v[(i+1)%len(v)]) for i in range(len(v)))
def components(E):
    remaining=set(V); result=[]
    while remaining:
        todo=[min(remaining)]; remaining.remove(todo[0])
        for x in todo:
            for y in tuple(sorted(remaining)):
                if edge(x,y) in E: remaining.remove(y); todo.append(y)
        result.append(sorted(todo))
    return sorted(result,key=lambda x:(len(x),x))
def deg(E): return [sum(v in e for e in E) for v in V]
def triangles(E): return sum(frozenset(combinations(t,2))<=E for t in combinations(V,3))
def apply(E,a,b,c,d):
    assert len({a,b,c,d})==4
    removed={edge(a,b),edge(c,d)}; added={edge(a,c),edge(b,d)}
    assert removed|{edge(b,c)}<=E and not added&E
    return (E-removed)|added
def legal(E,a,b,c,d):
    return {edge(a,b),edge(b,c),edge(c,d)}<=E and not {edge(a,c),edge(b,d)}&E
def ext_delta(E,a,b,c,d):
    return sum((int(edge(u,a) in E)-int(edge(u,d) in E))*
               (int(edge(u,c) in E)-int(edge(u,b) in E))
               for u in V if u not in (a,b,c,d))
def label(E): return ''.join(map(str,map(len,components(K-E))))
def trace_cube(E):
    L=[[deg(E)[i] if i==j else -int(edge(i,j) in E) for j in V] for i in V]
    return sum(L[i][j]*L[j][k]*L[k][i] for i in V for j in V for k in V)

def run():
    # The unchanged archived graph sector: complements C7 or C3 union C4.
    configs={K-cycle(p) for p in permutations(V)}
    configs|={K-(cycle(p[:3])|cycle(p[3:])) for p in permutations(V)}
    sizes=Counter(map(label,configs)); assert sizes=={'7':360,'34':105}
    moves=[p for p in permutations(V,4) if p<p[::-1]]
    rows=Counter(); transition_count=0; deltas=Counter()
    for E in configs:
        assert deg(E)==[4]*7 and len(E)==14 and len(components(E))==1
        counts=Counter()
        for a,b,c,d in moves:
            if not legal(E,a,b,c,d):continue
            H=apply(E,a,b,c,d)
            assert H in configs and apply(H,a,c,b,d)==E
            assert deg(H)==deg(E) and components(H)==components(E)
            delta=triangles(H)-triangles(E)
            assert delta==ext_delta(E,a,b,c,d)
            counts[label(H)]+=1; deltas[delta]+=1; transition_count+=1
        expected={'7':21,'34':14} if label(E)=='7' else {'7':48}
        assert counts==expected
        for t,n in counts.items():rows[label(E)+'->'+t]+=n
    assert rows['7->34']==rows['34->7']
    G=K-cycle(V); switch=(0,2,6,3); H=apply(G,*switch)
    assert label(H)=='34' and triangles(G)==7 and triangles(H)==6
    assert trace_cube(G)==742 and trace_cube(H)==748
    return {'scope':'unweighted spatial graph Laplacians only; no transporter or physical-Hamiltonian intertwiner',
            'orbit_sizes':dict(sizes),'directed_channels':transition_count,
            'channels_by_orbit':dict(rows),'triangle_change_counts':{str(k):v for k,v in deltas.items()},
            'witness':{'switch':switch,'old_complement':sorted(K-G),'new_complement':sorted(K-H),
                       'degrees':deg(G),'vertices':7,'edges':14,'cycle_rank':8,
                       'triangles':[triangles(G),triangles(H)],'trace_L_cubed':[trace_cube(G),trace_cube(H)],
                       'trace_difference':trace_cube(H)-trace_cube(G),
                       'exact_unitary_defect_lower_bound':'2*(1-cos(2*pi/7))'}}
if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
