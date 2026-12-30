"""Finite TFT geometry and electric-sector certificate.
All geometric computations are exact integers in Z[phi], phi^2=phi+1.
No continuum, numerical eigensolver, or external dependencies.
"""
from collections import Counter, defaultdict
from itertools import permutations, product, combinations
from math import log10
from fractions import Fraction
from pathlib import Path
import json

def mul(x,y):
    a,b=x;c,d=y
    return (a*c+b*d,a*d+b*c+b*d)
def dot(x,y):
    z=[mul(a,b) for a,b in zip(x,y)]
    return tuple(map(sum,zip(*z)))
def sign(x,s): return tuple(s*a for a in x)
def even(p): return sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2==0
def regular():
    zero=(0,0); one=(1,0); phi=(0,1); inv=(-1,1)
    vs=set()
    for i in range(4):
        for s in [-1,1]:
            v=[zero]*4;v[i]=(2*s,0);vs.add(tuple(v))
    vs.update(tuple((s,0) for s in ss) for ss in product([-1,1],repeat=4))
    for ss in product([-1,1],repeat=3):
        v=(sign(phi,ss[0]),sign(one,ss[1]),sign(inv,ss[2]),zero)
        for p in permutations(range(4)):
            if even(p):vs.add(tuple(v[i] for i in p))
    v=sorted(vs);assert len(v)==120 and all(dot(x,x)==(4,0) for x in v)
    adj=[set() for _ in v]
    for i,j in combinations(range(len(v)),2):
        if dot(v[i],v[j])==(0,2):
            adj[i].add(j);adj[j].add(i)
    assert all(len(a)==12 for a in adj)
    tet=[]
    for i in range(len(v)):
        for j in sorted(adj[i]):
            if j<=i:continue
            for k in sorted(adj[i]&adj[j]):
                if k<=j:continue
                for l in sorted(adj[i]&adj[j]&adj[k]):
                    if l>k:tet.append((i,j,k,l))
    assert len(tet)==600
    return tet

def chain(base,k):
    """Simplicial connected sum, identifying the 4 vertices on each seam."""
    left=base[0]
    right=next(t for t in base if not set(t)&set(left))
    result=[]
    old_right=None
    for n in range(k):
        ids=[120*n+i for i in range(120)]
        if n:
            for a,b in zip(left,old_right):ids[a]=b
        for t in base:
            if (n and t==left) or (n<k-1 and t==right):continue
            result.append(tuple(sorted(ids[i] for i in t)))
        old_right=[ids[i] for i in right]
    assert len(set(result))==len(result)
    return result

def graph(tets):
    incident=defaultdict(list); valence=Counter()
    for i,t in enumerate(tets):
        for f in combinations(t,3):incident[f].append(i)
        valence.update(combinations(t,2))
    assert all(len(x)==2 for x in incident.values())
    adj=[set() for t in tets]
    for i,j in incident.values():
        assert j not in adj[i]
        adj[i].add(j);adj[j].add(i)
    assert all(len(a)==4 for a in adj)
    # exact connectivity
    seen={0};todo=[0]
    for i in todo:
        for j in adj[i]-seen:seen.add(j);todo.append(j)
    assert len(seen)==len(adj)
    return adj,Counter(valence.values()),len({v for t in tets for v in t})

def cycle_counts(adj, maxlen=5):
    # Each simple cycle counted once: its least vertex first; one orientation.
    out=Counter();pentagons=[]
    def visit(start,path):
        u=path[-1]
        if len(path)>=3 and start in adj[u] and path[1]<u:
            out[len(path)]+=1
            if len(path)==5:pentagons.append(tuple(path))
        if len(path)==maxlen:return
        for v in adj[u]:
            if v>start and v not in path:visit(start,path+[v])
    for s in range(len(adj)):visit(s,[s])
    return out,pentagons

def normalized_atomic_bounds(N,E,b,q):
    """Exact rational enclosure of log S for the dual Potts sum S.
    For 4-regular triangle-free graph and 0<=b<1/48, 0<=q<=1.
    Lower: q^disagree >= q^(4k); log(1+t)>=t-t^2/2.
    Upper: polymer gas; drop incompatibility, log(1+w)<=w.
    Enumerate connected polymers of sizes 1,2,3 exactly and bound
    larger sets by N*16^(k-1), using spanning-tree depth-first walks.
    """
    assert 0<=b<Fraction(1,48) and 0<=q<=1
    t=3*b*q**4
    w2=b*b*(3*q**6+6*q**7)
    w3=b**3*3*(1+2*q)**2*q**8
    tail=N*16**3*(3*b)**4/(1-48*b)
    lo=N*(t-t*t/2)
    hi=N*t+E*w2+6*N*w3+tail
    assert 0<=lo<=hi
    return {"lower_fraction":str(lo),"upper_fraction":str(hi),
            "lower":float(lo),"upper":float(hi),"width":float(hi-lo),
            "tail_upper":float(tail)}


