#!/usr/bin/env python3
"""All dominant-coordinate sign boundaries, exact dyadic simplex certificate.
Inherit MID-J integer matrix enclosure and MID-E signed-factor verifier.
Floating eigensolvers propose only; exact integer residuals certify each node.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import sys,json
from pathlib import Path
from itertools import product
from math import gcd
from functools import reduce
from fractions import Fraction as F
from collections import defaultdict,Counter
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mid-001j'))
import separator_replay as j
e=j.e
TARGET=F(34419,10000)
LOWER=j.LOWER

def point(i,other,free,c,N):
    z=[0]*4
    for k,v in zip(free,c):z[k]=v
    z[other]=2*N-sum(c)
    g=reduce(gcd,z)
    return tuple(v//g for v in z)

def subdiv(vertices):
    # Coordinates are integer lattice vertices at denominator N. New lattice
    # denominator is 2N. Split each segment or triangle by edge midpoints.
    n=len(vertices)
    twice=lambda v:tuple(2*x for x in v)
    mid=lambda a,b:tuple(x+y for x,y in zip(a,b))
    if n==2:
        a,b=vertices;q=mid(a,b)
        return [(twice(a),q),(q,twice(b))]
    assert n==3
    a,b,c=vertices;p=mid(a,b);q=mid(a,c);r=mid(b,c)
    return [(twice(a),p,q),(p,twice(b),r),(q,r,twice(c)),(p,q,r)]

def replay():
    T=e.standard_templates(e.p);byF=defaultdict(list)
    for (F0,rr),_ in T.items():byF[F0].append(rr)
    out={};total=0;maxb=F(0)
    for i in range(4):
        other=(i+2)%4
        for support,pairs in sorted(byF.items()):
            if other not in support:continue
            free=tuple(k for k in support if k%2!=i%2);dim=len(free)
            rings=sorted({r for pair in pairs for r in pair})
            for ring in rings:
                for _,_,d,_ in ring[1]:
                    assert any(sum(a*b for a,b in zip(n,d))==0 for n in product(*[(1,) if t in support else (-1,0,1) for t in range(4)]))
            verts=tuple([tuple(0 for _ in free)]+[tuple(int(k==l) for k in range(dim)) for l in range(dim)])
            cells=[verts];N=1;cache={};counts=Counter();bound=F(0)
            while cells:
                assert N<=512,(i,support,N)
                corners={cell:[point(i,other,free,c,N) for c in cell] for cell in cells}
                pts=sorted({z for vs in corners.values() for z in vs if z not in cache})
                for b in range(0,len(pts),128):
                    p=pts[b:b+128];Z=np.array(p,dtype=np.int64)
                    U={(r,s):e.upper(j.standard_matrix(Z,r,s),F(96,j.S)) for r in rings for s in (-1,1)}
                    mh=np.maximum.reduce([U[pair[0],s]+U[pair[1],s] for pair in pairs for s in (-1,1)])
                    cache.update((z,F(int(h),2*j.H)) for z,h in zip(p,mh))
                bad=[]
                # Pair-square distance <= 1/(2N²); variance <= d/(4(d+1)N²).
                rem=F(12*dim,5*(dim+1)*N*N)
                for cell,vs in corners.items():
                    b=max(cache[z] for z in vs)+rem
                    if b<=TARGET:
                        counts[N]+=1;bound=max(bound,b)
                    else:
                        assert dim>0,(i,support,b)
                        bad.extend(subdiv(cell))
                cells=bad;N*=2
            assert sum(F(c,n**dim) for n,c in counts.items())==1
            nmat=len(cache)*len(rings)*2;total+=nmat;maxb=max(maxb,bound)
            out[str((i,support))]={'dimension':dim,'templates':len(pairs),'nodes':len(cache),'signed_matrices':nmat,'leaves':dict(sorted(counts.items())),'upper':str(bound)}
            print(i,support,out[str((i,support))],file=sys.stderr,flush=True)
    assert len(out)==32 and maxb<=TARGET<LOWER
    return {'boundary':'z_i=0; z_(i+2)>=1/2, all four i, all clipped support sets containing i+2','target':str(TARGET),'max_leaf_upper':str(maxb),'limiting_edge_lower':str(LOWER),'margin_at_least':str(LOWER-TARGET),'signed_ring_matrices':total,'strata':out}

if __name__=='__main__':print(json.dumps(replay(),indent=2,sort_keys=True))
