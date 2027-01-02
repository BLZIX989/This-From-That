#!/usr/bin/env python3
"""Exact adaptive certificate of the balanced alternating-coordinate separator.
MID-E templates and integer Cholesky verifier are unchanged. Every leaf of each
parameter face is certified by a rational grid upper bound plus Taylor remainder.
Floating point only proposes rounded entries and Cholesky factors.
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
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mid-001e'))
import replay as e
S=e.S; H=e.H
TARGET=F(344205,100000)
LOWER=F(34421,10000)

def standard_matrix(z,ring,sg):
    # MID-E tensor rounding, with arbitrary-precision checks if the integer
    # square products exceed int64. No floating-point error enters the result.
    B=np.zeros((len(z),64,64),complex);diag,edges=ring
    for x in diag:B[:,4*x:4*x+4,4*x:4*x+4]=S*np.eye(4)
    for x,y,d,f in edges:
        # Bound integer cross product and squared norm before computing.
        assert 3*int(np.abs(z).max())*max(map(abs,d))<10**8
        v=e.vec(z,d);N=np.sum(v*v,axis=1);assert np.all(N>0)
        mag=np.abs(v);k=np.rint(S*mag/np.sqrt(N)[:,None]).astype(np.int64)
        assert np.all(k>=0) and np.all(k<=S)
        if int(N.max())*(S+2)**2>=2**63:
            n=N.astype(object)[:,None];kk=k.astype(object);mm=mag.astype(object)
        else:n=N[:,None];kk=k;mm=mag
        sq=S*S*mm*mm
        assert np.all(np.maximum(kk-1,0)**2*n<=sq) and np.all(sq<=(kk+1)**2*n)
        a,b,c=(sg*np.sign(v)*k).T
        qr=np.zeros((len(z),2,2),dtype=np.int64);qi=qr.copy()
        qr[:,0,1]=b;qr[:,1,0]=-b;qi[:,0,0]=a;qi[:,1,1]=-a;qi[:,0,1]=c;qi[:,1,0]=c
        fl=np.array([[round(t.mid()*S) for t in row] for row in e.flags[f]],dtype=np.int64)
        assert np.max(np.abs(fl))<=S
        assert all((e.flags[f][i][j]-F(int(fl[i,j]),S)).mag()<=F(1,S) for i,j in product(range(2),repeat=2))
        Q=((fl[None,:,None,:,None]*qr[:,None,:,None,:]+S//2)//S).reshape(-1,4,4)
        Q=Q+1j*((fl[None,:,None,:,None]*qi[:,None,:,None,:]+S//2)//S).reshape(-1,4,4)
        B[:,4*y:4*y+4,4*x:4*x+4]=Q;B[:,4*x:4*x+4,4*y:4*y+4]=Q.conj().transpose(0,2,1)
    return B

def point(groups,coords,N):
    z=[0]*4; k=0
    for group in groups:
        if len(group)==1:z[group[0]]=N
        else:
            i=coords[k];k+=1
            z[group[0]]=i;z[group[1]]=N-i
    g=reduce(gcd,z);return tuple(x//g for x in z)

def certify():
    T=e.standard_templates(e.p); byF=defaultdict(list)
    for (support,rr),_ in T.items():byF[support].append(rr)
    out={};allmax=F(0);total=0
    for support, pairs in sorted(byF.items()):
        groups=[tuple(i for i in support if i%2==j) for j in (0,1)]
        if not all(groups):continue
        dim=sum(len(g)==2 for g in groups)
        rings=sorted({r for pair in pairs for r in pair})
        for ring in rings:
            for _,_,d,_ in ring[1]:
                assert any(sum(a*b for a,b in zip(n,d))==0 for n in product(*[(1,) if i in support else (-1,0,1) for i in range(4)]))
        cache={}; counts=Counter(); bound=F(0)
        # Disjoint dyadic cells, cover whole product; dimension zero is a point.
        N=1;cells=[(0,)*dim]
        while cells:
            assert N<=1024, (support,N)
            corners={cell:[point(groups,tuple(a+b for a,b in zip(cell,offset)),N) for offset in product((0,1),repeat=dim)] for cell in cells}
            points=sorted({z for vs in corners.values() for z in vs if z not in cache})
            for i in range(0,len(points),128):
                batch=points[i:i+128]; Z=np.array(batch,dtype=np.int64)
                U={(r,s):e.upper(standard_matrix(Z,r,s),F(96,S)) for r in rings for s in (-1,1)}
                mh=np.maximum.reduce([U[p[0],s]+U[p[1],s] for p in pairs for s in (-1,1)])
                cache.update((z,F(int(h),2*H)) for z,h in zip(batch,mh))
            bad=[]
            # Each free interval contributes at most 1/(8 N²) to the
            # barycentric variance; MID-E Taylor coefficient is 48/5.
            rem=F(6*dim,5*N*N)
            for cell,vs in corners.items():
                b=max(cache[z] for z in vs)+rem
                if b<=TARGET:
                    counts[N]+=1;bound=max(bound,b)
                else:
                    assert dim>0,(support,b)
                    bad.extend(tuple(2*x+y for x,y in zip(cell,offset)) for offset in product((0,1),repeat=dim))
            cells=bad;N*=2
        assert sum(F(c,n**dim) for n,c in counts.items())==1
        nmat=len(cache)*len(rings)*2;total+=nmat;allmax=max(allmax,bound)
        out[str(support)]={'dimension':dim,'templates':len(pairs),'unique_nodes':len(cache),'signed_matrices':nmat,'leaves':dict(sorted(counts.items())),'certified_upper':str(bound)}
        print(support, out[str(support)],file=sys.stderr,flush=True)
    assert len(out)==9 and allmax<=TARGET<LOWER
    # Same independent recurrent interior lower witness as MID-E.
    assert F(e.standard_lower()['standard_bloch_lower'])==LOWER
    return {'separator':'|z0|+|z2|=|z1|+|z3|; normalized unsigned barycentric sum=1',
            'target_upper':str(TARGET),'max_leaf_upper':str(allmax),'limiting_edge_lower':str(LOWER),
            'margin_at_least':str(LOWER-TARGET),'signed_ring_matrices':total,'strata':out}

if __name__=='__main__': print(json.dumps(certify(),sort_keys=True,indent=2))
