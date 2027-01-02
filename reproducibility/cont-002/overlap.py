#!/usr/bin/env python3
"""Exact cell-average overlap on the dyadic REC-E decorated reference tetrahedron."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json
from replay import rec

def determinant(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]))
def solve(A,b):
    D=determinant(A)
    if not D:return None
    return tuple(determinant([r[:j]+[b[i]]+r[j+1:] for i,r in enumerate(A)])/D for j in range(3))
def hull(pts,ij):
    pts=sorted(pts,key=lambda p:(p[ij[0]],p[ij[1]]))
    def cross(a,b,c):
        i,j=ij
        return (b[i]-a[i])*(c[j]-a[j])-(b[j]-a[j])*(c[i]-a[i])
    def half(seq):
        out=[]
        for p in seq:
            while len(out)>1 and cross(out[-2],out[-1],p)<=0:out.pop()
            out.append(p)
        return out
    return half(pts)[:-1]+half(reversed(pts))[:-1]
def fraction(t,i):
    # Variables are fine-cell local coordinates mu_1,mu_2,mu_3.
    A=[([F(-int(j==k)) for j in range(3)],F(0)) for k in range(3)]+[([F(1)]*3,F(1))]
    for j in range(4):
        if j==i:continue
        v=[x[i]-x[j] for x in t]
        A.append(([x-v[0] for x in v[1:]],-v[0]))
    def dot(a,x):return sum(u*v for u,v in zip(a,x))
    V=set()
    for ix in combinations(A,3):
        p=solve([a for a,b in ix],[b for a,b in ix])
        if p is not None and all(dot(a,p)<=b for a,b in A):V.add(p)
    if len(V)<4:return F(0)
    center=tuple(sum(p[k] for p in V)/len(V) for k in range(3))
    seen=set();vol=F(0)
    for a,b in A:
        face=frozenset(p for p in V if dot(a,p)==b)
        if len(face)<3 or face in seen:continue
        seen.add(face)
        for ij in combinations(range(3),2):
            h=hull(face,ij)
            if len(h)>=3:break
        else:continue
        for j in range(1,len(h)-1):
            vol+=abs(determinant([[p[k]-center[k] for k in range(3)] for p in (h[0],h[j],h[j+1])]))
    return vol
def main():
    cells=[]
    for u in rec.chamber(2,3):
        t=[tuple(F(x,2) for x in rec.bary(v,2)) for v in u]
        c=tuple(sum(x)/4 for x in zip(*t))
        for j in range(4):cells.append(t[:j]+t[j+1:]+[c])
    P=[[fraction(t,i) for i in range(4)] for t in cells]
    assert len(P)==32 and all(sum(r)==1 for r in P)
    assert all(sum(r[i] for r in P)==8 for i in range(4))
    G=[[sum(r[i]*r[j] for r in P)/8 for j in range(4)] for i in range(4)]
    lower=min(2*G[i][i]-1 for i in range(4))
    assert lower>0 and any(sum(x>0 for x in r)>1 for r in P)
    assert all(sum(r)==1 for r in G)
    # Explicit independent rational eigenvector checks.
    row=[F(645,900),F(107,900),F(41,900),F(107,900)]
    assert G==[[row[(j-i)%4] for j in range(4)] for i in range(4)]
    for v,lam in [([1,1,1,1],F(1)),([1,-1,1,-1],F(118,225)),([1,0,-1,0],F(151,225)),([0,1,0,-1],F(151,225))]:
        assert [sum(r[j]*v[j] for j in range(4)) for r in G]==[lam*x for x in v]
    out={'overlap_fraction_rows':P,'gram':G,'gershgorin_lower':lower,'mixed_rows':sum(sum(x>0 for x in r)>1 for r in P)}
    print(json.dumps(out,default=str,indent=2))
if __name__=='__main__':main()
