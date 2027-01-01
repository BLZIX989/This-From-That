#!/usr/bin/env python3
"""Exact rational diagnostics of CAL.524 triangle and spin selection; no fitted spectra."""
import itertools as it
import json
from fractions import Fraction as F

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def muls(a,k): return tuple(k*x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def qm(a,b):
    x,u=a[0],a[1:]; y,v=b[0],b[1:]
    return (x*y-dot(u,v),)+add(add(muls(u,y),muls(v,x)),cross(u,v))
def qc(a): return (a[0],)+muls(a[1:],-1)
ONE=(F(1),F(0),F(0),F(0))
ZERO=(F(0),)*4
def stereo_inv(t):
    r=dot(t,t)
    return ((r-1)/(r+1),)+muls(t,2/(r+1))
def uq(p,i,j):
    # Unnormalized source i -> target j, positive chord norm omitted.
    return sub(qm(qc(p[j]),p[i]),ONE)
def hol(p,i,j,k): return qm(uq(p,k,i),qm(uq(p,j,k),uq(p,i,j)))
def transpose_label(i,j):
    p=list(range(3));p[i],p[j]=p[j],p[i];return p
def std_matrix(p):
    # Sum-zero plane basis e0-e2, e1-e2.
    cols=[]
    for k in range(2):
        c=[F(0)]*3;c[p[k]]+=1;c[p[2]]-=1;cols.append(c[:2])
    return [list(row) for row in zip(*cols)]
def reflected(v):
    den=dot(v,v);assert den>0
    return [[2*v[i]*v[j]/den-int(i==j) for j in range(3)] for i in range(3)]
def mat_rank(a):
    a=[list(map(F,r)) for r in a];rank=0
    for j in range(len(a[0])):
        piv=next((i for i in range(rank,len(a)) if a[i][j]),None)
        if piv is None:continue
        a[rank],a[piv]=a[piv],a[rank]
        s=a[rank][j];a[rank]=[v/s for v in a[rank]]
        for i in range(len(a)):
            if i!=rank:
                s=a[i][j]
                if s:a[i]=[x-s*y for x,y in zip(a[i],a[rank])]
        rank+=1
        if rank==len(a):break
    return rank
def nullity(ts,kind):
    d=2 if kind=='standard' else 1
    rows=[]
    for i,j in it.combinations(range(3),2):
        R=reflected(sub(ts[j],ts[i]))
        Q=std_matrix(transpose_label(i,j)) if kind=='standard' else [[F(1 if kind=='trivial' else -1)]]
        for a in range(3):
            for b in range(d):
                row=[F(0)]*(3*d)
                for c in range(3):row[c*d+b]+=R[a][c]
                for e in range(d):row[a*d+e]-=Q[e][b]
                rows.append(row)
    return 3*d-mat_rank(rows)
def axis_normal(ts):
    v=sub(ts[1],ts[0]);w=sub(ts[2],ts[0]);n=cross(v,w)
    if dot(n,n)==0:
        n=next(cross(v,e) for e in [(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1))] if dot(cross(v,e),cross(v,e)))
    return n
examples={
 'equilateral':([(1,0,0),(0,1,0),(0,0,1)],[0,1,1]),
 'irregular':([(1,0,0),(0,1,0),(0,0,2)],[0,1,0]),
 'collinear':([(1,0,0),(2,0,0),(3,0,0)],[1,2,0]),
 'antipodal_root_pair':([(0,0,0),(1,0,0),(0,2,0)],[0,1,0]),
}
out={}
triangle_checks=0
for name,(raw,expected) in examples.items():
    ts=[tuple(map(F,t)) for t in raw]
    p=[ONE]+[stereo_inv(t) for t in ts]
    assert len(set(p))==4 and all(dot(q,q)==1 for q in p)
    # Check all oriented rooted triangles without choosing one favored root.
    for i,j,k in it.permutations(range(4),3):
        H=hol(p,i,j,k)
        d2=dot(uq(p,i,j),uq(p,i,j))*dot(uq(p,j,k),uq(p,j,k))*dot(uq(p,k,i),uq(p,k,i))
        assert d2>0 and dot(H,H)==d2
        assert H[0]==0 and qm(H,H)==muls(ONE,-d2)
        assert uq(p,i,j)==qc(uq(p,j,i))
        triangle_checks+=1
    # Root-based exact numerator/axis, chord ratio, sign anti-conjugacy.
    n=(F(0),)+axis_normal(ts)
    for i,j in it.combinations(range(1,4),2):
        H=hol(p,0,i,j);v=sub(ts[j-1],ts[i-1])
        k=2*(1-p[i][0])*(1-p[j][0])
        assert H==(F(0),)+muls(v,k)
        assert qm(n,H)==muls(qm(H,n),-1)
        assert dot(v,v)*dot(sub(p[i],ONE),sub(p[i],ONE))*dot(sub(p[j],ONE),sub(p[j],ONE))==4*dot(sub(p[i],p[j]),sub(p[i],p[j]))
    dims=[nullity(ts,k) for k in ['trivial','sign','standard']]
    assert dims==expected
    out[name]={'stereographic_side_lengths_squared':[str(dot(sub(ts[j],ts[i]),sub(ts[j],ts[i]))) for i,j in it.combinations(range(3),2)],'adjoint_parallel_dimensions_per_copy':dims}
# Algebraic floor comparison: sqrt(3)<16/9, since 3<256/81.
assert F(3)<F(16,9)**2
# All exact half-integer triangle holonomies have eigenangles +/-pi/2,
# whose cube roots give maximum real part sqrt(3)/2.
# Finite flag permutation check: all rooted cluster triangles return a transposition.
def compose(a,b):return tuple(a[b[i]] for i in range(4))
def trans(i,j):
    p=list(range(4));p[i],p[j]=p[j],p[i];return tuple(p)
for i,j,k in it.permutations(range(4),3):
    p=compose(trans(k,i),compose(trans(j,k),trans(i,j)))
    assert p==trans(j,k) and compose(p,p)==tuple(range(4))
print(json.dumps({'certificate':'MID.001B exact rational finite diagnostics','distinct_center_examples':len(examples),'oriented_triangle_checks':triangle_checks,'flag_triangle_checks':24,'root_axis_and_chord_checks':3*len(examples),'adjoint_nullity_checks':3*len(examples),'half_integer_floor':'(3/2)*(2-sqrt(3))','examples':out,'scope':'exact finite algebra, not actual refined mesh calibration or interacting diagonalization'},indent=2,sort_keys=True))
