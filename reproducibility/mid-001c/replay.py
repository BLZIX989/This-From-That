#!/usr/bin/env python3
"""CAL direct radial-affine-center experiment on closed 16-cell REC-E meshes.
Exact rational intervals and verified integer Cholesky/Rayleigh certificates.
NumPy only proposes certificates; no unverified numerical edge is output as a bound.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import itertools as it
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
import json
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

# Closed rational interval arithmetic, exact endpoints.
class I:
    __slots__=("l","u")
    def __init__(self,l=0,u=None):
        if isinstance(l,I): self.l,self.u=l.l,l.u;return
        self.l=F(l); self.u=F(l if u is None else u);assert self.l<=self.u
    def __add__(a,b):
        b=I(b);return I(a.l+b.l,a.u+b.u)
    __radd__=__add__
    def __neg__(a):return I(-a.u,-a.l)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);x=[a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u];return I(min(x),max(x))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b);assert b.l*b.u>0;return a*I(1/b.u,1/b.l)
    def __rtruediv__(a,b):return I(b)/a
    def sqrt(a):
        assert a.l>=0
        s=10**24
        def floor(x):return isqrt((x.numerator*s*s)//x.denominator)
        return I(F(floor(a.l),s),F(floor(a.u)+1,s))
    def mid(a):return (a.l+a.u)/2
    def mag(a):return max(abs(a.l),abs(a.u))
    def away(a):return min(abs(a.l),abs(a.u)) if a.l*a.u>0 else F(0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def qm(a,b):
    x,u=a[0],a[1:];y,v=b[0],b[1:]
    return (x*y-dot(u,v),)+add(add(scale(u,y),scale(v,x)),cross(u,v))
def qc(a):return (a[0],)+scale(a[1:],-1)
def det(a):
    return sum((-1)**sum(p[i]>p[j] for i,j in it.combinations(range(4),2))*prod(a[i][p[i]] for i in range(4)) for p in it.permutations(range(4)))
def prod(a):
    z=1
    for x in a:z*=x
    return z
def parity(p):return (-1)**sum(p[i]>p[j] for i,j in it.combinations(range(4),2))
def trans(i,j):
    p=list(range(4));p[i],p[j]=p[j],p[i];return tuple(p)
def projectivity(a,b):
    shared=set(a)&set(b);assert len(shared)==3
    k=next(x for x in b if x not in shared)
    return tuple(b.index(x if x in shared else k) for x in a)
def chamber(m):
    for a in it.product(range(m),repeat=3):
        for p in it.permutations(range(3)):
            x=list(a);chain=[tuple(x)]
            for i in p:x[i]+=1;chain.append(tuple(x))
            if all(tuple(sorted(x))==x for x in chain):yield chain
def bary(x,m):return tuple(b-a for a,b in zip((0,)+x,x+(m,)))
def mesh(m):
    # Same global integer barycentric keys, ordered Freudenthal mesh and
    # inherited terminal frames as REC-E. Base 16-cell vertices +/- e_i.
    v=[tuple((1 if s==0 else -1)*int(i==j) for j in range(4)) for i in range(4) for s in range(2)]
    verts=[];keys={};mid=[];coords=[];orient=[]
    for signs in it.product(range(2),repeat=4):
        t=tuple(2*i+s for i,s in enumerate(signs))
        for cell in chamber(m):
            ids=[]
            for x in cell:
                l=bary(x,m);k=tuple((i,a) for i,a in zip(t,l) if a)
                if k not in keys:
                    keys[k]=len(verts);verts.append(tuple(sum(l[i]*v[t[i]][j] for i in range(4)) for j in range(4)))
                ids.append(keys[k])
            ids=tuple(sorted(ids));mid.append(ids)
            mat=[verts[i] for i in ids];sg=det(mat);assert sg!=0
            orient.append(1 if sg>0 else -1)
            c=tuple(sum(w[j] for w in mat) for j in range(4))
            coords.extend(sub(scale(c,5),scale(w,4)) for w in mat)
    assert len(mid)==16*m**3
    fs=defaultdict(list)
    edges=[]
    for a,t in enumerate(mid):
        for i,j in it.combinations(range(4),2):edges.append((4*a+i,4*a+j,trans(i,j)))
        for i in range(4):fs[t[:i]+t[i+1:]].append((a,i))
    assert len(fs)==2*len(mid)
    exterior=[]
    for _,inc in sorted(fs.items()):
        assert len(inc)==2
        (a,i),(b,j)=inc;p=projectivity(mid[a],mid[b])
        assert p[i]==j
        exterior.append((4*a+i,4*b+j,p));edges.append(exterior[-1])
    assert len(edges)==2*len(coords)
    assert all(parity(p)==-orient[u//4]*orient[v//4] for u,v,p in edges)
    norms=[I(dot(x,x)).sqrt() for x in coords]
    centers=[tuple(I(y)/n for y in x) for x,n in zip(coords,norms)]
    return coords,centers,norms,edges,exterior
def inverse(mat):
    n=len(mat);r=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(mat)]
    for j in range(n):
        k=next(i for i in range(j,n) if r[i][j]);r[j],r[k]=r[k],r[j]
        r[j]=[x/r[j][j] for x in r[j]]
        for i in range(n):
            if i!=j:
                c=r[i][j];r[i]=[a-c*b for a,b in zip(r[i],r[j])]
    return [row[n:] for row in r]
def tangent_lines(raw,centers,norms):
    lines=[]
    for k in range(0,len(raw),4):
        # N satisfies N dot p_i=1, so raw_i dot N=norm(raw_i).
        inv=inverse(raw[k:k+4]);N=tuple(dot(row,norms[k:k+4]) for row in inv)
        for i in range(k,k+4):lines.append(sub(N,centers[i]))
    return lines
def reflect(w,p,q):
    d=sub(p,q)
    return sub(w,scale(d,2*dot(w,d)/dot(d,d)))
def geometry(m):
    raw,p,n,edges,ext=mesh(m);lines=tangent_lines(raw,p,n)
    # Certified incompatibility from the wedge of transported and target
    # local lines. Record the strongest squared-sine lower bound.
    best=F(0);wit=None;certified=0
    for u,v,_ in ext:
        w=reflect(lines[u],p[u],p[v]);z=lines[v]
        wedge=[w[i]*z[j]-w[j]*z[i] for i,j in it.combinations(range(4),2)]
        lo=sum(x.away()**2 for x in wedge)
        upper=dot(lines[u],lines[u]).u*dot(z,z).u
        assert upper>0
        value=lo/upper
        if value>0:certified+=1
        if value>best:best=value;wit=[u,v]
    # m=1 exact geometric gluing: each exterior edge is a coordinate
    # reflection, carrying its cluster's normal and center to the other.
    if m==1:
        for u,v,_ in ext:
            dif=[i for i in range(4) if raw[u][i]!=raw[v][i]]
            assert len(dif)==1
            i=dif[0];assert raw[u][i]==-raw[v][i]
            a=raw[4*(u//4):4*(u//4)+4];b=raw[4*(v//4):4*(v//4)+4]
            assert {tuple(-x if j==i else x for j,x in enumerate(z)) for z in a}==set(b)
        assert certified==0
    else:assert certified>0 and best>F(1,100)
    # Coarse parent graph connected, thus global kernel determined by one root.
    seen={0};todo=[0];adj=defaultdict(list)
    for u,v,_ in edges:adj[u].append(v);adj[v].append(u)
    for u in todo:
        for v in adj[u]:
            if v not in seen:seen.add(v);todo.append(v)
    assert len(seen)==len(raw)
    floor100=int(best*100)
    return {'fine_cells':len(raw),'edges':len(edges),'exterior_edges':len(ext),'orientation_checks':len(edges),'exterior_line_incompatibilities_certified':certified,'witness_edge':wit,'witness_squared_sine_lower_bound':str(F(floor100,100)),'global_sign_adjoint_kernel_dimension':1 if m==1 else 0}
# Three pair partitions, quotient S4 action. Exact orthonormal standard fiber.
partitions=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
def flag_matrix(p,kind):
    if kind=='trivial':return [[I(1)]]
    if kind=='sign':return [[I(parity(p))]]
    image=[partitions.index(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in x))) for x in partitions]
    V=[(I(1)/I(2).sqrt(),-I(1)/I(2).sqrt(),I(0)),(I(1)/I(6).sqrt(),I(1)/I(6).sqrt(),-I(2)/I(6).sqrt())]
    return [[sum(V[a][image[k]]*V[b][k] for k in range(3)) for b in range(2)] for a in range(2)]
S=10**7
def spin_real(q):
    a,b,c,d=q
    # realify [[a+ib,c+id],[-c+id,a-ib]]
    re=((a,c),(-c,a));im=((b,d),(d,-b))
    return [[re[i][j] if i<2 and j<2 else -im[i][j-2] if i<2 else im[i-2][j] if j<2 else re[i-2][j-2] for j in range(4)] for i in range(4)]
def adjacency(raw,p,edges,kind):
    d=2 if kind=='standard' else 1
    n=len(raw)*4*d;B=np.zeros((n,n),dtype=np.int64)
    for u,v,f in edges:
        # q_yx exact, from normalized centers. Use intervals throughout.
        chord=dot(sub(p[u],p[v]),sub(p[u],p[v])).sqrt()
        q=scale(sub(qm(qc(p[v]),p[u]),(1,0,0,0)),1/chord)
        mat=spin_real(q);flag=flag_matrix(f,kind)
        for a,b,i,j in it.product(range(d),range(d),range(4),range(4)):
            z=flag[a][b]*mat[i][j];k=round(z.mid()*S)
            assert (z-F(k,S)).mag()<=F(1,S)
            r=(v*d+a)*4+i;c=(u*d+b)*4+j
            B[r,c]=B[c,r]=k
    return B
def verify_max(B,lo,hi):
    # B/S approximates the true symmetric A entrywise within 1/S.
    # ||A-B/S|| <= n/S. Float eigsh and Cholesky are only proposals.
    # Products of integer-valued binary64 factors are exact provided
    # the sum of absolute products is strictly below 2**53. Assert
    # that bound and check each row of the exact integer residual.
    n=len(B);eps=F(n,S);margin=F(1 if n<1024 else 2,1000);T=500000
    lo,hi=F(lo),F(hi)
    M=B.astype(float)/S
    sp=csr_matrix(M)
    _,V=eigsh(sp,k=1,which="LA",tol=1e-10,v0=np.random.default_rng(42).standard_normal(n))
    v=np.rint(V[:,-1]*S).astype(np.int64)
    assert n*int(np.max(np.abs(B)))*int(np.max(np.abs(v)))<2**62
    Bv=B@v
    num=sum(int(a)*int(b) for a,b in zip(v,Bv));den=sum(int(a)**2 for a in v)
    assert den>0 and F(num,S*den)-eps>lo
    M*=-1
    M[np.diag_indices(n)]+=float(hi-margin)
    C=np.linalg.cholesky(M)
    C0=np.rint(C*T)
    assert C0.dtype==np.float64 and np.finfo(np.float64).nmant==52 and np.all(np.isfinite(C0))
    assert n*int(np.max(np.abs(C0)))**2<2**53
    assert T*T%S==0
    diag=(hi-margin)*T*T;assert diag.denominator==1
    # Check blocks to avoid retaining two additional dense matrices.
    maxrow=0
    for k in range(0,n,128):
        stop=min(k+128,n)
        prodmat=C0[k:stop]@C0.T
        assert np.all(prodmat==np.rint(prodmat))
        R=-B[k:stop]*(T*T//S)-prodmat.astype(np.int64)
        R[np.arange(stop-k),np.arange(k,stop)]+=int(diag)
        # residual integer row sum (Python ints, no overflow).
        maxrow=max(maxrow,max(sum(abs(int(x)) for x in row) for row in R))
    residual=F(maxrow,T*T)
    assert residual+eps<margin, (n,float(residual),float(eps))
    return {'lower':str(lo),'upper':str(hi),'dimension_realified':n,'verified_positive_margin':True}
def main():
    gs={str(m):geometry(m) for m in [1,2]}
    bands={}
    for m in (1,2):
        raw,p,_,edges,_=mesh(m)
        # Upper/lower endpoints are predetermined rational numbers.
        for kind,lo,hi in ([('trivial','3.352','3.355'),('standard','3.352','3.355')] if m==1 else [('trivial','3.401','3.405'),('standard','3.413','3.418')]):
            B=adjacency(raw,p,edges,kind)
            bands[f'm={m}/{kind}']=verify_max(B,lo,hi)
            if kind=='trivial':
                # Oriented sign flag adjacency is unitarily equivalent to -A_triv.
                bands[f'm={m}/sign']=verify_max(-B,lo,hi)
            del B
    assert F(bands['m=2/standard']['lower'])-max(F(bands['m=2/trivial']['upper']),F(bands['m=2/sign']['upper']))==F(1,125)
    print(json.dumps({'scope':'closed 16-cell direct CAL radial-affine-center meshes; exact intervals; no interacting diagonalization or continuum spectrum','geometries':gs,'adjacency_top_enclosures':bands,'m2_standard_relative_gap_to_trivial_and_sign_lower_bound':'1/125'},sort_keys=True,indent=2))
if __name__=='__main__':main()
