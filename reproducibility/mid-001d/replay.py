#!/usr/bin/env python3
"""Deterministic finite CAL spectral certificates. Solvers propose, integer residuals certify."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import importlib.util
from pathlib import Path
from collections import defaultdict
from itertools import product, combinations
from fractions import Fraction as F
import json
import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh, splu
spec=importlib.util.spec_from_file_location("prior",Path(__file__).resolve().parents[1]/"mid-001c/replay.py")
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
I=p.I
S=10**7
T=10**7
def mesh(m):
    base=[tuple((1 if s==0 else -1)*int(i==j) for j in range(4)) for i in range(4) for s in range(2)]
    verts=[];keys={};mid=[];raw=[];eta=[]
    for signs in product(range(2),repeat=4):
        t=tuple(2*i+s for i,s in enumerate(signs))
        for cell in p.chamber(m):
            ids=[]
            for x in cell:
                w=p.bary(x,m);key=tuple((i,a) for i,a in zip(t,w) if a)
                if key not in keys:
                    keys[key]=len(verts);verts.append(tuple(sum(w[i]*base[t[i]][j] for i in range(4)) for j in range(4)))
                ids.append((sum(x)%4,keys[key]))
            assert set(i for i,_ in ids)==set(range(4))
            ids=tuple(j for _,j in sorted(ids));mid.append(ids)
            mat=[verts[i] for i in ids];d=p.det(mat);assert d
            eta.append(1 if d>0 else -1)
            c=tuple(sum(w[j] for w in mat) for j in range(4))
            raw.extend(p.sub(p.scale(c,5),p.scale(w,4)) for w in mat)
    assert len(raw)==64*m**3
    fs=defaultdict(list);edges=[]
    for a,t in enumerate(mid):
        for i,j in combinations(range(4),2):edges.append((4*a+i,4*a+j,p.trans(i,j)))
        for i in range(4):fs[tuple(sorted(t[:i]+t[i+1:]))].append((a,i))
    for _,inc in sorted(fs.items()):
        (a,i),(b,j)=inc;f=p.projectivity(mid[a],mid[b]);assert f[i]==j
        edges.append((4*a+i,4*b+j,f))
    assert len(edges)==2*len(raw)
    directed={}
    for u,v,f in edges:
        assert p.parity(f)==-eta[u//4]*eta[v//4]
        assert (u,v) not in directed and (v,u) not in directed
        directed[u,v]=f;directed[v,u]=tuple(f.index(i) for i in range(4))
    ids={x:i for i,x in enumerate(raw)};assert len(ids)==len(raw)
    r=[ids[p.qc(x)] for x in raw]
    assert all(r[r[i]]==i for i in range(len(r)))
    for (u,v),f in directed.items():
        assert directed[r[u],r[v]]==f
        assert p.qm(p.qc(raw[r[v]]),raw[r[u]])==p.qm(raw[v],p.qc(raw[u]))
        assert p.dot(raw[u],raw[v])==p.dot(raw[r[u]],raw[r[v]])
    return raw,edges
def adjacency(raw,edges,kind):
    d=2 if kind=='standard' else 1;k=2*d;n=len(raw)*k
    flags={f:p.flag_matrix(f,kind) for f in set(f for _,_,f in edges)}
    norms=[p.dot(x,x) for x in raw]
    rows=[];cols=[];vals=[]
    for u,v,f in edges:
        s=I(norms[u]*norms[v]).sqrt()
        chord=(2-2*I(p.dot(raw[u],raw[v]))/s).sqrt()
        q=p.scale(p.sub(p.qm(p.qc(raw[v]),raw[u]),(s,0,0,0)),1/(s*chord))
        a,b,c,e=q
        re=((a,c),(-c,a));im=((b,e),(e,-b));flag=flags[f]
        for i,j,h,l in product(range(d),range(d),range(2),range(2)):
            x=flag[i][j]*re[h][l];y=flag[i][j]*im[h][l]
            xr=round(x.mid()*S);yi=round(y.mid()*S)
            assert (x-F(xr,S)).mag()<=F(1,S) and (y-F(yi,S)).mag()<=F(1,S)
            rr=v*k+i*2+h;cc=u*k+j*2+l
            rows.extend((rr,cc));cols.extend((cc,rr));vals.extend((complex(xr,yi),complex(xr,-yi)))
    B=coo_matrix((vals,(rows,cols)),shape=(n,n),dtype=np.complex128).tocsr()
    assert B.nnz==len(vals) and (B!=B.conj().T).nnz==0
    assert np.diff(B.indptr).max()<=4*k
    B.eliminate_zeros()
    return B,F(8*k,S)
def exact_complex(z):
    assert z.dtype==np.complex128 and np.all(np.isfinite(z)) and np.all(z.real==np.rint(z.real)) and np.all(z.imag==np.rint(z.imag))
def lower(B,eps,lo):
    _,V=eigsh(B/S,k=1,which='LA',tol=1e-10,v0=np.random.default_rng(42).normal(size=B.shape[0]))
    v=np.rint(V[:,-1].real*S)+1j*np.rint(V[:,-1].imag*S)
    exact_complex(v);exact_complex(B.data)
    a=int(max(np.abs(B.data.real).max(),np.abs(B.data.imag).max()))
    b=int(max(np.abs(v.real).max(),np.abs(v.imag).max()))
    assert 2*int(np.diff(B.indptr).max())*a*b<2**53
    w=B@v;exact_complex(w)
    num=sum(int(x.real)*int(y.real)+int(x.imag)*int(y.imag) for x,y in zip(v,w))
    den=sum(int(x.real)**2+int(x.imag)**2 for x in v)
    assert den>0 and F(num,S*den)-eps>lo
def upper(B,eps,hi):
    n=B.shape[0];margin=F(1,1000)
    M=float(hi-margin)*eye(n,dtype=complex,format='csc')-B.tocsc()/S
    fac=splu(M,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,options={'SymmetricMode':True})
    assert np.array_equal(fac.perm_r,fac.perm_c)
    d=fac.U.diagonal().real;assert np.all(d>0)
    C=(fac.L@diags(np.sqrt(d))).tocsr()
    C.data=np.rint(C.data.real*T)+1j*np.rint(C.data.imag*T);C.eliminate_zeros()
    exact_complex(C.data)
    # Cauchy-Schwarz bounds the absolute sum of all real/imaginary
    # elementary products in any entry of C C*: hence complex binary64
    # multiplication/addition on these integers is exact, in any order.
    rownorm=max(sum(int(x.real)**2+int(x.imag)**2 for x in C.data[C.indptr[i]:C.indptr[i+1]]) for i in range(n))
    diag=(hi-margin)*T*T;assert diag.denominator==1 and T*T%S==0
    target_bound=max(int(diag),int(max(np.abs(B.data.real).max(),np.abs(B.data.imag).max()))*(T*T//S))
    assert rownorm+target_bound<2**53
    perm=np.argsort(fac.perm_r)
    target=-B[perm][:,perm]*(T*T//S)+int(diag)*eye(n,dtype=complex,format='csr')
    Ct=C.conj().T.tocsc()
    maxrow=0
    for k in range(0,n,128):
        stop=min(k+128,n);G=C[k:stop]@Ct;exact_complex(G.data)
        R=(target[k:stop]-G).tocsr();exact_complex(R.data)
        maxrow=max(maxrow,max(sum(abs(int(z.real))+abs(int(z.imag)) for z in R.data[R.indptr[i]:R.indptr[i+1]]) for i in range(stop-k)))
    assert F(maxrow,T*T)+eps<margin
def main():
    assert np.finfo(np.float64).nmant==52
    cert={}
    for m,l0,h0,ls in [(3,3413,3416,3426),(4,3418,3421,3430),(5,3420,3424,3432)]:
        raw,ed=mesh(m)
        A,eps=adjacency(raw,ed,'trivial');lower(A,eps,F(l0,1000));upper(A,eps,F(h0,1000))
        B,eps=adjacency(raw,ed,'standard');lower(B,eps,F(ls,1000))
        cert[str(m)]={'fine_cells':len(raw),'edges':len(ed),'directed_reflection_checks':2*len(ed),'trivial_and_sign_enclosure':[str(F(l0,1000)),str(F(h0,1000))],'standard_lower':str(F(ls,1000)),'relative_gap_lower':str(F(ls-h0,1000))}
        print(f'm={m}: verified',file=__import__('sys').stderr)
    print(json.dumps(cert,indent=2,sort_keys=True))
if __name__=='__main__':main()
