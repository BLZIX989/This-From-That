#!/usr/bin/env python3
"""Exact finite symmetry and certified reduced top multiplicities; solver only proposes."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import importlib.util
from fractions import Fraction as F
from itertools import product
import json,sys
import numpy as np
from scipy.sparse import coo_matrix,diags,eye
from scipy.sparse.linalg import splu
spec=importlib.util.spec_from_file_location("prior",Path(__file__).resolve().parents[1]/"mid-001d/replay.py")
d=importlib.util.module_from_spec(spec);spec.loader.exec_module(d)
p=d.p; I=d.I; S=d.S; T=10**6
def permute(x,g):
    return tuple(x[g.index(i)] for i in range(4))
def flip(x,i):
    return tuple(-a if j==i else a for j,a in enumerate(x))
def inv(f):
    return tuple(f.index(i) for i in range(4))
def comp(f,g):
    return tuple(f[g[i]] for i in range(4))
def check_geometry(m,raw,ed):
    ids={x:i for i,x in enumerate(raw)}
    directed={}
    for u,v,f in ed:
        directed[u,v]=f;directed[v,u]=inv(f)
    for g,j in [((1,2,3,0),tuple((i-m)%4 for i in range(4))),((0,3,2,1),tuple((6*m-i)%4 for i in range(4)))]:
        a=[ids[permute(x,g)] for x in raw];assert len(set(a))==len(raw)
        assert all(a[x]%4==j[x%4] for x in range(len(raw)))
        for (u,v),f in directed.items():assert directed[a[u],a[v]]==comp(j,comp(f,inv(j)))
    for k in range(4):
        a=[ids[flip(x,k)] for x in raw]
        assert all(a[a[x]]==x and a[x]%4==x%4 for x in range(len(raw)))
        for (u,v),f in directed.items():assert directed[a[u],a[v]]==f
        for x in range(0,len(raw),4):assert p.det([raw[a[x+j]] for j in range(4)])==-p.det(raw[x:x+4])
    e=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    for i,j in product(range(4),repeat=2):
        c=p.scale(p.qm(p.qc(e[i]),e[j]),-1)
        assert c==(-1,0,0,0) if i==j else c==p.qm(p.qc(e[j]),e[i])
    return 6*len(directed)
def reduced(raw,ed):
    # Z1=i S0 S1 and Z2=i S2 S3, joint (+,+), pair-sign orbits.
    assert all(all(x) for x in raw)
    reps=[x for x in raw if x[0]>0 and x[2]>0]
    ids={x:i for i,x in enumerate(reps)}
    orbit=[]; signs=[]
    for x in raw:
        a=x[0]<0;b=x[2]<0
        y=tuple(-v if (a if i<2 else b) else v for i,v in enumerate(x))
        orbit.append(ids[y]);signs.append(((-1)**b,(-1)**a))
    assert len(reps)*4==len(raw)
    flags={f:p.flag_matrix(f,'standard') for f in set(f for _,_,f in ed)|set(inv(f) for _,_,f in ed)}
    norms=[p.dot(x,x) for x in raw]
    rows=[];cols=[];vals=[]
    for x,y,g in ed:
        for u,v,f in ((x,y,g),(y,x,inv(g))):
            if raw[v] not in ids:continue
            s=I(norms[u]*norms[v]).sqrt()
            chord=(2-2*I(p.dot(raw[u],raw[v]))/s).sqrt()
            a,b,c,e=p.scale(p.sub(p.qm(p.qc(raw[v]),raw[u]),(s,0,0,0)),1/(s*chord))
            re=((a,c),(-c,a));im=((b,e),(e,-b));flag=flags[f]
            for i,j,h,l in product(range(2),repeat=4):
                z=flag[i][j]*re[h][l];w=flag[i][j]*im[h][l]
                zr=round(z.mid()*S);wi=round(w.mid()*S)
                assert (z-F(zr,S)).mag()<=F(1,S) and (w-F(wi,S)).mag()<=F(1,S)
                rows.append(4*ids[raw[v]]+2*i+h);cols.append(4*orbit[u]+2*j+l)
                vals.append(signs[u][l]*complex(zr,wi))
    n=4*len(reps)
    B=coo_matrix((vals,(rows,cols)),shape=(n,n),dtype=np.complex128).tocsr()
    assert (B!=B.conj().T).nnz==0
    B.eliminate_zeros()
    return B,F(32,S)
def inertia(B,eps,t,delta):
    n=B.shape[0]
    fac=splu(float(t)*eye(n,dtype=complex,format='csc')-B.tocsc()/S,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,options={'SymmetricMode':True})
    assert np.array_equal(fac.perm_r,fac.perm_c)
    z=fac.U.diagonal().real;assert np.all(z!=0)
    sig=np.where(z>0,1,-1);neg=int(np.sum(sig<0));assert neg==1
    C=(fac.L@diags(np.sqrt(np.abs(z)))).tocsr()
    C.data=np.rint(C.data.real*T)+1j*np.rint(C.data.imag*T);C.eliminate_zeros()
    d.exact_complex(C.data);d.exact_complex(B.data)
    rownorm=max(sum(int(x.real)**2+int(x.imag)**2 for x in C.data[C.indptr[i]:C.indptr[i+1]]) for i in range(n))
    diag=t*T*T;assert diag.denominator==1 and T*T%S==0
    target_bound=int(diag)+int(max(np.abs(B.data.real).max(),np.abs(B.data.imag).max()))*(T*T//S)
    assert rownorm+target_bound<2**53,(rownorm,target_bound)
    perm=np.argsort(fac.perm_r)
    target=-B[perm][:,perm]*(T*T//S)+int(diag)*eye(n,dtype=complex,format='csr')
    Ct=C.conj().T.tocsc();CJ=(C@diags(sig,dtype=np.float64)).tocsr()
    maxrow=0
    for k in range(0,n,128):
        stop=min(k+128,n);G=CJ[k:stop]@Ct;d.exact_complex(G.data)
        R=(target[k:stop]-G).tocsr();d.exact_complex(R.data)
        maxrow=max(maxrow,max(sum(abs(int(z.real))+abs(int(z.imag)) for z in R.data[R.indptr[i]:R.indptr[i+1]]) for i in range(stop-k)))
    assert F(maxrow,T*T)+eps<delta,(maxrow,delta)
    return {'negative_columns':neg,'residual_plus_rounding_below':'3/1000','integer_product_bound_below':2**53,'threshold':str(t+delta)}
def main():
    assert np.finfo(np.float64).nmant==52
    out={}
    # The finite tests do not imply eventual rank four.
    cuts={1:3100,2:3380,3:3412,4:3424,5:3428,6:3430}
    selected=tuple(map(int,sys.argv[1:])) or tuple(cuts)
    for m in selected:
        raw,ed=d.mesh(m);count=check_geometry(m,raw,ed)
        B,eps=reduced(raw,ed)
        t=F(cuts[m],1000);delta=F(3,1000)
        cert=inertia(B,eps,t,delta);d.lower(B,eps,t+delta)
        out[str(m)]={'cells':len(raw),'directed_symmetry_checks':count,'quotient_dimension':B.shape[0],'standard_top_complex_rank':4,**cert}
        print(f'm={m}: verified',file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
