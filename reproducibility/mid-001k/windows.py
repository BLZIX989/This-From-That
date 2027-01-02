#!/usr/bin/env python3
"""Finite CAL coordinate-source window lower certificates.
A single Ritz witness per window; not a complete spectral-projector rank claim.
Inherit verified MID-H/I beta1/beta2 intervals. Floating proposals are checked
by exact integer residuals, norm bounds, and rational overlap inequalities.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from math import isqrt
import importlib.util,json,sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('midf',root/'mid-001f/replay.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
p=f.p; I=f.I; S=f.S

def matrices(m):
    raw,ed=f.d.mesh(m)
    reps=[x for x in raw if x[0]>0 and x[2]>0]
    ids={x:i for i,x in enumerate(reps)};orbit=[];signs=[];par=[]
    for x in raw:
        a=x[0]<0;b=x[2]<0
        y=tuple(-v if (a if i<2 else b) else v for i,v in enumerate(x))
        orbit.append(ids[y]);signs.append(((-1)**b,(-1)**a));par.append((-1)**a)
    assert len(reps)*4==len(raw)
    flags={g:p.flag_matrix(g,'standard') for g in set(g for _,_,g in ed)|set(f.inv(g) for _,_,g in ed)}
    norms=[p.dot(x,x) for x in raw]
    rows=[];cols=[];vs=[];ws=[]
    for x,y,g in ed:
        for u,v,g in ((x,y,g),(y,x,f.inv(g))):
            if raw[v] not in ids:continue
            s=I(norms[u]*norms[v]).sqrt();chord=(2-2*I(p.dot(raw[u],raw[v]))/s).sqrt()
            a,b,c,e=p.scale(p.sub(p.qm(p.qc(raw[v]),raw[u]),(s,0,0,0)),1/(s*chord))
            re=((a,c),(-c,a));im=((b,e),(e,-b));flag=flags[g]
            for i,j,h,l in product(range(2),repeat=4):
                z=flag[i][j]*re[h][l];w=flag[i][j]*im[h][l]
                zr=round(z.mid()*S);wi=round(w.mid()*S)
                assert (z-F(zr,S)).mag()<=F(1,S) and (w-F(wi,S)).mag()<=F(1,S)
                rows.append(4*ids[raw[v]]+2*i+h);cols.append(4*orbit[u]+2*j+l)
                q=signs[u][l]*complex(zr,wi);vs.append(q);ws.append(par[u]*q)
    n=4*len(reps);B=coo_matrix((vs,(rows,cols)),shape=(n,n)).tocsr();C=coo_matrix((ws,(rows,cols)),shape=(n,n)).tocsr()
    for A in [B,C]:
        assert (A!=A.conj().T).nnz==0 and np.diff(A.indptr).max()<=16
        A.eliminate_zeros();f.d.exact_complex(A.data)
    coord=[]
    for x in reps:
        q=I(x[0])/I(p.dot(x,x)).sqrt();v=round(q.mid()*S)
        assert (q-F(v,S)).mag()<=F(1,S);coord.extend([v]*4)
    return B,C,np.array(coord,dtype=np.int64),F(32,S)

def norm2(v):return sum(int(x.real)**2+int(x.imag)**2 for x in v)
def sqrt_upper(x,D=10**10):
    assert x>=0
    n=isqrt((x.numerator*D*D)//x.denominator)
    return F(n+1,D)
def sqrt_lower(x,D=10**10):
    assert x>=0
    return F(isqrt((x.numerator*D*D)//x.denominator),D)
def check_vec(A,v,lam,eps):
    # adaptive integer rounding with exact binary64 dot product guard.
    a=int(max(np.abs(A.data.real).max(),np.abs(A.data.imag).max()));nnz=int(np.diff(A.indptr).max())
    T=10**8
    while True:
        W=np.rint(v.real*T)+1j*np.rint(v.imag*T);b=int(max(np.abs(W.real).max(),np.abs(W.imag).max()))
        if 2*nnz*a*b+abs(lam)*b<2**53:break
        T//=2;assert T>=10**6
    f.d.exact_complex(W);N=norm2(W);assert N
    R=A@W-lam*W;f.d.exact_complex(R)
    return W,N,sqrt_upper(F(norm2(R),S*S*N))+eps

def beta_bounds(m):
    H=json.loads((root/'mid-001h/gap-results.json').read_text());J=json.loads((root/'mid-001i/results.json').read_text())
    if str(m) in H:
        lo,hi=map(F,H[str(m)]['beta1_interval']);_,u2=map(F,H[str(m)]['beta2_interval'])
    else:lo,hi=map(F,J[str(m)]['beta1']);_,u2=map(F,J[str(m)]['beta2'])
    if str(m) in H and str(m) in J:
        a,b=map(F,J[str(m)]['beta1']);_,c=map(F,J[str(m)]['beta2']);lo=max(lo,a);hi=min(hi,b);u2=min(u2,c)
    assert lo>u2
    return lo,hi,u2

def one(m):
    B,C,X,eps=matrices(m);N=B.shape[0];lo,hi,u2=beta_bounds(m)
    E,V=eigsh(B/S,k=1,which='LA',tol=1e-11,v0=np.random.default_rng(42).normal(size=N))
    lam=round(E[0]*S);W,G,rho=check_vec(B,V[:,0],lam,eps)
    assert F(lam,S)>u2 and rho<F(lam,S)-u2
    err=2*rho/(F(lam,S)-u2)+F(1,S)
    EC,VC=eigsh(C/S,k=min(16,N-2),which='LA',tol=1e-10,v0=np.random.default_rng(43).normal(size=N))
    result={}
    # Combine near-degenerate Ritz proposals by projecting the source onto
    # their span. This is rotation-robust; each resulting vector is still
    # independently residual-checked. Retain all individual proposals.
    proposals=[(e,VC[:,k]) for k,e in enumerate(EC)]
    src=(X/S)*V[:,0]
    visited=set()
    for k,e in enumerate(EC):
        if k in visited:continue
        ids=np.flatnonzero(np.abs(EC-e)<1e-6)
        visited.update(map(int,ids))
        sub=VC[:,ids];v=sub@(sub.conj().T@src);nv=np.linalg.norm(v)
        if nv>1e-12:proposals.append((e,v/nv))
    # use single exact witness; lower bounds are rounded down to 1e-6
    for a,b in [(F(1,2),F(3)),(F(1,10),F(3))]:
        best=F(0); info=None
        for e,proposal in proposals:
            L=round(e*S);center=F(L,S)
            margin=min(center-(hi-b/(m*m)),(lo-a/(m*m))-center)
            if margin<=0:continue
            v,n,rv=check_vec(C,proposal,L,eps)
            # <v,diag(X)W> exact integer via Python arbitrary precision.
            re=im=0
            for u,w,x in zip(v,W,X):
                vr,vi,wr,wi=int(u.real),int(u.imag),int(w.real),int(w.imag);x=int(x)
                re+=x*(vr*wr+vi*wi);im+=x*(vr*wi-vi*wr)
            overlap=sqrt_lower(F(re*re+im*im,S*S*n*G))
            lb=max(F(0),overlap-err-rv/margin)**2
            if lb>best:best=lb;info=(L,margin,overlap,rv)
        low=F(best.numerator*10**6//best.denominator,10**6)
        result[f'[{a},{b}]']={'certified_lower':str(low)}
        if info:
            L,margin,overlap,rv=info
            result[f'[{a},{b}]'].update({'proposal_energy':round(m*m*(float(lam-L)/S),7),'witness_margin':float(margin),'rounded_overlap_lower':float(overlap),'residual_upper':float(rv)})
    return {'dimension':N,'ground_rank':4,'ground_error_upper':float(err),'windows':result,
            'first_16_normalized_energies_proposal':[round(m*m*(float(E[0])-x),7) for x in sorted(EC,reverse=True)]}

def main():
    check='--check' in sys.argv
    args=[x for x in sys.argv[1:] if x!='--check']
    targets=json.loads(Path(__file__).with_name('windows-results.json').read_text()) if check else None
    out={}
    for m in map(int,args or range(1,9)):
        d=one(m)
        if check:
            tar=targets[str(m)]
            assert d['dimension']==tar['dimension'] and d['ground_rank']==tar['ground_rank']
            for k,v in tar['windows'].items():
                assert F(d['windows'][k]['certified_lower'])>=F(v),(m,k,d['windows'][k],v)
            out[str(m)]=tar
        else:out[str(m)]=d
        print(m,out[str(m)],file=sys.stderr,flush=True)
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=='__main__':main()
