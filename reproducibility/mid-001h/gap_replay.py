#!/usr/bin/env python3
"""Independent signed-inertia gap enclosures for the unchanged MID-F quotient.
Floating eigensolver and LU are proposal mechanisms only. The verifier checks
integer products, residual row sums, triangular invertibility and signature.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import importlib.util
from fractions import Fraction as F
import json,sys
import numpy as np
from scipy.sparse import diags,eye,triu
from scipy.sparse.linalg import eigsh,splu
spec=importlib.util.spec_from_file_location('midf',Path(__file__).resolve().parents[1]/'mid-001f/replay.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
S=f.S;T=10**6
def cert(B,eps,t,bound=F(1,1000)):
    n=B.shape[0];fac=splu(float(t)*eye(n,format='csc',dtype=complex)-B.tocsc()/S,
        permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,options={'SymmetricMode':True})
    assert np.array_equal(fac.perm_r,fac.perm_c)
    z=fac.U.diagonal().real
    assert np.all(np.isfinite(z)) and np.all(z!=0)
    sig=np.where(z>0,1,-1);k=int((sig<0).sum())
    C=(fac.L@diags(np.sqrt(np.abs(z)))).tocsr()
    C.data=np.rint(C.data.real*T)+1j*np.rint(C.data.imag*T);C.eliminate_zeros()
    f.d.exact_complex(C.data);f.d.exact_complex(B.data)
    assert triu(C,k=1).nnz==0 and np.all(C.diagonal()!=0)
    rownorm=max(sum(int(a.real)**2+int(a.imag)**2 for a in C.data[C.indptr[i]:C.indptr[i+1]]) for i in range(n))
    diag=t*T*T;assert diag.denominator==1 and T*T%S==0
    bmax=int(max(np.abs(B.data.real).max(),np.abs(B.data.imag).max()))
    target_bound=abs(int(diag))+bmax*(T*T//S)
    assert rownorm+target_bound<2**53
    perm=np.argsort(fac.perm_r)
    target=-B[perm][:,perm]*(T*T//S)+int(diag)*eye(n,dtype=complex,format='csr')
    Ct=C.conj().T.tocsc();CJ=(C@diags(sig,dtype=np.float64)).tocsr()
    maxrow=0
    for i in range(0,n,128):
        end=min(i+128,n);G=CJ[i:end]@Ct;f.d.exact_complex(G.data)
        R=(target[i:end]-G).tocsr();f.d.exact_complex(R.data)
        maxrow=max(maxrow,max(sum(abs(int(a.real))+abs(int(a.imag)) for a in R.data[R.indptr[j]:R.indptr[j+1]]) for j in range(end-i)))
    error=F(maxrow,T*T)+eps
    # Round up to a deterministic common rational error; only this margin is recorded.
    assert error<bound,(str(error),str(bound))
    return k,bound
def lower(B,eps,V,t):
    # Exact Gram and Rayleigh compression of independently rounded proposal vectors.
    W=np.rint(V.real*S)+1j*np.rint(V.imag*S)
    f.d.exact_complex(W.ravel());f.d.exact_complex(B.data)
    a=int(max(np.abs(B.data.real).max(),np.abs(B.data.imag).max()))
    b=int(max(np.abs(W.real).max(),np.abs(W.imag).max()))
    assert 2*int(np.diff(B.indptr).max())*a*b<2**53
    BW=B@W;f.d.exact_complex(BW.ravel())
    def dot(u,v):
        return (sum(int(x.real)*int(y.real)+int(x.imag)*int(y.imag) for x,y in zip(u,v)),
                sum(int(x.real)*int(y.imag)-int(x.imag)*int(y.real) for x,y in zip(u,v)))
    k=W.shape[1];assert k in (1,2)
    G=[[dot(W[:,i],W[:,j]) for j in range(k)] for i in range(k)]
    M=[[dot(W[:,i],BW[:,j]) for j in range(k)] for i in range(k)]
    # B/S is the rational matrix; subtract transfer error eps in forms.
    Q=[[(F(M[i][j][0],S)-(t+eps)*G[i][j][0],
          F(M[i][j][1],S)-(t+eps)*G[i][j][1]) for j in range(k)] for i in range(k)]
    def positive(H):
        assert H[0][0][1]==0 and H[0][0][0]>0
        if k==2:
            assert H[1][1][1]==0 and H[1][1][0]>0 and H[0][1]==(H[1][0][0],-H[1][0][1])
            assert H[0][0][0]*H[1][1][0]>H[0][1][0]**2+H[0][1][1]**2
    positive(G);positive(Q)
def main():
    out={}
    cuts=json.loads(Path(__file__).with_name("gap-results.json").read_text())
    for m in (tuple(map(int,sys.argv[1:])) or tuple(range(1,7))):
        raw,ed=f.d.mesh(m);B,eps=f.reduced(raw,ed)
        approx,V=eigsh(B/S,k=3,which='LA',tol=1e-10,v0=np.random.default_rng(42).normal(size=B.shape[0]))
        order=np.argsort(approx)[::-1];approx=approx[order];V=V[:,order]
        print(m,approx,file=sys.stderr,flush=True)
        results=[];vals=[]
        # Fixed rational thresholds are the certificate targets, not solver output.
        target=cuts[str(m)]
        for j in (1,2):
            lo=F(target[f'beta{j}_interval'][0])
            lower(B,eps,V[:,:j],lo)
            cut=target['upper_cuts'][j-1]
            t=F(cut['t']);k,err=cert(B,eps,t,F(cut['error_bound']))
            assert k<j and k==cut['negative_count']
            results.append((t,k,err));hi=t+err
            assert lo<hi
            vals.append((lo,hi))
        gaplo=vals[0][0]-vals[1][1];gaphi=vals[0][1]-vals[1][0]
        assert gaplo>0 and gaphi>gaplo
        out[str(m)]={'reduced_dimension':B.shape[0],'upper_cuts':[{'t':str(t),'negative_count':k,'error_bound':str(e)} for t,k,e in results],
            'beta1_interval':list(map(str,vals[0])),'beta2_interval':list(map(str,vals[1])),
            'dimensionless_gap_interval':[str(gaplo),str(gaphi)],
            'm_squared_gap_interval':[str(gaplo*m*m),str(gaphi*m*m)]}
        print(f'm={m} gap bounds {out[str(m)]["m_squared_gap_interval"]}',file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
