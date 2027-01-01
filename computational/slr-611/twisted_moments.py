#!/usr/bin/env python3
"""Twisted spin-2 comparator, fixed magnetization sectors; finite numerical tests.
No original-electronic identification. N=4,6 replay; N=8 new.
"""
import argparse, json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, cg
def sector(N,M,allstates,digits,powers):
    select=digits.sum(axis=1)==M+2*N
    b=allstates[select]; d=digits[select]; z=d.astype(float)-2
    index=np.full(len(allstates),-1,dtype=np.int32);index[b]=np.arange(len(b))
    diag=np.zeros(len(b)); rr=[];cc=[];vv=[]
    for j in range(N):
        k=(j+1)%N; sign=-1 if k==0 else 1
        diag+=z[:,j]*z[:,k]
        for a,c in [(j,k),(k,j)]:
            good=(d[:,a]<4)&(d[:,c]>0); col=np.flatnonzero(good)
            row=index[b[good]+powers[a]-powers[c]]
            amp=sign*.5*np.sqrt((6-z[good,a]*(z[good,a]+1))*(6-z[good,c]*(z[good,c]-1)))
            rr.append(row);cc.append(col);vv.append(amp)
    H=sp.coo_matrix((np.concatenate(vv+[diag]),(np.concatenate(rr+[np.arange(len(b))]),np.concatenate(cc+[np.arange(len(b))]))),shape=(len(b),len(b))).tocsr()
    if (H-H.T).nnz:assert np.max(np.abs((H-H.T).data))<1e-12
    return b,d,index,H
def low(H):
    if H.shape[0]<=3:
        e,v=np.linalg.eigh(H.toarray());return e[:2],v[:,:2]
    return eigsh(H,k=2,which="SA",tol=1e-11,v0=np.cos(np.arange(H.shape[0])+.3))
def run(N):
    powers=5**np.arange(N,dtype=np.int64); states=np.arange(5**N,dtype=np.int64);digits=((states[:,None]//powers)%5).astype(np.int8)
    ground=None; mins={}
    # Spin flip symmetry makes M and -M spectra identical.
    for M in range(2*N+1):
        b,d,idx,H=sector(N,M,states,digits,powers); ev,V=low(H)
        mins[M]=float(ev[0])
        if ground is None or ev[0]<ground[0]-1e-9:ground=(ev[0],M,b,d,H,V[:,0],float(ev[1]-ev[0]) if len(ev)>1 else None)
    E0,M,b,d,H,g,gap=ground
    assert M==0, "ground not in M=0; projected degenerate multiplet treatment required"
    assert min(mins[m]-E0 for m in mins if m)>1e-8 and gap>1e-8
    coeff=np.cos(np.pi*np.arange(N)/N);coeff/=np.linalg.norm(coeff)
    m0=m1=m3=mi=0.;resid=0.
    for dm in (-1,1):
        bt,dt,idx,Ht=sector(N,dm,states,digits,powers)
        f=np.zeros(len(bt))
        for j in range(N):
            good=d[:,j]>0 if dm==-1 else d[:,j]<4
            z=d[good,j].astype(float)-2; dest=idx[b[good]+dm*powers[j]]
            np.add.at(f,dest,.5*coeff[j]*np.sqrt(6-z*(z+dm))*g[good])
        K=Ht-E0*sp.eye(Ht.shape[0]); Kf=K@f; m0+=float(f@f);m1+=float(f@Kf)*N;m3+=float(Kf@(K@Kf))*N**3
        x,info=cg(N*K,f,rtol=1e-11,atol=0,maxiter=8000)
        assert info==0
        resid=max(resid,np.linalg.norm(N*(K@x)-f)); mi+=float(f@x)
    A=N*4*4*np.sin(np.pi/(2*N))**2; S=m0*m0/(mi*m1);mean=m1/m0
    assert 0<S<=1+1e-8
    return dict(N=N,dimension_full=int(5**N),dimension_M0=len(b),E0_J1=float(E0),ground_residual=float(np.linalg.norm(H@g-E0*g)),sector_minima=mins,M0=m0,M1=m1,Mminus1=mi,M3=m3,A=float(A),M0_over_A=float(m0/A),M1_over_A=float(m1/A),Mminus1_over_A=float(mi/A),coherence=S,mean_energy=mean,M3_over_M1=m3/m1,linear_residual=float(resid),lower_R30=float(S*max(0,1-mean/30)**2))
def main():
    a=argparse.ArgumentParser();a.add_argument("--sizes",nargs="+",type=int,default=[4,6,8]);a.add_argument("--out",type=Path,default=Path(__file__).with_name("twisted_results.json"));args=a.parse_args()
    rows=[]
    for n in args.sizes:
        row=run(n);rows.append(row);print(n,row["coherence"],row["mean_energy"],row["M0_over_A"],row["lower_R30"],flush=True)
    args.out.write_text(json.dumps(dict(scope="finite twisted spin-two comparator, J=N, antiperiodic k_phys=pi",rows=rows),indent=2,sort_keys=True)+"\n")
if __name__=="__main__":main()
