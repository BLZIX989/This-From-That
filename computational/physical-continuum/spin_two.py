"""Untwisted periodic S=2 chain, J=1. Numerical Ritz checks, not gap enclosures."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

def build(n,M):
    powers=5**np.arange(n,dtype=np.int64)
    labels=np.arange(5**n,dtype=np.int32)
    total=np.zeros(len(labels),np.int8)
    for p in powers: total+=(labels//p%5).astype(np.int8)-2
    codes=labels[total==M]; del labels,total
    ms=(codes[:,None]//powers%5).astype(np.int16)-2
    index=np.full(5**n,-1,np.int32); index[codes]=np.arange(len(codes),dtype=np.int32)
    diag=np.einsum('ij,ij->i',ms,np.roll(ms,-1,axis=1),dtype=np.int32)
    ii=np.arange(len(codes),dtype=np.int32)
    rows=[ii];cols=[ii];values=[diag.astype(float)]
    for a in range(n):
        b=(a+1)%n
        for i,j in ((a,b),(b,a)):
            src=np.flatnonzero((ms[:,i]<2)&(ms[:,j]>-2)).astype(np.int32)
            dst=index[codes[src]+powers[i]-powers[j]]
            w=np.sqrt(((6-ms[src,i]*(ms[src,i]+1))*(6-ms[src,j]*(ms[src,j]-1))).astype(float))/2
            assert np.min(dst)>=0
            rows.append(dst);cols.append(src);values.append(w)
    H=coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(len(codes),)*2).tocsr()
    assert (H-H.T).nnz==0
    return H,codes,ms,powers

def spectrum(H,k,seed):
    E,U=eigsh(H,k=k,which='SA',tol=1e-11,ncv=24,v0=np.random.default_rng(seed).normal(size=H.shape[0]))
    order=np.argsort(E); E=E[order]; U=U[:,order]
    residuals=[float(np.linalg.norm(H@U[:,i]-E[i]*U[:,i])) for i in range(k)]
    assert max(residuals)<1e-7
    return E,U,residuals

def solve(n):
    H,c,m,p=build(n,0)
    E,U,r=spectrum(H,2,120+n)
    del H
    H1,c1,_,_=build(n,1)
    F,V,r1=spectrum(H1,1,220+n)
    index=np.full(5**n,-1,np.int32);index[c1]=np.arange(len(c1),dtype=np.int32)
    # S_tot^+ tests S(S+1) for M=0, and independently intertwines the sectors.
    raise_U=np.zeros((len(c1),2))
    for i in range(n):
        src=np.flatnonzero(m[:,i]<2);dst=index[c[src]+p[i]]
        coeff=np.sqrt((6-m[src,i]*(m[src,i]+1)).astype(float))
        raise_U[dst,:]+=U[src,:]*coeff[:,None]
    s2=np.sum(raise_U**2,axis=0)
    assert abs(s2[0])<1e-10 and abs(s2[1]-2)<1e-7 and abs(E[1]-F[0])<1e-7
    overlap=abs(float(V[:,0]@raise_U[:,1]))/np.sqrt(s2[1])
    assert abs(overlap-1)<1e-6
    return dict(N=n,dimension_M0=len(c),dimension_M1=len(c1),E0_J=float(E[0]),E1_M0_J=float(E[1]),E0_M1_J=float(F[0]),gap_J=float(E[1]-E[0]),gap_M1_J=float(F[0]-E[0]),residual_ground_J=r[0],residual_excited_J=r[1],residual_M1_J=r1[0],S2_ground=float(s2[0]),S2_excited=float(s2[1]),triplet_overlap=float(overlap))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--sizes',type=int,nargs='+',default=[4,6,8,10]);ap.add_argument('--output',type=Path,default=Path('results'));args=ap.parse_args()
    out=args.output;out.mkdir(parents=True,exist_ok=True); rows=[]
    for n in args.sizes:
        assert 4<=n<=10 and n%2==0
        rows.append(solve(n));print(json.dumps(rows[-1]),flush=True)
        (out/'spin_two.json').write_text(json.dumps(rows,indent=2)+'\n')
        with (out/'spin_two.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
