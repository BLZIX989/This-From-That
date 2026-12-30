"""Independent numerical check in archived physical one-orbit two-cell model.
Gauge-fix the one V4 link to identity; impose diagonal V4 on matter, with
electric term kappa(I-average relative translations). At fixed N_up=N_dn=4.
Use the particle-hole odd block for resolvents. Numerical, not interval proof.
"""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh,splu
from exchange_certificate import annih,create
def translate(b,g,which):
    p=[i//8*8+2*((i%8//2)^g)+i%2 if i//8 in which else i for i in range(16)]
    l=[p[i] for i in range(16) if b>>i&1]
    return sum(1<<i for i in l),(-1)**sum(l[i]>l[j] for i in range(len(l)) for j in range(i+1,len(l)))
def ph(b):
    c=b;sig=1
    for f in range(8):
        t=(b>>(2*f))&3
        if t==0:c^=3<<(2*f)
        elif t==3:c^=3<<(2*f);sig=-sig
        elif f<4:sig=-sig
    return c,sig
def maxabs(A):return float(np.max(np.abs(A.data),initial=0))
def hop(b,src,dst):
    q=annih(b,src)
    if q:
        t=create(q[0],dst)
        if t:return t[0],t[1]*q[1]
def matrix(entries,n):
    r,c,v=zip(*entries);return sp.coo_matrix((v,(r,c)),shape=(n,n)).tocsr()
def main():
    B=[sum(1<<(2*i) for i in u)+sum(1<<(2*i+1) for i in d) for u,d in product(combinations(range(8),4),repeat=2)]
    idx={b:i for i,b in enumerate(B)};seen=set();r=[];c=[];v=[];dim=0
    for b in B:
        if b in seen:continue
        orbit={}
        for g in range(4):
            t,s=translate(b,g,(0,1));orbit[t]=orbit.get(t,0)+s
        seen.update(orbit); n=np.sqrt(sum(s*s for s in orbit.values()))
        if n:
            for t,s in orbit.items():
                if s:r.append(idx[t]);c.append(dim);v.append(s/n)
            dim+=1
    P=sp.coo_matrix((v,(r,c)),shape=(len(B),dim)).tocsr()
    assert maxabs(P.T@P-sp.eye(dim))<1e-13
    H0=[];T=[];K=[];C=[]
    u=np.zeros(len(B))
    for i,b in enumerate(B):
        bad=sum(((b>>(2*f))&3) in (0,3) for f in range(8))
        if bad==0:
            na=(b&0x55).bit_count()
            u[i]=(-1)**na/comb(4,na)
        H0.append((i,i,bad/2+1))
        for g in range(4):
            t,s=translate(b,g,(1,));H0.append((idx[t],i,-s/4))
        for m in range(8):
            for f,src,dst in ((1,m,m+8),(-1,m+8,m)):
                t=hop(b,src,dst)
                if t:T.append((idx[t[0]],i,t[1]));K.append((idx[t[0]],i,f*t[1]))
        t,s=ph(b);C.append((idx[t],i,s))
    def proj(q):
        A=matrix(q,len(B));Ap=(P.T@A@P).tocsr()
        assert maxabs(A@P-P@Ap)<1e-12
        return Ap
    H0,T,K,C=map(proj,(H0,T,K,C))
    assert maxabs(H0-H0.T)<1e-12 and maxabs(T-T.T)<1e-12 and maxabs(K+K.T)<1e-12
    assert maxabs(C@C-sp.eye(dim))<1e-12 and maxabs(C@T-T@C)<1e-12 and maxabs(C@H0-H0@C)<1e-12 and maxabs(C@K+K@C)<1e-12
    # Odd eigenspace basis of signed permutation C, re-normalized exactly in floating point.
    seen=set();rr=[];cc=[];vv=[];nd=0
    C=C.tocsc()
    for i in range(dim):
        if i in seen:continue
        v=C[:,i];j=v.indices[0];sg=v.data[0]
        assert v.nnz==1 and abs(abs(sg)-1)<1e-12
        seen.update((i,j))
        if i==j:
            if sg<0:rr.append(i);cc.append(nd);vv.append(1);nd+=1
        else:
            rr.extend((i,j));cc.extend((nd,nd));vv.extend((1/np.sqrt(2),-sg/np.sqrt(2)));nd+=1
    O=sp.coo_matrix((vv,(rr,cc)),shape=(dim,nd)).tocsr()
    assert maxabs(O.T@O-sp.eye(nd))<1e-12 and maxabs(C@O+O)<1e-12
    u=P.T@u;u/=np.linalg.norm(u)
    rows=[]
    for a in (.3,.1,.05,.02,.01,.005):
        H=H0+a*T
        e,psi=eigsh(H,k=1,which='SA',v0=u,tol=1e-12,maxiter=100000)
        e=float(e[0]);psi=psi[:,0]
        err=float(np.linalg.norm(H@psi-e*psi)); parity=float(np.linalg.norm(C@psi-psi))
        assert err<1e-8 and parity<1e-7
        v=O.T@(a*K@psi) # omit global i, which drops from all quadratic weights
        odd=(O.T@H@O-e*sp.eye(nd)).tocsc()
        lu=splu(odd); x=lu.solve(v); y=lu.solve(x)
        diam=-a*float(psi@(T@psi))
        chi0=2*float(v@x)
        # K^-3 quadratic = (K^-1 v, K^-2 v)
        P2=2*float(x@y)
        res=max(float(np.linalg.norm(odd@x-v)),float(np.linalg.norm(odd@y-x)))
        assert abs(diam-chi0)<1e-8 and res<1e-8
        row=dict(a=a,ground_energy=e,ground_residual=err,parity_error=parity,
                 diamagnetic=diam,paramagnetic=chi0,ward_error=abs(diam-chi0),
                 dynamic_coefficient_over_a_squared=P2/a**2,resolvent_residual=res)
        rows.append(row); print(row,flush=True)
    assert abs(rows[-1]['dynamic_coefficient_over_a_squared']-55/8)<.02
    out=dict(full_Mz0_dimension=len(B),physical_dimension=dim,odd_dimension=nd,
             U=1,kappa=1,hbar=1,exact_small_hopping_coefficient='55/8',rows=rows)
    Path(__file__).with_name('current_numerical_results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
