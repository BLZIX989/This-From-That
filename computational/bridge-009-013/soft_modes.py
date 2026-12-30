#!/usr/bin/env python3
"""Independent sparse implementation of the spin-2 twisted exchange ring.
J=1, additive -4N is omitted. Finite Ritz estimates, not interval bounds.
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python soft_modes.py.
"""
import json, os, sys, time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, cg

# All nonzero matrix elements are from SzSz and (S+S-+S-S+)/2.
def build(N, magnetization):
    powers=5**np.arange(N,dtype=np.int64)
    labels=np.arange(5**N,dtype=np.int32)
    total=np.zeros(len(labels),np.int8)
    for p in powers: total+=(labels//p%5).astype(np.int8)-2
    codes=labels[total==magnetization]; del labels,total
    m=(codes[:,None]//powers%5).astype(np.int16)-2
    index=np.full(5**N,-1,np.int32); index[codes]=np.arange(len(codes),dtype=np.int32)
    diag=np.einsum('ij,ij->i',m,np.roll(m,-1,axis=1),dtype=np.int32)
    ii=np.arange(len(codes),dtype=np.int32)
    rows=[ii]; cols=[ii]; vals=[diag.astype(float)]
    for a in range(N):
        b=(a+1)%N
        for i,j in ((a,b),(b,a)):
            src=np.flatnonzero((m[:,i]<2)&(m[:,j]>-2)).astype(np.int32)
            dst=index[codes[src]+powers[i]-powers[j]]
            rad=(6-m[src,i]*(m[src,i]+1))*(6-m[src,j]*(m[src,j]-1))
            w=np.sqrt(rad.astype(np.float64))/2
            rows.append(dst);cols.append(src);vals.append(w*(-1 if a==N-1 else 1))
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(codes),len(codes))).tocsr()
    assert (H-H.T).nnz==0
    return H,codes,m,index,powers

def eig(H,k,seed):
    E,U=eigsh(H,k=k,which='SA',tol=2e-11,ncv=24,v0=np.random.default_rng(seed).normal(size=H.shape[0]))
    i=np.argsort(E); E=E[i]; U=U[:,i]
    return E,U,[float(np.linalg.norm(H@U[:,i]-E[i]*U[:,i])) for i in range(k)]

def moments(H,E,v):
    w=H@v-E*v; return float(v@v),float(v@w),float(w@w)

def main(N):
    t=time.time(); H,c,m,ix,pw=build(N,0); e,U,res=eig(H,2,100+N); E=e[0]; psi=U[:,0].copy(); del U
    # Test spin inversion, which equates positive and negative magnetization response.
    invert=ix[(5**N-1)-c]; inversion=float(psi@psi[invert]); assert abs(abs(inversion)-1)<1e-6
    # Bond transverse energy in rotated frame. U(1) makes x and y expectations equal.
    bond=[]
    for i in range(N):
        j=(i+1)%N; src=np.flatnonzero((m[:,i]<2)&(m[:,j]>-2)); dst=ix[c[src]+pw[i]-pw[j]]
        coeff=np.sqrt(((6-m[src,i]*(m[src,i]+1))*(6-m[src,j]*(m[src,j]-1))).astype(np.float64))
        xy=float(np.dot(psi[dst],coeff*psi[src]))*(-1 if i==N-1 else 1)
        zz=float(np.dot(psi**2,m[:,i]*m[:,j])); bond.append((xy,zz))
    assert abs(sum(x+y for x,y in bond)-E)<1e-7
    # New axial slow-mode benchmark alongside previously archived axial staggered excitation.
    axial=[]
    for k in range(1,N//2+1):
        f=np.cos(2*np.pi*k*np.arange(N)/N); f/=np.linalg.norm(f)
        v=(m@f)*psi; v-=psi*(psi@v); g,b,c2=moments(H,E,v)
        predicted=-.5*sum((f[(i+1)%N]-f[i])**2*xy for i,(xy,zz) in enumerate(bond))
        axial.append(dict(k=k,g=g,m1=b,m2=c2,m1_comm=predicted,defect=abs(b-predicted),rayleigh=b/g))
    # Corrected axial staggered source pole, using the same Lanczos convention as BRIDGE-011.
    from scipy.linalg import eigh_tridiagonal
    f=(-1.)**np.arange(N)/np.sqrt(N); v=(m@f)*psi; v-=psi*(psi@v)
    weight=v@v; q=v/np.sqrt(weight); prev=np.zeros_like(q); beta=0.; aa=[]; bb=[]; poles=[]
    for i in range(60):
        w=H@q-E*q-beta*prev; alpha=q@w; w-=alpha*q; w-=psi*(psi@w); bn=np.linalg.norm(w); aa.append(alpha)
        if i+1 in (10,20,40,60):
            en,z=eigh_tridiagonal(aa,bb); wt=weight*z[0,:]**2; inverse=wt/en; j=np.argmax(inverse)
            poles.append(dict(steps=i+1,energy=float(en[j]),weight=float(wt[j]),chi=float(2*sum(inverse)),fraction=float(inverse[j]/sum(inverse)),ritz_residual=float(bn*abs(z[-1,j]))))
        if bn<1e-13: break
        bb.append(bn); prev,q=q,w/bn; beta=bn
    del H,ix
    H1,c1,m1,ix1,pw1=build(N,1); e1,U1,res1=eig(H1,1,200+N); del U1,m1,c1
    result=[]
    # collinear antiperiodic transverse source, lowest nonzero connection eigenvalue.
    for phase in [0,np.pi/2]:
        f=np.cos(np.pi*np.arange(N)/N+phase); f/=np.linalg.norm(f)
        v=np.zeros(H1.shape[0]);
        for i in range(N):
            src=np.flatnonzero(m[:,i]<2); dst=ix1[c[src]+pw[i]]
            v[dst]+=f[i]*np.sqrt((6-m[src,i]*(m[src,i]+1)).astype(np.float64))*psi[src]
        # Q=Sx=(S++S-)/2 and +/- sectors equal: multiply positive sector by 1/sqrt(2).
        v/=np.sqrt(2)
        g,b,c2=moments(H1,E,v); lam=4*np.sin(np.pi/(2*N))**2
        d=np.roll(f,-1)-f; d[-1]=f[0]+f[-1]; predicted=-.5*sum(d[i]**2*(xy/2+zz) for i,(xy,zz) in enumerate(bond))
        # CG in M=1, provided numerical spectrum has positive separation from M=0 ground.
        from scipy.sparse.linalg import LinearOperator
        A=LinearOperator(H1.shape,matvec=lambda w:H1@w-E*w,dtype=float)
        w,info=cg(A,v,rtol=2e-10,atol=1e-13,maxiter=1500)
        rr=float(np.linalg.norm(A@w-v)); chi=float(2*v@w)
        result.append(dict(phase=float(phase),lambda_geo=lam,g=g,m1=b,m2=c2,m1_comm=predicted,defect=abs(b-predicted),bound=4*lam,rayleigh=b/g,chi=chi,cg_info=int(info),cg_residual=rr,scaled_g=g/lam,scaled_chi=chi/lam,M1_edge_Ritz_estimate=float(e1[0]-E)))
    out=dict(N=N,dimension_M0=len(c),E0=float(E),E1_M0=float(e[1]),M0_gap=float(e[1]-E),M1_gap=float(e1[0]-E),residual_M0=res,residual_M1=res1,inversion=inversion,bond=bond,axial=axial,poles=poles,transverse=result,seconds=time.time()-t)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    p=Path(__file__).with_name('soft_modes.json'); records=[]
    for N in map(int,sys.argv[1:] or ['4','6','8','10']):
        records.append(main(N));p.write_text(json.dumps(records,indent=2)+'\n')
