#!/usr/bin/env python3
"""Periodic four-flag V4 model, exact gauge-fixed orbit basis. hbar=1."""
import argparse, itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh_tridiagonal
from scipy.special import logsumexp

def build(N,rho,M):
    # bit permutation by flag translation on sites >= start
    tables=[[sum(((b>>f)&1)<<(f^g) for f in range(4)) for b in range(16)] for g in range(4)]
    def shift(b,g,start=0):
        for x in range(start,N):
            t=4*x; b=(b&~(15<<t))|(tables[g][(b>>t)&15]<<t)
        return b
    def canon(b): return min(shift(b,g) for g in range(4))
    reps=[]
    for occ in itertools.combinations(range(4*N),M):
        b=sum(1<<i for i in occ)
        if canon(b)==b: reps.append(b)
    orbits={b:len({shift(b,g) for g in range(4)}) for b in reps}
    states=[(b,h) for b in reps for h in range(4)]
    idx={v:i for i,v in enumerate(states)}
    rows=[];cols=[];vals=[]
    def add(i,b,h,v):
        c=canon(b); j=idx[c,h]
        rows.append(j);cols.append(i);vals.append(v*np.sqrt(orbits[states[i][0]]/orbits[c]))
    for i,(b,h) in enumerate(states):
        d=0.
        for x in range(N):
            y=(x+1)%N
            for f in range(4):
                a=4*x+f; z=4*y+(f^h if x==N-1 else f)
                if ((b>>a)^(b>>z))&1:
                    d-=2; add(i,b^(1<<a)^(1<<z),h,2.)
            # shift link coordinate by g; restore tree gauge by translating suffix
            d+=rho
            for g in range(4):
                c=shift(b,g,x+1) if x<N-1 else b
                add(i,c,h^g,-rho/4)
        add(i,b,h,d)
    H=coo_matrix((vals,(rows,cols)),shape=(len(states),)*2).tocsr()
    err=H-H.T
    assert not err.nnz or np.max(np.abs(err.data))<1e-10
    return H,states

def run(N,rho,alpha,L,tau,m,steps,M):
    H,states=build(N,rho,M); D=H.shape[0]; J=alpha*N
    # Resolve all ground degeneracies within selected magnetization sector.
    n=min(8,D-1)
    while True:
        e,V=eigsh(H,k=n,which='SA',tol=1e-11,v0=np.random.default_rng(42).normal(size=D))
        ix=np.argsort(e);e=e[ix];V=V[:,ix]; mask=e-e[0]<1e-8
        if not mask[-1]:break
        if n>=D-1:raise RuntimeError('Ground multiplicity unresolved')
        n=min(2*n,D-1)
    E0=e[0]; gs=V[:,mask]; omega=gs[:,0]
    k=2*np.pi*m/N; kp=2*np.pi*abs(m)/L; A=J*.25*4*np.sin(k/2)**2
    phase=np.exp(1j*k*np.arange(N)); q=np.array([.5/np.sqrt(N)*sum(phase[x]*(2-bin((b>>(4*x))&15).count('1')) for x in range(N)) for b,h in states])
    f=q*omega; f-=gs@(gs.conj().T@f); M0=np.vdot(f,f).real
    if M0<1e-14:raise RuntimeError('Probe has zero connected weight')
    v=f/np.sqrt(M0); basis=[]; a=[]; b=[]; prev=np.zeros_like(v); beta=0.
    for j in range(min(steps,D)):
        basis.append(v.copy()); z=H@v-E0*v-beta*prev; aj=np.vdot(v,z).real; a.append(aj);z-=aj*v
        for _ in range(2):
            for u in basis:z-=np.vdot(u,z)*u
        bn=np.linalg.norm(z)
        if bn<1e-11 or j+1==min(steps,D):break
        b.append(bn);prev,v=v,z/bn;beta=bn
    e,U=eigh_tridiagonal(a,b); E=J*e; w=abs(U[0])**2
    if min(E)<-1e-7:raise RuntimeError('Negative excitation Ritz energy')
    logw=np.full_like(w,-np.inf);np.log(w,out=logw,where=w>0)
    ell=logw-tau*E; lz=logsumexp(ell); p=np.exp(ell-lz); mean=p@E; var=p@((E-mean)**2)
    print(f'N={N} rho={rho} down_spins={M} dimension={D} ground={E0:.12g} multiplicity_estimate={sum(mask)}')
    print(f'ground_residual={np.linalg.norm(H@omega-E0*omega):.3g} steps={len(a)} terminal_beta={bn:.3g}')
    print(f'G={M0/A*np.exp(lz):.12g} energy={mean:.12g} v={mean/kp:.12g} P={var/mean**2:.12g} B={tau*tau*var:.12g}')
    print(f'lowest_Ritz_fraction={p[0]:.12g} M1/A={M0/A*(w@E):.12g}')
    if D<=400:
        ee,UU=np.linalg.eigh(H.toarray()); ww=abs(UU.conj().T@f)**2; EE=J*(ee-E0); exact=np.dot(ww,np.exp(-tau*EE))/A
        print(f'dense_G={exact:.12g} absolute_error={abs(exact-M0/A*np.exp(lz)):.3g}')
        assert np.isclose(exact,M0/A*np.exp(lz),rtol=1e-7,atol=1e-12)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--N',type=int,default=4);p.add_argument('--rho',type=float,default=1);p.add_argument('--alpha',type=float,default=1);p.add_argument('--L',type=float,default=1);p.add_argument('--tau',type=float,default=.1);p.add_argument('--m',type=int,default=1);p.add_argument('--steps',type=int,default=60);p.add_argument('--down',type=int);a=p.parse_args()
    if a.N<2 or a.N>4 or a.N%2 or a.m%a.N==0 or min(a.alpha,a.L,a.tau)<=0 or a.rho<0 or a.steps<1:p.error('Use even N=2 or 4, nonzero lattice momentum, positive scales and nonnegative rho')
    M=2*a.N if a.down is None else a.down
    if not 0<M<4*a.N:p.error('Invalid down-spin count')
    run(a.N,a.rho,a.alpha,a.L,a.tau,a.m,a.steps,M)
