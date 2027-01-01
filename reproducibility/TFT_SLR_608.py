#!/usr/bin/env python3
"""Matrix-free momentum reduction of tft_solver.py. N=2,4,6; fixed Sz=0.
Ground search in all momenta (unless --ground-zero); residual bounds conditional
on ground identification. No sparse Hamiltonian except optional N<=4 benchmark.
"""
import argparse, itertools, csv
import numpy as np
from numba import njit
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.linalg import eigh_tridiagonal

@njit(cache=True)
def shift(b,g,start,N):
    for x in range(start,N):
        t=4*x; a=(b>>t)&15; c=0
        for f in range(4): c|=((a>>f)&1)<<(f^g)
        b=(b&~(15<<t))|(c<<t)
    return b
@njit(cache=True)
def canon(b,N):
    return min(b,shift(b,1,0,N),shift(b,2,0,N),shift(b,3,0,N))
@njit(cache=True)
def translate(b,h,N):
    return ((b<<4)&((1<<(4*N))-1))|shift(b>>(4*(N-1)),h,0,1)
@njit(cache=True)
def orbit(b,h,N):
    a=canon(b,N); c=a; rmin=0; ell=N
    for r in range(1,N+1):
        c=canon(translate(c,h,N),N)
        if c==canon(b,N): ell=r; break
        if c<a: a=c; rmin=r
    g=1
    for j in range(1,4):
        if shift(a,j,0,N)==a: g+=1
    return a,(-rmin)%ell,ell,4//g
@njit(cache=True)
def make_basis(N):
    # Gosper enumeration, sorted by packed key 4*b+h.
    M=2*N; b=(1<<M)-1; limit=1<<(4*N)
    keys=[]; lengths=[]; sizes=[]
    while b<limit:
        if canon(b,N)==b:
            for h in range(4):
                a,r,l,g=orbit(b,h,N)
                if a==b: keys.append(4*b+h); lengths.append(l); sizes.append(g*l)
        c=b&-b; t=b+c; b=(((t^b)>>2)//c)|t
    return np.array(keys,np.int64),np.array(lengths,np.int64),np.array(sizes,np.int64)
@njit(cache=True)
def add(out,keys,sizes,i,b,h,amp,v,N,m):
    a,r,l,g=orbit(b,h,N)
    if (m*l)%N: return
    j=np.searchsorted(keys,4*a+h)
    if j>=len(keys) or keys[j]!=4*a+h: raise ValueError('missing orbit')
    out[j]+=amp*v*np.sqrt(sizes[i]/sizes[j])*np.exp(2j*np.pi*m*r/N)
@njit(cache=True)
def action(v,keys,sizes,N,m,rho,bond_only=False):
    out=np.zeros(len(keys),np.complex128)
    for i in range(len(keys)):
        b=keys[i]//4; h=keys[i]%4; d=0.
        for x in range(N):
            y=(x+1)%N
            if bond_only: continue
            for f in range(4):
                a=4*x+f; z=4*y+(f^h if x==N-1 else f)
                if ((b>>a)^(b>>z))&1:
                    d-=2; add(out,keys,sizes,i,b^(1<<a)^(1<<z),h,2.,v[i],N,m)
            d+=rho
            for g in range(4): add(out,keys,sizes,i,shift(b,g,x+1,N),h^g,-rho/4,v[i],N,m)
        out[i]+=d*v[i]
    return out
@njit(cache=True)
def probe(v,keys,sizes,target,tsizes,N,m,q,scalar):
    out=np.zeros(len(target),np.complex128)
    for i in range(len(keys)):
        b=keys[i]//4; h=keys[i]%4
        # O_q is covariant, not invariant: representative formula uses target momentum.
        for x in range(N):
            phase=np.exp(-2j*np.pi*q*x/N)/np.sqrt(N)
            y=(x+1)%N
            if scalar:
                for f in range(4):
                    a=4*x+f; sa=.5-((b>>a)&1)
                    for t in range(4):
                        z=4*y+t; sz=.5-((b>>z)&1)
                        emit(out,target,tsizes,sizes[i],b,h,phase*sa*sz*v[i],N,(m+q)%N)
                        if sa!=sz: emit(out,target,tsizes,sizes[i],b^(1<<a)^(1<<z),h,.5*phase*v[i],N,(m+q)%N)
            else:
                s=2.
                for f in range(4): s-= (b>>(4*x+f))&1
                emit(out,target,tsizes,sizes[i],b,h,phase*s*v[i],N,(m+q)%N)
    return out
@njit(cache=True)
def emit(out,keys,sizes,source_size,b,h,v,N,m):
    a,r,l,g=orbit(b,h,N)
    if m*l%N: return
    j=np.searchsorted(keys,4*a+h)
    if j>=len(keys) or keys[j]!=4*a+h: raise ValueError('missing probe orbit')
    out[j]+=v*np.sqrt(source_size/sizes[j])*np.exp(2j*np.pi*m*r/N)

def sector(base,N,m,rho):
    keys,l,s=base; mask=(m*l)%N==0; keys=keys[mask]; s=s[mask]
    H=LinearOperator((len(keys),)*2,matvec=lambda v:action(v,keys,s,N,m,rho),dtype=np.complex128)
    return keys,s,H

def benchmark(base,N,rho):
    from tft_solver import build
    from scipy.sparse import coo_matrix
    H,states=build(N,rho,2*N); rng=np.random.default_rng(8)
    for m in range(N):
        keys,s,A=sector(base,N,m,rho); lookup={int(k):j for j,k in enumerate(keys)}
        rows=[];cols=[];vals=[]
        for i,(b,h) in enumerate(states):
            a,r,l,g=orbit(b,h,N); j=lookup.get(4*a+h)
            if j is not None: rows.append(i);cols.append(j);vals.append(np.exp(-2j*np.pi*m*r/N)/np.sqrt(l))
        U=coo_matrix((vals,(rows,cols)),shape=(len(states),len(keys))).tocsr()
        v=rng.normal(size=len(keys))+1j*rng.normal(size=len(keys)); v/=np.linalg.norm(v)
        err=np.linalg.norm(H@(U@v)-U@(A@v)); iso=np.linalg.norm(U.conj().T@(U@v)-v)
        print('benchmark',N,m,'intertwining',err,'isometry',iso,flush=True)
        assert max(err,iso)<1e-9

def response(H,f,E0,J,Lambda,steps):
    norm=np.linalg.norm(f); u=Lambda/J; v=f/norm; prev=np.zeros_like(v); beta=0.; aa=[]; bb=[]
    M1=np.vdot(f,H@f-E0*f).real
    if M1<=0: raise ValueError('nonpositive first moment')
    # Two-pass Lanczos: O(d) vector storage, no reorthogonalization.
    for i in range(steps):
        z=H@v-E0*v-beta*prev; a=np.vdot(v,z).real; z-=a*v; bn=np.linalg.norm(z); aa.append(a)
        if bn<1e-12 or i==steps-1: break
        bb.append(bn);prev,v=v,z/bn;beta=bn
    e,U=eigh_tridiagonal(aa,bb); coeff=U@((U[0,:]*norm)/(e-1j*u))
    v=f/norm; prev=np.zeros_like(v); x=np.zeros_like(v); beta=0.
    for i,a in enumerate(aa):
        x+=coeff[i]*v
        if i==len(aa)-1: break
        z=H@v-E0*v-beta*prev-a*v;prev,v=v,z/bb[i];beta=bb[i]
    residual=np.linalg.norm(f-(H@x-(E0+1j*u)*x)); T=np.vdot(f,x).real/(J*J*M1); err=norm*residual/(J*Lambda*M1)
    return T,err,residual,M1

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--N',type=int,default=4,choices=[2,4,6]);p.add_argument('--rho',type=float,nargs='+',default=[9,64]);p.add_argument('--steps',type=int,default=80);p.add_argument('--Lambda',type=float,default=5);p.add_argument('--cutoff',type=float,default=20);p.add_argument('--alpha',type=float,default=1);p.add_argument('--benchmark',action='store_true');p.add_argument('--basis-only',action='store_true');p.add_argument('--ground-zero',action='store_true');p.add_argument('--output',default='TFT_SLR_608_results.csv');a=p.parse_args();N=a.N
    if min(a.Lambda,a.cutoff,a.alpha,a.steps)<=0 or min(a.rho)<0:p.error('invalid scales')
    base=make_basis(N); dims=[int(np.sum((m*base[1])%N==0)) for m in range(N)]
    from math import comb
    assert sum(dims)==comb(4*N,2*N)+3*comb(2*N,N)
    print('momentum dimensions',dims,'total',sum(dims),flush=True)
    if a.benchmark:
        if N>4:p.error('benchmark only N<=4')
        benchmark(base,N,a.rho[0])
    if a.basis_only:return
    with open(a.output,'w',newline='') as file:
        w=csv.writer(file);w.writerow(['N','rho','ground_m','E0','ground_residual','channel','q','Lambda','T','conditional_error','linear_residual','M1','p_lower','p_upper'])
        for rho in a.rho:
            best=None
            for m in ([0] if a.ground_zero else range(N)):
                keys,s,H=sector(base,N,m,rho); e,V=eigsh(H,k=1,which='SA',tol=1e-10,v0=np.random.default_rng(42).normal(size=len(keys))); E=float(e[0]); v=V[:,0]; res=np.linalg.norm(H@v-E*v); print('ground',rho,m,E,res,flush=True)
                if best is None or E<best[0]:best=(E,m,keys,s,v,res)
            E,m,keys,s,v,res=best
            for name,q,scalar in [('scalar',N//2,True),('vector_staggered',N//2,False),('vector_long',1,False)]:
                target,ts,H=sector(base,N,(m+q)%N,rho); f=probe(v,keys,s,target,ts,N,m,q,scalar)
                if np.linalg.norm(f)<1e-10:continue
                T,err,r,M1=response(H,f,E,a.alpha*N,a.Lambda,a.steps); C=a.cutoff; L=a.Lambda; lo=max(0,L*L/(C*C)*((C*C+L*L)*(T-err)-1)); hi=min(1,(C*C+L*L)*(T+err)); row=[N,rho,m,E,res,name,q,L,T,err,r,M1,lo,hi];w.writerow(row);file.flush();print(row,flush=True)
if __name__=='__main__':main()
