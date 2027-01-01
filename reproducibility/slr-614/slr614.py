#!/usr/bin/env python3
"""SLR-614 local moment envelopes and optimized fixed-degree polynomial trials.
Numerical ring output is conditional; exact finite trial/ground certificates are SLR-613E-H.
"""
import argparse,csv,math,sys,importlib.util
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.linalg import solve
HERE=Path(__file__).resolve().parent
Z=5/6
TH=36/425

def moment_bound(m,l,b,rho):
    """Absolute odd-moment ceiling from connected edge sequences."""
    assert m>0 and m%2 and l>=1 and b>0 and rho>0
    # Electric operators commute with either bare probe density, so the
    # first commutator uses the exchange diameter 16, not 16+rho.
    return Q(16*b*b*(2*l+m-1)*math.factorial(l+m),math.factorial(l))*(16+rho)**(m-1)

def exp_envelope(l,b,rho,a):
    """For tau=1/(2*(16+rho)), upper bound for E_nu exp(tau E).
    Sum even Taylor coefficients exactly via derivatives of geometric series:
    (2j+2l)*(2j+l+1)!/(2j)! = (n+2l)(l+1)! binom(n+l+1,l+1).
    """
    assert a>0
    t=Q(1,2);k=l+1
    def full(x):
        return math.factorial(k)*( (k+1)*x/(1-x)**(k+2)+2*l/(1-x)**(k+1))
    even=(full(t)+full(-t))/2
    return 32*b*b*even/(math.factorial(l)*a)

def constant_bounds(a,b,z2):
    """a=M3/M1, b=M5/M1, finite positive spectral moments."""
    assert a>=0 and b>=a*a and z2>0
    L=1/(a+z2)
    U=1/z2 if a==0 else (1-a*a/(b+z2*a))/z2
    return L,U

def basis(K,f,maxdim):
    """Euclidean orthonormal basis of span{f,K²f,...}, twice reorthogonalized."""
    arr=[]; v=f/np.linalg.norm(f)
    for _ in range(maxdim):
        arr.append(v)
        w=K@(K@v)
        for _ in range(2):
            for b in arr:w-=b*(b@w)
        n=np.linalg.norm(w)
        if n<1e-12:break
        v=w/n
    return np.column_stack(arr)

def optimize(K,f,maxdim=16):
    """Separate exact variational optima on the polynomial space.
    All matrices and evaluations here are approximate, not interval enclosures.
    """
    m=f@(K@f);assert m>0
    U=basis(K,f,maxdim)
    KU=K@U;K2U=K@KU;K3U=K@K2U
    # lower quadratic uses K B; upper uses K³ B
    Gv=KU.T@(K2U+Z*Z*U);Gv=(Gv+Gv.T)/2
    Gs=K2U.T@(K3U+Z*Z*KU);Gs=(Gs+Gs.T)/2
    bv=KU.T@f
    bs=K3U.T@f
    rows=[]
    for d in range(1,U.shape[1]+1):
        cv=solve(Gv[:d,:d],bv[:d],assume_a="pos")
        cs=solve(Gs[:d,:d],bs[:d],assume_a="pos")
        xv=U[:,:d]@cv;xs=U[:,:d]@cs
        rv=f-K@(K@xv)-Z**2*xv;rs=f-K@(K@xs)-Z**2*xs
        qv=(f+rv)@(K@xv)/m
        qs=(f+rs)@(K@xs)/m
        ws=rs@(K@rs)/(Z**2*m)
        # Stable evaluation via direct residual; matrix objective is independent check.
        assert abs(qv-bv[:d]@cv/m)<2e-7
        assert abs(qs+ws-(1-bs[:d]@cs/m)/Z**2)<2e-7
        rows.append((d,qv,qs+ws,qs,ws))
    return rows

def model():
    path=HERE.parent/"slr-613-exact/slr613.py"
    spec=importlib.util.spec_from_file_location("exact613",path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod,mod.matrices(4)

def ring(ρ,maxdim,mod,mat):
    X,P,S,V,o,states,sign=mat
    # Reuse independently verified integer ground witnesses, no eigensolve.
    path=HERE.parent/"slr-613-exact/results"/f"witness_rho{ρ}.npz"
    with np.load(path,allow_pickle=False) as r: u=np.array(r["u"],dtype=float)
    D=np.sqrt(o);ground=u/D;ground/=np.linalg.norm(ground)
    H=(X+ρ*P).astype(float).multiply(D[None,:]).multiply(1/D[:,None]).tocsr()/4
    e=ground@(H@ground);K=H-e*diags(np.ones(len(o)))
    f_v=(V/2)*ground
    f_s=S.astype(float).multiply(D[None,:]).multiply(1/D[:,None]).tocsr()@ground/8
    f_v-=ground*(ground@f_v);f_s-=ground*(ground@f_s)
    out=[]
    for v,s in zip(optimize(K,f_v,maxdim),optimize(K,f_s,maxdim)):
        d=v[0];assert d==s[0]
        v_lower=v[1];s_upper=s[2];delta=v_lower-16*s_upper-TH
        out.append(dict(N=4,rho=ρ,degree=d-1,dimension=d,vector_lower=v_lower,scalar_upper=s_upper,
                        scalar_Q=s[3],scalar_W=s[4],delta=delta,weight_lower=425/576*delta))
    return out

def save(path,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n");w.writeheader();w.writerows(rows)

def minimum_pairs(rows):
    result=[]
    for rho in sorted({x["rho"] for x in rows}):
        data=[x for x in rows if x["rho"]==rho]
        pairs=[]
        for v in data:
            for s in data:
                dv,ds=v["degree"],s["degree"]
                delta=v["vector_lower"]-16*s["scalar_upper"]-TH
                if delta>0:pairs.append((max(dv,ds),dv+ds,dv,ds,delta))
        if not pairs:continue
        _,_,dv,ds,delta=min(pairs)
        result.append(dict(N=4,rho=rho,vector_degree=dv,scalar_degree=ds,
             vector_max_odd_m=4*dv+3,scalar_max_odd_m=4*ds+5,delta=delta,
             weight_lower=425*delta/576))
    return result

def uniform_coarse():
    rows=[]
    for rho in (9,64):
        a=Q(1644,289); A=Q(868+384*rho)/a; z2=Q(25,36)
        L=1/(A+z2); U=1/z2;delta=L-16*U-Q(36,425)
        rows.append(dict(rho=rho,vector_A_upper=str(A),vector_constant_trial=str(L),
          vector_lower=float(L),scalar_zero_trial_upper=float(U),delta_lower=float(delta),
          scalar_M1_absolute_upper=str(moment_bound(1,2,6,rho))))
    return rows

def envelopes():
    rows=[]
    for rho in (9,64):
        for l,b,ch in [(1,2,"vector"),(2,6,"scalar")]:
            a=Q(1644,289) if ch=="vector" else None
            for m in (1,3,5,9,25,65):
                val=moment_bound(m,l,b,rho)
                rows.append(dict(rho=rho,channel=ch,odd_m=m,absolute_upper=str(val),
                                 normalized_upper=str(val/a) if a else "",
                                 exp_tau=str(Q(1,2*(16+rho))),
                                 exp_upper=str(exp_envelope(l,b,rho,a)) if a else "requires scalar M1 floor"))
    return rows

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,default=HERE/"results")
    ap.add_argument("--maxdim",type=int,default=16);ap.add_argument("--envelopes-only",action="store_true")
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True);save(a.out/"uniform_moment_envelopes.csv",envelopes());save(a.out/"coarse_paired_bounds.csv",uniform_coarse())
    if not a.envelopes_only:
        mod,mat=model();rows=[]
        for rho in (9,64):
            r=ring(rho,a.maxdim,mod,mat);rows+=r
            first=next((x for x in r if x["delta"]>0),None)
            print(rho,first,flush=True)
        save(a.out/"optimized_trials.csv",rows);save(a.out/"minimum_pairs.csv",minimum_pairs(rows))
