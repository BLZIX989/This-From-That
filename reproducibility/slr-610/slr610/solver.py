"""610A/C: source-preserving small-system tests and fixed-energy solves."""
import math
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh
from .upstream import load
from .analysis import write_csv
from .bounds import (positive, nonnegative, response_interval, weight_bounds,
                     moment_bounds, inverse_moment_obstruction)


def dense(H):
    eye=np.eye(H.shape[0],dtype=complex)
    A=np.column_stack([H@eye[:,i] for i in range(H.shape[0])])
    if np.max(np.abs(A-A.conj().T))>1e-9:
        raise RuntimeError("Hamiltonian failed Hermiticity check")
    return A


def identities():
    s=load(2)
    N=2
    base=s.make_basis(N)
    dims=[int(np.sum((m*base[1])%N==0)) for m in range(N)]
    assert dims==[50,38]
    report={"N":2,"momentum_dimensions":dims,"dimension":sum(dims)}
    scalar_error=alias_error=0.
    for m in range(N):
        keys,sz,_=s.sector(base,N,m,9.)
        target,ts,_=s.sector(base,N,(m+1)%N,9.)
        for i in range(len(keys)):
            v=np.zeros(len(keys),complex);v[i]=1
            f=s.probe(v,keys,sz,target,ts,N,m,N//2,True)
            a=s.probe(v,keys,sz,target,ts,N,m,N//2,False)
            b=s.probe(v,keys,sz,target,ts,N,m,1,False)
            scalar_error=max(scalar_error,float(np.linalg.norm(f)))
            alias_error=max(alias_error,float(np.linalg.norm(a-b)))
    if scalar_error>1e-10 or alias_error>1e-10:
        raise AssertionError("N=2 source operator identity check failed")
    report.update(scalar_operator_column_max_norm=scalar_error,
                  vector_alias_column_max_error=alias_error,
                  conclusion="N=2 scalar absent; vector probes identical",
                  proof="Algebraic identity in PROOFS.md; floating-point all-column check")
    return report


def ground(s,base,N,rho):
    best=None
    sector_energies=[]
    for m in range(N):
        keys,sizes,H=s.sector(base,N,m,rho)
        if N==2:
            A=dense(H)
            e,V=np.linalg.eigh(A)
            val,v=float(e[0]),V[:,0]
        else:
            e,V=eigsh(H,k=1,which="SA",tol=1e-10,
                      v0=np.random.default_rng(42).normal(size=len(keys)))
            val,v=float(e[0]),V[:,0]
        res=float(np.linalg.norm(H@v-val*v))
        sector_energies.append(val)
        print("ground",rho,m,val,res,flush=True)
        if best is None or val<best[0]:
            best=(val,m,keys,sizes,v,res)
    return best,sector_energies


def solve_sizes(N,rhos,lamb,c,alpha,steps,out,old_Lambda=5.,old_cutoff=20.):
    positive(lamb,c,alpha,steps,old_Lambda,old_cutoff)
    if N not in (2,4,6): raise ValueError("608 source supports N=2,4,6 only")
    for rho in rhos: nonnegative(rho)
    s=load(N);base=s.make_basis(N)
    dim=sum(int(np.sum((m*base[1])%N==0)) for m in range(N))
    assert dim==math.comb(4*N,2*N)+3*math.comb(2*N,N)
    print("physical dimension",dim,flush=True)
    rows=[]; gaps=[]; sep=[]
    # Never overwrite source CSVs; output folder is user-selected.
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    for rho in rhos:
        (E,m,keys,sizes,v,res),energies=ground(s,base,N,rho)
        for k,E_k in enumerate(energies):
            gaps.append(dict(N=N,rho=rho,sector=k,E_min=E_k,relative_to_ground=E_k-E,
                             status="numerical_sector_minimum_not_probe_gap"))
        group={}
        for name,q,scalar in (("scalar",N//2,True),("vector_staggered",N//2,False),("vector_long",1,False)):
            target,ts,H=s.sector(base,N,(m+q)%N,rho)
            f=s.probe(v,keys,sizes,target,ts,N,m,q,scalar)
            fn=float(np.linalg.norm(f))
            row=dict(N=N,rho=rho,channel=name,q=q,ground_m=m,E0=E,
                     ground_residual=res,lambda_phys=lamb,cutoff_phys=c,
                     alpha=alpha,J=alpha*N,probe_norm=fn,M1="",F="",conditional_error="",
                     linear_residual="",p_lower="",p_upper="",moment1_energy_weighted="",
                     moment2_energy_weighted="",inverse1_upper="",old_response_upper="",
                     old_weight_upper="",old_Lambda=old_Lambda,old_cutoff=old_cutoff,
                     status="undefined_probe")
            if fn >= 1e-10:
                # Exactly the existing response routine with J=1, fixed physical lambda.
                # For N=2 use direct spectral sums as an independent oracle.
                Af=H@f-E*f
                M1=float(np.vdot(f,Af).real)
                if not M1>0:
                    raise RuntimeError(f"nonpositive first moment: {name}")
                m1=float(np.vdot(Af,Af).real/M1)
                m2=float(np.vdot(Af,H@Af-E*Af).real/M1)
                B=fn**2/M1
                if min(m1,m2)<-1e-10:
                    raise RuntimeError("negative spectral moment")
                F,err,lin,_=s.response(H,f,E,1.,lamb,steps)
                lo,hi=response_interval(F,err,lamb)
                pl,pu=weight_bounds(lo,hi,lamb,c)
                obs=inverse_moment_obstruction(N,alpha,old_Lambda,old_cutoff,B)
                if N==2:
                    A=dense(H)
                    ev,U=np.linalg.eigh(A)
                    d=ev-E
                    if min(d)<-1e-8: raise RuntimeError("target below ground")
                    weights=np.abs(U.conj().T@f)**2*np.maximum(0.,d)
                    weights/=sum(weights)
                    F_exact=float(np.sum(weights/(d*d+lamb*lamb)))
                    p_exact=float(np.sum(weights[d<=c]))
                    if abs(F-F_exact)>max(1e-9,err*10) or not pl-1e-8<=p_exact<=pu+1e-8:
                        raise RuntimeError("dense reference disagrees with response/bounds")
                row.update(M1=M1,F=F,conditional_error=err,linear_residual=lin,
                           p_lower=pl,p_upper=pu,moment1_energy_weighted=m1,
                           moment2_energy_weighted=m2,inverse1_upper=B,
                           old_response_upper=obs["response_upper"],
                           old_weight_upper=obs["weight_upper"],
                           status="conditional_numeric_ground_and_roundoff")
                group[name]=row
            rows.append(row)
            print(row,flush=True)
            write_csv(out/"fixed_responses.csv",rows)
            write_csv(out/"sector_energies.csv",gaps)
        mr1=mr2=regular=""
        status="missing_or_undefined_channel"
        if {"scalar","vector_staggered"}<=set(group):
            a,b=group["vector_staggered"],group["scalar"]
            regular=a["p_lower"]-b["p_upper"]
            for order in (1,2):
                lv,us=moment_bounds(c,vector_moment=a[f"moment{order}_energy_weighted"],
                                    order=order,scalar_inverse1=b["inverse1_upper"])
                if order==1:mr1=lv-us
                else:mr2=lv-us
            status="finite_size_conditional_only"
        sep.append(dict(N=N,rho=rho,lambda_phys=lamb,cutoff_phys=c,
                        resolvent_separation_lower=regular,moment1_separation_lower=mr1,
                        moment2_separation_lower=mr2,status=status))
        write_csv(out/"fixed_separation.csv",sep)
    return rows
