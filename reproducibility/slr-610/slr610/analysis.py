"""Archive reader and fixed-energy retargeting; no Hamiltonian applications."""
from pathlib import Path
import csv
from math import isfinite
from collections import defaultdict
from .bounds import (positive, nonnegative, response_interval, weight_bounds,
                     convert_608_interval, retarget, recover_608_probe_norm,
                     inverse_moment_obstruction, concentration_lower)

DATA = Path(__file__).resolve().parents[1].parent
CHANNELS = ("scalar", "vector_staggered", "vector_long")

def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError("no rows to write")
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def read_608(paths, cutoff):
    positive(cutoff)
    seen = {}
    for path in paths:
        with open(path, newline="") as f:
            for raw in csv.DictReader(f):
                N, q, m = (int(raw[k]) for k in ("N", "q", "ground_m"))
                c = raw["channel"]
                if N < 2 or N%2 or c not in CHANNELS or not 0<=m<N:
                    raise ValueError(f"invalid channel/size: {raw}")
                if q != (1 if c == "vector_long" else N//2):
                    raise ValueError(f"invalid probe momentum: {raw}")
                r = {k: float(raw[k]) for k in
                    ("rho","E0","ground_residual","Lambda","T","conditional_error",
                     "linear_residual","M1","p_lower","p_upper")}
                if not all(map(isfinite,r.values())):
                    raise ValueError(f"nonfinite row: {raw}")
                nonnegative(r["rho"],r["ground_residual"],r["linear_residual"])
                positive(r["M1"],r["Lambda"])
                lo, hi = response_interval(r["T"],r["conditional_error"],r["Lambda"])
                p = weight_bounds(lo,hi,r["Lambda"],cutoff)
                if not 0 <= r["p_lower"] <= r["p_upper"] <= 1:
                    raise ValueError(f"invalid archived bounds: {raw}")
                if max(abs(p[0]-r["p_lower"]),abs(p[1]-r["p_upper"])) > 1e-9:
                    raise ValueError(f"archived cutoff/bound mismatch: {raw}")
                r.update(N=N,q=q,ground_m=m,channel=c)
                key=(r["rho"],N,r["Lambda"],c)
                if key in seen:
                    old = {k:v for k,v in seen[key].items() if k!="source"}
                    if old != r:
                        raise ValueError(f"conflicting duplicate {key}")
                else:
                    r["source"]=Path(path).name
                    seen[key]=r
    if not seen:
        raise ValueError("no 608 data")
    return [seen[k] for k in sorted(seen)]

def analyze_archive(paths, out, alpha, old_cutoff, fixed_lambda, fixed_cutoff):
    positive(alpha,old_cutoff,fixed_lambda,fixed_cutoff)
    records, separations, diagnostics = [], [], []
    grouped=defaultdict(dict)
    for r in read_608(paths, old_cutoff):
        n,L=r["N"],r["Lambda"]
        u,lo,hi=convert_608_interval(r["T"],r["conditional_error"],n,alpha,L)
        flo,fhi=retarget(lo,hi,u,fixed_lambda)
        pl,pu=weight_bounds(flo,fhi,fixed_lambda,fixed_cutoff)
        # Also directly bound the new cutoff from the old physical response.
        # Intersect both intervals, since their respective inequalities hold.
        dl,du=weight_bounds(lo,hi,u,fixed_cutoff)
        pl,pu=max(pl,dl),min(pu,du)
        if pl>pu+1e-10:
            raise ValueError("inconsistent fixed-energy probability bounds")
        item=dict(N=n,rho=r["rho"],channel=r["channel"],q=r["q"],
                  ground_m=r["ground_m"],E0=r["E0"],ground_residual=r["ground_residual"],
                  alpha_declared=alpha,J=alpha*n,Lambda_608=L,C_608=old_cutoff,
                  T_608=r["T"],error_608=r["conditional_error"],M1=r["M1"],
                  lambda_old_phys=u,cutoff_old_phys=old_cutoff/(alpha*n),
                  p_old_lower=r["p_lower"],p_old_upper=r["p_upper"],
                  fixed_lambda=fixed_lambda,fixed_cutoff=fixed_cutoff,
                  F_fixed_lower=flo,F_fixed_upper=fhi,
                  p_fixed_lower=pl,p_fixed_upper=pu,
                  source=r["source"],status="conditional_archived_bound")
        grouped[r["rho"],n,L][r["channel"]]=item
        records.append(item)
        # The source defines error = ||f|| * linear_residual / (J*Lambda*M1).
        # Recover the numerical norm; no norm can be recovered from 0/0.
        diag=dict(N=n,rho=r["rho"],channel=r["channel"],J=alpha*n,
                  Lambda=L,old_cutoff=old_cutoff,source=r["source"],
                  recovered_probe_norm="",B_norm2_over_M1="",B_over_N="",
                  unweighted_mean_energy="",old_response_upper="",
                  old_weight_upper="",response_saturation_lower="",
                  unweighted_mass_factor2_lower="",
                  factor2_energy_low=u/2,factor2_energy_high=2*u,
                  status="unavailable_zero_error_or_residual")
        if r["conditional_error"]>0 and r["linear_residual"]>0:
            norm=recover_608_probe_norm(r["M1"],r["conditional_error"],
                       r["linear_residual"],alpha*n,L)
            B=norm**2/r["M1"]
            obs=inverse_moment_obstruction(n,alpha,L,old_cutoff,B)
            tlo=max(0.,r["T"]-r["conditional_error"])
            sat=tlo*2*alpha*n*L/B
            mass=concentration_lower(tlo,B,alpha*n,L)
            diag.update(recovered_probe_norm=norm,B_norm2_over_M1=B,
                        B_over_N=B/n,unweighted_mean_energy=1/B,
                        old_response_upper=obs["response_upper"],
                        old_weight_upper=obs["weight_upper"],
                        response_saturation_lower=sat,
                        unweighted_mass_factor2_lower=mass,
                        status="conditional_recovered_numerical_probe_norm")
        diagnostics.append(diag)
    for (rho,n,L),group in sorted(grouped.items()):
        if len({r["ground_m"] for r in group.values()})!=1 or max(r["E0"] for r in group.values())-min(r["E0"] for r in group.values())>1e-8:
            raise ValueError(f"inconsistent ground within group {(rho,n,L)}")
        if "scalar" in group and "vector_staggered" in group:
            s,v=group["scalar"],group["vector_staggered"]
            old=v["p_old_lower"]-s["p_old_upper"]
            fixed=v["p_fixed_lower"]-s["p_fixed_upper"]
            status="conditional_positive" if fixed>0 else "not_certified"
        else:
            old=fixed=""
            status="missing_scalar_or_vector; N2 scalar undefined for this probe" if n==2 else "missing_channel"
        row=dict(N=n,rho=rho,Lambda_608=L,alpha_declared=alpha,
                 fixed_lambda=fixed_lambda,fixed_cutoff=fixed_cutoff,
                 shrinking_window_separation_lower=old,
                 fixed_window_separation_lower=fixed,status=status)
        separations.append(row)
        print(row)
    out=Path(out)
    write_csv(out/"archive_bounds.csv",records)
    write_csv(out/"archive_separation.csv",separations)
    write_csv(out/"archive_obstruction.csv",diagnostics)
    return records,separations
