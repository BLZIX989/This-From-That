#!/usr/bin/env python3
"""TFT-SLR-610A–D research driver. Run --help for commands."""
import argparse
import json
from pathlib import Path
from slr610.analysis import DATA, analyze_archive
from slr610.bounds import uniform_moment_criterion, inverse_moment_obstruction

def save_json(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(json.dumps(data,indent=2,allow_nan=False))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("identities",help="610A: N=2 all-column probe checks")
    a.add_argument("--out",type=Path,default=Path("results/identities.json"))
    a=sub.add_parser("archive",help="610B/C: no diagonalization; analyze old CSVs")
    a.add_argument("csv",nargs="*",type=Path)
    a.add_argument("--alpha",type=float,required=True,help="must match original 608 run")
    a.add_argument("--old-cutoff",type=float,default=20.)
    a.add_argument("--lambda-phys",type=float,default=5/6)
    a.add_argument("--cutoff-phys",type=float,default=20/6)
    a.add_argument("--out",type=Path,default=Path("results/archive"))
    a=sub.add_parser("solve",help="610C/D: compute direct fixed-energy responses and moments")
    a.add_argument("--N",type=int,choices=(2,4,6),default=2)
    a.add_argument("--rho",type=float,nargs="+",default=[9,64])
    a.add_argument("--lambda-phys",type=float,default=5/6)
    a.add_argument("--cutoff-phys",type=float,default=20/6)
    a.add_argument("--alpha",type=float,default=1.)
    a.add_argument("--old-Lambda",type=float,default=5.)
    a.add_argument("--old-cutoff",type=float,default=20.)
    a.add_argument("--steps",type=int,default=80)
    a.add_argument("--out",type=Path,default=Path("results/fixed"))
    a=sub.add_parser("uniform",help="610D: evaluate a sufficient theorem under externally established uniform bounds")
    a.add_argument("--A",type=float,required=True,help="uniform upper bound on vector weighted moment")
    a.add_argument("--B",type=float,required=True,help="uniform upper bound on scalar weighted inverse moment")
    a.add_argument("--order",type=int,choices=(1,2),default=2)
    a.add_argument("--cutoff",type=float)
    a.add_argument("--N0",type=int,required=True)
    a.add_argument("--rho",type=float,required=True)
    a.add_argument("--hypothesis-source",required=True,help="proof reference or explicit hypothetical label")
    a.add_argument("--out",type=Path,default=Path("results/uniform.json"))
    a=sub.add_parser("obstruction",help="610B: evaluate inverse-moment upper bounds for a supplied B")
    a.add_argument("--N",type=int,required=True)
    a.add_argument("--alpha",type=float,required=True)
    a.add_argument("--Lambda",type=float,default=5.)
    a.add_argument("--cutoff",type=float,default=20.)
    a.add_argument("--B",type=float,required=True)
    a.add_argument("--out",type=Path,default=Path("results/obstruction.json"))
    args=p.parse_args()
    if args.mode=="identities":
        from slr610.solver import identities
        save_json(args.out,identities())
    elif args.mode=="archive":
        analyze_archive(args.csv or sorted(DATA.glob("TFT_SLR_608_*.csv")),args.out,args.alpha,
                        args.old_cutoff,args.lambda_phys,args.cutoff_phys)
    elif args.mode=="solve":
        from slr610.solver import solve_sizes
        solve_sizes(args.N,args.rho,args.lambda_phys,args.cutoff_phys,args.alpha,
                    args.steps,args.out,args.old_Lambda,args.old_cutoff)
    elif args.mode=="uniform":
        from math import isfinite
        if args.N0<4 or args.N0%2 or not isfinite(args.rho) or args.rho<0:
            p.error("N0 must be even >=4 and rho finite nonnegative")
        out=uniform_moment_criterion(args.A,args.B,args.order,args.cutoff)
        out.update(N0=args.N0,rho=args.rho,hypothesis_source=args.hypothesis_source,
                   status="conditional theorem; uniform hypotheses NOT verified by code")
        save_json(args.out,out)
    else:
        if args.N<2 or args.N%2: p.error("N must be even >=2")
        out=inverse_moment_obstruction(args.N,args.alpha,args.Lambda,args.cutoff,args.B)
        out.update(N=args.N,alpha=args.alpha,Lambda=args.Lambda,cutoff=args.cutoff,
                   B=args.B,status="conditional on valid inverse moment upper bound")
        save_json(args.out,out)

if __name__=="__main__":
    main()
