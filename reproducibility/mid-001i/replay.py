#!/usr/bin/env python3
"""Pinned exact MID-H replay at m=6,7,8; 4x factor scale.
Floating proposals only; every reported interval is rationally verified.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import importlib.util,sys,json
from fractions import Fraction as F
import numpy as np
from scipy.sparse.linalg import eigsh
spec=importlib.util.spec_from_file_location("h",Path(__file__).resolve().parents[1]/"mid-001h/gap_replay.py")
h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
CUTS={
    6:("34347/10000","343503/100000","171341/50000","68543/20000"),
    7:("171771/50000","13743/4000","42869/12500","68603/20000"),
    8:("34359/10000","343623/100000","171567/50000","343197/100000")
}
def main():
    out={}
    for m in map(int,sys.argv[1:] or CUTS):
        lo1,t1,lo2,t2=map(F,CUTS[m])
        raw,ed=h.f.d.mesh(m);B,eps=h.f.reduced(raw,ed)
        E,V=eigsh(B/h.S,k=4,which='LA',tol=1e-10,v0=np.random.default_rng(42).normal(size=B.shape[0]))
        # Floating eigenvalues only order proposal vectors; exact lower checks are decisive.
        V=V[:,np.argsort(E)[::-1]]
        h.T=4*10**6
        bounds=[]
        for j,lo,t in [(1,lo1,t1),(2,lo2,t2)]:
            h.lower(B,eps,V[:,:j],lo)
            k,err=h.cert(B,eps,t,F(1,1000));assert k==j-1
            bounds.append([lo,t+err])
        a,b=bounds
        low=a[0]-b[1];high=a[1]-b[0];assert 0<low<=high
        out[str(m)]={'dimension':B.shape[0],'factor_scale':h.T,'entry_scale':h.S,
                'beta1':list(map(str,a)),'beta2':list(map(str,b)),
                'normalized_gap':[str(m*m*low),str(m*m*high)],
                'upper_cuts':[str(t1),str(t2)],'residual_margin':'1/1000'}
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=='__main__':main()
