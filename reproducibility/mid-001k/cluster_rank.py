#!/usr/bin/env python3
"""Complete (not Ritz-only) finite cluster rank at normalized cut 1/2.
Uses prior checked MID-H/I beta1 brackets and exact signed-factor comparisons
at two rational adjacency cuts straddling the entire possible threshold.
"""
import sys,json,importlib.util
from pathlib import Path
from fractions import Fraction as F
from math import floor,ceil
from windows import beta_bounds
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('h',root/'mid-001h/gap_replay.py')
h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
def verified_side(B,eps,x,side):
    # Exact certificate proposals: vary the cut and factor scale to avoid
    # unlucky signed pivots. A failed proposal certifies nothing.
    for b in (F(1,1000),F(3,2000),F(1,2000),F(1,400),F(1,4000)):
        for j in range(6):
            q=(x+side*(b+F(j,10000)))*100000
            t=F(ceil(q) if side>0 else floor(q),100000)
            assert side*(t-x)>=b
            for T in (10**6,2*10**6,4*10**6):
                h.T=T
                try:
                    k,_=h.cert(B,eps,t,b)
                    if k==4:return t,b,T,k
                except AssertionError:
                    pass
    raise AssertionError(('no verified factor',str(x),side))
def one(m,target=None):
    lo,hi,_=beta_bounds(m);cut=F(1,2*m*m)
    raw,ed=h.f.d.mesh(m);B,eps=h.f.reduced(raw,ed)
    if target is None:
        s,b,e,k=verified_side(B,eps,lo-cut,-1)
        t,b2,e2,k2=verified_side(B,eps,hi-cut,1)
    else:
        s,t=F(target['lower_cut']),F(target['upper_cut'])
        b,b2=map(F,target['strict_residual_margins'])
        e,e2=target['factor_scales']
        h.T=e;k,_=h.cert(B,eps,s,b)
        h.T=e2;k2,_=h.cert(B,eps,t,b2)
    assert s+b<=lo-cut<=hi-cut<=t-b2
    assert k==k2==4
    return {'dimension':B.shape[0],'lower_cut':str(s),'upper_cut':str(t),
            'strict_residual_margins':[str(b),str(b2)],'negative_counts':[k,k2],
            'factor_scales':[e,e2],'reduced_cluster_rank':4,'standard_copy_cluster_rank':16}
def main():
    check='--check' in sys.argv
    args=[x for x in sys.argv[1:] if x!='--check']
    targets=json.loads(Path(__file__).with_name('cluster-rank-results.json').read_text()) if check else None
    out={}
    for m in map(int,args or (targets.keys() if check else range(1,9))):
        if check and str(m) not in targets:
            print(f'm={m}: no pinned complete cluster rank certificate',file=sys.stderr)
            continue
        out[str(m)]=one(m,targets[str(m)] if check else None)
        if check: assert out[str(m)]==targets[str(m)]
        print(m,out[str(m)],file=sys.stderr,flush=True)
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=='__main__':main()
