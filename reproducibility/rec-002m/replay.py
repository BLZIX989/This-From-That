#!/usr/bin/env python3
"""Exact source-incidence and rational spectral illustrations; not a ground solver."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002l/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.g

def graph_case(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    I=[(x,y) for x,y in E if x//4==y//4]
    X=[(x,y) for x,y in E if x//4!=y//4]
    ext={x:e for e in X for x in e}
    assert len(ext)==N and len(I)==3*N//2 and len(X)==N//2
    line={tuple(sorted((ext[x],ext[y]))) for x,y in I}
    assert len(line)==len(I) and all(e!=f for e,f in line)
    degree=Counter(e for pair in line for e in pair)
    assert set(degree)==set(X) and all(d==6 for d in degree.values())
    # Integer test vectors in two independent coordinates; evaluate after scaling by 72.
    numerator=rhs=norm=0
    for k in range(2):
        val={e:((j*(7+2*k)+3*k)%23)-11 for j,e in enumerate(sorted(E))}
        norm+=sum(v*v for v in val.values())
        for x,y in I:
            u,v,z=val[x,y],val[ext[x]],val[ext[y]]
            lhs=2*((3*v-u)**2+(3*z-u)**2)
            split=(2*u-3*(v+z))**2+9*(v-z)**2
            assert lhs==split
            numerator+=lhs;rhs+=split
    assert numerator==rhs and 9*numerator<=72*14*norm
    # Null and extremal constant edge source patterns.
    null=2*len(I)*(3-3)**2
    assert null==0
    sharp=F(2*len(I))*(F(1,2)+F(1,54))**2
    assert sharp==F(14,9)*(len(X)+F(len(I),81))
    return {"cells":N,"internal_edges":len(I),"exterior_edges":len(X),"mixed_paths":2*len(I),
            "exterior_line_edges":len(line),"exterior_line_degree":6,
            "two_coordinate_rational_decomposition_checks":2*len(I),
            "source_frame_bound":"14/9","null_pattern":"internal=3 exterior",
            "sharp_pattern":"internal=-exterior/9"}

def examples():
    out=[]
    for den in (2,4,16,64,256,1024):
        e=F(1,den);Q=F(1);Wj=F(1);Wb=1+e;Xi=1+e/e**2
        assert Xi==1+1/e
        r=F(1,2);reg=F(1,16);low=e
        chi=1/(1+reg)+e/(e**2+reg)
        assert reg/(reg+r)*low<=reg*chi<=low+reg/(reg+r)*Wb
        assert (Q+reg*Wj)*chi>=1
        assert reg*chi<1
        # Cross contribution supported at energy one, despite low-energy B mass.
        # Two-level shared soft model: Q=e, F=U_J=U_B=1.
        soft_cut=4*e
        assert e<soft_cut and e*(1/e)==1
        out.append({"epsilon":str(e),"mild_divergence_Q":str(Q),"mild_divergence_Xi":str(Xi),
                    "low_B_mass":str(low),"fixed_regulator_times_chi":str(reg*chi),
                    "shared_soft_Q":str(e),"shared_soft_cutoff":str(soft_cut),
                    "shared_soft_cross_mass":"1","shared_soft_J_mass":"1","shared_soft_B_mass":"1"})
    # Ground cluster curvature of isolated ground of [[0,t],[t,d]]: E''=-2/d.
    # Coefficient follows from E(E-d)=t^2, E(0)=E'(0)=0.
    curv=[]
    for d in (F(1,3),F(1),F(5,2)):
        Xi=1/d;second=-2/d
        assert -d*second==2 and -second/2==Xi
        curv.append({"gap":str(d),"second_derivative":str(second),"inverse_moment":str(Xi)})
    return {"spectral_examples":out,"two_level_curvature_identities":curv}

def main():
    base={"5-cell":list(combinations(range(5),4)),
          "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
          "600-cell":g.regular()}
    cases={}
    for name,b in base.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(b,m)
    print(json.dumps({"scope":"Exact source-space geometry and rational illustrative identities, not numerical TFT interacting ground spectra.","cases":cases,"examples":examples()},sort_keys=True,indent=2))
if __name__=="__main__":main()
