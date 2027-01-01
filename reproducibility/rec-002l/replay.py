#!/usr/bin/env python3
"""Exact incidence, permutation commutator, ground trace and soft-spectrum examples."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002k/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.g
def graph_case(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    nbr=[{y for y,_ in row} for row in adj]; counts=Counter()
    paths=set()
    for y in range(N):
        z,= [v for v in nbr[y] if v//4!=y//4]
        for x in nbr[y]-{z}:
            assert x//4==y//4 and x not in nbr[z] and nbr[x]&nbr[z]=={y}
            pair=tuple(sorted((x,z)))
            assert pair not in paths
            paths.add(pair)
            counts[tuple(sorted((x,y)))]+=1
            counts[tuple(sorted((y,z)))]+=1
    assert len(paths)==3*N and set(counts)==set(E)
    internal=external=0
    for x,y in E:
        if x//4==y//4:
            assert counts[x,y]==2
            internal+=1
        else:
            assert counts[x,y]==6
            external+=1
    assert internal==3*N//2 and external==N//2
    return {"cells":N,"mixed_paths":len(paths),"internal_incidence_two":internal,"external_incidence_six":external}

# Matrices act as signed partial permutations of the 72 one-body flag modes.
# Spin identity adds a duplicate block. Arbitrary unitary tree transport is
# treated analytically in the manuscript. Strip i*alpha from J.
def forward(x,y,p):
    return {24*x+i:(24*y+g.S4.index(g.comp(p,r)),1) for i,r in enumerate(g.S4)}
def transpose(A):return {i:(j,c) for j,(i,c) in A.items()}
def join(A,B):
    assert not(set(A)&set(B))
    return A|B
def multiply(A,B):
    return {i:(A[j][0],A[j][1]*b) for i,(j,b) in B.items() if j in A}
def as_entries(A):return {(j,i):c for i,(j,c) in A.items()}
def sub(A,B):
    d=Counter(as_entries(A));d.subtract(as_entries(B))
    return {k:v for k,v in d.items() if v}
def check_car():
    tests=0
    for p,q in product(g.S4,repeat=2):
        X=forward(0,1,p);Y=forward(1,2,q);Z=multiply(Y,X)
        Txy=join(X,transpose(X));Tyz=join(Y,transpose(Y))
        skew=join(transpose(Z),{i:(j,-v) for i,(j,v) in Z.items()})
        assert sub(multiply(skew,Tyz),multiply(Tyz,skew))==as_entries(Txy)
        assert sub(multiply(skew,Txy),multiply(Txy,skew))=={k:-v for k,v in as_entries(Tyz).items()}
        tests+=2
    return {"projectivity_pairs":24**2,"one_body_commutator_checks":tests,"weighted_star_nonzero_eigenvalue_squared":"5/18","spin_scope":"identity for integer replay; arbitrary unitary analytic tree reduction"}
def examples():
    # Pauli y and x on ground/excited states: all moments are rational.
    soft=[]
    for den in (1,2,4,16,64,256):
        e=F(1,den);W=F(1);Q=e;Xi=1/e
        assert Q*Xi==1 and W==1
        soft.append({"epsilon":str(e),"positive_weight":str(W),"first_moment":str(Q),"companion_inverse_moment":str(Xi),"commutator_modulus":"2"})
    # Pure degenerate ground can have a commutator carried entirely in P0.
    # J=sigma_y, B=sigma_x in a ground block; zero on excited state.
    # [J,B]=diag(-2i,+2i) on that block; normalized trace zero.
    deg={"ground_energies":[0,0],"excited_energy":1,"pure_ground_commutator_imag_parts":[-2,2],"ground_trace_commutator":0,"positive_energy_weight":0}
    assert sum(deg["pure_ground_commutator_imag_parts"])==0
    return {"soft_two_level_examples":soft,"degenerate_block_example":deg}
def main():
    base={"5-cell":list(combinations(range(5),4)),
          "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
          "600-cell":g.regular()}
    cases={}
    for name,b in base.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph_case(b,m)
    print(json.dumps({"scope":"Exact geometric multiplicities, identity-spin permutation matrices, and finite rational illustrations; no numerical interacting ground spectrum computed.","cases":cases,"local":check_car(),"examples":examples()},sort_keys=True,indent=2))
if __name__=="__main__":main()
