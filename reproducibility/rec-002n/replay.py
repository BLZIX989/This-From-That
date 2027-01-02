#!/usr/bin/env python3
"""Exact source-frame and incidence tests; no interacting ground-state solver."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002m/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.g

def determinant(A):
    A=[[F(x) for x in r] for r in A];d=F(1)
    for i in range(len(A)):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:return F(0)
        if j!=i:A[i],A[j]=A[j],A[i];d=-d
        v=A[i][i];d*=v
        for j in range(i+1,len(A)):
            if A[j][i]:
                f=A[j][i]/v
                for k in range(i+1,len(A)):A[j][k]-=f*A[i][k]
                A[j][i]=0
    return d

def graph(base,m,small=False):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine)
    I=[(x,y) for x,y in E if x//4==y//4]
    X=sorted((x,y) for x,y in E if x//4!=y//4)
    labels={v:j for j,e in enumerate(X) for v in e}
    rows=[tuple(sorted((labels[x],labels[y]))) for x,y in I]
    assert len(set(rows))==len(rows)==3*N//2
    assert len(X)==N//2 and Counter(j for row in rows for j in row)==Counter({j:6 for j in range(len(X))})
    stars={p:[] for p in range(N//4)}
    for j,(x,y) in enumerate(X):
        stars[x//4].append(j);stars[y//4].append(j)
    assert all(len(v)==4 for v in stars.values())
    dual_pairs=Counter(tuple(sorted((x//4,y//4))) for x,y in X)
    assert all(v==1 for v in dual_pairs.values())
    parent_line={tuple(sorted(pair)) for s in stars.values() for pair in combinations(s,2)}
    assert parent_line==set(rows)
    # Explicit rational test of quadratic Gram and Schur forms.
    v=[F((j*7)%19-9,3) for j in range(len(X))]
    u=[F((j*11)%23-11,5) for j in range(len(I))]
    lhs=sum((v[x]/2-q/6)**2+(v[y]/2-q/6)**2 for q,(x,y) in zip(u,rows))
    gram=sum(q*q/18-q*(v[x]+v[y])/6 for q,(x,y) in zip(u,rows))+F(3,2)*sum(q*q for q in v)
    schur=sum((v[x]-v[y])**2/8 for x,y in rows)
    completed=sum((q-F(3,2)*(v[x]+v[y]))**2/18 for q,(x,y) in zip(u,rows))+schur
    assert lhs==gram==completed
    tests=0
    if small:
        ni,ne=len(I),len(X)
        G=[[F(0) for _ in range(ni+ne)] for _ in range(ni+ne)]
        for j in range(ni):G[j][j]=F(1,18)
        for j in range(ne):G[ni+j][ni+j]=F(3,2)
        for i,row in enumerate(rows):
            for j in row:G[i][ni+j]=G[ni+j][i]=F(-1,12)
        # Parent K5 spectrum 0, 5^4; line graph adds 8^5.
        assert ne==10 and ni==30 and len(dual_pairs)==10
        eig=[0]+[5]*4+[8]*5
        for z in map(F,[-1,0,1,2,3]):
            A=[[q-(z if i==j else 0) for j,q in enumerate(row)] for i,row in enumerate(G)]
            expected=(F(1,18)-z)**(ni-ne)
            for ell in eig:expected*=z*z-F(14,9)*z+F(ell,144)
            assert determinant(A)==expected
            tests+=1
    return {"cells":N,"internal":len(I),"exterior":len(X),"mixed_paths":2*len(I),"exterior_degree":6,"parent_degree":4,"exact_gram_schur_checks":1,"determinant_evaluations":tests}

def main():
    base={"5-cell":list(combinations(range(5),4)),
          "16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
          "600-cell":g.regular()}
    cases={}
    for name,b in base.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            cases[f"{name}/m={m}"]=graph(b,m,name=="5-cell" and m==1)
    # Exact scalar factor and threshold calculations for illustrative data.
    for l in [F(0),F(1),F(5),F(8),F(12)]:
        for z in [F(-1),F(0),F(2,3),F(5)]:
            assert (F(1,18)-z)*(F(3,2)-z)-(12-l)/144==z*z-F(14,9)*z+l/144
    F2,U,D=F(1),F(3),F(4608);gamma=F2/(8*U*D)
    required=F(9,14)*F2/(8*U)
    assert gamma*D+F(14,9)*required==F2/(4*U)
    print(json.dumps({"scope":"Exact incidence, Gram and Schur scalar forms, five determinant evaluations of K5 source frame (not full polynomial interpolation), illustrative threshold algebra; no actual ground-state solution or continuum simulation.","cases":cases,"scalar_polynomial_checks":20,"threshold_checks":1},indent=2,sort_keys=True))
if __name__=="__main__":main()
