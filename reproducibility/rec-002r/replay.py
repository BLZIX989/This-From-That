#!/usr/bin/env python3
"""Exact incidence, CAR matrices and algebra for REC-R. No interacting ground-state solver."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002l/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.g

def add(A,B,k=1):
    C=Counter(A)
    for ij,b in B.items():C[ij]+=k*b
    return {ij:v for ij,v in C.items() if v}
def mul(A,B):
    C=Counter();rows={}
    for (i,j),b in B.items():rows.setdefault(i,[]).append((j,b))
    for (i,j),a in A.items():
        for k,b in rows.get(j,[]):C[i,k]+=a*b
    return {ij:v for ij,v in C.items() if v}
def scale(k,A):return {ij:k*v for ij,v in A.items() if k*v}
def tr(A):return {(j,i):v for (i,j),v in A.items()}
def comm(A,B):return add(mul(A,B),mul(B,A),-1)
def projector(v):
    # vector has two +/-1 coordinates; normalized outer product
    return {(i,j):F(a*b,2) for i,a in v.items() for j,b in v.items()}

def geometry(base,m):
    fine,E,adj,_,_=g.mesh(base,m);N=len(fine);nbr=[{y for y,_ in row} for row in adj]
    endpoints=Counter();edge_curv=Counter();links=Counter();pairs=set()
    for y in range(N):
        z,=[v for v in nbr[y] if v//4!=y//4]
        for x in nbr[y]-{z}:
            assert x//4==y//4 and x not in nbr[z] and nbr[x]&nbr[z]=={y}
            pair=tuple(sorted((x,z)));assert pair not in pairs;pairs.add(pair)
            endpoints.update((x,z))
            for u,v in ((x,y),(y,z)):links[tuple(sorted((u,v)))]+=1
            for u in (x,z):
                for v in nbr[u]:edge_curv[tuple(sorted((u,v)))]+=1
    assert len(pairs)==3*N and all(endpoints[x]==6 for x in range(N))
    assert set(edge_curv)==set(E) and all(edge_curv[e]==12 for e in E)
    assert all(links[x,y]==(2 if x//4==y//4 else 6) for x,y in E)
    return {'tetrahedra':N,'edges':len(E),'mixed_paths':len(pairs),'endpoint_incidences':sum(endpoints.values()),
            'hopping_edge_incidences':sum(edge_curv.values()),'link_coordinate_incidences':sum(links.values())}

def onebody():
    # 24 flag modes per site, identity spin; J=i*alpha*S, S skew.
    def W(x,y,p):
        return {(24*y+g.S4.index(g.comp(p,r)),24*x+i):1 for i,r in enumerate(g.S4)}
    tests=0
    for p in g.S4:
        Z=W(0,2,p);S=add(tr(Z),Z,-1)
        assert mul(S,S)=={(24*x+i,24*x+i):-1 for x in (0,2) for i in range(24)}
        for u,v in combinations(range(4),2):
            if (u,v)==(0,2):continue
            incident=len({u,v}&{0,2})
            assert incident in (0,1)
            for q in g.S4:
                X=W(u,v,q);T=add(X,tr(X))
                assert scale(-1,comm(S,comm(S,T)))==scale(incident,T)
                tests+=1
    return {'transport_permutations':24,'hopping_permutations':24,'double_commutator_checks':tests,
            'scope':'exact identity-spin flags; arbitrary FM.16 spin unitary proved analytically'}

def hop(b,i,j):
    if not (b>>j&1) or b>>i&1:return None
    sig=(-1)**((b&((1<<j)-1)).bit_count());b^=1<<j
    sig*=(-1)**((b&((1<<i)-1)).bit_count());b|=1<<i
    return b,sig

def hubbard():
    S=Counter()
    for b in range(16):
        for i,j,c in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1)):
            h=hop(b,i,j)
            if h:S[h[0],b]+=c*h[1]
    S={ij:v for ij,v in S.items() if v}
    assert tr(S)==scale(-1,S)
    V={(b,b):F(((b&3).bit_count()-1)**2+((b>>2).bit_count()-1)**2,2) for b in range(16)}
    V={ij:v for ij,v in V.items() if v}
    C=scale(F(-1,2),comm(S,comm(V,S))) # I=i*S
    PS=projector({6:1,9:-1});PD=projector({3:1,12:-1})
    assert C==scale(4,add(PS,PD,-1))
    assert mul(PS,PS)==PS and mul(PD,PD)==PD and not mul(PS,PD)
    assert mul(V,PD)==PD and not mul(V,PS)
    assert all(V.get((i,i),0)>=0 for i in range(16))
    assert C==tr(C)
    # Two orthogonal rank-one eigenprojectors give exact spectrum.
    assert sum(PS.get((i,i),0) for i in range(16))==sum(PD.get((i,i),0) for i in range(16))==1
    return {'dimension':16,'nonzero_entries':[[i,j,str(v)] for (i,j),v in sorted(C.items())],
            'spectrum':{'-4':1,'0':14,'4':1},'matrix_entries_compared':256,
            'scope':'one paired flag, exact Fock signs; not interacting ground-state evaluation'}

def algebra():
    # Electric projector can have negative curvature even though positive.
    J={(0,1):1,(1,0):1};P={(0,0):1}
    C=scale(F(1,2),comm(J,comm(P,J)))
    assert C=={(0,0):-1,(1,1):1}
    # Rational coupling test using c^2+D*c/2=12 A^2 and monotonicity.
    A=F(1);rows=[]
    for u,b in product((F(1,1000),F(1,100),F(1,20),F(1,5),F(1)),
                       (F(1,100000),F(1,10000),F(1,5000),F(1,100),F(1))):
        D=u+3*b/4;t=48*u+2304*b
        passes=t*t+D*t/2<12*A*A
        wedge=t<=A
        if wedge:assert passes and D<=A and 9*A*A+3*D*A/2<12*A*A
        rows.append({'U/A':str(u),'kappa/A':str(b),'exact_sufficient_region':passes,'conservative_wedge':wedge})
    L=322*97;r=2304*L**2;d=F(1,2304)
    assert d*432==F(3,16) and 432*L**2/F(r)==F(3,16)
    assert r>2*d
    return {'electric_curvature_example':[[i,j,str(v)] for (i,j),v in sorted(C.items())],
            'parameter_cases':rows,'L_star':L,'window_d':str(d),'window_r':r}

if __name__=='__main__':
    bases={'5-cell':list(combinations(range(5),4)),
           '16-cell':[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           '600-cell':g.regular()}
    out={}
    for name,base in bases.items():
        for m in ((1,2,3,4,8) if name=='5-cell' else ((1,2,4) if name=='16-cell' else (1,2))):
            out[f'{name}/m={m}']=geometry(base,m)
    print(json.dumps({'scope':'Exact incidence, Fock algebra, finite rational bounds and illustrative positive-projector curvature; no actual interacting ground-state spectrum computed.',
                      'geometries':out,'one_body':onebody(),'hubbard':hubbard(),'algebra':algebra()},indent=2,sort_keys=True))
