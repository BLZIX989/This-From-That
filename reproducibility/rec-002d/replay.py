#!/usr/bin/env python3
"""Exact 1–4 radial subdivision; flag descent, holonomy and local spectrum."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
from fractions import Fraction
import json, sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'computational/bridge-003'))
from geometry_base import regular, dot, even, sign
from twisted_certificate import projectivity, comp, inv, action, I
sys.path.insert(0,str(ROOT/'computational/bridge-008'))
from holonomy_axes import Z, ONE, qmul, qcon, qsub, compress

def v600():
    vs=set()
    for i in range(4):
        for sg in [-1,1]:
            v=[Z]*4;v[i]=(2*sg,0);vs.add(tuple(v))
    vs.update(tuple((sg,0) for sg in ss) for ss in product([-1,1],repeat=4))
    for ss in product([-1,1],repeat=3):
        v=(sign((0,1),ss[0]),sign(ONE,ss[1]),sign((-1,1),ss[2]),Z)
        for p in permutations(range(4)):
            if even(p):vs.add(tuple(v[i] for i in p))
    return sorted(vs)
def fvec(T):return [len({x for t in T for x in combinations(t,k)}) for k in range(1,5)]
def faces(t):return set(combinations(t,3))
def graph(T):
    D=defaultdict(list)
    for i,t in enumerate(T):
        for f in faces(t):D[f].append(i)
    assert len(T)==len(set(T)) and all(len(v)==2 for v in D.values())
    E={tuple(v) for v in D.values()};assert len(E)==len(D)==2*len(T)
    return E,D
def trans(i,j):
    p=list(I);p[i],p[j]=p[j],p[i];return tuple(p)
def matmul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def charpoly(A):
    n=len(A);B=[[int(i==j) for j in range(n)] for i in range(n)];c=[1]
    for k in range(1,n+1):
        B=matmul(A,B);tr=sum(B[i][i] for i in range(n));assert tr%k==0
        v=-tr//k;c.append(v)
        for i in range(n): B[i][i]+=v
    assert not any(x for r in B for x in r)
    return c
def poly(roots):
    c=[1]
    for r in roots:
        d=[0]*(len(c)+1)
        for i,x in enumerate(c):d[i]+=x;d[i+1]-=r*x
        c=d
    return c
def run_case(T,V,expected_diag,expected_off,inner):
    E,D=graph(T);n=len(T);nv=len(V);new=[];H=[]
    # original vertices and Gram entries are checked exactly
    for t in T:
        assert all(inner(V[i],V[j])==(expected_diag if i==j else expected_off) for i in t for j in t)
    for a,t in enumerate(T):
        b=nv+a;children=[tuple(sorted(set(t)-{t[i]}|{b})) for i in range(4)]
        assert len(set(children))==4
        for i,c in enumerate(children):
            H.append(tuple(c.index(b if j==i else t[j]) for j in range(4)))
        new.extend(children)
        # barycentric coefficient matrix: replacing column i by (1/4,...,1/4)
        # determinant is 1/4 by column multilinearity; exact rational check.
        for i in range(4):
            M=[[Fraction(1,4) if j==i else Fraction(int(k==j)) for j in range(4)] for k in range(4)]
            det=sum((-1)**sum(p[k]>p[l] for k,l in combinations(range(4),2))*prodq([M[k][p[k]] for k in range(4)]) for p in permutations(range(4)))
            assert det==Fraction(1,4)
    F,Faces=graph(new); assert set(D)<=set(Faces)
    f0,f1=fvec(T),fvec(new);assert [y-x for x,y in zip(f0,f1)]==[n,4*n,6*n,3*n]
    internal=0;external=0;flags={}
    for u,v in sorted(F):
        p=comp(inv(H[v]),comp(projectivity(new[u],new[v]),H[u]))
        if u//4==v//4:
            i,j=u%4,v%4;assert p==trans(i,j);internal+=1
            flags[u,v]=p;flags[v,u]=inv(p)
        else:
            assert p==projectivity(T[u//4],T[v//4]);external+=1
    assert internal==6*n and external==len(E)
    triangle_count=0;root_invariants=0
    for a in range(n):
        for i in range(4):
            others=[j for j in range(4) if j!=i];hol=[]
            for j,k in combinations(others,2):
                u,v,w=(4*a+x for x in (i,j,k))
                h=comp(flags[w,u],comp(flags[v,w],flags[u,v]))
                assert h==trans(j,k)
                hol.append(action(h));triangle_count+=1
            assert [x for x in range(4) if all(h[x]==x for h in hol)]==[0];root_invariants+=1
    return {'coarse_f_vector':f0,'fine_f_vector':f1,'coarse_dual_edges':len(E),'fine_dual_edges':len(F),
            'external_flags_preserved':external,'internal_edges':internal,'based_triangle_transpositions':triangle_count,'roots_with_no_nonzero_parallel_charge':root_invariants}
def prodq(xs):
    p=1
    for x in xs:p*=x
    return p
def run():
    # 5-cell in sum-zero hyperplane of R5 (scaled coordinates 5e_i-1)
    V5=[tuple(5*int(i==j)-1 for j in range(5)) for i in range(5)]
    V16=[tuple((1 if s==0 else -1) if j==i else 0 for j in range(4)) for i in range(4) for s in range(2)]
    ip=lambda a,b:sum(x*y for x,y in zip(a,b))
    vals={'5-cell':run_case(list(combinations(range(5),4)),V5,20,-5,ip),
          '16-cell':run_case([tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],V16,1,0,ip),
          '600-cell':run_case(regular(),v600(),(4,0),(0,2),dot)}
    # 12-dimensional permutation-charge graph Laplacian; exact charpoly.
    L=[[3*int(i==j) for j in range(12)] for i in range(12)]
    for i,j in combinations(range(4),2):
        p=action(trans(i,j))
        for k in range(1,4):
            a,b=3*i+k-1,3*j+p[k]-1;L[a][b]=L[b][a]=-1
    c=charpoly(L);assert c==poly([0]+[1]*3+[3]*2+[4]*3+[5]*3)
    # Conditional extension to irregular spherical circumcenters, not original
    # microscopic law: for parent e0..e3 and b=(1,1,1,1)/2, C_i has -1 at i.
    C=[tuple((-1 if i==j else 1,0) for j in range(4)) for i in range(4)]
    Q={(i,j):compress(qmul(qcon(C[j]),qsub(C[i],C[j]))) for i in range(4) for j in range(4) if i!=j}
    hol=[]
    for i,j,k in combinations(range(4),3):
        h=compress(qmul(Q[k,i],qmul(Q[j,k],Q[i,j])))
        assert h[0]==Z and any(x!=Z for x in h[1:])
        hol.append({'triangle':[i,j,k],'projective_quaternion_Zphi':h})
    return {'scope':'one simultaneous abstract/radial 1-4 per original cell; exact Gram and barycentric checks, flags and local spectrum; circumcenter spin extension diagnostic only',
            'cases':vals,'full_charge_laplacian_charpoly_coefficients':c,
            'charge_sum_zero_spectrum':{'1':3,'3':2,'5':3},'conditional_16cell_circumcenter_spin_holonomy':hol}
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
