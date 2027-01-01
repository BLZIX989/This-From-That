#!/usr/bin/env python3
"""REC-002F: exact one-fermion neutral reduction and triangle-charge witnesses.
No full many-body diagonalization, spin extension or fitted scaling.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json, sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'reproducibility/rec-002e'))
from replay import chamber, bary, key, incidence, regular, projectivity, comp, inv, action
from twisted_certificate import V4, I, flux, confirm_flux, ip, dual

S4 = tuple(permutations(range(4)))
coset = {f: min(comp(g,f) for g in V4) for f in S4}
cosets = sorted(set(coset.values()))
assert len(cosets) == 6

def char(mu,g):
    return 1-2*ip(mu,g)

def algebra():
    # Exact Walsh coefficient: one-particle local characters are each
    # present once in each of six regular V4 orbits (times spin two).
    for mu,nu in product(range(4), repeat=2):
        assert sum(char(mu,g)*char(nu,g) for g in range(4)) == 4*(mu==nu)
    checks=0
    for p,f,h in product(S4,S4,V4):
        # Projectivity carries left cosets; link dressing disappears in
        # the neutral orbit sum, with no dependence on the link variable.
        assert coset[comp(h,comp(p,f))] == coset[comp(p,coset[f])]
        for mu in range(4):
            nu=dual(action(inv(p)),mu)
            assert all(char(nu,action(p)[g])==char(mu,g) for g in range(4))
            checks+=1
    return checks

def mesh(coarse,m):
    coarse=[tuple(sorted(t)) for t in coarse]
    keys={}
    mid=[]
    # Scalar trial in first parent, min barycentric coordinates of
    # final child affine centers. Integer common denominator 16m.
    amplitudes=[]
    ts=tuple(chamber(m,3))
    for j,t in enumerate(coarse):
        for u in ts:
            vs=sorted((keys.setdefault(key(t,bary(x,m)),len(keys)),x) for x in u)
            mid.append(tuple(i for i,x in vs))
            vals=[bary(x,m) for i,x in vs]
            s=[sum(v[k] for v in vals) for k in range(4)]
            for i in range(4):
                # 4*sum(three old vertices) + sum(all parent vertices).
                amplitudes.append(min(5*s[k]-4*vals[i][k] for k in range(4)) if j==0 else 0)
    fine=[]
    nv=len(keys)
    for a,t in enumerate(mid):
        for i in range(4):
            fine.append(tuple(sorted(set(t)-{t[i]}|{nv+a})))
    fs=incidence(fine)
    assert len(fs)==2*len(fine) and all(len(inc)==2 for inc in fs.values())
    E=sorted(tuple(inc) for inc in fs.values())
    adj=[[] for _ in fine]
    A={}
    for x,y in E:
        p=projectivity(fine[x],fine[y])
        A[x,y]=action(p); A[y,x]=action(inv(p))
        adj[x].append((y,p)); adj[y].append((x,inv(p)))
    assert all(len(row)==4 for row in adj)
    return fine,E,adj,A,amplitudes

def run(coarse,m):
    fine,E,adj,A,amp=mesh(coarse,m)
    N=len(fine)
    # Construct exact six-sheet adjacency by explicit permutation of
    # left cosets. It is the neutral, spin-identity one-particle block.
    cover=[[] for _ in range(6*N)]
    for x,row in enumerate(adj):
        for y,p in row:
            for i,c in enumerate(cosets):
                k=cosets.index(coset[comp(p,c)])
                cover[6*x+i].append(6*y+k)
    assert all(len(set(row))==4 for row in cover)
    assert all(i in cover[j] for i,row in enumerate(cover) for j in row)
    seen={0}; queue=deque([0])
    while queue:
        for j in cover[queue.popleft()]:
            if j not in seen: seen.add(j); queue.append(j)
    assert len(seen)==len(cover)
    # Count exact support-three electric characters. A triangle crossing
    # clusters is impossible because each fine vertex has one external link.
    assert all(sum(y//4!=x//4 for y,p in row)==1 for x,row in enumerate(adj))
    neutral=set()
    single=set()
    coverage=defaultdict(set)
    for a in range(N//4):
        for tri in combinations(range(4*a,4*a+4),3):
            for k,x in enumerate(tri):
                cyc=list(tri[k:]+tri[:k])
                n=0
                for l in (1,2,3):
                    q,ls=flux(cyc,A,l)
                    check=confirm_flux(ls,A)
                    assert check=={x:v for x,v in q.items() if v}
                    label=tuple(sorted(ls.items()))
                    assert len(label)==3
                    if not check:
                        neutral.add(label); n+=1
                    else:
                        assert set(check)=={x}
                        mu=check[x]
                        single.add((x,mu,label)); coverage[x].add(mu)
                assert n==1
    assert len(neutral)==N and len(single)==6*N
    assert len(coverage)==N and all(v=={1,2,3} for v in coverage.values())
    # Scalar reducing subspace, spin fixed, coefficient a chosen negative
    # merely for the sign-specific excitation test. Work in units |a|.
    # Orthogonal to uniform constant: center amplitudes exactly.
    S=sum(amp); D=N*sum(v*v for v in amp)-S*S
    Q=N*sum((amp[x]-amp[y])**2 for x,y in E)
    assert D>0 and Q>0
    rayleigh=Fraction(Q,D)
    # Direct matrix application K/|a|=4I-A, and exact second moment.
    kf=[4*amp[x]-sum(amp[y] for y,p in row) for x,row in enumerate(adj)]
    assert sum(kf)==0 and sum(amp[x]*kf[x] for x in range(N))*N==Q
    lifted=[amp[i//6] for i in range(6*N)]
    assert all(4*lifted[i]-sum(lifted[j] for j in row)==kf[i//6] for i,row in enumerate(cover))
    sec=Fraction(N*sum(x*x for x in kf),D)
    return dict(fine_cells=N,dual_edges=len(E),neutral_one_particle_dimension=12*N,
                six_sheet_adjacency_vertices=6*N,six_sheet_adjacency_edges=12*N,
                zero_flux_scalar_dimension=N,zero_flux_scalar_degree=4,
                exact_neutral_support_three_characters=len(neutral),
                exact_single_charge_support_three_assignments=len(single),
                all_site_nonzero_character_pairs_covered=3*N,
                first_moment_over_abs_a=str(rayleigh),
                second_moment_over_abs_a_squared=str(sec),
                m_squared_first_moment_over_abs_a=str(m*m*rayleigh))
def solve(M,b):
    """Small exact rational elimination, nonsingular pinned Laplacian."""
    n=len(b); a=[[Fraction(v) for v in row]+[Fraction(y)] for row,y in zip(M,b)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        a[j],a[k]=a[k],a[j]
        d=a[j][j];a[j]=[x/d for x in a[j]]
        for k in range(n):
            if k!=j:
                d=a[k][j];a[k]=[x-d*y for x,y in zip(a[k],a[j])]
    return [row[-1] for row in a]

def periodic_reference():
    """Infinite affine Freudenthal lattice with terminal centroid split.
    Bloch symbol is exact in the scalar reducing block, not a global
    spherical continuum theorem. Solve the cell corrector rationally.
    """
    tiles=[]
    for p in permutations(range(3)):
        v=[(0,0,0)]; x=[0,0,0]
        for i in p:
            x[i]+=1;v.append(tuple(x))
        b=tuple(sum(y[k] for y in v) for k in range(3))
        vs=[tuple(4*u for u in y) for y in v]
        for i in range(4):
            tiles.append(tuple(sorted(vs[:i]+[b]+vs[i+1:])))
    M=len(tiles); assert M==24
    face_map=defaultdict(list)
    for d in product((-1,0,1),repeat=3):
        for i,t in enumerate(tiles):
            u=tuple(tuple(x[k]+4*d[k] for k in range(3)) for x in t)
            for f in combinations(u,3): face_map[f].append((i,d))
    edges=set(); z=(0,0,0)
    for i,t in enumerate(tiles):
        for f in combinations(t,3):
            inc=face_map[f]
            assert len(inc)==2 and (i,z) in inc
            j,d=next(x for x in inc if x!=(i,z))
            edges.add(min((i,j,d),(j,i,tuple(-x for x in d))))
    edges=sorted(edges); assert len(edges)==2*M
    B=[]; D=[]
    for i,j,d in edges:
        B.append([int(k==j)-int(k==i) for k in range(M)]);D.append(d)
    L=[[sum(row[i]*row[j] for row in B) for j in range(M)] for i in range(M)]
    # Pinned corrector with chi_0=0; row equations include the unpinned one.
    chis=[]
    for q in range(3):
        rhs=[-sum(row[i]*d[q] for row,d in zip(B,D)) for i in range(M)]
        chi=[Fraction(0)]+solve([row[1:] for row in L[1:]],rhs[1:])
        assert all(sum(x*y for x,y in zip(row,chi))==v for row,v in zip(L,rhs))
        chis.append(chi)
    corr=[[Fraction(d[q])+sum(row[i]*chis[q][i] for i in range(M)) for q in range(3)] for row,d in zip(B,D)]
    tensor=[[sum(v[i]*v[j] for v in corr)/M for j in range(3)] for i in range(3)]
    assert all(tensor[i][j]==tensor[j][i] for i in range(3) for j in range(3))
    assert tensor[0][0]>0
    assert tensor[0][0]*tensor[1][1]-tensor[0][1]**2>0
    det=sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(3),2))*tensor[0][p[0]]*tensor[1][p[1]]*tensor[2][p[2]] for p in permutations(range(3)))
    assert det>0
    return {"cell_vertices":M,"undirected_periodic_edges":len(edges),"oriented_edge_list":[[i,j,list(d)] for i,j,d in edges],"corrector_columns":[[str(x) for x in c] for c in chis],"bloch_quadratic_tensor":[[str(x) for x in row] for row in tensor],"determinant":str(det)}
def main():
    r={"scope":"Exact gauge character algebra, refined geometry, scalar and six-sheet physical one-fermion block, triangle fluxes, and rational spectral moments. Gap upper bound from trial, not eigenvalue. Identity spin and a<0 for collective scalar test; arbitrary unitary spin for neutral reduction.","finite_character_covariance_checks":algebra(),"cases":{},"periodic_reference":periodic_reference()}
    bases={"5-cell":list(combinations(range(5),4)),"16-cell":[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],"600-cell":regular()}
    for name,t in bases.items():
        for m in ((1,2,3,4,8) if name=="5-cell" else ((1,2,4) if name=="16-cell" else (1,2))):
            r["cases"][f"{name}/m={m}"]=run(t,m)
    print(json.dumps(r,sort_keys=True,indent=2))
if __name__=='__main__': main()
