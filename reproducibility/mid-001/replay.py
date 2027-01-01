#!/usr/bin/env python3
"""Exact finite certificates for MID.001A; no many-body ground-state solve."""
import itertools as it
import json
from fractions import Fraction as F

def mul(a,b):
    return tuple(a[b[i]] for i in range(4))
def parity(a):
    return (-1)**sum(a[i]>a[j] for i in range(len(a)) for j in range(i+1,len(a)))
def transpose(i,j):
    a=list(range(4)); a[i],a[j]=a[j],a[i]; return tuple(a)
def eye(n): return [[int(i==j) for j in range(n)] for i in range(n)]
def scale(a,k): return [[k*x for x in row] for row in a]
def add(a,b): return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]
def prod(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a): return sum(a[i][i] for i in range(len(a)))
def iszero(a): return all(x==0 for row in a for x in row)
perms=list(it.permutations(range(4)))
v4=[(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
def quotient(g): return min(mul(v,g) for v in v4)
Q=sorted(set(map(quotient,perms)))
assert len(Q)==6 and all(parity(g)==parity(quotient(g)) for g in perms)
assert all(quotient(mul(a,b))==quotient(mul(quotient(a),quotient(b))) for a in perms for b in perms)
nodes=list(it.product(range(4),Q)); index={x:i for i,x in enumerate(nodes)}
n=len(nodes)
bijection={(g[0],quotient(g)):g for g in perms}
assert len(bijection)==24
L=scale(eye(n),3)
edges=set()
for u,(i,q) in enumerate(nodes):
    for j in range(4):
        if i==j: continue
        t=transpose(i,j)
        target=(j,quotient(mul(t,q)))
        v=index[target]
        L[u][v]-=1; edges.add(tuple(sorted((u,v))))
        g=bijection[(i,q)]
        k=g.index(j)
        assert mul(t,g)==mul(g,transpose(0,k))==bijection[target]
assert len(edges)==36 and all(sum(row)==0 for row in L)
assert L==list(map(list,zip(*L)))
I=eye(n)
P0=[[int(i==j) for j,q2 in nodes] for i,q1 in nodes] # six times projector
Ps=[[int(i==j)*parity(q1)*parity(q2) for j,q2 in nodes] for i,q1 in nodes]
Pt=add(scale(I,6),scale(add(P0,Ps),-1))
P=[P0,Ps,Pt]
for i,A in enumerate(P):
    assert prod(A,A)==scale(A,6)
    assert prod(L,A)==prod(A,L)
    for j,B in enumerate(P):
        if i!=j: assert iszero(prod(A,B))
    for q in Q:
        perm=[index[(x,quotient(mul(r,q)))] for x,r in nodes]
        assert all(L[u][v]==L[perm[u]][perm[v]] for u in range(n) for v in range(n))
    assert all(sum((A[u][j]-A[v][j])**2 for j in range(n))==12*A[u][u] for u,v in edges)
poly=prod(prod(add(L,scale(I,-1)),add(L,scale(I,-3))),add(L,scale(I,-5)))
assert iszero(prod(poly,Pt))
assert iszero(prod(prod(L,add(L,scale(I,-4))),P0))
assert iszero(prod(prod(add(L,scale(I,-2)),add(L,scale(I,-6))),Ps))
moments=[[tr(A)//6,tr(prod(L,A))//6,tr(prod(prod(L,L),A))//6] for A in P]
assert moments==[[4,12,48],[4,12,48],[16,48,192]]
choices=[[r for r in it.product(range(25),repeat=len(energies)) if all(sum(c*e**j for c,e in zip(r,energies))==target[j] for j in range(3))] for energies,target in zip([(0,4),(2,6),(1,3,5)],moments)]
assert choices==[[(1,3)],[(3,1)],[(6,4,6)]]
# Exact longitudinal source phase covariance on all lifted edges,
# using fourth roots of unity and a nonconstant deterministic source.
chi=[(5*u+u//6)%4 for u in range(n)]
roots=[1,1j,-1,-1j]
for u,v in edges:
    for p in range(4):
        assert roots[(p+chi[v]-chi[u])%4]==roots[chi[v]]*roots[p]*roots[(-chi[u])%4]
# Standard spin cancellation: use the sum-zero plane in R^3.
# The projection onto that plane, viewed as a tensor, is invariant
# under simultaneous permutations (3 times the projection is 3I-J).
pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
def pair_action(g):
    def canonical(p):return tuple(sorted(tuple(sorted(g[k] for k in ab)) for ab in p))
    return tuple(pairs.index(canonical(p)) for p in pairs)
K=[[3*int(i==j)-1 for j in range(3)] for i in range(3)]
assert all(sum(row)==0 for row in K)
for i,j in it.combinations(range(4),2):
    p=pair_action(transpose(i,j))
    assert all(K[p[u]][p[v]]==K[u][v] for u in range(3) for v in range(3))
# Rational moment-window algebra checks, not sampled ground-state spectra.
a=F(1); c=F(1,3); c0=c/6; M0=F(96); M2=6144*a*a; B=32*a
delta=c0/(4*M0); R=4*M2/c0
assert delta*M0+M2/R==c0/2 and delta<R
assert c0/(4*B)==c/(768*a)
print(json.dumps({"certificate":"MID.001A exact finite algebra","cluster_vertices":n,"cluster_edges":len(edges),"quotient_product_checks":len(perms)**2,"projector_ranks":[t[0] for t in moments],"projector_first_second_moments":moments,"eigenvalues":{"trivial":{"0":1,"4":3},"sign":{"2":3,"6":1},"standard":{"1":6,"3":4,"5":6}},"polynomial_certificate":True,"right_symmetry_checks":6*n*n,"incidence_fraction_checks":3*len(edges),"phase_covariance_checks":4*len(edges),"standard_spin_invariant_checks":6*9,"rational_window_example":{"delta":str(delta),"R":str(R),"rank_fraction":str(c0/(4*B))},"scope":"exact internal finite matrix and algebra only; no interacting diagonalization"},sort_keys=True,indent=2))
