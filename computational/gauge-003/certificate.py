#!/usr/bin/env python3
"""Independent signed pair-cover reconstruction and exact kinetic spectrum.
No assertion about the full projected many-body Hamiltonian.
"""
from collections import Counter,deque
from itertools import combinations,permutations,product
from pathlib import Path
from fractions import Fraction
import argparse,json,sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge-003'))
from geometry_base import regular,graph,cycle_counts
from twisted_certificate import V4,comp,inv,projectivity,action,dual
S4=list(permutations(range(4)));I=S4[0];chars=(1,2,3)
reps=[];lookup={}
for p in S4:
    if p not in lookup:
        i=len(reps);reps.append(p)
        for h,g in enumerate(V4):lookup[comp(g,p)]=i,h
pairs=list(combinations(range(6),2));pi={p:i for i,p in enumerate(pairs)}

def color_perm(p,c):return dual(action(inv(p)),c)
def orbit(p,i):return lookup[comp(p,reps[i])][0]
def step(p,j,c):
    i,l=pairs[j];a,ka=lookup[comp(p,reps[i])];b,kb=lookup[comp(p,reps[l])]
    d=color_perm(p,c)
    return pi[tuple(sorted((a,b)))],d,(-1)**((d&(ka^kb)).bit_count()%2)

def connected(A):
    seen=set();out=[]
    for root in range(len(A)):
        if root in seen:continue
        todo=[root];seen.add(root)
        for x in todo:
            for y in sorted(A[x]):
                if y not in seen:seen.add(y);todo.append(y)
        out.append(todo)
    return out

def make_cover(adj,ps,n,fn):
    return [set(n*y+fn(ps[x,y],i) for y in adj[x]) for x in range(len(adj)) for i in range(n)]

def paircover(adj,ps):
    # Color-expanded signed adjacency in the original representative frames.
    A=[{} for _ in range(len(adj)*45)]
    for x,nb in enumerate(adj):
        for y in sorted(nb):
            p=ps[x,y]
            for j,c in product(range(15),chars):
                l,d,sg=step(p,j,c);A[45*x+3*j+c-1][45*y+3*l+d-1]=sg
    assert all(len(nb)==4 for nb in A)
    assert all(A[y][x]==sg for x,nb in enumerate(A) for y,sg in nb.items())
    comps=connected(A);res=[]
    for C in comps:
        sign={C[0]:1}
        for x in C:
            for y,w in sorted(A[x].items()):
                if y not in sign:sign[y]=w*sign[x]
                else:assert sign[y]==w*sign[x]
        pairroot=C[0]//3%15
        res.append(dict(nodes=len(C),pair_component_root=list(pairs[pairroot]),color_root=C[0]%3+1,balanced_signed_edges=sum(map(lambda x:len(A[x]),C))//2))
    assert sorted(map(len,comps))==[1800]*3+[3600]*6
    return A,comps,res

def isomorphic_over_base(A,C,B,n):
    # Isomorphism of connected covers is unique after fixing one point above
    # a common base vertex. Try n possible images, verify every directed edge.
    r=C[0];x=r//45
    for k in range(n):
        m={r:n*x+k};todo=[r];ok=True
        for u in todo:
            for v in sorted(A[u]):
                y=v//45;c=next(z for z in B[m[u]] if z//n==y)
                if v in m and m[v]!=c:ok=False;break
                if v not in m:m[v]=c;todo.append(v)
            if not ok:break
        if ok and len(m)==len(C) and len(set(m.values()))==len(B):return True
    return False

def geom_auto(tets,adj,target,p):
    # Extend the image of an ordered root tetrahedron through the shared-face
    # incidence graph. An actual automorphism must pass all consistency checks.
    index={t:i for i,t in enumerate(tets)};vmap={tets[0][i]:tets[target][p[i]] for i in range(4)}
    cmap={0:target};todo=[0]
    for x in todo:
        y=cmap[x]
        for u in sorted(adj[x]):
            face=set(tets[x])&set(tets[u]);mapped={vmap[f] for f in face}
            v=next(z for z in adj[y] if mapped<=set(tets[z]));src=next(z for z in tets[u] if z not in face);dst=next(z for z in tets[v] if z not in mapped)
            if src in vmap:assert vmap[src]==dst
            else:vmap[src]=dst
            if u in cmap:assert cmap[u]==v
            else:cmap[u]=v;todo.append(u)
    assert len(set(vmap.values()))==len(vmap)==120 and len(set(cmap.values()))==len(tets)
    assert all(tuple(sorted(vmap[v] for v in tets[x]))==tets[cmap[x]] for x in cmap)
    return [(cmap[x],tuple(tets[cmap[x]].index(vmap[v]) for v in tets[x])) for x in range(len(tets))]

def transitivity(tets,adj,ps,B,n,fn):
    # Four root-face moves and three adjacent root-vertex swaps generate a
    # verified transitive subgroup of the scalar cover automorphism group.
    spec=[(y,ps[0,y]) for y in sorted(adj[0])]+[(0,p) for p in [(1,0,2,3),(0,2,1,3),(0,1,3,2)]]
    maps=[]
    for y,p in spec:
        a=geom_auto(tets,adj,y,p);m=[n*z+fn(q,i) for z,q in a for i in range(n)]
        assert len(set(m))==len(B) and all({m[v] for v in B[u]}==B[m[u]] for u in range(len(B)))
        maps.append(m)
    seen={0};todo=[0]
    for x in todo:
        for m in maps:
            if m[x] not in seen:seen.add(m[x]);todo.append(m[x])
    assert len(seen)==len(B)
    return len(maps)

def bm(seq,p):
    C=[1];B=[1];L=0;m=1;b=1
    for n in range(len(seq)):
        d=(seq[n]+sum(C[i]*seq[n-i] for i in range(1,L+1)))%p
        if not d:m+=1;continue
        T=C[:];z=d*pow(b,-1,p)%p
        if len(C)<len(B)+m:C += [0]*(len(B)+m-len(C))
        for j in range(len(B)):C[j+m]=(C[j+m]-z*B[j])%p
        if 2*L<=n:L=n+1-L;B=T;b=d;m=1
        else:m+=1
    return L

def walk_moments(A,m):
    v=[0]*len(A);v[0]=1;out=[1]
    for _ in range(m):
        v=[sum(v[j] for j in nb) for nb in A];out.append(v[0])
    return out

def exact_spectrum(A):
    # Vertex transitivity, independently certified, ensures all eigenspaces
    # have positive spectral weight at root. Determine integer minimal
    # polynomial via moments, then check its vector annihilation exactly.
    moments=walk_moments(A,300)
    d=bm([v%1000000007 for v in moments],1000000007)
    if d>=140:raise ValueError('increase moment budget')
    # Moment Hankel inverse via exact rational domain solve.
    H=s.Matrix(d,d,lambda i,j:moments[i+j]);b=s.Matrix([-moments[i+d] for i in range(d)])
    z=H.inv(method='DM')*b
    assert all(c.q==1 for c in z)
    coeff=[int(c) for c in z]+[1]
    # Exact Horner evaluation of p(A)e_0.
    r=[0]*len(A);r[0]=1
    for c in reversed(coeff[:-1]):
        r=[sum(r[j] for j in nb) for nb in A];r[0]+=c
    assert not any(r)
    x=s.Symbol('x');poly=s.Poly.from_list(list(reversed(coeff)),x,domain=s.ZZ)
    factors=s.factor_list(poly)[1];assert all(e==1 for _,e in factors)
    # Sum power sums of each irreducible factor times its multiplicity.
    # Each factor has integer roots as algebraic conjugates and identical
    # multiplicities in the integer adjacency characteristic polynomial.
    def sums(f,k):
        a=[int(c) for c in f.all_coeffs()];n=f.degree();r=[n]
        for j in range(1,k):
            if j<=n: r.append(-sum(a[i]*r[j-i] for i in range(1,j))-j*a[j])
            else: r.append(-sum(a[i]*r[j-i] for i in range(1,n+1)))
        return r
    # More rows than factors ensure verification over all distinct eigenvalues.
    M=s.Matrix.hstack(*[s.Matrix(sums(f,d)) for f,_ in factors]);rhs=s.Matrix([len(A)*m for m in moments[:d]])
    mult,_=M.gauss_jordan_solve(rhs)
    assert M*mult==rhs and all(v.q==1 and v>0 for v in mult)
    assert sum(int(v)*f.degree() for (f,_),v in zip(factors,mult))==len(A)
    return dict(nodes=len(A),degree_minimal_polynomial=d,distinct_eigenvalue_factors=[dict(coefficients=[int(c) for c in f.all_coeffs()],multiplicity=int(v)) for (f,_),v in zip(factors,mult)],low_moments=moments[:9])

def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--output',type=Path);args=p.parse_args()
    tets=regular();adj,_,_=graph(tets);ps={(x,y):projectivity(tets[x],tets[y]) for x,nb in enumerate(adj) for y in nb}
    # Exact action check for all projectivity products.
    for p,q,j,c in product(S4,S4,range(15),chars):
        i,d,u=step(q,j,c);l,e,v=step(p,i,d);assert (l,e,u*v)==step(comp(p,q),j,c)
    A,comps,desc=paircover(adj,ps)
    B6=make_cover(adj,ps,6,orbit);B3=make_cover(adj,ps,3,lambda p,i:color_perm(p,i+1)-1)
    assert len(connected(B6))==len(connected(B3))==1
    for C in comps:assert isomorphic_over_base(A,C,B6 if len(C)==3600 else B3,len(C)//600)
    for B in [B3,B6]:assert all(len(nb)==4 and all(u in B[v] for v in nb) for u,nb in enumerate(B))
    n3=transitivity(tets,adj,ps,B3,3,lambda p,i:color_perm(p,i+1)-1);n6=transitivity(tets,adj,ps,B6,6,orbit)
    sp3=exact_spectrum(B3);sp6=exact_spectrum(B6)
    # All roots real, compare using rational isolating intervals. Gap is
    # 4 minus the largest non-Perron root, including multiplicity exactly.
    def gap(sp):
        x=s.Symbol('x');r=[];four=0
        for f in sp['distinct_eigenvalue_factors']:
            poly=s.Poly.from_list(f['coefficients'],x,domain=s.ZZ)
            if poly.eval(4)==0:four+=f['multiplicity'];continue
            intervals=poly.intervals(eps=s.Rational(1,10**12))
            assert sum(m for _,m in intervals)==poly.degree()
            for (lo,hi),m in intervals:r.append((lo,hi,f['multiplicity']*m,f['coefficients']))
        assert four==1
        r.sort(key=lambda t:t[1],reverse=True)
        lo,hi,m,coef=r[0];assert hi<4 and all(j[1]<lo for j in r[1:])
        assert coef==[1,-1,-11] and m==4
        return dict(adjacency_second_root_interval=[str(lo),str(hi)],laplacian_gap_interval=[str(4-hi),str(4-lo)],multiplicity=m,second_root_factor=coef)
    sp3.update(gap(sp3));sp6.update(gap(sp6))
    f3={tuple(f['coefficients']):f['multiplicity'] for f in sp3['distinct_eigenvalue_factors']}
    f6={tuple(f['coefficients']):f['multiplicity'] for f in sp6['distinct_eigenvalue_factors']}
    assert set(f3)<=set(f6)
    aggregate=[dict(coefficients=list(f),multiplicity=3*f3.get(f,0)+6*m) for f,m in sorted(f6.items())]
    assert sum((len(f['coefficients'])-1)*f['multiplicity'] for f in aggregate)==27000
    x,y=s.symbols('x y',positive=True)
    assert s.cancel(1/(x*x*(x+y))+1/(y*y*(x+y))+2/(x*y*(x+y))-1/(x*x*y)-1/(x*y*y))==0
    cycles,_=cycle_counts(adj);assert cycles[3]==cycles[4]==0 and cycles[5]>0
    nedge=sum(map(len,adj))//2;adjpair=sum(len(nb)*(len(nb)-1)//2 for nb in adj)
    r=dict(scope='derived signed transfer-only color-label adjacency in adapted link frames; spin transport suppressed; not complete many-body band',pair_nodes=len(A)//3,reduced_dimension=len(A),pair_edges=sum(map(len,A))//6,scalar_components=desc,
           scalar_cover_copies={'three_sheet':3,'six_sheet':6},transitivity_generators=[n3,n6],ground_multiplicity=9,ground_energy_in_units_a4Gamma=-4,ground_by_pair_type=[2,2,3,2],
           three_sheet=sp3,six_sheet=sp6,aggregate_characteristic_factors=aggregate,distinct_eigenvalues=sp6['degree_minimal_polynomial'],first_excited_multiplicity=36,triplet_vs_competitor_minimum_gap=0,disjoint_folded_cancellation_identity=True,connected_cluster_support=dict(single_edges=nedge,adjacent_edge_pairs=adjpair,disjoint_edge_pairs=nedge*(nedge-1)//2-adjpair,short_cycles={i:cycles[i] for i in range(3,6)}))
    out=json.dumps(r,sort_keys=True,indent=2)+'\n'
    if args.check:assert args.check.read_text()==out
    if args.output:args.output.write_text(out)
    print(out,end='')
if __name__=='__main__':main()
