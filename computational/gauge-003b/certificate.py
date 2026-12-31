#!/usr/bin/env python3
"""Exact checks for the spin-sector ground-ordering theorem.
The full-cover bounds are analytic; no full spinful diagonalization is claimed.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import argparse,json,sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge-003'))
from geometry_base import regular, graph, even
from twisted_certificate import V4, comp, projectivity, inv

def spins(j):
    d=2*j+1
    P=s.zeros(d)
    for m in range(-j,j):P[m+1+j,m+j]=s.sqrt((j-m)*(j+m+1))
    M=P.T; Z=s.diag(*range(-j,j+1))
    return [(P+M)/2,(P-M)/(2*s.I),Z],P,M

def channel():
    a,_,_=spins(2);b,_,_=spins(1);c,_,_=spins(1)
    L=[s.kronecker_product(x,s.eye(3)) for x in a]
    T=[x+s.kronecker_product(s.eye(5),y) for x,y in zip(L,b)]
    inds=[i*3+k for i,m in enumerate(range(-2,3)) for k,n in enumerate(range(-1,2)) if m+n==1]
    raise_=T[0]+s.I*T[1];lower=T[0]-s.I*T[1]
    v=raise_[:,inds].nullspace();assert len(v)==1
    u=s.zeros(15,1)
    for i,z in zip(inds,v[0]):u[i]=z
    u=u/s.sqrt((u.T*u)[0]);mid=s.simplify(lower*u/s.sqrt(2));lo=s.simplify(lower*mid/s.sqrt(2))
    W=s.Matrix.hstack(lo,mid,u)
    def eq(a,b):return (a-b).applyfunc(s.simplify)==s.zeros(*a.shape)
    assert eq(W.conjugate().T*W,s.eye(3))
    assert all(eq(x*W,W*y) for x,y in zip(T,c))
    assert all(eq(W.conjugate().T*x*W,s.Rational(3,2)*y) for x,y in zip(L,c))
    # Normalized Hilbert-Schmidt identities used in quantitative propagation.
    assert all(s.trace(x)==0 for x in a)
    assert all(s.simplify(s.trace(x*y)/5)==2*(i==k) for i,x in enumerate(a) for k,y in enumerate(a))
    return {'isometry_shape':[15,3],'isometry_columns':[list(map(str,W[:,i])) for i in range(3)],'spin1_to_spin2_amplification':'3/2','normalized_spin2_trace_gram':2}

def neutral_counts():
    res={}
    for r in range(7):
        counts=Counter()
        for cs in product((1,2,3),repeat=r):
            g=0
            for c in cs:g^=c
            counts[g]+=1
        assert counts[0]==(3**r+3*(-1)**r)//4
        res[str(r)]=counts[0]
    assert list(res.values())==[1,0,3,6,21,60,183]
    return res

def lift_graph():
    t=regular();adj,_,_=graph(t)
    reps=[];idx={}
    for p in permutations(range(4)):
        if p not in idx:
            i=len(reps);reps.append(p)
            for g in V4:idx[comp(g,p)]=i
    A=[set() for _ in range(6*len(t))]
    for x,nb in enumerate(adj):
        for y in nb:
            p=projectivity(t[x],t[y])
            for i,r in enumerate(reps):A[6*x+i].add(6*y+idx[comp(p,r)])
    assert len(A)==3600 and all(len(nb)==4 for nb in A)
    assert all(i not in A[i] and i in A[j] and not(A[i]&A[j]) for i,nb in enumerate(A) for j in nb)
    A=[tuple(sorted(nb)) for nb in A]
    n=len(A);m=sum(map(len,A))//2;assert m==7200
    def dist(root):
        d=[-1]*n;d[root]=0;q=[root]
        for i in q:
            for j in A[i]:
                if d[j]<0:d[j]=d[i]+1;q.append(j)
        assert len(q)==n
        return d
    d0=dist(0);assert all((d0[i]-d0[j])%2==1 for i,nb in enumerate(A) for j in nb)
    # Exact eccentricity of every root, not a sampling estimate.
    ecc=Counter(max(dist(i)) for i in range(n));D=max(ecc)
    left=[i for i,d in enumerate(d0) if d%2==0]
    assert len(left)==n//2
    # Deterministic augmenting-path matching. Hall's theorem gives saturation.
    mates={}
    for root in left:
        pred={root:None};q=[root];found=None
        for x in q:
            for y in A[x]:
                if y in pred:continue
                pred[y]=x
                if y not in mates:found=y;break
                z=mates[y]
                if z not in pred:pred[z]=y;q.append(z)
            if found is not None:break
        assert found is not None
        y=found
        while y is not None:
            x=pred[y];old=mates.get(x)
            mates[x]=y;mates[y]=x
            y=old
    assert len(mates)==n and all(mates[mates[i]]==i and mates[i] in A[i] for i in range(n))
    return A,mates,dict(nodes=n,edges=m,bipartition=[len(left),n-len(left)],triangles=0,diameter=D,eccentricity_counts=dict(sorted(ecc.items())),root_distance_histogram=dict(sorted(Counter(d0).items())),perfect_matching_edges=n//2)


def pair_symmetry(A):
    # Exact orientation-preserving geometric generators and commuting right
    # translations of the regular S3 orbit labels. Both preserve spin exchange
    # spectra (geometric maps up to one common spin rotation).
    t=regular();adj,_,_=graph(t);reps=[];idx={}
    P=list(permutations(range(4)))
    for f in P:
        if f not in idx:
            j=len(reps);reps.append(f)
            for g in V4:idx[comp(g,f)]=j
    z=(0,0);one=(1,0);phi=(0,1);iv=(-1,1)
    vs=set()
    for j in range(4):
        for sg in [-1,1]:
            u=[z]*4;u[j]=(2*sg,0);vs.add(tuple(u))
    vs.update(tuple((sg,0) for sg in sig) for sig in product([-1,1],repeat=4))
    for sig in product([-1,1],repeat=3):
        v=tuple((a*sg,b*sg) for (a,b),sg in zip((phi,one,iv),sig))+(z,)
        for f in P:
            if even(f):vs.add(tuple(v[k] for k in f))
    vs=sorted(vs);assert len(vs)==120
    V=[s.Matrix([a+b*(1+s.sqrt(5))/2 for a,b in v]) for v in vs]
    X=s.Matrix.hstack(*(V[v] for v in t[0]))
    d0=s.simplify(X.det());assert d0!=0
    specs=[]
    for y in sorted(adj[0]):
        p0=projectivity(t[0],t[y]);Y=s.Matrix.hstack(*(V[t[y][k]] for k in p0))
        d=s.simplify(Y.det()/d0);assert d in (1,-1)
        specs.append((y,p0 if d==1 else comp(p0,(1,0,2,3))))
    specs += [(0,(1,2,0,3)),(0,(0,2,3,1))]
    maps=[]
    for y,p in specs:
        vmap={t[0][i]:t[y][p[i]] for i in range(4)};cmap={0:y};todo=[0]
        for x in todo:
            w=cmap[x]
            for u in sorted(adj[x]):
                face=set(t[x])&set(t[u]);mapped={vmap[f] for f in face}
                v=next(k for k in adj[w] if mapped<=set(t[k]))
                src=next(k for k in t[u] if k not in face);dst=next(k for k in t[v] if k not in mapped)
                if src in vmap:assert vmap[src]==dst
                else:vmap[src]=dst
                if u in cmap:assert cmap[u]==v
                else:cmap[u]=v;todo.append(u)
        assert len(set(vmap.values()))==120 and len(set(cmap.values()))==600
        # In the Q(sqrt(5)) number field, certify the global orthogonal map.
        K=s.QQ.algebraic_field(s.sqrt(5))
        from sympy.polys.matrices import DomainMatrix
        vec=[DomainMatrix.from_Matrix(v).convert_to(K) for v in V]
        xx=DomainMatrix.from_Matrix(X).convert_to(K)
        yy=DomainMatrix.from_Matrix(s.Matrix.hstack(*(V[vmap[i]] for i in t[0]))).convert_to(K)
        O=yy*xx.inv()
        assert O.det()==K.one and (O.transpose()*O).to_Matrix()==s.eye(4)
        assert all((O*vec[i]).to_Matrix()==vec[vmap[i]].to_Matrix() for i in range(120))
        m=[]
        for x in range(600):
            w=cmap[x];q=tuple(t[w].index(vmap[v]) for v in t[x])
            m.extend(6*w+idx[comp(q,r)] for r in reps)
        maps.append(m)
    for r in reps:
        maps.append([6*x+idx[comp(f,r)] for x in range(600) for f in reps])
    assert all(len(set(m))==len(A) and all({m[j] for j in A[i]}==set(A[m[i]]) for i in range(len(A))) for m in maps)
    pairs=[(6*x+i,6*x+j) for x in range(600) for i,j in combinations(range(6),2)]
    seen=set();components=[]
    for root in pairs:
        if root in seen:continue
        todo=[root];seen.add(root)
        for i,j in todo:
            for m in maps:
                uv=tuple(sorted((m[i],m[j])))
                assert uv[0]//6==uv[1]//6
                if uv not in seen:seen.add(uv);todo.append(uv)
        typ={'relative_transposition' if not even(comp(inv(reps[i%6]),reps[j%6])) else 'relative_three_cycle' for i,j in todo}
        assert len(typ)==1
        components.append({'type':typ.pop(),'representative':list(root),'positions':len(todo)})
    assert sorted(c['positions'] for c in components)==[3600,5400] and len(seen)==9000
    return dict(orientation_preserving_geometric_generators=len(specs),right_deck_maps=len(reps),pair_position_orbits=components)

def coupling(a,b):return -min(a,b)*(max(a,b)+1)
def star_checks():
    # Enumerate every allowed total-neighbor representation by exact CG ranges.
    def totals(q):
        T={0}
        for a in q:T={j for b in T for j in range(abs(a-b),a+b+1)}
        return T
    for a in range(3):
        for q in product(range(3),repeat=4):
            mn=min((j*(j+1)-a*(a+1)-b*(b+1))//2 for b in totals(q) for j in range(abs(a-b),a+b+1))
            assert mn==coupling(a,sum(q))
    return 3**5

def bounds(A,mates,geo):
    n=len(A);m=geo['edges']
    def star_delta(defs):
        local=set(defs)
        for v in defs:local.update(A[v])
        return sum(coupling(defs.get(v,2),sum(defs.get(w,2) for w in A[v]))+18 for v in local)
    def dimer_delta(defs):
        pairs={tuple(sorted((v,mates[v]))) for v in defs}
        return sum(coupling(defs.get(v,2),defs.get(w,2))+6 for v,w in pairs)
    assert {star_delta({v:1}) for v in range(n)}=={17}
    assert {star_delta({v:0}) for v in range(n)}=={34}
    pair_count=0
    for x in range(n//6):
        for i,j in combinations(range(6),2):
            v,w=6*x+i,6*x+j
            assert w not in A[v]
            assert star_delta({v:1,w:1})==34 and dimer_delta({v:1,w:1})==6
            pair_count+=1
    assert pair_count==9000
    B=6*m;W=2*B;C=1+6*B
    assert W==86400 and C==259201
    # In units J_ex; scalar shift -4m is common.
    E_lower=-9*n-4*m; E_upper=-6*(n//2)-4*m
    denom=8*C*C; exponent=2**geo['diameter']
    return dict(all_spin_two_energy_interval=[E_lower,E_upper],single_spin_one_energy_lower=str(Fraction(E_lower)+Fraction(17,2)),single_spin_zero_energy_lower=E_lower+17,same_tetrahedron_spin_one_pair_interval=[E_lower+17,E_upper+6],pair_positions_checked=pair_count,
                energy_norm_B=B,energy_width_W=W,propagation_C=C,strict_sector_gap_lower_bound={'numerator':W//3,'denominator_base':denom,'denominator_exponent':exponent},
                physical_all_spin_two_dimension='5^3600',one_pair_per_location_character_dimension='9*5^3598')

def square(sp):
    # Illustrative nonflat four-cycle: R_z(pi) on closing edge; not a
    # 600-cell subgraph. Magnetization blocks use rational, nonorthonormal
    # spin bases. Multiply the exchange by two for integer matrices.
    # Exact ground root interval from all blocks; no floating eigensolver.
    basis=sorted(product(*[range(-j,j+1) for j in sp]));blocks={}
    for v in basis:blocks.setdefault(sum(v),[]).append(v)
    z=s.Symbol('z'); root_candidates=[];factors={}
    for weight,bs in sorted(blocks.items()):
        if weight<0:continue # global simultaneous m->-m symmetry
        ind={v:i for i,v in enumerate(bs)};M=s.zeros(len(bs))
        for k,v in enumerate(bs):
            for i,j,sg in [(0,1,1),(1,2,1),(2,3,1),(3,0,-1)]:
                M[k,k]+=2*v[i]*v[j]
                for di in [-1,1]:
                    if -sp[i]<=v[i]+di<=sp[i] and -sp[j]<=v[j]-di<=sp[j]:
                        u=list(v);u[i]+=di;u[j]-=di
                        M[ind[tuple(u)],k]+=sg*(sp[i]-di*v[i])*(sp[j]+di*v[j])
        p=M.charpoly(z).as_poly()
        for f,m in s.factor_list(p)[1]:
            key=tuple(map(int,f.all_coeffs()))
            factors[key]=factors.get(key,0)+m*(2 if weight else 1)
    assert sum((len(k)-1)*v for k,v in factors.items())==len(basis)
    for co,m in factors.items():
        f=s.Poly.from_list(co,z)
        ints=f.intervals(eps=s.Rational(1,10**9))
        assert sum(k for _,k in ints)==f.degree()
        for (a,b),k in ints:root_candidates.append((a,b,m*k,co))
    root_candidates.sort(key=lambda q:q[0])
    lo,hi,m,co=root_candidates[0]
    assert all(hi<x[0] for x in root_candidates[1:])
    return dict(spins=list(sp),dim=len(basis),ground_energy_interval=[str(lo/2),str(hi/2)],ground_multiplicity=m,twice_energy_minimal_factor=list(co))

def prior_spectra():
    root=Path(__file__).resolve().parents[1]
    a=json.loads((root/'gauge-003/results.json').read_text())
    b=json.loads((root/'gauge-003a/results.json').read_text())
    f={tuple(x['coefficients']):x['multiplicity'] for x in a['aggregate_characteristic_factors']}
    g={tuple(x['monic_coefficients']):x['multiplicity_per_root'] for x in b['full_charpoly_factors']}
    assert f==g and len(f)==38 and sum((len(k)-1)*m for k,m in f.items())==27000
    return dict(identical_full_characteristic_factors=len(f),dimensions=27000)

def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--output',type=Path);args=p.parse_args()
    ch=channel();nc=neutral_counts();A,mates,geo=lift_graph()
    bn=bounds(A,mates,geo);count=star_checks();psym=pair_symmetry(A)
    benchmarks=[square(sp) for sp in [(2,2,2,2),(1,2,2,2),(0,2,2,2),(1,2,1,2)]]
    intervals=[list(map(Fraction,r['ground_energy_interval'])) for r in benchmarks]
    assert all(intervals[0][1]<x[0] for x in intervals[1:])
    r=dict(scope='analytic finite spin-sector ordering; exact geometry and representation checks; illustrative twisted square is not the full-cover spectrum',channel=ch,neutral_multiplicity=nc,geometry=geo,bounds=bn,star_representation_cases=count,twisted_square_benchmarks=benchmarks,prior_spectral_crosscheck=prior_spectra(),one_pair_spin_spectrum_equivalence=psym)
    out=json.dumps(r,sort_keys=True,indent=2)+'\n'
    if args.check:assert args.check.read_text()==out
    if args.output:args.output.write_text(out)
    print(out,end='')
if __name__=='__main__':main()
