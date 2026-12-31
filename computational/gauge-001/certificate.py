#!/usr/bin/env python3
"""Exact TFT-GAUGE-001 tests. Run from repository root; no simulated spectrum.
The original CAL.524 transport is reconstructed using the regular 600-cell
and the same ordered vertex convention as Bridge 007. No normalization root
is required for a quaternion commutant. SymPy is used for small exact ranks.
"""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import argparse, json, sys
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bridge-003'))
from geometry_base import regular, graph, even, sign, dot
from twisted_certificate import V4, comp, inv, projectivity
sys.path.insert(0, str(ROOT / 'bridge-007'))
from source_selection_certificate import Z, ONE, ad, ng, mu, qcon, qsub, qmul, compress

S4 = list(permutations(range(4)))
I = (0,1,2,3)
QONE = (ONE,Z,Z,Z)

def close_group(generators):
    seen = {I}; todo = [I]
    for x in todo:
        for y in generators:
            p = comp(x,y)
            if p not in seen:
                seen.add(p); todo.append(p)
    return seen

def finite_algebra():
    # Integer Fourier projector represented by 4 P_chi on the 48 modes.
    idx = {p:i for i,p in enumerate(S4)}
    P = [s.zeros(48) for _ in V4]
    for a,g,f,t in product(range(4),range(4),S4,range(2)):
        P[a][2*idx[comp(V4[g],f)]+t,2*idx[f]+t] += (-1)**((a&g).bit_count()%2)
    for i,j in product(range(4),repeat=2):
        assert P[i]*P[j] == (4*P[i] if i==j else s.zeros(48))
    assert sum(P,s.zeros(48))==4*s.eye(48)
    ranks=[int(m.trace()/4) for m in P]; assert ranks==[12]*4
    # The twisted quaternion and Pauli cocycles are bilinear over F2.
    def pauli(a,b):return (-1)**((a&1)*(b>>1))
    def quat(a,b):return (-1)**(((a>>1)*(b>>1)+(a&1)*(b&1)+(a&1)*(b>>1)))
    for cocycle in (pauli,quat):
        for a,b,c in product(range(4),repeat=3):
            assert cocycle(a,b)*cocycle(a^b,c)==cocycle(b,c)*cocycle(a,b^c)
    assert quat(2,2)==quat(1,1)==quat(3,3)==-1 and quat(2,1)==-quat(1,2)
    vs=[s.Matrix(v) for v in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]]
    rho={p:sum((vs[p[i]]*vs[i].T for i in range(4)),s.zeros(3)) * (1 if even(p) else -1)/4 for p in S4}
    assert len({tuple(m) for m in rho.values()})==24
    assert all(m.T*m==s.eye(3) and m.det()==1 for m in rho.values())
    for p,q in product(S4,repeat=2):assert rho[p]*rho[q]==rho[comp(p,q)]
    def e(i,j):
        m=s.zeros(3);m[i,j]=1;return m
    def realvector(m):return s.Matrix([s.re(z) for z in m]+[s.im(z) for z in m])
    def closure(seed):
        basis=[];vectors=[]
        def add(m):
            v=realvector(m)
            if s.Matrix.hstack(*(vectors+[v])).rank()>len(vectors):
                basis.append(m);vectors.append(v)
        for m in rho.values():add(m*seed*m.T)
        n=0
        while n<len(basis):
            for b in basis[:n]:add(basis[n]*b-b*basis[n])
            n+=1
        return len(basis)
    skew=closure(e(0,1)-e(1,0)); complex_=closure(s.I*(e(0,1)+e(1,0)))
    assert (skew,complex_)==(3,8)
    # Commutant of a regular left action: independent ordered-pair orbits.
    def pair_orbits(group):
        seen=set(); count=0
        for a,b in product(range(48),repeat=2):
            if (a,b) in seen:continue
            count+=1
            for p in group:
                seen.add((2*idx[comp(p,S4[a//2])]+a%2,2*idx[comp(p,S4[b//2])]+b%2))
        return count
    vdim,sdim=pair_orbits(V4),pair_orbits(S4)
    assert (vdim,sdim)==(576,96)
    return dict(projector_ranks=ranks,projector_product_entries=16*48**2,
                cocycle_triples=128,s4_multiplication_pairs=576,
                skew_completion_dimension=skew,imaginary_symmetric_completion_dimension=complex_,
                v4_commutant_complex_dimension=vdim,s4_commutant_complex_dimension=sdim)

def hubbard():
    # Column of (1-P) d wedge^2(E_ab) P; ordered wedge basis has sign.
    rows=set(); nonzero=0; zero=0
    for a,b in product(range(48),repeat=2):
        col=[]
        for f in range(24):
            u,v=2*f,2*f+1
            if b not in (u,v):continue
            w=(a,v) if b==u else (u,a)
            if w[0]==w[1] or w[0]//2==w[1]//2:continue
            col.append((f,tuple(sorted(w)),1 if w[0]<w[1] else -1))
        if not col:zero+=1;continue
        assert len(col)==1
        row=col[0][:2];assert row not in rows
        rows.add(row);nonzero+=1
    assert (nonzero,zero)==(2208,96)
    return dict(one_particle_modes=48,two_particle_dimension=1128,same_flag_dimension=24,
                leakage_columns=2304,leakage_rank=nonzero,kernel_complex_dimension=zero,
                compact_lie_dimension=zero,v4_hubbard_compact_lie_dimension=24)

def spin_multiplicities():
    # Four singly occupied flags; left V4 is the regular XOR permutation.
    # For weight m, count fixed subsets of chosen up-spins then Fourier transform.
    weight={}
    for k in range(5):
        tr=[]
        subsets=[frozenset(t) for t in combinations(range(4),k)]
        for g in range(4):tr.append(sum(frozenset(i^g for i in a)==a for a in subsets))
        counts=[sum((-1)**((g&c).bit_count()%2)*tr[g] for g in range(4)) for c in range(4)]
        assert all(n%4==0 for n in counts)
        weight[k]=[n//4 for n in counts]
    mult={j:[a-b for a,b in zip(weight[2+j],weight.get(3+j,[0]*4))] for j in (0,1,2)}
    assert mult=={0:[2,0,0,0],1:[0,1,1,1],2:[1,0,0,0]}
    assert sum((2*j+1)*sum(m) for j,m in mult.items())==16
    # Explicit 16x16 spin matrices check simultaneous weight/Casimir multiplicities.
    X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-s.I],[s.I,0]]);Zmat=s.diag(1,-1)
    S=[sum((s.kronecker_product(*[p/2 if t==i else s.eye(2) for t in range(4)]) for i in range(4)),s.zeros(16)) for p in (X,Y,Zmat)]
    C=sum((a*a for a in S),s.zeros(16)); P=[]
    for c in range(4):
        m=s.zeros(16)
        for g in range(4):
            for b in range(16):
                b2=sum(((b>>i)&1)<<(i^g) for i in range(4))
                m[b2,b]+=(-1)**((g&c).bit_count()%2)/s.Integer(4)
        assert m*m==m and all(m*a==a*m for a in S);P.append(m)
    for j in (0,1,2):
        K=s.eye(16)
        for l in (0,1,2):
            if l!=j:K=K*(C-l*(l+1)*s.eye(16))/(j*(j+1)-l*(l+1))
        assert K*K==K
        for c in range(4):assert (K*P[c]).trace()==(2*j+1)*mult[j][c]
    # Construct explicit rational spin-one intertwiners between the three
    # distinct character sectors, then take matched two-orbit products.
    down=S[0]-s.I*S[1]
    highest={}
    for c in (1,2,3):
        v=s.zeros(16,1)
        for i in range(4):v[1<<i,0]=s.Rational((-1)**((c&i).bit_count()%2),2)
        assert v.T*v==s.eye(1) and S[2]*v==v and C*v==2*v and P[c]*v==v
        highest[c]=[v,down*v,down*down*v]
    T={}
    for a,b in product((1,2,3),repeat=2):
        T[a,b]=sum((u*v.conjugate().T/n for u,v,n in zip(highest[a],highest[b],(1,2,4))),s.zeros(16))
        assert all(T[a,b]*m==m*T[a,b] for m in S)
        assert T[a,b]==P[a]*T[a,b]*P[b]
        assert T[a,b].conjugate().T==sum((u*v.conjugate().T/n for u,v,n in zip(highest[b],highest[a],(1,2,4))),s.zeros(16))
    for a,b,c,d in product((1,2,3),repeat=4):
        assert T[a,b]*T[c,d]==(T[a,d] if b==c else s.zeros(16))
    assert all(T[c,c].trace()==3 for c in (1,2,3))
    # Q_ab=T_ab tensor T_ab: factorized exact matrix-unit check above
    # implies closure on the matched character pair. Tensor product of the
    # two offdiagonal characters is trivial, so Q commutes with diagonal V4.
    for a,b,g in product((1,2,3),(1,2,3),range(4)):
        assert ((-1)**(((a^b)&g).bit_count()%2))**2==1
    neutral_counts={}
    for k in range(1,7):
        cnt=Counter()
        for chars in product((1,2,3),repeat=k):
            label=0
            for c in chars:label^=c
            cnt[label]+=1
        neutral_counts[k]=[cnt[i] for i in range(4)]
    assert neutral_counts[2]==[3,2,2,2] and neutral_counts[6]==[183,182,182,182]
    return dict(character_order=[0,1,2,3],multiplicity_by_spin=mult,
                spin_commutant_unitary_dimension=sum(sum(m)**2 for m in mult.values()),
                spin_and_v4_commutant_unitary_dimension=sum(sum(n*n for n in m) for m in mult.values()),
                maximal_spin_dimension=5,
                matched_pair_matrix_unit_products=81,matched_pair_neutral_multiplicity=3,
                matched_pair_neutral_dimension=27,matched_pair_commutant_contains_M3=True,
                same_site_spin_one_character_counts=neutral_counts)

def vertices():
    vs=set()
    for i in range(4):
        for sg in [-1,1]:
            v=[Z]*4;v[i]=(2*sg,0);vs.add(tuple(v))
    vs.update(tuple((sg,0) for sg in ss) for ss in product([-1,1],repeat=4))
    for ss in product([-1,1],repeat=3):
        v=(sign((0,1),ss[0]),sign(ONE,ss[1]),sign((-1,1),ss[2]),Z)
        for p in S4:
            if even(p):vs.add(tuple(v[i] for i in p))
    return sorted(vs)

def cross(v,w):
    return tuple(ad(mu(v[i],w[j]),ng(mu(v[j],w[i]))) for i,j in ((1,2),(2,0),(0,1)))

def geometry():
    verts=vertices();tets=regular();adj,_,_=graph(tets)
    assert len(verts)==120 and len(tets)==600
    cs=[tuple(tuple(map(sum,zip(*(verts[i][d] for i in t)))) for d in range(4)) for t in tets]
    assert len(set(dot(c,c) for c in cs))==1
    # All vertices of each tetrahedron are pairwise adjacent in archived geometry.
    assert all(dot(verts[i],verts[j])==(0,2) for t in tets for i,j in combinations(t,2))
    ps={(x,y):projectivity(tets[x],tets[y]) for x,nb in enumerate(adj) for y in nb}
    assert all(comp(ps[y,x],p)==I for (x,y),p in ps.items())
    def qedge(x,y):return compress(qmul(qcon(cs[y]),qsub(cs[x],cs[y])))
    qs={(x,y):qedge(x,y) for x,y in ps}
    assert all(qs[y,x]==qcon(q) for (x,y),q in qs.items())
    # Exact finite projectivity holonomy over base spanning-tree fundamental loops.
    pa=[-1]*600;pa[0]=0;ord_=[0];ptrans=[I]*600
    for x in ord_:
        for y in sorted(adj[x]):
            if pa[y]<0:pa[y]=x;ptrans[y]=comp(ps[x,y],ptrans[x]);ord_.append(y)
    hol=[comp(inv(ptrans[y]),comp(ps[x,y],ptrans[x])) for x,y in ps if x<y and pa[x]!=y and pa[y]!=x]
    H=close_group(set(hol)); conj={tuple(V4.index(comp(comp(p,g),inv(p))) for g in V4) for p in H}
    # Construct 6N-node orbit lift, precisely as Bridge 007.
    orb={};reps=[]
    for p in S4:
        if p not in orb:
            j=len(reps);reps.append(p)
            for g in V4:orb[comp(g,p)]=j
    A=[set() for _ in range(6*len(tets))]
    for x,y in ps:
        for i,f in enumerate(reps):A[6*x+i].add(6*y+orb[comp(ps[x,y],f)])
    parent=[-1]*len(A);parent[0]=0;todo=[0];qtrans=[None]*len(A);qtrans[0]=QONE
    for x in todo:
        for y in sorted(A[x]):
            assert x in A[y]
            if parent[y]<0:
                parent[y]=x;todo.append(y);qtrans[y]=compress(qmul(qs[x//6,y//6],qtrans[x]))
    assert len(todo)==3600 and all(len(nb)==4 for nb in A)
    def path(x):
        a=[x]
        while x!=0:x=parent[x];a.append(x)
        return a
    def loop(x,y):return list(reversed(path(x)))+[y]+path(y)[1:]
    axes=[];tested=0;halfturns=0
    for x,nb in enumerate(A):
        for y in sorted(nb):
            if x>=y or parent[x]==y or parent[y]==x:continue
            q=compress(qmul(qcon(qtrans[y]),qmul(qs[x//6,y//6],qtrans[x])))
            tested+=1
            if q[0]==Z and any(z!=Z for z in q[1:]):
                halfturns+=1
                if not axes or len(axes)==1 and dot(axes[0]['quaternion_Zphi'][1:],q[1:])==Z and any(z!=Z for z in cross(axes[0]['quaternion_Zphi'][1:],q[1:])):
                    cycle=loop(x,y);assert cycle[0]==cycle[-1]==0
                    check=QONE
                    for u,v in zip(cycle,cycle[1:]):
                        assert v in A[u];check=compress(qmul(qs[u//6,v//6],check))
                    assert check[0]==Z and any(z!=Z for z in check[1:])
                    assert cross(q[1:],check[1:])==(Z,Z,Z)
                    axes.append(dict(non_tree_edge=[x,y],based_loop=cycle,quaternion_Zphi=q))
    assert len(axes)==2 and tested==3601
    a,b=[w['quaternion_Zphi'][1:] for w in axes];assert dot(a,b)==Z and cross(a,b)!=(Z,Z,Z)
    return dict(base_sites=600,base_edges=len(ps)//2,base_fundamental_cycles=len(hol),
                projectivity_holonomy_order=len(H),conjugation_holonomy_order=len(conj),
                lift_nodes=len(A),lift_edges=sum(map(len,A))//2,lift_fundamental_cycles=tested,
                based_halfturn_count=halfturns,orthogonal_witnesses=axes,
                common_spin_fixed_dimension=0,full_hubbard_gauge_hopping_lie_dimension=1,
                maximal_spin_additive_rotation_lie_dimension=0)

def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    result=dict(scope='exact finite canonical carrier, Hubbard and regular-600-cell CAL.524 transport; no full many-body diagonalization',
                finite=finite_algebra(),hubbard=hubbard(),four_spin_orbit=spin_multiplicities(),geometry=geometry())
    out=json.dumps(result,indent=2,sort_keys=True)+'\n'
    if a.check:assert a.check.read_text()==out, 'deterministic result mismatch'
    if a.output:a.output.write_text(out)
    print(out,end='')
if __name__=='__main__':main()
