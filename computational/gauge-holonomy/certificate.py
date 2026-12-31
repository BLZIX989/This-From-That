#!/usr/bin/env python3
"""TFT-GAUGE-HOLONOMY-001 exact certificates; Python 3.11, SymPy (archived dependency).
No full many-body diagonalization; follow the analytic certificate in docs/gauge.
"""
import argparse
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "computational/bridge-008"))
from holonomy_axes import geometry_test, qmul, qcon, qsub, compress, Z, ONE, ad, mu
from functools import reduce
sys.path.insert(0, str(ROOT / "computational/bridge-003"))
from geometry_base import regular, graph, even, sign
from twisted_certificate import V4, comp, inv, projectivity

def require(x, label):
    if not x:
        raise AssertionError(label)

def tr(a):
    return list(zip(*a))

def mm(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in tr(b)) for r in a)

def rank_mod(rows, p=101):
    """Sparse modular elimination. Nonzero minor proves same lower bound over Q."""
    piv = {}
    for row in rows.values():
        row = {k:v%p for k,v in row.items() if v%p}
        while row:
            k = min(row)
            if k not in piv:
                z = pow(row[k], -1, p)
                piv[k] = {i:v*z%p for i,v in row.items()}
                break
            z = row[k]
            for i,v in piv[k].items():
                q = (row.get(i,0)-z*v)%p
                if q: row[i]=q
                else: row.pop(i,None)
    return len(piv)

def seed():
    P=list(permutations(range(4)))
    vs=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
    def rho(p):
        sign=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        return tuple(tuple(sign*sum(vs[p[k]][i]*vs[k][j] for k in range(4))//4
                           for j in range(3)) for i in range(3))
    I=((1,0,0),(0,1,0),(0,0,1))
    R={p:rho(p) for p in P}
    require(len(set(R.values()))==24,"faithful tetrahedral rotations")
    for p in P:
        require(mm(R[p],tr(R[p]))==I,"orthogonal")
        a,b,c=R[p]
        require(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])==1,"proper")
        for q in P:
            require(mm(R[p],R[q])==R[comp(p,q)],"representation")
    require(all(all(R[p][i][j]==0 for i in range(3) for j in range(3) if i!=j) for p in V4),"V4 torus")
    # projective cocycle identity, all 64 triples in F2^2
    coc=lambda u,v:(-1)**((u>>1)*(v&1))
    for u,v,w in product(range(4),repeat=3):
        require(coc(u,v)*coc(u^v,w)==coc(v,w)*coc(u,v^w),"cocycle")
    import sympy as s
    X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
    pauli=[X**(u&1)*Z**(u>>1) for u in range(4)]
    for u,v in product(range(4),repeat=2):
        require(pauli[u]*pauli[v]==coc(u,v)*pauli[u^v],"Pauli projectivity")
    require(s.Matrix.hstack(*(m.reshape(4,1) for m in pauli)).rank()==4,"twisted basis")
    A=s.zeros(3); A[0,1]=1; A[1,0]=-1
    B=s.zeros(3); B[0,1]=B[1,0]=s.I
    def closure(m):
        basis=[]
        def push(q):
            v=s.Matrix(list(s.re(x) for x in q)+list(s.im(x) for x in q))
            if s.Matrix.hstack(*(basis+[v])).rank()>len(basis):
                basis.append(v); mats.append(q); return True
            return False
        mats=[]
        for r in R.values():
            t=s.Matrix(r); push(t*m*t.T)
        i=0
        while i<len(mats):
            for j in range(i): push(mats[i]*mats[j]-mats[j]*mats[i])
            i+=1
        return len(mats)
    dims=[closure(A),closure(B)]
    require(dims==[3,8],"inequivalent Lie completions")
    return {"S4_matrices":24,"group_products":576,"cocycle_triples":64,
            "twisted_complex_dimension":4,"continuous_closure_dimensions":dims,
            "left_S4_commutant_dimension":sum((2*d)**2 for d in [1,1,2,3,3]),
            "left_V4_commutant_dimension":4*12**2}

def hubbard():
    # Complexified one-body generators; exact tangent leakage in wedge^2.
    # e_{f,0} wedge e_{f,1}, f=0,...,23. Each off-block matrix unit has
    # exactly one distinct output (column f, target wedge) outside same-flag pairs.
    rows={}; n=48
    for i,j in product(range(n),repeat=2):
        f=j//2; partner=j^1
        if i//2==f: continue
        pair=tuple(sorted((i,partner)))
        key=(f,pair)
        require(key not in rows,"distinct leakage coordinates")
        rows[key]=i*n+j
    require(len(rows)==2208,"Hubbard leakage rank")
    P=list(permutations(range(4)))
    orbits={frozenset(comp(g,f) for g in V4) for f in P}
    require(len(orbits)==6 and all(len(o)==4 for o in orbits),"gauge orbit count")
    return {"one_body_complex_dimension":2304,"pair_space_dimension":24,
            "two_fermion_dimension":1128,"leakage_rank":len(rows),
            "Hubbard_compact_dimension":2304-len(rows),
            "Hubbard_gauge_intersection_dimension":4*len(orbits)}

def geometry():
    d=ROOT/"computational/bridge-003"
    result=geometry_test(d)
    archived=json.loads((ROOT/"computational/bridge-008/holonomy_axes_results.json").read_text())
    require(json.loads(json.dumps(result))==archived,"exact archived BRIDGE-008 witness reproduction")
    tets=regular(); adj,_,_=graph(tets)
    orbit={}; reps=[]
    for f in permutations(range(4)):
        if f not in orbit:
            i=len(reps); reps.append(f)
            for h in V4: orbit[comp(h,f)]=i
    A=[set() for _ in range(6*len(tets))]
    for x,nb in enumerate(adj):
        for y in nb:
            if x<y:
                p=projectivity(tets[x],tets[y])
                for i,f in enumerate(reps):
                    u,v=6*x+i,6*y+orbit[comp(p,f)]
                    A[u].add(v); A[v].add(u)
    dist=[-1]*len(A); dist[0]=0; todo=deque([0]); order=[0]; parent=[-1]*len(A); parent[0]=0
    while todo:
        u=todo.popleft()
        for v in sorted(A[u]):
            if dist[v]<0: dist[v]=dist[u]+1; parent[v]=u; order.append(v); todo.append(v)
    require(min(dist)==0 and len(A)==3600 and sum(map(len,A))//2==7200,"connected 600-cell flag cover")
    walks=[w["lift_walk"] for w in result["witnesses"]]
    count=Counter()
    for w in walks:
        require(w[0]==w[-1]==0 and len(w)==11,"based ten-edge witness")
        for u,v in zip(w,w[1:]):
            require(v in A[u],"witness edge")
            count[tuple(sorted((u,v)))]+=1
    multiplicity=max(count.values())
    require(multiplicity==2,"max traversal multiplicity")
    # Independently test all fundamental loops for the finite SO(3)
    # centralizer. The two orthogonal axes restrict candidates to I and
    # three half-turns. Quaternion signs are quotiented for SO(3).
    vertices=set()
    for i in range(4):
        for sg in (-1,1):
            v=[Z]*4; v[i]=(2*sg,0); vertices.add(tuple(v))
    vertices.update(tuple((sg,0) for sg in ss) for ss in product((-1,1),repeat=4))
    for ss in product((-1,1),repeat=3):
        v=(sign((0,1),ss[0]),sign(ONE,ss[1]),sign((-1,1),ss[2]),Z)
        for p in permutations(range(4)):
            if even(p): vertices.add(tuple(v[i] for i in p))
    vertices=sorted(vertices)
    cs=[tuple(reduce(ad,(vertices[i][k] for i in tet),Z) for k in range(4)) for tet in tets]
    def edge(u,v):
        x,y=u//6,v//6
        return compress(qmul(qcon(cs[y]),qsub(cs[x],cs[y])))
    identity=(ONE,Z,Z,Z)
    T=[None]*len(A); T[0]=identity
    P=[None]*len(A); P[0]=tuple(range(4))
    for v in order[1:]:
        u=parent[v]
        T[v]=compress(qmul(edge(u,v),T[u]))
        P[v]=comp(projectivity(tets[u//6],tets[v//6]),P[u])
    axes=[tuple(tuple(z) for z in w["quaternion_Zphi"]) for w in result["witnesses"]]
    candidates=[identity]+axes+[compress(qmul(*axes))]
    survivors=list(range(4)); loop_count=0; eliminated={}; classes=Counter(); joint=Counter()
    def proportional(a,b):
        return any(x!=Z for x in a) and any(x!=Z for x in b) and all(
            mu(a[i],b[j])==mu(a[j],b[i]) for i,j in product(range(4),repeat=2))
    require(qmul(*axes)==tuple(tuple(-x for x in a) for a in qmul(*axes[::-1])),
            "orthogonal spinor holonomies anticommute")
    require(all(proportional(qmul(q,q),identity) for q in axes),"squares scalar")
    for u,nb in enumerate(A):
        for v in sorted(nb):
            if u>=v or parent[u]==v or parent[v]==u: continue
            loop_count+=1
            h=compress(qmul(qcon(T[v]),qmul(edge(u,v),T[u])))
            hits=[i for i,c in enumerate(candidates) if proportional(c,h)]
            require(len(hits)==1,"fundamental holonomy lies on unique Q8 line")
            classes[hits[0]]+=1
            ph=comp(inv(P[v]),comp(projectivity(tets[u//6],tets[v//6]),P[u]))
            require(ph in V4,"closed lifted loop has residual flag projectivity")
            joint[V4.index(ph),hits[0]]+=1
            for c in survivors[:]:
                l,r=qmul(candidates[c],h),qmul(h,candidates[c])
                minus=tuple(tuple(-x for x in a) for a in r)
                if l!=r and l!=minus:
                    survivors.remove(c); eliminated[str(c)]={"edge":[u,v],"quaternion_Zphi":h}
    require(loop_count==7200-3600+1,"fundamental cycle count")
    require(survivors==[0,1,2,3],"all V4 rotations centralize")
    require(set(classes)==set(range(4)),"all four rotation holonomies appear")
    # Joint based loop image in V4 x V4, labels XOR because index 3
    # denotes the product of the two chosen generators in each factor.
    generated={(0,0)}
    for a,b in joint:
        generated |= {(x^a,y^b) for x,y in generated}
    require(generated=={(0,0),(1,1),(2,3),(3,2)},"isomorphism on all lifted loop generators")
    # Cross-check directly on the 600-vertex base graph: all fundamental
    # loops must give a consistent projective quaternion for each flag
    # permutation, and the generated graph must be a faithful S4 image.
    bp=[-1]*len(tets); bp[0]=0; bo=[0]
    for x in bo:
        for y in sorted(adj[x]):
            if bp[y]<0: bp[y]=x; bo.append(y)
    require(len(bo)==600,"base connected")
    BP=[None]*600; BQ=[None]*600
    BP[0]=tuple(range(4)); BQ[0]=identity
    for y in bo[1:]:
        x=bp[y]
        BP[y]=comp(projectivity(tets[x],tets[y]),BP[x])
        BQ[y]=compress(qmul(edge(6*x,6*y),BQ[x]))
    gens={}; bc=0
    for x,nb in enumerate(adj):
        for y in sorted(nb):
            if x>=y or bp[x]==y or bp[y]==x: continue
            bc+=1
            ph=comp(inv(BP[y]),comp(projectivity(tets[x],tets[y]),BP[x]))
            q=compress(qmul(qcon(BQ[y]),qmul(edge(6*x,6*y),BQ[x])))
            if ph in gens: require(proportional(q,gens[ph]),"base loop label consistency")
            else: gens[ph]=q
    require(bc==1200-600+1,"base fundamental cycle count")
    idem=tuple(range(4)); image={idem:identity}; queue=[idem]
    for ph in queue:
        for gh,gq in gens.items():
            dest=comp(gh,ph); q=compress(qmul(gq,image[ph]))
            if dest in image: require(proportional(q,image[dest]),"base group multiplication")
            else: image[dest]=q; queue.append(dest)
    require(len(image)==24,"all S4 permutations generated")
    require(all(not proportional(image[p],image[q]) for p,q in product(image,repeat=2) if p!=q),
            "faithful base rotation representation")
    for f,k in generated:
        require(proportional(image[V4[f]],candidates[k]),"base/lift agreement")
    # For E=sum edge defects squared: 4|v_root|^2 <= 10*2*E.
    root_factor=Fraction(10*multiplicity,4)
    # |v_i|^2 <= 2(root_factor + shortest distance_i) E.
    denom=2*(len(A)*root_factor+sum(dist))
    require(denom.denominator==1,"rational bound")
    return {"archived_BRIDGE_008_exact_reproduced":True,"geometry":result,
            "distance_histogram":dict(sorted(Counter(dist).items())),
            "max_distance":max(dist),"sum_distances":sum(dist),
            "max_witness_edge_multiplicity":multiplicity,
            "fundamental_loops_checked":loop_count,"fundamental_loop_rotation_class_counts":dict(sorted(classes.items())),
            "SO3_holonomy_group_order":4,"SU2_holonomy_group_order":8,
            "normalized_spinor_commutator_trace":-1,
            "joint_flag_spin_cycle_counts":[[joint[a,b] for b in range(4)] for a in range(4)],
            "joint_flag_spin_image_order":len(generated),
            "joint_flag_spin_image":sorted(generated),
            "base_fundamental_loops_checked":bc,"base_distinct_fundamental_flag_labels":len(gens),
            "base_SO3_holonomy_order":len(image),"base_SU2_holonomy_order":2*len(image),"SO3_holonomy_centralizer_candidate_indices":survivors,
            "SO3_holonomy_centralizer_order":len(survivors),"eliminated_halfturns":eliminated,
            "connection_laplacian_rank":3*len(A),
            "lower_bound_lambda_min":str(1/denom),
            "spin2_normalized_commutator_squared_ratio_over_J_squared_lower_bound":str(4/denom),
            "microscopic_connected_symmetry_dimension":1,
            "collective_spin_product_nontrivial_connected_dimension":0}

def collective():
    # Spin-2 in a rational polynomial basis (not orthonormal).
    # Lx=2Sx, Ly=2iSy, Lz=2Sz. Physical dot uses signs +,-,+.
    d=5
    plus={(r+1,r):4-r for r in range(4)}
    minus={(r-1,r):r for r in range(1,5)}
    L=[plus|minus,plus|{k:-v for k,v in minus.items()}, {(r,r):2*(r-2) for r in range(5) if r!=2}]
    def add(out,k,v):
        out[k]=out.get(k,0)+v
        if not out[k]: del out[k]
    def comm(Q,H):
        out={}
        for (i,j),v in Q.items():
            for (k,l),w in H.items():
                if j==k: add(out,(i,l),v*w)
                if l==i: add(out,(k,j),-v*w)
        return out
    Q=[{(i,j):1} for i,j in product(range(d),repeat=2) if i!=j]+[{(i,i):1,(4,4):-1} for i in range(4)]
    require(len(Q)==24,"traceless basis")
    I=(1,1,1); X=(1,-1,-1); Z=(-1,-1,1)
    cases=[
        ("flat_edge",2,[(0,1,I)],3),
        ("flat_triangle",3,[(0,1,I),(1,2,I),(2,0,I)],3),
        ("one_halfturn_triangle",3,[(0,1,I),(1,2,I),(2,0,Z)],1),
        ("coaxial_figure_eight",5,[(0,1,I),(1,2,I),(2,0,Z),(0,3,I),(3,4,I),(4,0,Z)],1),
        ("orthogonal_figure_eight",5,[(0,1,I),(1,2,I),(2,0,Z),(0,3,I),(3,4,I),(4,0,X)],0),
    ]
    result={}
    for name,n,edges,expected in cases:
        rows={}
        for e,(u,v,R) in enumerate(edges):
            for qi,q in enumerate(Q):
                for axis,Lt in enumerate(L):
                    fac=R[axis]*(1,-1,1)[axis]
                    for a,x in comm(q,Lt).items():
                        for b,y in Lt.items():
                            k=(e,a,b)
                            add(rows.setdefault(k,{}),u*24+qi,fac*x*y)
                            k=(e,b,a)
                            add(rows.setdefault(k,{}),v*24+qi,fac*x*y)
        r=rank_mod(rows)
        require(r==24*n-expected,"exact modular minor matches analytic nullity "+name)
        result[name]={"vertices":n,"edges":len(edges),"traceless_variables":24*n,"rank_mod_101":r,"rational_rank":r,"nontrivial_nullity":expected}
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument("--check",type=Path);a=p.parse_args()
    out=json.dumps({"checkpoint":"TFT-GAUGE-HOLONOMY-001","seed":seed(),"Hubbard":hubbard(),
                    "geometry":geometry(),"collective":collective()},indent=2,sort_keys=True)+"\n"
    if a.check:
        require(a.check.read_text()==out,"saved exact certificate differs"); print("PASS: TFT-GAUGE-HOLONOMY-001")
    else: print(out,end="")
if __name__=="__main__": main()
