#!/usr/bin/env python3
"""Exact spin-inclusive comparison certificate; uses original geometry only."""
import argparse, json, sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bridge-003"))
from geometry_base import regular, graph, dot, even, sign
from twisted_certificate import V4, comp, inv, projectivity

def check(x):
    if not x:
        raise AssertionError("exact certificate failed")

def spin(j):
    ms = list(range(j, -j-1, -1))
    P = s.zeros(len(ms))
    for i, m in enumerate(ms):
        if m < j:
            P[i-1, i] = s.sqrt(j*(j+1)-m*(m+1))
    M = P.T
    return ((P+M)/2, (P-M)/(2*s.I), s.diag(*ms)), P, M

def clean(m):
    return m.applyfunc(s.simplify)

def spin_checks():
    S1, p1, m1 = spin(1)
    S2, p2, m2 = spin(2)
    # Embed spin 1 into spin 2 tensor spin 1 through the total-spin-1 summand.
    Jp = s.kronecker_product(p2, s.eye(3)) + s.kronecker_product(s.eye(5), p1)
    Jm = Jp.T
    ms = [(m,n) for m in range(2,-3,-1) for n in range(1,-2,-1)]
    indices = [i for i,(m,n) in enumerate(ms) if m+n == 1]
    ker = Jp[:,indices].nullspace()
    check(len(ker) == 1)
    top = s.zeros(15,1)
    for i, z in zip(indices, ker[0]):
        top[i] = z
    top = clean(top / s.sqrt((top.T*top)[0]))
    middle = clean(Jm*top/s.sqrt(2))
    bottom = clean(Jm*middle/s.sqrt(2))
    W = top.row_join(middle).row_join(bottom)
    check(clean(W.H*W)==s.eye(3))
    factors=[]
    for a in range(3):
        A = s.kronecker_product(S2[a],s.eye(3))
        B = s.kronecker_product(s.eye(5),S1[a])
        check(clean((A+B)*W-W*S1[a])==s.zeros(15,3))
        check(clean(W.H*A*W-s.Rational(3,2)*S1[a])==s.zeros(3))
        factors.append("3/2")
    # Exact spectra of actual exchange bonds in local adapted frames.
    spectra={}
    for j,k in [(1,1),(1,2),(2,2)]:
        L = sum((s.kronecker_product(spin(j)[0][a],spin(k)[0][a])
                 for a in range(3)),s.zeros((2*j+1)*(2*k+1)))
        roots={str(z):int(m) for z,m in sorted(L.eigenvals().items())}
        expected={str(s.Rational(l*(l+1)-j*(j+1)-k*(k+1),2)):2*l+1
                  for l in range(abs(j-k),j+k+1)}
        check(roots==expected)
        spectra[f"{j},{k}"]=roots
    # Verify all adjoint commutators used in the local comparison.
    eps=lambda a,b,c: (0 if len({a,b,c})<3 else (1 if (b-a)%3==1 else -1))
    for S in (S1,S2):
        for a,b in product(range(3),repeat=2):
            rhs=sum((s.I*eps(a,b,c)*S[c] for c in range(3)),s.zeros(S[0].rows))
            check(clean(S[a]*S[b]-S[b]*S[a]-rhs)==s.zeros(S[0].rows))
    star_min = [min((l*(l+1)-j*(j+1)-k*(k+1))//2
                    for k in range(9) for l in range(abs(j-k),j+k+1))
                for j in (1,2)]
    check(star_min==[-9,-18])
    return {"spin_raising_isometry_shape":[15,3],
            "isometry_entries":[[str(z) for z in row] for row in W.tolist()],
            "pullback_factors":factors,"bond_spectra":spectra,
            "star_ground_spin1_neighbors_four_spin2":star_min[0],
            "star_ground_spin2_neighbors_four_spin2":star_min[1]}

def vertices():
    Z=(0,0); one=(1,0)
    vs=set()
    for i in range(4):
        for sg in [-1,1]:
            v=[Z]*4;v[i]=(2*sg,0);vs.add(tuple(v))
    vs.update(tuple((sg,0) for sg in ss) for ss in product([-1,1],repeat=4))
    for ss in product([-1,1],repeat=3):
        v=(sign((0,1),ss[0]),sign(one,ss[1]),sign((-1,1),ss[2]),Z)
        for p in permutations(range(4)):
            if even(p):vs.add(tuple(v[i] for i in p))
    return sorted(vs)

def orbit_bfs(root, actions):
    seen={root};todo=[root]
    for v in todo:
        for act in actions:
            u=act[v]
            if u not in seen:
                seen.add(u);todo.append(u)
    return seen

def geometry_checks():
    tets=regular(); base,_,_=graph(tets)
    ps={(x,y):projectivity(tets[x],tets[y]) for x,nb in enumerate(base) for y in nb}
    reps=[];lookup={}
    for p in permutations(range(4)):
        if p not in lookup:
            j=len(reps);reps.append(p)
            for g in V4:lookup[comp(g,p)]=j
    check(len(reps)==6)
    N=6*len(tets);G=[set() for _ in range(N)]
    for (x,y),p in ps.items():
        for i,r in enumerate(reps):
            G[6*x+i].add(6*y+lookup[comp(p,r)])
    check(N==3600 and all(len(nb)==4 for nb in G))
    check(all(u in G[v] for u,nb in enumerate(G) for v in nb))
    check(all(not (base[x]&base[y]) for x,nb in enumerate(base) for y in nb))
    check(all(not (G[u]&G[v]) for u,nb in enumerate(G) for v in nb))
    check(all(v//6!=u//6 for u,nb in enumerate(G) for v in nb))
    # Construct four exact geometric automorphisms by propagation of local
    # vertex assignments. Metric preservation verified on every vertex pair.
    vs=vertices();check(len(vs)==120)
    def auto(target,p):
        local={0:(target,p)};todo=[0]
        vm={v:tets[target][p[i]] for i,v in enumerate(tets[0])}
        for x in todo:
            y,px=local[x]
            for x1 in sorted(base[x]):
                miss=next(i for i,v in enumerate(tets[x]) if v not in tets[x1])
                y1=next(z for z in base[y] if tets[y][px[miss]] not in tets[z])
                px1=comp(ps[y,y1],comp(px,inv(ps[x,x1])))
                if x1 in local:check(local[x1]==(y1,px1))
                else:local[x1]=(y1,px1);todo.append(x1)
                for i,v in enumerate(tets[x1]):
                    w=tets[y1][px1[i]]
                    check(vm.setdefault(v,w)==w)
        check(len(vm)==len(set(vm.values()))==120)
        check(len(local)==len(set(y for y,p in local.values()))==600)
        check(all(dot(vs[i],vs[j])==dot(vs[vm[i]],vs[vm[j]]) for i,j in combinations(range(120),2)))
        return [6*local[x][0]+lookup[comp(local[x][1],r)] for x in range(600) for r in reps]
    gens=[]
    for i in range(3):
        p=list(range(4));p[i],p[i+1]=p[i+1],p[i]
        gens.append(auto(0,tuple(p)))
    y=min(base[0]);gens.append(auto(y,ps[0,y]))
    decks=[[6*x+lookup[comp(r,g)] for x in range(600) for r in reps] for g in reps]
    for act in gens+decks:
        check(len(set(act))==N)
        check(all(act[v] in G[act[u]] for u,nb in enumerate(G) for v in nb))
    pp=list(combinations(range(6),2));idx={p:i for i,p in enumerate(pp)}
    def pair_action(a):
        z=[]
        for x in range(600):
            for i,j in pp:
                u,v=a[6*x+i],a[6*x+j]
                check(u//6==v//6)
                z.append(15*(u//6)+idx[tuple(sorted((u%6,v%6)))])
        return z
    geom_acts=[pair_action(a) for a in gens]
    all_acts=geom_acts+[pair_action(a) for a in decks]
    def classes(acts):
        left=set(range(9000));out=[]
        while left:
            r=min(left);c=orbit_bfs(r,acts);left-=c
            out.append((r,len(c)))
        return out
    gc=classes(geom_acts);ac=classes(all_acts)
    check(gc==[(0,1800),(1,1800),(2,3600),(4,1800)])
    check(ac==[(0,5400),(2,3600)])
    # Actual pair-cover connected components, independently of automorphisms.
    pair_edges=[set() for _ in range(9000)]
    for (x,y),p in ps.items():
        for ij,(i,j) in enumerate(pp):
            a,b=lookup[comp(p,reps[i])],lookup[comp(p,reps[j])]
            pair_edges[15*x+ij].add(15*y+idx[tuple(sorted((a,b)))])
    left=set(range(9000));cc=[]
    while left:
        r=min(left);seen={r};todo=[r]
        for u in todo:
            for v in sorted(pair_edges[u]):
                if v not in seen:seen.add(v);todo.append(v)
        cc.append((r,len(seen)));left-=seen
    check(cc==gc)
    # Orbit graph distances between same-base representatives, independent of
    # floating coordinates. Both pair classes have different loop distances.
    dist=[-1]*N;dist[0]=0;todo=[0]
    for u in todo:
        for v in sorted(G[u]):
            if dist[v]<0:dist[v]=dist[u]+1;todo.append(v)
    check(len(todo)==N and dist[:6]==[0,5,5,8,8,5])
    check(all((dist[u]-dist[v])%2 for u,nb in enumerate(G) for v in nb))
    # Deterministic perfect matching via alternating paths in a bipartite graph.
    left=[u for u in range(N) if dist[u]%2==0]
    rightmatch={};lm={}
    for root in left:
        prev={root:None};todo=[root];end=None
        for u in todo:
            for v in sorted(G[u]):
                if v not in rightmatch:
                    end=(u,v);break
                w=rightmatch[v]
                if w not in prev:prev[w]=(u,v);todo.append(w)
            if end is not None:break
        check(end is not None)
        u,v=end
        while True:
            rightmatch[v]=u;lm[u]=v
            if prev[u] is None:break
            u,v=prev[u]
    check(len(lm)==len(rightmatch)==1800 and len(set(lm.values()))==1800)
    check(all(v in G[u] and rightmatch[v]==u for u,v in lm.items()))
    E=sum(map(len,G))//2
    check(E==7200)
    for i,j in pp:check(j not in G[i] and not G[i]&G[j])
    return {"base_vertices":600,"base_edges":1200,"base_triangles":0,
            "lift_vertices":N,"lift_edges":E,"lift_triangles":0,
            "perfect_matching_edges":len(lm),"geometric_isometries":len(gens),
            "metric_pair_checks":len(gens)*7140,"deck_maps":len(decks),
            "pair_cover_components":[list(x) for x in cc],
            "spin_pair_equivalence_classes":[list(x) for x in ac],
            "root_same_base_orbit_distances":dist[:6],
            "spin1_incident_edges":8,"spin2_spin2_edges":E-8}

def rational_bounds(g,sp):
    # h excludes constant -4 per edge. Width of 2,2 bond=10; 1,2=5.
    D=g["spin2_spin2_edges"]*10+g["spin1_incident_edges"]*5
    check(D==71960)
    # 3 <= epsilon + 24 sqrt(3 b), b <= (3/2) D epsilon.
    K2=2592*D
    r=F(1,288*D+1)
    check(0<r<3 and (3-r)**2>K2*r)
    check(K2==186520320)
    J_over_a2=F(5,8);B=96*600
    weight_bound=8*B**4/(J_over_a2*r)
    check(weight_bound*F(1,10**14)**2<F(1,2))
    def moment(jk,n):
        z=sp["bond_spectra"][jk];return F(sum(int(k)**n*m for k,m in z.items()),sum(z.values()))
    m22=[moment("2,2",n) for n in (2,3)];m12=[moment("1,2",n) for n in (2,3)]
    check(m22==[12,-6] and m12==[4,-2])
    check(g["perfect_matching_edges"]==1800)
    all_bounds=[7200*(-6-4),1800*(-6)-7200*4]
    pair_bounds=[7192*(-6)+8*(-3)-7200*4,1798*(-6)+2*(-3)-7200*4]
    return {"pair_sector_width_bound":D,"epsilon_K_squared":K2,
            "rational_strict_gap_over_J":str(r),
            "rational_strict_gap_check":str((3-r)**2-K2*r),
            "gap_decimal_over_J":float(r),
            "all_spin2_energy_bounds_over_J":all_bounds,
            "one_pair_energy_bounds_over_J":pair_bounds,
            "centered_variance_all_spin2":int(7200*m22[0]),
            "centered_variance_pair":int(7192*m22[0]+8*m12[0]),
            "centered_third_moment_all_spin2":int(7200*m22[1]),
            "centered_third_moment_pair":int(7192*m22[1]+8*m12[1]),
            "U_equals_kappa_equals_1_J_over_a2":str(J_over_a2),
            "U_equals_kappa_equals_1_gap_over_a2":str(J_over_a2*r),
            "microscopic_B_bound":B,
            "small_hopping_pair_atomic_weight_bound_coefficient":str(weight_bound),
            "weight_bound_at_a_1e_minus_14":str(weight_bound*F(1,10**14)**2)}

def main():
    p=argparse.ArgumentParser();p.add_argument("--check",type=Path);a=p.parse_args()
    g=geometry_checks();sp=spin_checks()
    out={"scope":"original FM.34 atomic exchange, exact analytic comparison and finite arithmetic checks; no full spin-spectrum diagonalization",
         "spin":sp,"geometry":g,"bounds":rational_bounds(g,sp)}
    rendered=json.dumps(out,indent=2)+"\n"
    if a.check:
        check(rendered==a.check.read_text())
        print("PASS: TFT-GAUGE-003B")
    else:print(rendered,end="")
if __name__=="__main__":main()
