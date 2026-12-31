#!/usr/bin/env python3
"""GAUGE-003C-M: exact first pair-class trace distinction and probe sum rules.
Uses original Bridge-003 geometry and Bridge-008 Z[phi] quaternion operations.
No full spin spectrum, numerical ground state, or continuum identification.
"""
import argparse,json,sys
from collections import Counter
from fractions import Fraction as F
from functools import reduce, lru_cache
from itertools import combinations,permutations,product
from math import factorial
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'bridge-003'))
from geometry_base import regular,graph,dot,even,sign
from twisted_certificate import V4,comp,projectivity
sys.path.insert(0,str(ROOT/'bridge-008'))
from holonomy_axes import Z,ONE,ad,mu,qcon,qsub,qmul,compress

def ck(ok):
    if not ok:raise AssertionError('exact certificate failed')

def vertices():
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

def geometry():
    t=regular();base,_,_=graph(t)
    reps=[];lookup={}
    for p in permutations(range(4)):
        if p not in lookup:
            j=len(reps);reps.append(p)
            for h in V4:lookup[comp(h,p)]=j
    ck(len(reps)==6)
    G=[set() for _ in range(3600)]
    for x,nb in enumerate(base):
        for y in nb:
            p=projectivity(t[x],t[y])
            for i,r in enumerate(reps):G[6*x+i].add(6*y+lookup[comp(p,r)])
    ck(all(len(nb)==4 for nb in G));ck(all(u in G[v] for u,nb in enumerate(G) for v in nb))
    def bfs(src):
        d=[-1]*len(G);d[src]=0;q=[src]
        for u in q:
            for v in sorted(G[u]):
                if d[v]<0:d[v]=d[u]+1;q.append(v)
        ck(len(q)==len(G));return d
    d=bfs(0)
    ck(all(abs(d[u]-d[v])==1 for u,nb in enumerate(G) for v in nb))
    ck(d[:6]==[0,5,5,8,8,5])
    vs=vertices();ck(len(vs)==120)
    cs=[tuple(reduce(ad,(vs[i][k] for i in tet),Z) for k in range(4)) for tet in t]
    ck(len(set(dot(x,x) for x in cs))==1)
    def edge(u,v):return compress(qmul(qcon(cs[v//6]),qsub(cs[u//6],cs[v//6])))
    def pathq(path):
        z=(ONE,Z,Z,Z)
        for u,v in zip(path,path[1:]):z=compress(qmul(edge(u,v),z))
        return z
    rows=[]
    for target in range(1,6):
        e=bfs(target);L=d[target];paths=[]
        def rec(p):
            if p[-1]==target:paths.append(p);return
            for v in sorted(G[p[-1]]):
                if d[v]==d[p[-1]]+1 and d[v]+e[v]==L:rec(p+[v])
        rec([0])
        row={'target':target,'distance':L,'shortest_path_count':len(paths)}
        if L==5:
            ck(len(paths)==4)
            ck(all(not set(p[1:-1])&set(q[1:-1]) for p,q in combinations(paths,2)))
            tr=[];hol=[]
            for p,q in combinations(paths,2):
                loop=p+list(reversed(q[:-1]));z=pathq(loop)
                norm=reduce(ad,(mu(x,x) for x in z),Z)
                w2=mu(z[0],z[0])
                ck(norm!=Z)
                # These six loops have exactly identity or half-turn SO(3) holonomy.
                ck(w2 in [Z,norm])
                tr.append(3 if w2==norm else -1)
                hol.append({'quaternion_Zphi':z,'trace_SO3':tr[-1]})
            ck(Counter(tr)=={3:2,-1:4})
            row.update({'paths':paths,'interior_disjoint':True,'six_loop_holonomies':hol,'trace_sum':sum(tr)})
        else:ck(len(paths)==48)
        rows.append(row)
    return {'vertices':len(G),'edges':sum(map(len,G))//2,'bipartite':True,
            'same_tetrahedron_distances':d[:6],'representatives':rows}

def spin(j):
    ms=list(range(j,-j-1,-1));P=s.zeros(len(ms))
    for i,m in enumerate(ms):
        if m<j:P[i-1,i]=s.sqrt(j*(j+1)-m*(m+1))
    M=P.T
    return ((P+M)/2,(P-M)/(2*s.I),s.diag(*ms)),M

def clean(m):return m.applyfunc(s.simplify)

def spin_tensor_checks():
    S1,L1=spin(1);S2,L2=spin(2)
    def eps(a,b,c):return 0 if len({a,b,c})<3 else (1 if (b-a)%3==1 else -1)
    for j,S in ((1,S1),(2,S2)):
        C=j*(j+1);alpha=s.Rational(C,3)
        for b,c in product(range(3),repeat=2):
            ck(s.simplify(s.trace(S[b]*S[c])/(2*j+1))==alpha*int(b==c))
            A=sum((S[a]*S[a]*S[b]*S[c] for a in range(3)),s.zeros(2*j+1))
            B=sum((S[a]*S[b]*S[a]*S[c] for a in range(3)),s.zeros(2*j+1))
            ck(s.simplify(s.trace(A)/(2*j+1))==C*alpha*int(b==c))
            ck(s.simplify(s.trace(B)/(2*j+1))==(C-1)*alpha*int(b==c))
    # V2 -> V1 tensor V1 maximal total spin; two Kraus factor maps.
    L=s.kronecker_product(L1,s.eye(3))+s.kronecker_product(s.eye(3),L1)
    top=s.zeros(9,1);top[0]=1;cols=[top]
    for m in range(2,-2,-1):cols.append(clean(L*cols[-1]/s.sqrt(6-m*(m-1))))
    W=s.Matrix.hstack(*cols);ck(clean(W.H*W)==s.eye(5))
    # Tr_aux W rho W†. Verify exact first and second pullbacks.
    for a,b in product(range(3),repeat=2):
        A=s.kronecker_product(S1[a],s.eye(3));B=s.kronecker_product(S1[b],s.eye(3))
        ck(clean(W.H*A*W-S2[a]/2)==s.zeros(5))
        C=s.Rational(1,3)*int(a==b)*s.eye(5)+(S2[a]*S2[b]+S2[b]*S2[a])/12+sum((s.I*s.Rational(1,4)*eps(a,b,c)*S2[c] for c in range(3)),s.zeros(5))
        ck(clean(W.H*A*B*W-C)==s.zeros(5))
    As=[W[[3*k+m for k in range(3)],:] for m in range(3)]
    ck(clean(sum((A.H*A for A in As),s.zeros(5)))==s.eye(5))
    # Direct independent 27x27 three-spin check of the two-edge fourth-order
    # log coefficient, including time-ordering and factorial conventions.
    A=sum((s.kronecker_product(q,q,s.eye(3)) for q in S1),s.zeros(27))
    B=sum((s.kronecker_product(s.eye(3),q,q) for q in S1),s.zeros(27))
    e=[A,B]
    m4=sum(s.trace(e[u]*e[v]*e[w]*e[x])/27 for u,v,w,x in sorted(set(permutations([0,0,1,1]))))
    log4=s.simplify(m4/24-(s.trace(A*A)/27)*(s.trace(B*B)/27)/4)
    ck(log4==s.Rational(-2,27))
    return {'three_spin_direct_log_coefficient':str(log4),'spin_lowering_isometry_shape':[9,5],
            'isometry_entries':[[str(z) for z in r] for r in W.tolist()],
            'kraus_count':3,'pair_kraus_count_per_color':9,
            'first_pullback':'S2/2',
            'second_pullback':'delta_ab I/3 + {S2a,S2b}/12 + i epsilon_abc S2c/4',
            'spin_trace_checks':54}

def words(n):
    loc=[[] for _ in range(n)];hist=Counter()
    def rec(k):
        if k==2*n:
            mask=0
            for i in range(n-1):
                a,b=loc[i];c,d=loc[i+1]
                if a<c<b<d or c<a<d<b:mask|=1<<i
            hist[mask]+=1;return
        for j in range(n):
            if len(loc[j])<2:
                loc[j].append(k);rec(k+1);loc[j].pop()
    rec(0);ck(sum(hist.values())==factorial(2*n)//(2**n))
    return hist

def partitions(items):
    if not items:yield [];return
    for p in partitions(items[1:]):
        yield [[items[0]]]+p
        for k in range(len(p)):
            yield p[:k]+[[items[0]]+p[k]]+p[k+1:]

def path_coeff(n):
    hist=words(n);allmask=(1<<(n-1))-1
    # Independent exact moment-cumulant sum over partitions of doubled edges,
    # for every possible relative alternation mask. Normalize by product tau h_e².
    parts=list(partitions(list(range(n))))
    for mask in range(1<<(n-1)):
        val=F(0)
        for p in parts:
            fac=F((-1)**(len(p)-1)*factorial(len(p)-1))
            for B in p:
                for i in range(n-1):
                    if i in B and i+1 in B and (mask>>i)&1:fac*=F(5,6)
            val+=fac
        ck(val==(F(-1,6)**(n-1) if mask==allmask else 0))
    return hist[allmask],sum(hist.values())

def bounds_and_moments(geom):
    n=5;count,total=path_coeff(n);ck((count,total)==(2480,113400))
    d_alpha=F(2,3)-2
    cycle=geom['representatives'][0]['trace_sum']*(d_alpha**2)*2**8
    # Product of doubled-bond moments is 3^5 alpha_i alpha_j (2^2)^4;
    # four internal connected factors are each -1/6 on alternating words.
    path=4*(d_alpha**2)*3**5*2**8*F(-1,6)**4*F(count,factorial(10))
    coeff=cycle+path;moment=coeff*factorial(10)
    ck(cycle==F(8192,9) and path==F(1984,8505))
    ck(coeff==F(7743424,8505) and moment==F(9911582720,3))
    # Exact star and matching ground bounds for K (no scalar shift).
    N=geom['vertices'];E=geom['edges'];ck(N==3600 and E==7200)
    Klo=-18*N//2;Khi=-6*(N//2)
    centroid=[F(-2*Khi,N),F(-2*Klo,N)]
    ck(centroid==[6,18])
    return {'first_distinguishing_order':10,'three_cycle_first_possible_connected_order':16,
            'doubled_path_words':total,'fully_alternating_words':count,
            'path_count':4,'cycle_count':6,
            'cycle_contribution':str(cycle),'doubled_path_contribution':str(path),
            'connected_log_partition_difference_beta10':str(coeff),
            'normalized_trace_moment10_difference':str(moment),
            'coefficient_decimal':float(coeff),
            'centered_ground_energy_bounds_K':[Klo,Khi],
            'color_probe_mean_energy_over_J_bounds':[str(z) for z in centroid],
            'U_equals_kappa_equals_1_mean_energy_over_a2_bounds':[str(z*F(5,8)) for z in centroid]}

def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);a=p.parse_args()
    geo=geometry()
    out={'scope':'finite exact normalized spectral moments and vacuum probe sum rules, not the lowest spectral edges',
         'geometry':geo,'spin_checks':spin_tensor_checks(),'results':bounds_and_moments(geo)}
    rendered=json.dumps(out,indent=2)+'\n'
    if a.check:
        ck(a.check.read_text()==rendered);print('PASS: TFT-GAUGE-003C-M')
    else:print(rendered,end='')
if __name__=='__main__':main()
