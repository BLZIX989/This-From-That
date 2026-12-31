#!/usr/bin/env python3
"""Exact pair-cover spectrum. Python 3.11+ SymPy 1.14; no eigensolver.
Uses original Bridge 003 projectivities, Bridge 008 spin-witness geometry.
"""
import argparse,json,sys
from pathlib import Path
from itertools import permutations,combinations,product
from fractions import Fraction as F
from collections import Counter
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'bridge-003'))
from geometry_base import regular,graph,dot
from twisted_certificate import V4,comp,inv,projectivity
sys.path.insert(0,str(ROOT/'bridge-008'))
from holonomy_axes import geometry_test
S4=list(permutations(range(4)));reps=[];lookup={}
for p in S4:
    if p not in lookup:
        i=len(reps);reps.append(p)
        for h,g in enumerate(V4):lookup[comp(g,p)]=i,h
pairs=list(combinations(range(6),2));pi={p:i for i,p in enumerate(pairs)}
chars=(1,2,3);eye=tuple((c,1) for c in chars)
def require(a,msg):
    if not a:raise AssertionError(msg)
def compose(m,n):return tuple((m[t-1][0],sg*m[t-1][1]) for t,sg in n)
def invert(m):return tuple(next((i+1,sg) for i,(j,sg) in enumerate(m) if j==c) for c in chars)
def step(p,ij):
    i,j=pairs[ij];a,ka=lookup[comp(p,reps[i])];b,kb=lookup[comp(p,reps[j])]
    A=[V4.index(comp(comp(p,g),inv(p))) for g in V4];out=[]
    for c in chars:
        e=next(d for d in chars if all((d&A[h]).bit_count()%2==(c&h).bit_count()%2 for h in range(4)))
        out.append((e,(-1)**((e&(ka^kb)).bit_count()%2)))
    return pi[tuple(sorted((a,b)))],tuple(out)
def construct():
    tets=regular();adj,_,_=graph(tets)
    ps={(x,y):projectivity(tets[x],tets[y]) for x,nb in enumerate(adj) for y in nb}
    A=[{} for _ in range(15*len(tets))]
    for (x,y),p in ps.items():
        for ij in range(15):
            j,m=step(p,ij);A[15*x+ij][15*y+j]=m
    require(all(len(nb)==4 for nb in A),"degree")
    require(all(A[v][u]==invert(m) for u,nb in enumerate(A) for v,m in nb.items()),"reverse")
    for p,q in product(S4,repeat=2):
        for ij in range(15):
            j,n=step(q,ij);k,m=step(p,j)
            require((k,compose(m,n))==step(comp(p,q),ij),"pair group composition")
    # Actual signed 27,000 x 27,000 sparse adjacency, one nonzero per
    # edge and color; entries are 0, ±1. Row u,target receives color from v.
    rows=[{} for _ in range(3*len(A))]
    for u,nb in enumerate(A):
        for v,m in nb.items(): # m transports u -> v
            for c,(d,phase) in enumerate(m):
                rows[3*v+d-1][3*u+c]=phase
    require(len(rows)==27000 and all(len(r)==4 for r in rows),"full color matrix shape")
    require(all(rows[j].get(i)==z for i,r in enumerate(rows) for j,z in r.items()),"full Hermiticity")
    return tets,adj,ps,A,rows

def automorphisms(tets,adj,ps,A):
    def automorphism(target,p):
        vmap={v:tets[target][p[i]] for i,v in enumerate(tets[0])}
        local={0:(target,p)};todo=[0]
        for x in todo:
            y,px=local[x]
            for x1 in sorted(adj[x]):
                missing=next(i for i,v in enumerate(tets[x]) if v not in tets[x1])
                y1=next(z for z in adj[y] if tets[y][px[missing]] not in tets[z])
                px1=comp(ps[y,y1],comp(px,inv(ps[x,x1])))
                if x1 in local:require(local[x1]==(y1,px1),"flag consistency")
                else:local[x1]=(y1,px1);todo.append(x1)
                for i,v in enumerate(tets[x1]):
                    w=tets[y1][px1[i]]
                    require(vmap.setdefault(v,w)==w,"vertex consistency")
        require(len(vmap)==len(set(vmap.values()))==120 and len(local)==len(set(y for y,_ in local.values()))==600,"geometric bijection")
        return local
    I=tuple(range(4));gens=[]
    for i in range(3):
        p=list(I);p[i],p[i+1]=p[i+1],p[i]
        gens.append(automorphism(0,tuple(p)))
    y=min(adj[0]);gens.append(automorphism(y,ps[0,y]))
    acts=[]
    for a in gens:
        z=[15*a[x][0]+step(a[x][1],ij)[0] for x in range(600) for ij in range(15)]
        require(len(set(z))==9000,"pair bijection")
        require(all(z[v] in A[z[u]] for u,nb in enumerate(A) for v in nb),"graph automorphism")
        acts.append(z)
    return acts

def components(A,acts):
    seen=set();data=[]
    for root in range(len(A)):
        if root in seen:continue
        order=[root];T={root:eye};seen.add(root)
        for u in order:
            for v,m in sorted(A[u].items()):
                if v not in seen:seen.add(v);order.append(v);T[v]=compose(m,T[u])
        ix={u:i for i,u in enumerate(order)};hol=set();B=[];S=[]
        for u in order:
            row=[];sig={}
            for v,m in sorted(A[u].items()):
                h=compose(invert(T[v]),compose(m,T[u]));hol.add(h)
                row.append(ix[v]);sig[ix[v]]=1 if h==eye else -1
            B.append(row);S.append(sig)
        require(len(hol) in (1,2) and eye in hol,"holonomy subgroup")
        if len(hol)==2:
            h=next(m for m in hol if m!=eye)
            require(all(z==1 for _,z in h) and compose(h,h)==eye and sum(c==g for c,(g,_) in zip(chars,h))==1,"transposition")
            # Exact switching certificate for signed antisymmetric scalar block:
            # S_ij=-d_i B_ij d_j.
            sign={0:1};todo=[0]
            for i in todo:
                for j,z in S[i].items():
                    k=-z*sign[i]
                    if j not in sign:sign[j]=k;todo.append(j)
                    else:require(sign[j]==k,"signed block switches to negative adjacency")
            require(len(sign)==len(order),"complete switching")
        orb={root};todo=[root]
        for u in todo:
            for a in acts:
                v=a[u]
                if v not in orb:orb.add(v);todo.append(v)
        require(orb==set(order),"component vertex transitivity")
        require(sum(map(len,B))==4*len(order),"degree scalar")
        data.append((root,B,hol))
    return data

def moments(B,n):
    v=[0]*len(B);v[0]=1;res=[]
    for k in range(n):
        res.append(v[0]);v=[sum(v[j] for j in row) for row in B]
    return res

def bm(seq):
    # Exact rational recurrence discovery; rank/degree not assumed.
    C=[F(1)];B=[F(1)];L=0;m=1;b=F(1)
    for N in range(len(seq)):
        d=F(seq[N])+sum(C[i]*seq[N-i] for i in range(1,L+1))
        if d==0:m+=1;continue
        old=C[:];q=d/b
        C += [F(0)]*max(0,len(B)+m-len(C))
        for j,v in enumerate(B):C[j+m]-=q*v
        if 2*L<=N:L=N+1-L;B=old;b=d;m=1
        else:m+=1
    return C[:L+1]
x=s.Symbol('x')
def exact_spectrum(B):
    mu=moments(B,205);c=bm(mu[:184]);d=len(c)-1
    require(all(a.denominator==1 for a in c),"integer polynomial")
    asc=list(reversed(c))
    # Norm squared p(B)e0; exactly zero establishes p(B)=0 by the
    # verified transitive automorphisms (not just fitting moments).
    require(sum(a*b*mu[i+j] for i,a in enumerate(asc) for j,b in enumerate(asc))==0,"annihilation norm")
    m=s.Poly.from_list([int(a) for a in c],x,domain=s.QQ);facs=s.factor_list(m)[1];out={}
    for g,e in facs:
        require(e==1,"squarefree")
        h=m.exquo(g);r=(s.invert(h,g)*h).rem(m)
        tr=sum(r.nth(i)*mu[i]*len(B) for i in range(r.degree()+1))
        mult=tr/g.degree()
        require(mult.is_Integer and mult>0,"exact spectral projection rank")
        out[tuple(map(int,g.all_coeffs()))]=int(mult)
    require(sum((len(p)-1)*n for p,n in out.items())==len(B),"complete characteristic polynomial")
    return out,mu[:11]
def negate(factors):
    return {tuple(a*(-1)**i for i,a in enumerate(p)):m for p,m in factors.items()}
def combine(*args):
    out=Counter()
    for d,k in args:
        for p,m in d.items():out[p]+=k*m
    return dict(out)
def serialize(factors):
    return [{"monic_coefficients":list(p),"multiplicity_per_root":n} for p,n in sorted(factors.items(),key=lambda a:(len(a[0]),a[0]))]
def intervals(factors):
    out=[]
    for p,n in factors.items():
        g=s.Poly.from_list(list(p),x,domain=s.QQ)
        for (l,r),m in g.intervals(eps=s.Rational(1,10**12)):
            require(m==1,"simple factor roots")
            out.append((l,r,n,p))
    out.sort(key=lambda a:a[0])
    require(sum(z[2] for z in out)==sum((len(p)-1)*n for p,n in factors.items()),"real roots")
    require(all(a[1]<b[0] for a,b in zip(out,out[1:])),"disjoint exact root intervals")
    return out
def gram_and_spin_obstruction():
    # Fourier character states and spin irreps: explicitly check 4 one-down
    # orthonormal vectors, then tensor product/same spin-sector labels.
    v=[[F((-1)**((c&f).bit_count()%2),2) for f in range(4)] for c in range(4)]
    require(all(sum(a*b for a,b in zip(v[c],v[d]))==int(c==d) for c,d in product(range(4),repeat=2)),"Fourier Gram")
    require(all(sum(v[c])==0 for c in chars),"spin-one highest weight")
    old=json.loads((ROOT/'bridge-008/holonomy_axes_results.json').read_text())
    new=geometry_test(ROOT/'bridge-003')
    require(json.loads(json.dumps(new))==old,"replay exact spin witness")
    a,b=old['witnesses'];qa,qb=a['quaternion_Zphi'],b['quaternion_Zphi']
    require(qa[0]==qb[0]==[0,0] and dot(qa[1:],qb[1:])==(0,0),"orthogonal halfturns")
    require(a['length']==b['length']==10,"loop lengths")
    return {"embedded_Gram":"identity on fixed coherent highest-weight basis","rank":27000,
            "scope":"one chosen spin quantization axis at each orbit; embedding not invariant under transported exchange",
            "spin_witness_lengths":[10,10],"uniform_max_squared_edge_axis_defect_lower_bound":"1/50",
            "normalized_H2_leakage_lower_bound_over_J_ex":"1/100"}
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',type=Path);args=parser.parse_args()
    tets,adj,ps,A,rows=construct();acts=automorphisms(tets,adj,ps,A);comps=components(A,acts)
    rec=[];ordinary=None;large=None
    for root,B,hol in comps:
        f,mu=exact_spectrum(B);n=len(B)
        if n==1800:
            if ordinary is None:ordinary=f
            require(ordinary==f,"three equal ordinary spectra")
        else:large=f
        rec.append({"root_pair":list(pairs[root]),"nodes":n,"holonomy_order":len(hol),
                    "vertex_transitive":True,"scalar_distinct_eigenvalues":sum(len(p)-1 for p in f),
                    "return_walk_counts_0_to_10":mu,"kinetic_ground_modes":3 if len(hol)==1 else 2})
    require(large==combine((ordinary,1),(negate(ordinary),1)),"regular six-sheet spectrum relation")
    full=combine((ordinary,9),(negate(ordinary),6));rs=intervals(full)
    require(len(rs)==83 and full[ (1,-4) ]==9 and sum((len(p)-1)*n for p,n in full.items())==27000,"aggregate spectrum")
    require(rs[-1][0]==rs[-1][1]==4 and rs[-2][3]==(1,-1,-11) and rs[-2][2]==36,"top two spectral levels")
    # Exactly 4 nonzeros per row, trace A² = 108000. Cross-check from spectrum:
    def ps2(p):
        d=len(p)-1
        return p[1]**2-2*p[2] if d>=2 else p[1]**2
    require(sum(n*ps2(p) for p,n in full.items())==sum(map(len,rows)),"trace A^2")
    sr=intervals(negate(ordinary))
    require(sr[-1][3]==(1,-2,-4),"signed spectral top")
    out={"checkpoint":"TFT-GAUGE-003A","arithmetic":"integer walks, exact rational recurrence, polynomial CRT, rational real-root isolation",
         "matrix_dimension":len(rows),"nonzero_entries":sum(map(len,rows)),"pair_vertices":len(A),
         "verified_graph_automorphism_generators":len(acts),"components":rec,
         "ordinary_1800_charpoly_factors":serialize(ordinary),"ordinary_3600_charpoly_factors":serialize(large),
         "full_charpoly_factors":serialize(full),"full_distinct_eigenvalues":len(rs),
         "spectrum_intervals":[{"lower":str(l),"upper":str(r),"multiplicity":n} for l,r,n,p in rs],
         "kinetic":{"ground_modes":9,"selection_gap":"0","next_level_multiplicity":36,
                    "ground_energy_over_a4_Gamma":"-4","gap_over_a4_Gamma":"(7-3*sqrt(5))/2",
                    "signed_sector_gap_over_a4_Gamma":"3-sqrt(5)"},
         "microscopic_embedding":gram_and_spin_obstruction()}
    st=json.dumps(out,indent=2,sort_keys=True)+"\n"
    if args.check:
        require(args.check.read_text()==st,"deterministic replay");print("PASS: TFT-GAUGE-003A")
    else:print(st,end="")
if __name__=="__main__":main()
