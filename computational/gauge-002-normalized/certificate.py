#!/usr/bin/env python3
"""TFT-GAUGE-002 exact fourth-order virtual transfer; SymPy 1.14.
Two original tetrahedral sites, one link, two active flag orbits. Other four
orbits fully polarized in an edge frame. No continuum or full-spectrum claim.
"""
import argparse
import json
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations, combinations
import sys
import sympy as s
# state: (hole_a,down_a,hole_b,down_b); each mode address 0..7
# (x=0,y=1)*4 + flag. 7 up electrons one down per orbit.
def acc(d,k,v):
    d[k]+=v
    if not d[k]:del d[k]
def hop(v):
    w=defaultdict(F)
    for st,z in v.items():
        for i in range(4):
            a=list(st);a[i]^=4
            acc(w,tuple(a),z*(-1 if i%2==0 else 1))
    return w
def shift(st,g,site):
    return tuple(x^g if x//4==site else x for x in st)
def avg(v,site=0):
    w=defaultdict(F)
    for st,z in v.items():
        for g in range(4):acc(w,shift(st,g,site),z/4)
    return w
def minus(v,w):
    a=defaultdict(F,v)
    for k,z in w.items():acc(a,k,-z)
    return a
def split(v):
    w=defaultdict(lambda:defaultdict(F))
    for st,z in v.items():
        n=int(st[0]!=st[1])+int(st[2]!=st[3])
        w[n][st]=z
    out={}
    for n,b in w.items():
        av=avg(b); nv=minus(b,av)
        if n and av:out[n,0]=av
        if nv:out[n,1]=nv
    return out
def dot(v,w):return sum(z*w.get(k,0) for k,z in v.items())
def pvec(a,b,c):
    w=defaultdict(F)
    for f,g in product(range(4),repeat=2):
        i,j=4*a+f,4*b+g
        w[i,i,j,j]=F((-1)**(((f^g)&c).bit_count()%2),4)
    return w
labs=[(0,0,c) for c in range(4)]+[(1,1,c) for c in range(4)]+[(0,1,0),(1,0,0)]
ps=[pvec(*x) for x in labs]
U,k=s.symbols('U k',positive=True)
def sym(q):return s.Rational(q.numerator,q.denominator)
A=[]
for p in ps:
    x=split(hop(p));assert set(x)=={(1,0),(1,1)}
    A.append(x)
den={(n,c):n*U+c*k for n in range(3) for c in range(2) if n or c}
M2=s.Matrix(10,10,lambda i,j:s.factor(sum(sym(dot(A[i][b],A[j][b]))/den[b] for b in A[i])))
B2=s.Matrix(10,10,lambda i,j:s.factor(sum(sym(dot(A[i][b],A[j][b]))/den[b]**2 for b in A[i])))
W=[]
for a in A:W.append({b:split(hop(v)) for b,v in a.items()})
M4=s.zeros(10)
for i,j in product(range(10),repeat=2):
    terms=[]
    for b,z in W[i].items():
        for c,w in W[j].items():
            for l in z.keys()&w.keys():
                d=dot(z[l],w[l])
                if d:terms.append(sym(d)/(den[b]*den[c]*den[l]))
    M4[i,j]=s.factor(sum(terms))
H4=(-M4+(M2*B2+B2*M2)/2).applyfunc(s.factor)

# Verify the one-hole/one-down reduction directly against 16-mode CAR.
def destroy(bits,i):
    if not (bits>>i)&1:return None
    return bits^(1<<i),(-1)**((bits&((1<<i)-1)).bit_count())
def create(bits,i):
    if (bits>>i)&1:return None
    return bits^(1<<i),(-1)**((bits&((1<<i)-1)).bit_count())
def fock(h,d):
    b,z=destroy(255,h);b,w=create(b,d+8)
    return b,z*w
def car_check():
    ix={fock(h,d)[0]:(h,d,fock(h,d)[1]) for h,d in product(range(8),repeat=2)}
    checked=0
    for h,d in product(range(8),repeat=2):
        b,phase=fock(h,d);actual=defaultdict(int)
        for i in range(16):
            t=destroy(b,i)
            if t is None:continue
            r=create(t[0],i^4)
            if r is None:continue
            j,l,q=ix[r[0]];actual[j,l]+=phase*t[1]*r[1]*q
        assert dict(actual)=={(h^4,d):-1,(h,d^4):1}
        checked+=1
    return checked

# Independent computation in the original four electric-link coordinate
# states, without gauge fixing. H_E=kap(I-|+><+|), H_U=U*defects.
def embed(v):
    w=defaultdict(F)
    for st,z in v.items():
        for h in range(4):w[(h,)+shift(st,h,1)]=z/2
    return w
def ohop(v):
    w=defaultdict(F)
    for key,z in v.items():
        h,*st=key
        for i in range(4):
            a=st[:];a[i]^=(4|h)
            acc(w,(h,)+tuple(a),z*(-1 if i%2==0 else 1))
    return w
def oavg(v):
    w=defaultdict(F)
    for key,z in v.items():
        for h in range(4):acc(w,(h,)+key[1:],z/4)
    return w
def oR(v,u,kap,power=1):
    groups=defaultdict(lambda:defaultdict(F))
    for key,z in v.items():
        _,h,d,j,l=key
        groups[int(h!=d)+int(j!=l)][key]=z
    w=defaultdict(F)
    for n,b in groups.items():
        av=oavg(b);nv=minus(b,av)
        if n:
            for key,z in av.items():acc(w,key,z/(n*u)**power)
        for key,z in nv.items():acc(w,key,z/(n*u+kap)**power)
    return w
def original_check(u,kap):
    v=[embed(p) for p in ps]
    assert all(dot(a,b)==int(i==j) for i,a in enumerate(v) for j,b in enumerate(v))
    ts=[ohop(x) for x in v];rs=[oR(x,u,kap) for x in ts]
    ww=[ohop(x) for x in rs];rr=[oR(x,u,kap) for x in ww]
    mat=lambda xs,ys:s.Matrix(len(xs),len(ys),lambda i,j:sym(dot(xs[i],ys[j])))
    a,b,c=mat(ts,rs),mat(rs,rs),mat(ww,rr)
    subs={U:sym(u),k:sym(kap)}
    assert a==M2.subs(subs) and b==B2.subs(subs) and c==M4.subs(subs)
    h=-c+(a*b+b*a)/2
    assert h==H4.subs(subs)
    return {"U":str(u),"kappa":str(kap),"second_order_m2":str(a[1,1]),
            "fourth_diagonal":str(h[1,1]),"fourth_transfer":str(h[5,1]),
            "original_h_matrix_entries_each":100}

def require(x,label):
    if not x:raise AssertionError(label)

def pair_transport():
    """Pair-label transport, not a full many-body invariant band."""
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bridge-003"))
    from geometry_base import regular,graph
    from twisted_certificate import V4,comp,inv,projectivity
    S4=list(permutations(range(4)));reps=[];lookup={}
    for p in S4:
        if p not in lookup:
            i=len(reps);reps.append(p)
            for h,g in enumerate(V4):lookup[comp(g,p)]=i,h
    pairs=list(combinations(range(6),2));pi={p:i for i,p in enumerate(pairs)}
    chars=(1,2,3);eye=tuple((c,1) for c in chars)
    def compose(m,n):
        return tuple((m[t-1][0],sg*m[t-1][1]) for t,sg in n)
    def invert(m):
        return tuple(next((i+1,sg) for i,(j,sg) in enumerate(m) if j==c) for c in chars)
    def step(p,ij):
        i,j=pairs[ij];a,ka=lookup[comp(p,reps[i])];b,kb=lookup[comp(p,reps[j])]
        A=[V4.index(comp(comp(p,g),inv(p))) for g in V4]
        out=[]
        for c in chars:
            e=next(d for d in chars if all((d&A[h]).bit_count()%2==(c&h).bit_count()%2 for h in range(4)))
            out.append((e,(-1)**((e&(ka^kb)).bit_count()%2)))
        return pi[tuple(sorted((a,b)))],tuple(out)
    for p,q in product(S4,repeat=2):
        for ij in range(15):
            j,n=step(q,ij);l,m=step(p,j)
            require((l,compose(m,n))==step(comp(p,q),ij),"pair action composition")
    tets=regular();adj,_,_=graph(tets)
    A=[{} for _ in range(15*len(tets))]
    for x,nb in enumerate(adj):
        for y in sorted(nb):
            p=projectivity(tets[x],tets[y])
            for ij in range(15):
                j,m=step(p,ij);A[15*x+ij][15*y+j]=m
    require(all(len(nb)==4 for nb in A),"pair-cover degree")
    require(all(A[v][u]==invert(m) for u,nb in enumerate(A) for v,m in nb.items()),"reverse monomial")
    seen=set();result=[]
    for root in range(len(A)):
        if root in seen:continue
        order=[root];parent={root:root};T={root:eye};seen.add(root)
        for u in order:
            for v,m in sorted(A[u].items()):
                if v not in seen:
                    seen.add(v);order.append(v);parent[v]=u;T[v]=compose(m,T[u])
        cycles=0;hol=set()
        for u in order:
            for v,m in sorted(A[u].items()):
                if u>=v or parent[u]==v or parent[v]==u:continue
                cycles+=1;hol.add(compose(invert(T[v]),compose(m,T[u])))
        require(len(hol) in (1,2) and eye in hol,"color loop image")
        require(all(all(sg==1 for _,sg in m) for m in hol),"unsigned based loop image")
        if len(hol)==2:
            q=next(m for m in hol if m!=eye)
            require(compose(q,q)==eye and sum(i==c for c,(i,sg) in zip(chars,q))==1,"transposition")
        require(cycles==len(order)+1,"cycle count")
        result.append({"root_pair":list(pairs[root%15]),"nodes":len(order),
                       "edges":2*len(order),"fundamental_cycles":cycles,
                       "holonomy_order":len(hol),"holonomy":sorted(hol),
                       "parallel_color_unitary_commutant_dimension":9 if len(hol)==1 else 5,
                       "parallel_color_traceless_lie_dimension":8 if len(hol)==1 else 4})
    require(sorted(x["nodes"] for x in result)==[1800,1800,1800,3600],"four pair-cover components")
    require(sum(x["fundamental_cycles"] for x in result)==9004,"full pair cycles")
    return {"group_pair_products_checked":24*24*15,"nodes":len(A),"edges":sum(map(len,A))//2,
            "components":result,"fundamental_cycles":9004,
            "scope":"signed multiplicity coefficient transport; not the full fourth-order Hamiltonian or an isolated spectral band"}

def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",type=Path);args=parser.parse_args()
    require(car_check()==64,"CAR")
    require(all(dot(a,b)==int(i==j) for i,a in enumerate(ps) for j,b in enumerate(ps)),"atomic basis orthonormal")
    require(all(avg(p,0)==p and avg(p,1)==p for p in ps),"local Gauss neutrality")
    # count atomic invariants from the 64 spin position states:
    # local independent V4 actions; one gauge-invariant orbit sum per orbit.
    seen=set(); count=0
    for i,j in product(range(8),repeat=2):
        if (i,i,j,j) in seen:continue
        count+=1
        for g,h in product(range(4),repeat=2):
            seen.add(shift(shift((i,i,j,j),g,0),h,1))
    require(count==10,"complete atomic space dimension")
    require(M2==M2.T and B2==B2.T and M4==M4.T and H4==H4.T,"Hermitian")
    alpha=(4*U+k)/(U*(U+k))
    beta=1/U**2+3/(U+k)**2
    d=(-32*U**4-32*U**3*k-14*U**2*k**2+6*U*k**3+3*k**4)/(2*U**2*k*(U+k)**3*(2*U+k))
    t=-(4*U+k)*(4*U**2+7*U*k+2*k**2)/(U**2*k*(U+k)**2*(2*U+k))
    color=[1,2,3,5,6,7]; other=[0,4,8,9]
    for i,j in product(color,repeat=2):
        require(s.simplify(M2[i,j]-alpha*int(i==j))==0,"color H2")
        require(s.simplify(B2[i,j]-beta*int(i==j))==0,"color B2")
        expected=d if i==j else t if abs(i-j)==4 else 0
        require(s.simplify(H4[i,j]-expected)==0,"color H4")
    require(all(H4[i,j]==M2[i,j]==B2[i,j]==0 for i,j in product(other,color)),"no cross-character leakage")
    # Independent endpoint matrix-unit commutator and diagonal symmetry.
    Qx=s.zeros(10);Qx[1,2]=1
    Qy=s.zeros(10);Qy[5,6]=1
    comm=lambda a,b:a*b-b*a
    require(comm(M2,Qx)==s.zeros(10),"second order local commutant")
    require(s.simplify(comm(H4,Qx)[5,2]-t)==0,"local generator witness")
    require(comm(H4,Qx+Qy).applyfunc(s.simplify)==s.zeros(10),"joint transported matrix unit")
    # All 81 matrix-unit products commute with total H4 on the six state block.
    for i,j in product(range(1,4),repeat=2):
        q=s.zeros(10);q[i,j]=q[i+4,j+4]=1
        require(comm(H4,q).applyfunc(s.simplify)==s.zeros(10),"diagonal M3")
    # Direct raw channel coefficients of C=P T R T R T R T P for x->y;
    # independent of symbolic simplification; use rational Gram weights.
    channels={}
    for (b,z),(c,w) in product(W[5].items(),W[1].items()):
        for l in z.keys()&w.keys():
            q=dot(z[l],w[l])
            if q:channels[str((b[1],l[0],l[1],c[1]))]=str(q)
    values=[original_check(F(1),F(1)),original_check(F(2),F(3)),original_check(F(3,2),F(2,3))]
    out={"checkpoint":"TFT-GAUGE-002","arithmetic":"exact rational CAR and symbolic U,kappa",
         "one_orbit_CAR_basis_checked":64,"gauge_fixed_ambient_dimension":4096,
         "physical_dimension":1024,"atomic_dimension":count,"original_link_ambient_dimension":16384,
         "second_order":str(s.factor(-alpha)),"folded_norm_coefficient":str(s.factor(beta)),
         "fourth_diagonal":str(s.factor(d)),"fourth_transfer":str(s.factor(t)),
         "transfer_channel_weights_(first_e,middle_defects,middle_e,last_e)":channels,
         "local_commutator_witness":str(s.factor(t)),"color_block_dimension":6,
         "diagonal_M3_commutes_fourth_order":True,"original_link_checks":values,"pair_transport":pair_transport(),
         "U_equals_kappa_equals_one":{"E2_coefficient":str(-alpha.subs({U:1,k:1})),
            "E4_bonding":str((d+t).subs({U:1,k:1})),"E4_antibonding":str((d-t).subs({U:1,k:1})),
            "splitting_coefficient":str((-2*t).subs({U:1,k:1}))}}
    st=json.dumps(out,indent=2,sort_keys=True)+"\n"
    if args.check:
        require(args.check.read_text()==st,"deterministic comparison")
        print("PASS: TFT-GAUGE-002")
    else:print(st,end="")
if __name__=="__main__":main()
