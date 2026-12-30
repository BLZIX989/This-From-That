"""Reconstruct archived projectivity-twisted residual V4 model on 1-16 blocks.
Exact integer/group arithmetic and rational thermal tests. No continuum limit.
"""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction as F
from math import log10, log2
from pathlib import Path
import json
from geometry_base import regular, chain, graph, cycle_counts, normalized_atomic_bounds

I=(0,1,2,3)
V4=(I,(1,0,3,2),(2,3,0,1),(3,2,1,0))
def comp(p,q):return tuple(p[q[i]] for i in range(4))
def inv(p):return tuple(p.index(i) for i in range(4))
def action(p):return tuple(V4.index(comp(comp(p,g),inv(p))) for g in V4)
def ip(a,b):return (a&b).bit_count()%2
def dual(A,l):return ip(A[1],l)|(ip(A[2],l)<<1)
def projectivity(a,b):return tuple(b.index(v) if v in b else next(i for i,w in enumerate(b) if w not in a) for v in a)
def get_automorphisms(tets,adj):
    return {(x,y):action(projectivity(tets[x],tets[y])) for x,nb in enumerate(adj) for y in nb}

def flux(cyc,A,l0):
    """Backward character transport on directed loop; convert to edge x<y basis."""
    charge={v:0 for v in cyc}; labels={}
    l=l0
    for x,y in reversed(list(zip(cyc,cyc[1:]+cyc[:1]))):
        assert l!=0
        charge[y]^=l; charge[x]^=dual(A[x,y],l)
        labels[min(x,y),max(x,y)]=l if x<y else dual(A[x,y],l)
        l=dual(A[x,y],l)
    return charge,labels

def confirm_flux(labels,A):
    charges=Counter()
    for (x,y),l in labels.items():charges[y]^=l;charges[x]^=dual(A[x,y],l)
    return {x:l for x,l in charges.items() if l}

def check_graph(tets):
    adj,inc,primal=graph(tets)
    N=len(adj);E=sum(map(len,adj))//2
    A=get_automorphisms(tets,adj)
    # Every tree-parallel section is determined by its value at root. Test all 3
    # nonzero possibilities to certify ker delta = 0, without dense elimination.
    parent=[-1]*N;parent[0]=0;order=[0]
    for x in order:
        for y in sorted(adj[x]):
            if parent[y]<0:parent[y]=x;order.append(y)
    assert len(order)==N
    null=[]
    for g0 in range(4):
        s=[0]*N;s[0]=g0
        for y in order[1:]:s[y]=A[parent[y],y][s[parent[y]]]
        if all(s[y]==A[x,y][s[x]] for x in range(N) for y in adj[x] if x<y):null.append(g0)
    assert null==[0]
    c,cycles=cycle_counts(adj)
    assert not(c[3] or c[4]) and c[5]>0
    coverage=[Counter() for _ in range(N)]; neutral=[]; witnesses={}
    for cyc in cycles:
        for j in range(5):
            loop=cyc[j:]+cyc[:j]
            root=loop[0]
            images=Counter(); nc=0
            for l in (1,2,3):
                ch,labels=flux(loop,A,l)
                assert all(not v for x,v in ch.items() if x!=root)
                mu=ch[root]
                assert confirm_flux(labels,A)==({root:mu} if mu else {})
                if mu:
                    images[mu]+=1; witnesses.setdefault((root,mu),labels)
                else:
                    nc+=1
                    if j==0:neutral.append(labels)
            assert nc==1 and sorted(images.values())==[2] # transposition holonomy
            coverage[root].update(images.keys())
    assert len(neutral)==len(cycles)
    # selected two-cycle probe: exact twisted neutral flux at two disjoint cycles
    i=next(i for i,c in enumerate(cycles) if not set(c)&set(cycles[0]))
    assert not set(neutral[0])&set(neutral[i])
    assert not confirm_flux(neutral[0]|neutral[i],A)
    nmin=min(min(c[l] for l in (1,2,3)) for c in coverage)
    # Missing length-five singleton charges after repeated seams. A one-edge
    # transport of a neighboring pentagon charge is a length-six witness.
    charge_costs=Counter(); exceptions=[]
    for x in range(N):
        for mu in (1,2,3):
            if coverage[x][mu]:
                charge_costs[5]+=1;continue
            found=False
            for y in sorted(adj[x]):
                for l in (1,2,3):
                    if dual(A[x,y],l)!=mu or (y,l) not in witnesses:continue
                    gl=(min(x,y),max(x,y))
                    fl=dict(witnesses[y,l])
                    fl[gl]=fl.get(gl,0)^(l if x<y else dual(A[x,y],l))
                    fl={e:v for e,v in fl.items() if v}
                    assert confirm_flux(fl,A)=={x:mu}
                    if len(fl)==6:
                        charge_costs[6]+=1;exceptions.append([x,mu,y]);found=True;break
                if found:break
            assert found, (x,mu)
    h=Counter(tuple(sorted(v[l] for l in (1,2,3))) for v in coverage)
    # local charge-neutral ground multiplicity on 24 singly occupied doublets
    d0=(2**24+3*2**12)//4; dchi=(2**24-2**12)//4
    d1=24*2**23//4
    assert d0==4197376 and dchi==4193280 and d1==50331648
    b=F(9,10)**12/4096;z=F(1,10);q=(1-z)/(1+3*z)
    return dict(sites=N,links=E,primal_vertices=primal,primal_incidence=dict(inc),
        twisted_rank=2*N,gauss_nullity=0,physical_neutral_bits=2*E-2*N,
        neutral_dimension=f"4^{E-N}",neutral_log10=(E-N)*log10(4),
        pentagons=c[5],neutral_first_excited_multiplicity=len(neutral),
        singleton_charge_cost_hist=dict(charge_costs),singleton_charge_cost_range=[min(charge_costs),max(charge_costs)],
        exceptional_singletons=exceptions,neutral_electric_gap_over_kappa=5,
        rooted_cycle_charge_hist={str(k):v for k,v in sorted(h.items())},
        min_rooted_cycles_per_charge=nmin,local_singly_occupied_trivial_dim=d0,
        local_singly_occupied_nontrivial_dim=dchi,local_one_doublon_trivial_dim=d1,
        fermionic_modes=48*N,half_filled_particle_number=24*N,
        ground_band_dimension=f"{d0}^{N}",ground_band_log10=N*log10(d0),
        full_grand_canonical_dim=f"2^{48*N+2*(E-N)}",
        half_filled_gap="min(U,kappa)",selected_addition_modes_trivial=6*N,
        selected_addition_modes_charged=18*N,
        selected_addition_mode_counts_by_flux_cost={str(k):6*v for k,v in charge_costs.items()},
        addition_band_dimension=f"{N}*{d1}*{d0}^{N-1}",
        probe_pentagons=[cycles[0],cycles[i]],
        atomic_log_S_bounds=normalized_atomic_bounds(N,E,b,q))

def small_checks():
    # exact Fourier check on a five-cycle with one nontrivial holonomy.
    # delta g directed x->y equals g_y + A g_x. A transposes 1,2.
    J=(0,2,1,3); As=[I]*4+[J]
    z=F(1,10); b=F(9,10)**12/4096;r=(1-b)/(1+3*b);q=(1-z)/(1+3*z)
    edge=F(0);spin=F(0);neutral=Counter()
    for lab in product(range(4),repeat=5):
        ch=[lab[(x-1)%5]^dual(As[x],lab[x]) for x in range(5)]
        k=sum(x!=0 for x in lab)
        edge+=z**k*r**sum(x!=0 for x in ch)
        if not any(ch):neutral[k]+=1
        spin+=b**k*q**sum(lab[(x+1)%5]!=As[x][lab[x]] for x in range(5))
    assert edge==((1+3*r)/4)**5*(1+3*z)**5*spin
    assert neutral=={0:1,5:1}
    # normalized response for exact witness
    m=lambda n:(F(1,5)**n+F(1,10)**n)/2
    v=m(1)*m(5)/m(3)**2-1
    a=m(3)/m(1); weights=[F(2,3),F(1,3)]; X=[F(1,25)/a,F(1,100)/a]
    Q=lambda t:1/sum(w/(1+t*x) for w,x in zip(weights,X))
    D=Q(1)-(Q(0)+Q(2))/2
    assert (v,D,D/2)==(F(2,9),F(2,35),F(1,35))
    print("Twisted Fourier, neutral five-cycle enumeration and spectral probe verified.")

def main():
    small_checks();base=regular();rows=[]
    for k in (1,2,4,8,16):
        row=check_graph(chain(base,k));row["blocks"]=k
        assert row["sites"]==598*k+2
        assert row["pentagons"]==708*k+12
        rows.append(row)
        print(json.dumps(row),flush=True)
    Path(__file__).with_name("twisted_results.json").write_text(json.dumps(rows,indent=2)+"\n")
if __name__=="__main__":main()
