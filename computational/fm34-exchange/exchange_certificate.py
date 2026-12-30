"""Exact FM.34 local exchange and finite lifted-graph construction.
Requires numpy/scipy for integer sparse matrices; optional numerical spectra separate.
No use of a continuum limit or fitted coupling. All assertions here are exact.
"""
from collections import Counter, defaultdict
from itertools import product, permutations
from pathlib import Path
from fractions import Fraction
from math import prod
import json
import numpy as np
from scipy.sparse import coo_matrix, identity
from geometry_base import regular, chain, graph, cycle_counts
from twisted_certificate import V4, comp, inv, projectivity, I

HERE=Path(__file__).parent
S4=list(permutations(range(4)))

def annih(b,j):
    if not b>>j&1:return None
    return b^(1<<j),(-1)**((b&((1<<j)-1)).bit_count())
def create(b,j):
    if b>>j&1:return None
    return b|(1<<j),(-1)**((b&((1<<j)-1)).bit_count())

def local_fock():
    # One four-flag orbit at each endpoint, 8 flags total; 16 fermion modes.
    # h translations of flags are XOR. For each h construct the hopping
    # map B_h from the 256 singly occupied spin states to exact Fock bitsets.
    entries=[[] for _ in range(4)]
    targets=set()
    for s in range(256):
        b=sum(1<<(2*i+((s>>i)&1)) for i in range(8))
        for h in range(4):
            for f in range(4):
                g=4+(f^h)
                for spin in (0,1):
                    for src,dest in ((2*f+spin,2*g+spin),(2*g+spin,2*f+spin)):
                        t=annih(b,src)
                        if t is None:continue
                        v=create(t[0],dest)
                        if v is None:continue
                        targets.add(v[0]); entries[h].append((v[0],s,t[1]*v[1]))
    index={b:i for i,b in enumerate(sorted(targets))}
    Bs=[]
    for ent in entries:
        rows,cols,vals=zip(*[(index[b],s,sign) for b,s,sign in ent])
        Bs.append(coo_matrix((np.array(vals,dtype=np.int64),(rows,cols)),shape=(len(index),256)).tocsr())
    # C=sum(I-Swap)=2 sum singlet projectors in the full 4x4 flag bond.
    rows=[];cols=[];vals=[]
    for s in range(256):
        for i in range(4):
            for j in range(4,8):
                if ((s>>i)^(s>>j))&1:
                    rows.extend((s,s^(1<<i)^(1<<j)));cols.extend((s,s));vals.extend((1,-1))
    C=coo_matrix((np.array(vals,dtype=np.int64),(rows,cols)),shape=(256,256)).tocsr()
    def zero(m):
        m=m.tocsr();m.eliminate_zeros();return m.nnz==0
    for i,j in product(range(4),repeat=2):
        if i!=j:assert zero(Bs[i].T@Bs[j])
    assert zero(sum((B.T@B for B in Bs),start=0)-2*C)
    Cs=[sum(((-1)**((l&h).bit_count()%2)*Bs[h] for h in range(4)),start=0) for l in range(4)]
    for M in Cs:assert zero(M.T@M-2*C)
    # Exact integer spectrum of C from eigenspace polynomial projectors.
    # E/J=-C/2. For C's nine distinct roots verify polynomial annihilation
    # and trace of each unnormalized projector exactly with int64.
    hist=Counter()
    mult={0:2,1:3,2:1}
    for j,k in product(range(3),repeat=2):
        for F in range(abs(j-k),j+k+1):
            energy=(F*(F+1)-j*(j+1)-k*(k+1))//2-4
            hist[energy]+=mult[j]*mult[k]*(2*F+1)
    roots=sorted(-2*e for e in hist)
    assert 256*52**9<2**63 # conservative row-sum bound, so int64 exact
    eye=identity(256,dtype=np.int64,format='csr')
    for root in roots:
        Q=eye
        for r in roots:
            if r!=root:Q=Q@(C-r*eye)
        denom=prod(root-r for r in roots if r!=root)
        assert zero((C-root*eye)@Q)
        assert int(Q.diagonal().sum())==denom*hist[-root//2]
    # Four-spin orbit decomposition: verify character multiplicity by
    # simultaneous spin-Sz weights and V4 traces on the 16-state basis.
    # weight character dims for each magnetization m (integer).
    W={}
    for m in range(-2,3):
        for chi in range(4):
            trace=0
            for g in range(4):
                nfix=0
                for b in range(16):
                    if b.bit_count()!=m+2:continue
                    bg=sum(((b>>i)&1)<<(i^g) for i in range(4))
                    nfix+=int(bg==b)
                trace+=(-1)**((g&chi).bit_count()%2)*nfix
            assert trace%4==0
            W[m,chi]=trace//4
    orbitrep={(j,c):W[j,c]-W.get((j+1,c),0) for j in range(3) for c in range(4)}
    assert orbitrep=={(j,c): (2 if j==0 and c==0 else 1 if (j==2 and c==0) or (j==1 and c>0) else 0) for j,c in orbitrep}
    return hist,orbitrep,len(index)

def spectral_polynomial(orbitrep,nsite):
    reps=[(j,c,m) for (j,c),m in orbitrep.items() if m]
    out=Counter()
    if nsite==2:
        for (j,c,m),(k,d,n) in product(reps,repeat=2):
            for F in range(abs(j-k),j+k+1):
                e=(F*(F+1)-j*(j+1)-k*(k+1))//2-4
                out[e,c|(d<<2)]+=m*n*(2*F+1)
    else:
        for (j,c,m),(k,d,n),(l,f,p) in product(reps,repeat=3):
            for L in range(abs(j-l),j+l+1):
                for F in range(abs(L-k),L+k+1):
                    e=(F*(F+1)-L*(L+1)-k*(k+1))//2-8
                    out[e,c|(d<<2)|(f<<4)]+=m*n*p*(2*F+1)
    assert sum(out.values())==16**nsite
    # six matched orbits; character of each site must XOR to zero.
    v=Counter({(0,0):1})
    for _ in range(6):
        w=Counter()
        for (e,c),m in v.items():
            for (f,d),n in out.items():w[e+f,c^d]+=m*n
        v=w
    physical={e:m for (e,c),m in v.items() if c==0}
    assert sum(physical.values())==4197376**nsite
    return dict(sorted(physical.items()))

def orbit_labels():
    orb={}; reps=[]
    for f in S4:
        if f not in orb:
            i=len(reps);reps.append(f)
            for h in V4:orb[comp(h,f)]=i
    assert len(reps)==6 and len(orb)==24
    return orb,reps

def lift_graph(tets):
    base,_,_=graph(tets)
    N=len(base);orb,reps=orbit_labels()
    adj=[set() for _ in range(6*N)]; pmap={}
    for x in range(N):
        for y in base[x]:
            p=projectivity(tets[x],tets[y])
            perm=tuple(orb[comp(p,f)] for f in reps)
            assert sorted(perm)==list(range(6))
            pmap[x,y]=perm
            for i,j in enumerate(perm):adj[6*x+i].add(6*y+j)
    assert all(len(a)==4 for a in adj)
    assert all(u in adj[v] for u,nb in enumerate(adj) for v in nb)
    colors=[-1]*len(adj); colors[0]=0;queue=[0]
    for u in queue:
        for v in sorted(adj[u]):
            if colors[v]<0:colors[v]=1-colors[u];queue.append(v)
            else:assert colors[v]!=colors[u]
    assert len(queue)==6*N and colors.count(0)==colors.count(1)==3*N
    _,pentagons=cycle_counts(base)
    for cyc in pentagons:
        perm=tuple(range(6))
        for x,y in zip(cyc,cyc[1:]+cyc[:1]):perm=tuple(pmap[x,y][i] for i in perm)
        assert all(perm[i]!=i and perm[perm[i]]==i for i in range(6))
    # Each base pentagon lifts to three disjoint closed simple decagons.
    # The lifted graph may have additional shorter even cycles; no odd cycle.
    E=sum(map(len,adj))//2;assert E==12*N
    # certified lower bound by exact star spectrum: spin 2 at center and <=8 total neighbor spin.
    starmin=min((F*(F+1)-s*(s+1)-l*(l+1))//2-16 for s in range(3) for l in range(9) for F in range(abs(s-l),s+l+1))
    assert starmin==-34
    return adj,dict(sites=N,lift_sites=6*N,lift_links=E,bipartition=[colors.count(0),colors.count(1)],
        lifted_decagons_from_base_pentagons=3*len(pentagons),spin_half_carriers=24*N,
        second_order_ground_lower_over_J=-102*N,neel_upper_over_J=-96*N,
        one_flip_E_over_J_extrema=[-16,0])

def main():
    hist,rep,n=local_fock()
    p2=spectral_polynomial(rep,2);p3=spectral_polynomial(rep,3)
    assert list(p2.items())[:2]==[(-60,1),(-59,18)]
    assert list(p3.items())[0]==(-108,5**6) and list(p3.items())[1][0]==-106
    result=dict(local_Fock_intermediates=n,one_orbit_spectrum_over_J=dict(sorted(hist.items())),
                orbit_character_rep={f'{j},{c}':m for (j,c),m in rep.items()},
                projected_two_site_spectrum_over_J=p2,projected_three_site_path_spectrum_over_J=p3,
                example_J_U1_kappa1_a3over10=str(Fraction(3,10)**2/4*(1+Fraction(3,2))),graphs=[])
    print('Exact Fock exchange Gram matrices, one-orbit spectrum, character decomposition and projected spectra verified.',flush=True)
    print('two site first 3',list(p2.items())[:3],'three site first 3',list(p3.items())[:3],flush=True)
    base=regular()
    for k in (1,2,4,8,16):
        tets=chain(base,k);adj,r=lift_graph(tets);r["blocks"]=k
        if k>1:
            # A test function constant throughout each block, increasing by one
            # between blocks. Exact cut certificate and Rayleigh quotient.
            sizes=[599]+[598]*(k-2)+[599]
            labels=[i for i,n in enumerate(sizes) for _ in range(6*n)]
            seams=Counter((labels[x],labels[y]) for x,nb in enumerate(adj) for y in nb if x<y and labels[x]!=labels[y])
            assert seams==Counter({(i,i+1):24 for i in range(k-1)})
            f=[Fraction(2*i-k+1,2) for i in range(k)]
            assert sum(n*v for n,v in zip(sizes,f))==0
            rq=Fraction(24*(k-1),1)/(6*sum(n*v*v for n,v in zip(sizes,f)))
            r["one_flip_laplacian_gap_rayleigh_upper"]=str(rq)
            r["one_flip_laplacian_gap_rayleigh_upper_decimal"]=float(rq)
        result['graphs'].append(r)
        print(json.dumps(r),flush=True)
    (HERE/'exchange_results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
