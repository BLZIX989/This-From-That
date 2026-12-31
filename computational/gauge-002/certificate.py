#!/usr/bin/env python3
"""Exact atomic-band Feshbach coefficients on one original FM.17 link.
Two active flag-orbit pairs; the four remaining pairs are fully polarized spectators.
Choose local spin/flag frames to trivialize this one link only. Orthogonal
Fourier link basis, full signed CAR, no projection of intermediate matter states.
All arithmetic uses unbounded Python integers and fractions.
"""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import lcm
from itertools import product
from pathlib import Path
import json, argparse

# Two orbit pairs, eight flags each. Each has 7 up and 1 down electrons.
UP=sum(1<<(2*f) for f in range(16)); DOWN=UP<<1

def state(upholes,downs):
    return (UP ^ sum(1<<(2*f) for f in upholes)) | sum(1<<(2*f+1) for f in downs)
def ch(a,b): return (-1)**((a&b).bit_count()%2)
def energy(m,lam,U,K): return U*((m & (m>>1) & UP).bit_count())+K*bool(lam)
def move(m,a,b):
    if not(m>>a&1) or m>>b&1:return None
    mask=((1<<max(a,b))-1)^((1<<(min(a,b)+1))-1)
    return m^(1<<a)^(1<<b),(-1)**((m&mask).bit_count()%2)

@lru_cache(None)
def raw_steps(m):
    # For a fixed h in V4, each orbit's hopping maps f -> f xor h.
    steps=[]
    for r,h,f,spin in product(range(2),range(4),range(4),range(2)):
        x=2*(8*r+f)+spin;y=2*(8*r+4+(f^h))+spin
        p=move(m,x,y) or move(m,y,x)
        if p is not None:steps.append((p[0],h,p[1]))
    return steps

def T4(v):
    w=defaultdict(int)
    for (m,lam),z in v.items():
        for n,h,sg in raw_steps(m):
            for mu in range(4):w[n,mu]+=z*sg*ch(lam^mu,h)
    return {k:z for k,z in w.items() if z}

def Rscale(v,U,K,L,power=1):
    w={}
    for (m,lam),z in v.items():
        e=energy(m,lam,U,K)
        if e:w[m,lam]=z*(L//e)**power
    return w

def P(v,U,K):return {k:z for k,z in v.items() if not energy(*k,U,K)}
def dot(v,w):return sum(z*w.get(k,0) for k,z in v.items())
def norm(v):return dot(v,v)
def minus_scaled(v,w,c):
    a=defaultdict(int,v)
    for k,z in w.items():a[k]-=c*z
    return {k:z for k,z in a.items() if z}

def pair(char,side):
    # Input/target vectors unnormalized: four character signs in each orbit.
    v={}
    for f,g in product(range(4),repeat=2):
        d=(4*side+f,8+4*side+g)
        v[state(d,d),0]=ch(char,f)*ch(char,g)
    assert norm(v)==16
    return v

def perm_state(m,site,g):
    # Full fermionic sign of flag permutation, including intermediate holes/doublons.
    occ=[i for i in range(32) if m>>i&1]; dest=[]
    for i in occ:
        f,s=divmod(i,2);r,k=divmod(f,8);q,j=divmod(k,4)
        dest.append(2*(8*r+4*q+(j^g if q==site else j))+s)
    parity=sum(a>b for k,a in enumerate(dest) for b in dest[k+1:])%2
    return sum(1<<i for i in dest),(-1)**parity

def gauge_check(v):
    for x,g in product(range(2),range(1,4)):
        for (m,lam),z in v.items():
            n,sg=perm_state(m,x,g)
            assert v.get((n,lam),0)==sg*ch(lam,g)*z

def exact(U,K):
    # At most two doublons in the conserved down-number block.
    L=lcm(U,K,U+K,2*U,2*U+K)
    vs=[pair(c,0) for c in (1,2,3)];ws=[pair(c,1) for c in (1,2,3)]
    h2=[];h4=[];deriv=[];g3=[];gauges=0
    for a,v in enumerate(vs):
        gauge_check(v)
        b=T4(v);gauge_check(b)
        rb=Rscale(b,U,K,L)
        c=T4(rb);p2=P(c,U,K)
        cQ=Rscale(c,U,K,L)
        d=T4(cQ);p3=P(d,U,K);assert not p3 # bipartite bond parity
        e=T4(Rscale(d,U,K,L));p4=P(e,U,K)
        pE=P(T4(Rscale(b,U,K,L,power=2)),U,K)
        for w in (p2,p4,pE):gauge_check(w);gauges+=6
        h2.append(p2);h4.append(p4);deriv.append(pE)
    den2=16*L;den4=256*L**3;denE=16*L**2
    def mat(cols,bras,den):return [[str(-F(dot(w,z),16*den)) for z in cols] for w in bras]
    def leakage(cols,den):
        # Squared norm of (I-P_pair) coefficient applied to normalized v.
        return [str((F(norm(z),16)-sum(F(dot(w,z)**2,256) for w in vs))/den**2) for z in cols]
    D2=mat(h2,vs,den2);D4=mat(h4,vs,den4);DE=mat(deriv,vs,denE);transfer=mat(h4,ws,den4)
    J=F(1,4)*(F(1,U)+3*F(1,U+K))
    assert D2==[[str(-4*J) if i==j else '0' for j in range(3)] for i in range(3)]
    assert leakage(h2,den2)==['0']*3 and leakage(deriv,denE)==['0']*3
    assert all(dot(w,z)==0 for w,z in product(ws,h2))
    assert all(dot(w,z)==0 for w,z in product(ws,deriv))
    # Orthogonality of source and destination pair subspaces and stable CAR normalization.
    assert all(dot(v,w)==0 for v,w in product(vs,ws))
    assert all(dot(v,w)==16*(i==j) for i,v in enumerate(vs) for j,w in enumerate(vs))
    return dict(U=U,kappa=K,denominator_L=L,atomic_spin_dimension=64,kinematic_fourier_dimension=4*64**2,
                second_order=D2,fourth_order=D4,energy_derivative_coefficient=DE,
                fourth_order_pair_transfer=transfer,leakage_squared_f4=leakage(h4,den4),
                second_order_leakage_squared=leakage(h2,den2),energy_derivative_leakage_squared=leakage(deriv,denE),
                third_order_zero=True,gauss_invariance_tests=gauges,
                output_support_sizes=[len(z) for z in h4])

def symbolic_transfer():
    # Group paths by the first/last virtual electric occupation and intermediate
    # doublon/electric occupation. This enumerates rational-function weights
    # without choosing U or kappa. T4 = 4T, input/target norms = 4 each.
    def middle(v):
        b=T4(v)
        return [{k:z for k,z in T4({k:z for k,z in b.items() if bool(k[1])==bool(j)}).items()
                 if energy(*k,1,1)>0} for j in (0,1)]
    left=[middle(pair(c,0)) for c in (1,2,3)]
    right=[middle(pair(c,1)) for c in (1,2,3)]
    expect={(0,0,0,1):F(1,2),(0,0,2,1):F(1,2),
            (0,1,0,1):F(3,2),(0,1,2,0):F(1),(0,1,2,1):F(5,2),
            (1,0,0,1):F(3,2),(1,0,2,0):F(1),(1,0,2,1):F(5,2),
            (1,1,0,1):F(9,2),(1,1,2,0):F(2),(1,1,2,1):F(13,2)}
    for a,b in product(range(3),repeat=2):
        m=defaultdict(int)
        for i,j in product(range(2),repeat=2):
            for (f,l),z in left[b][i].items():
                d=(f&(f>>1)&UP).bit_count()
                m[i,j,d,int(bool(l))]+=z*right[a][j].get((f,l),0)
        weights={k:F(z,4096) for k,z in m.items() if z}
        assert weights==(expect if a==b else {})
    return [dict(first_electric=i,last_electric=j,middle_doublons=d,middle_electric=l,weight=str(z))
            for (i,j,d,l),z in sorted(expect.items())]

def gamma(U,K,weights):
    return sum(F(w['weight'])/((U+w['first_electric']*K)*(w['middle_doublons']*U+w['middle_electric']*K)*(U+w['last_electric']*K)) for w in weights)

def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    weights=symbolic_transfer()
    benches=[exact(u,k) for u,k in ((1,1),(2,1),(1,2))]
    for b in benches:
        U,K=b['U'],b['kappa'];g=gamma(U,K,weights);s=F(1,U);t=F(1,U+K)
        assert g==(s+3*t)**2/(2*K)+(s*s+10*s*t+13*t*t)/(2*(2*U+K))+(s*t+t*t)/U
        assert all(F(b['fourth_order_pair_transfer'][i][j])==(-g if i==j else 0) for i,j in product(range(3),repeat=2))
        assert all(F(n)==g*g for n in b['leakage_squared_f4'])
    r=dict(scope='one canonical FM.17 link in adapted frames; two active orbit pairs, four polarized spectator pairs; E=0 Feshbach coefficients; full graph transfer follows from separate support theorem',
           transfer_symbolic_weights=weights, offdiagonal_character_weights_zero=True,
           transfer_sign='strictly negative for all U,kappa>0',benchmarks=benches)
    data=json.dumps(r,indent=2,sort_keys=True)+'\n'
    if a.check:assert a.check.read_text()==data
    if a.output:a.output.write_text(data)
    print(data,end='')
if __name__=='__main__':main()
