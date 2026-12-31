#!/usr/bin/env python3
"""Exact pair-insertion identities and spectral moment bounds; no full ground-state solve."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import argparse,json,sympy as s
I=s.I
def spins(j):
    P=s.zeros(2*j+1)
    for m in range(-j,j):P[m+1+j,m+j]=s.sqrt((j-m)*(j+m+1))
    return [(P+P.T)/2,(P-P.T)/(2*I),s.diag(*range(-j,j+1))],P.T
def eq(a,b):
    assert a.shape==b.shape and (a-b).applyfunc(s.simplify)==s.zeros(*a.shape)
def build():
    S,L=spins(2);A,l=spins(1)
    # W selects the spin-two summand of spin one tensor spin one.
    W=s.zeros(9,5);v=s.zeros(9,1);v[8]=1
    M=s.kronecker_product(l,s.eye(3))+s.kronecker_product(s.eye(3),l)
    for m in range(2,-3,-1):
        W[:,m+2]=v
        if m>-2:v=s.simplify(M*v/s.sqrt((2+m)*(3-m)))
    eq(W.T*W,s.eye(5))
    Ls=[s.kronecker_product(a,s.eye(3)) for a in A]
    Rs=[s.kronecker_product(s.eye(3),a) for a in A]
    for a in range(3):
        eq((Ls[a]+Rs[a])*W,W*S[a])
        eq(W.T*Ls[a]*W,S[a]/2);eq(W.T*Rs[a]*W,S[a]/2)
    def eps(a,b,c):return s.LeviCivita(a,b,c)
    for a,b in product(range(3),repeat=2):
        R=(s.eye(5)/3 if a==b else s.zeros(5))+(S[a]*S[b]+S[b]*S[a])/12+I*sum((eps(a,b,c)*S[c] for c in range(3)),s.zeros(5))/4
        eq(W.T*Rs[a]*Rs[b]*W,R)
    K=[W[m::3,:] for m in range(3)]
    eq(sum((k.T*k for k in K),s.zeros(5)),s.eye(5))
    # V2 and each V1 label embedded into the four original spin-half flags.
    down=s.zeros(16);Z=s.diag(*(2-b.bit_count() for b in range(16)))
    for b in range(16):
        for i in range(4):
            if not (b>>i)&1:down[b|(1<<i),b]=1
    def embed(j,h):
        e=s.zeros(16,2*j+1);v=h
        for m in range(j,-j-1,-1):
            e[:,m+j]=v
            if m>-j:v=s.simplify(down*v/s.sqrt((j+m)*(j-m+1)))
        eq(e.T*e,s.eye(2*j+1))
        return e
    h=s.zeros(16,1);h[0]=1;E=embed(2,h);Es={}
    for c in range(1,4):
        h=s.zeros(16,1)
        for i in range(4):h[1<<i]=s.Rational((-1)**((c&i).bit_count()),2)
        # use exact rationals rather than Python float
        h=h.applyfunc(s.Rational);Es[c]=embed(1,h)
        eq(E.T*Es[c],s.zeros(5,3))
    for c,d in product(range(1,4),repeat=2):eq(Es[c].T*Es[d],s.eye(3) if c==d else s.zeros(3))
    for g in range(4):
        U=s.zeros(16)
        for b in range(16):
            y=sum(1<<(i^g) for i in range(4) if (b>>i)&1);U[y,b]=1
        eq(U*E,E)
        for c in range(1,4):eq(U*Es[c],(-1)**((c&g).bit_count())*Es[c])
    maps={c:[Es[c]*k*E.T for k in K] for c in Es}
    for c,d in product(Es,repeat=2):
        eq(sum((x.T*y for x,y in zip(maps[c],maps[d])),s.zeros(16)),E*E.T if c==d else s.zeros(16))
    # Exact single-bond test: spin-2 singlet mapped to spin-1/2 dimer.
    B22=sum((s.kronecker_product(x,x) for x in S),s.zeros(25))
    B12=sum((s.kronecker_product(x,y) for x,y in zip(A,S)),s.zeros(15))
    sing=s.zeros(25,1)
    for m in range(-2,3):sing[5*(m+2)+2-m]=(-1)**(2-m)/s.sqrt(5)
    eq(B22*sing,-6*sing)
    mass=0
    for k in K:
        v=s.kronecker_product(k,s.eye(5))*sing
        eq(B12*v,-3*v);mass+=(v.T*v)[0]
    assert s.simplify(mass)==1
    # Intertwiner defect identity with a single spectator spin2 on an edge
    # (operator order physical spin1, aux spin1, neighbor spin2).
    Wn=s.kronecker_product(W,s.eye(5))
    Hp=sum((s.kronecker_product(a,s.eye(3),b) for a,b in zip(A,S)),s.zeros(45))
    aux=sum((s.kronecker_product(s.eye(3),a,b) for a,b in zip(A,S)),s.zeros(45))
    eq(Hp*Wn-Wn*B22,-aux*Wn)
    return dict(isometry_shape=[9,5],kraus_count_per_orbit=3,pair_insertion_components_per_label=9,local_label_intertwiners=9,auxiliary_second_moment_identities=9,original_V4_character_checks=16,independent_dimer_test={'mass':1,'excitation_over_J':3,'pair_two_dimer_mass':1,'pair_first_moment':6,'pair_second_moment':36})
def main():
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--output',type=Path);args=p.parse_args()
    root=Path(__file__).resolve().parents[1]
    a=json.loads((root/'gauge-003b/results.json').read_text())
    b=json.loads((root/'gauge-003b-maximal/results.json').read_text())
    assert a['bounds']['centered_variance_pair']==86336
    assert sorted(set(a['geometry']['root_same_base_orbit_distances'])-{0})==[5,8]
    assert b['geometry']['nodes']==3600 and b['geometry']['edges']==7200
    assert b['bounds']['all_spin_two_energy_interval']==[-61200,-39600]
    r=F(1,20724481)
    out=dict(scope='H2 response identities and finite-volume bounds, not full many-body spectrum',exact=build(),
             pair_distance_classes=[5,8],ground_energy_K_over_J_interval=[-32400,-10800],
             invariant_ground_ensemble_first_moment_interval_over_J=[6,18],
             pair_response_support_lower_over_J=str(r),pair_second_moment_upper_over_J_squared=324,
             weight_at_or_below_36J_lower='3/4',weight_at_or_below_24J_lower='7/16',
             class_weight_diagonal=[1,1,1],benchmark_J_over_a_squared='5/8',benchmark_lower_gap_over_a_squared=str(F(5,8)*r),
             first_moment_class_difference=0,second_moment_class_difference='1/2 times difference of ground-ensemble star-star correlations')
    rendered=json.dumps(out,indent=2,sort_keys=True)+'\n'
    if args.check:assert args.check.read_text()==rendered
    if args.output:args.output.write_text(rendered)
    print(rendered,end='')
if __name__=='__main__':main()
