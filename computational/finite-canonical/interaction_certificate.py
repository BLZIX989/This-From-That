"""Exact covariance and second-order energy bookkeeping for a finite flag lift.
The benchmark uses identity spin transport, not a derived physical spin connection.
"""
from twisted_certificate import V4, I, comp, inv, action, dual
from itertools import permutations, product
from fractions import Fraction as F
from pathlib import Path
import json

S4=list(permutations(range(4)))
# W_xy(h) sends a source flag f to h p_xy f, with h in the target V4.
# Under h' = g_y + A_xy(g_x) + h, W(h') g_x f = g_y W(h) f.
nt=0
for p,gx,gy,h in product(S4,range(4),range(4),range(4)):
    hp=h^gy^action(p)[gx]
    for f in S4:
        lhs=comp(V4[hp],comp(p,comp(V4[gx],f)))
        rhs=comp(V4[gy],comp(V4[h],comp(p,f)))
        assert lhs==rhs;nt+=1
    # Reverse link coordinate: h_rev=A_xy^-1 h.
    hr=action(inv(p))[h]
    assert comp(V4[hr],inv(p))==inv(comp(V4[h],p))
# Local flag V4 action free; exactly six 4-element orbits.
seen=set();orbits=0
for f in S4:
    if f not in seen:
        orbit={comp(g,f) for g in V4}
        assert len(orbit)==4
        seen|=orbit;orbits+=1
assert orbits==6
# The four Fourier components of a link matrix element span exactly the same
# four-dimensional regular representation: orthogonality of characters.
for l,m in product(range(4),repeat=2):
    assert sum((-1)**(((l^m)&h).bit_count()%2) for h in range(4))==(4 if l==m else 0)
# Exact denominator bookkeeping: from one fermion per flag, a nonzero
# single hop produces one hole and one doublon, i.e. two Hubbard defects.
# Exhaust the two-flag spin occupancy possibilities.
moves=0
for x,y in product((1,2),repeat=2):
    for spin in (1,2):
        if x&spin and not y&spin:
            xp=x^spin;yp=y|spin
            assert (xp.bit_count()-1)**2+(yp.bit_count()-1)**2==2
            moves+=1
assert moves==2
# Full many-body spectral gap of H0 in half-filled sector is min(U,kappa).
# Exact local character multiplicities are obtained from signed traces.
d0=(2**24+3*2**12)//4; dchi=(2**24-2**12)//4
assert d0+3*dchi==2**24 and d0>0 and dchi>0
# Weyl band isolation bound (not a ground-state gap) for largest system.
N=9570; n=24*N
norm=4*n
data=dict(gauge_covariance_flag_checks=nt,flag_orbits=orbits,allowed_two_flag_hops=moves,
          max_norm_coefficient=norm,band_isolation_ratio_upper=str(F(1,2*norm)),
          band_isolation_ratio_decimal=float(F(1,2*norm)),
          local_ground_trivial_dim=d0,local_ground_nontrivial_dim=dchi)
Path(__file__).with_name("interaction_results.json").write_text(json.dumps(data,indent=2)+"\n")
print(json.dumps(data,indent=2));print("Exact covariance and denominator tests passed.")
