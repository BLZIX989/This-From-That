#!/usr/bin/env python3
"""Exact Clifford/POVM sharpness and affine geometric row-bound certificate."""
from itertools import permutations,product
from fractions import Fraction as F
import sympy as s
import json
I=s.I;Id=s.eye(2);sx=s.Matrix([[0,1],[1,0]]);sy=s.Matrix([[0,-I],[I,0]]);sz=s.diag(1,-1)
G=[s.kronecker_product(sx,Id),s.kronecker_product(sy,Id),
   s.kronecker_product(sz,sx),s.kronecker_product(sz,sy)]
Id4=s.eye(4);zero=s.zeros(4)
for i,j in product(range(4),repeat=2):
    assert G[i].H==G[i] and G[i]*G[j]+G[j]*G[i]==(2*Id4 if i==j else zero)
# Exact sharpness: coordinate-axis eight-outcome POVM. The block map V
# is a genuine isometry; no CAL spectrum is asserted for this example.
V=s.Matrix.vstack(*[(Id4+sg*G[i])/4 for i,sg in product(range(4),(-1,1))])
assert V.H*V==Id4
P=(V*V.H).applyfunc(s.expand);assert (P*P-P).applyfunc(s.expand)==s.zeros(32) and s.expand(P.trace())==4
weights=[]
for i in range(4):
    X=s.diag(*[sg if j==i else 0 for j,sg in product(range(4),(-1,1)) for _ in range(4)])
    A=(V.H*X*V).applyfunc(s.expand)
    assert A==G[i]/4
    M0=s.expand((V.H*X*(s.eye(32)-P)*X*V).trace()/4)
    assert M0==s.Rational(3,16)
    weights.append(str(M0))
# Chord bound: consecutive-coordinate wall lattice D. All six tetrahedron
# permutations and all four vertex rows are enumerated exactly.
D=((1,-1,0,0),(0,1,-1,0),(0,0,1,-1))
sq=lambda a,b:sum((x-y)**2 for x,y in zip(a,b))
rows=[];max_pair=0
for perm in permutations(range(3)):
    vs=[(0,0,0,0)]
    for j in perm:vs.append(tuple(a+b for a,b in zip(vs[-1],D[j])))
    for v in vs:
        ds=[sq(v,w) for w in vs]; rows.append(sum(ds));max_pair=max(max_pair,max(ds))
assert max(rows)==8 and max_pair==4
# Internal terminal raw-centroid difference is opposite-vertex difference/(4m);
# exterior difference is opposite-vertex difference/(16m). Radial normalization
# multiplies distances by <=2 since every planar raw centre has l1 norm one.
internal=F(max(rows),4);exterior=F(4**2,64)
chord2=internal+exterior
M1agg=chord2/2;M1per=M1agg/4
M0per=F(3,16);gap=M1per/M0per
assert (chord2,M1agg,M1per,gap)==(F(9,4),F(9,8),F(9,32),F(3,2))
# Flat-spectrum countermodel K_epsilon=epsilon(I-P): exact same POVM mass,
# but gap and all positive-energy source residues collapse at epsilon ->0.
print(json.dumps({'clifford_pairs':16,'sharpness_povm_outcomes':8,'sharpness_ground_rank':4,
 'individual_positive_energy_mass':weights,'aggregate_mass':'3/4','geometry_vertex_rows':len(rows),
 'max_affine_vertex_pair_squared':max_pair,'max_affine_vertex_row_squared':max(rows),
 'degree_weighted_chord_squared_coefficient':str(chord2),'aggregate_first_moment_coefficient':str(M1agg),
 'unit_coordinate_first_moment_coefficient':str(M1per),'gap_upper_coefficient':str(gap),
 'countermodel':'epsilon*(I-P), same source weight at energy epsilon; not CAL.524'},indent=2,sort_keys=True))
