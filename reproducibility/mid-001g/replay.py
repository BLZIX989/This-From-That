#!/usr/bin/env python3
"""Exact integer trial-space illustration, not a CAL.524 eigensolve."""
import json
from fractions import Fraction

# A cycle of 64 sites, two real spin basis vectors per site. K is the
# cycle Laplacian tensor I_2, with Kramers conjugation (a,b)->(-b,a).
n = 64
vectors = []
for j in range(8):
    for spin in range(2):
        vectors.append({(8*j+k,spin): c for k,c in enumerate((1,2,1),1)})
def dot(a,b):
    return sum(c*b.get(i,0) for i,c in a.items())
def apply(v):
    return {(i,s):2*v.get((i,s),0)-v.get(((i-1)%n,s),0)-v.get(((i+1)%n,s),0)
            for i in range(n) for s in range(2)}
def theta(v):
    return {(i,1-s):(-1 if s else 1)*c for (i,s),c in v.items()}
for i,u in enumerate(vectors):
    assert theta(theta(u)) == {k:-v for k,v in u.items()}
    for j,v in enumerate(vectors):
        assert dot(u,v) == (6 if i==j else 0)
        assert dot(u,apply(v)) == (4 if i==j else 0)
print(json.dumps({'scope':'synthetic exact trial-space illustration only',
                  'trial_dimension':len(vectors),'gram_diagonal':6,
                  'energy_diagonal':4,'rayleigh':str(Fraction(4,6)),
                  'exact_pair_checks':len(vectors)**2},indent=2))
