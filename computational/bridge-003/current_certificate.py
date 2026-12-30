"""Exact signed Fock certificate for FM.17 link current.
One orbit per endpoint, 4 flags each. All integer matrix equalities and
rational norms; no eigensolver. Full geometry uses the same local link maps.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json
import numpy as np
from scipy.sparse import coo_matrix
from exchange_certificate import annih,create

def hop(b,src,dst):
    q=annih(b,src)
    if q:
        t=create(q[0],dst)
        if t:return t[0],q[1]*t[1]
    return None

# Particle-hole unitary, eta=+1 for first four flags, -1 for second.
# Each even local factor maps empty -> doublon, doublon -> -empty,
# singly occupied -> -eta times itself. It is parity preserving.
def ph(b):
    c=b;sign=1
    for f in range(8):
        t=(b>>(2*f))&3
        if t==0:c^=3<<(2*f)
        elif t==3:c^=3<<(2*f);sign=-sign
        elif f<4:sign=-sign
    return c,sign

# Fock basis of eight singly occupied flags; spin down encoded by bit.
srcs=[sum(1<<(2*f+((s>>f)&1)) for f in range(8)) for s in range(256)]
ent={(h,d):[] for h in range(4) for d in (0,1)}
target=set()
for s,b in enumerate(srcs):
    assert ph(b)==(b,1)
    for h,d in ent:
        for f,sp in product(range(4),range(2)):
            i=2*f+sp;j=8+2*(f^h)+sp
            t=hop(b,i,j) if d==0 else hop(b,j,i)
            if t:ent[h,d].append((t[0],s,t[1]));target.add(t[0])
idx={b:i for i,b in enumerate(sorted(target))}
A={}
for key,vals in ent.items():
    r,c,v=zip(*[(idx[b],s,sg) for b,s,sg in vals])
    A[key]=coo_matrix((np.array(v,dtype=np.int64),(r,c)),shape=(len(target),256)).tocsr()
def zero(M):M=M.tocsr();M.eliminate_zeros();return M.nnz==0
for p,q in product(A,repeat=2):
    if p!=q:assert zero(A[p].T@A[q])
# Norm of each direction and Fourier character independent of reflection.
# Exact spin half exchange sum C = sum(I-Swap) across 16 flagged pairs.
rr=[];cc=[];vv=[]
for s in range(256):
    for i in range(4):
        for j in range(4,8):
            if ((s>>i)^(s>>j))&1:
                rr.extend((s,s^(1<<i)^(1<<j)));cc.extend((s,s));vv.extend((1,-1))
C=coo_matrix((np.array(vv,np.int64),(rr,cc)),shape=(256,256)).tocsr()
for d in (0,1):
    assert zero(sum((A[h,d].T@A[h,d] for h in range(4)),start=0)-C)
# Unnormalized spin-2 singlet, integer scale by 12 (LCM of Dicke binomial).
u=np.zeros(256,dtype=np.int64)
for s in range(256):
    n=(s&15).bit_count()
    if s.bit_count()==4:u[s]=((-1)**n)*12//comb(4,n)
assert int(u@u)==720
assert np.array_equal(C@u,20*u)
weights={}
for l in range(4):
    D=[sum(((-1)**((l&h).bit_count()%2)*A[h,d] for h in range(4)),start=0) for d in (0,1)]
    assert zero(D[0].T@D[0]-C) and zero(D[1].T@D[1]-C)
    assert zero(D[0].T@D[1])
    S=D[0]+D[1];K=D[0]-D[1]
    assert zero(S.T@S-K.T@K) and zero(S.T@K)
    # Fourier matrices contain a factor 1/4. Current has additional ±i.
    weight=F(int((K@u)@(K@u)),16*int(u@u))
    assert weight==F(5,2)
    weights[str(l)]=str(weight)
# Whole half-filled Fock space: independently check particle-hole reversal
# on each directed hopping and preservation of atomic occupation costs.
cases=0
for b in range(1<<16):
    if b.bit_count()!=8:continue
    c,sg=ph(b)
    def bad(x):return sum(((x>>(2*f))&3) in (0,3) for f in range(8))
    assert c.bit_count()==8 and bad(b)==bad(c)
    for h,f,sp in product(range(4),range(4),range(2)):
        i=2*f+sp;j=8+2*(f^h)+sp
        for i1,j1 in ((i,j),(j,i)):
            t=hop(b,i1,j1);r=hop(c,j1^1,i1^1)
            assert (t is None)==(r is None)
            if t:
                cb,st=ph(t[0]);assert r==(cb,t[1]*st*sg)
            cases+=1
# At U=kappa=1, one orbit: chi(0)/a^2 -> 25/2;
# coefficient of (hbar*omega)^2 / a^2 -> 55/8.
stat=2*(F(5,2)+3*F(5,2)/2)
dyn=2*(F(5,2)+3*F(5,2)/8)
assert (stat,dyn)==(F(25,2),F(55,8))
out=dict(virtual_target_count=len(target),fourier_current_weights=weights,
    particle_hole_directed_cases=cases,static_chi_over_a_squared_U1_k1=str(stat),
    dynamic_coeff_over_a_squared_U1_k1=str(dyn),
    full_two_cell_six_orbits_dynamic_coeff_over_a_squared_U1_k1=str(6*dyn))
Path(__file__).with_name('current_exact_results.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: exact directed Grams, signs, Fourier weights and full half-filled particle-hole transformation')
print(out)
