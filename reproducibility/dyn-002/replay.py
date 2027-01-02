#!/usr/bin/env python3
"""Exact projected FM.18 four-flag two-cell, half-filled identity-spin benchmark.
Derived from archived_projected_two_cell.py; no eigensolver or physical identification.
All sparse matrices integer; products certified by conservative max-row bounds.
"""
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
import json
import numpy as np
from scipy.sparse import coo_matrix,eye
def sparse(rows,cols,vals,n):
    z=coo_matrix((np.array(vals,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
    z.eliminate_zeros();return z
def clean(z):
    z=z.tocsr();z.eliminate_zeros();return z
def norm(z):
    return int(np.asarray(abs(z).sum(axis=1)).max(initial=0))
def mul(a,b):
    # Every integer partial sum is bounded by the product of abs-row bounds.
    assert norm(a)*norm(b)<2**62
    return clean(a@b)
def comm(a,b):
    assert 2*norm(a)*norm(b)<2**62
    return clean(mul(a,b)-mul(b,a))
def translate(b,g,cells):
    p=[i//8*8+2*((i%8//2)^g)+i%2 if i//8 in cells else i for i in range(16)]
    l=[p[i] for i in range(16) if b>>i&1]
    return sum(1<<i for i in l),(-1)**sum(l[i]>l[j] for i in range(len(l)) for j in range(i+1,len(l)))
def hop(b,i,j):
    if not (b>>j&1) or b>>i&1:return None
    sig=(-1)**((b&((1<<j)-1)).bit_count());b^=1<<j
    sig*=(-1)**((b&((1<<i)-1)).bit_count());return b|1<<i,sig
def build():
    bs=[sum(1<<i for i in c) for c in combinations(range(16),8)];ids={b:i for i,b in enumerate(bs)};n=len(bs)
    arrays=[([],[],[]) for _ in range(4)]
    def insert(k,i,j,v):
        a,b,c=arrays[k];a.append(i);b.append(j);c.append(v)
    for j,b in enumerate(bs):
        bad=sum(((b>>(2*f))&3) in (0,3) for f in range(8))
        insert(0,j,j,2*bad+4)
        for g in range(4):
            q,s=translate(b,g,(1,));insert(0,ids[q],j,-s)
            if bad==0:insert(3,ids[q],j,s)
            q,s=translate(b,g,(0,1));insert(2,ids[q],j,s)
        for i in range(8):
            for dest,src in [(i,i+8),(i+8,i)]:
                q=hop(b,dest,src)
                if q:insert(1,ids[q[0]],j,q[1])
    return [sparse(*x,n) for x in arrays]
def main():
    a,t,p,atomic=build();n=a.shape[0] # H0=A4/4, P=P4/4
    for x in (a,t,p):assert clean(x-x.T).nnz==0
    assert clean(mul(p,p)-4*p).nnz==0 and comm(a,p).nnz==0 and comm(t,p).nnz==0
    assert norm(t)<=8
    p0=mul(atomic,p)
    assert clean(p0-p0.T).nnz==0 and clean(mul(p0,p0)-16*p0).nnz==0 and mul(a,p0).nnz==0
    assert int(p0.diagonal().sum())%16==0
    rank0=int(p0.diagonal().sum())//16;assert rank0==49
    c=comm(a,t);aa=comm(a,c);bb=comm(t,c)
    # H0 and hopping shift commute with gauge P, and restriction norm is at most norm(C P).
    assert clean(c+c.T).nnz==0 and clean(aa-aa.T).nnz==0 and clean(bb-bb.T).nnz==0
    a_hop=F(3,10)
    bounds={
      'first':F(norm(mul(c,p)),16)*a_hop,               # [H0, aT]P
      'AA':F(norm(mul(aa,p)),64)*a_hop,                # [H0,[H0,aT]]P
      'BB':F(norm(mul(bb,p)),16)*a_hop*a_hop}           # [aT,[H0,aT]]P
    # For real symmetric or skew-symmetric matrices, max absolute row sum bounds 2-norm.
    first=bounds['first']/2;second=bounds['AA']/24+bounds['BB']/12
    out={'model':'archived residual V4 four-flag two-cell half-filled identity-spin benchmark; finite subset, not full FM.18',
         'U':'1','kappa':'1','a':str(a_hop),'kinematic_dimension':n,'physical_dimension':int(p.diagonal().sum())//4,
         'atomic_physical_ground_rank':rank0,'atomic_positive_gap_lower_bound':'1 (integer spectrum from commuting half-filled Hubbard and electric projectors)',
         'small_hopping_dressing_example':{'a':'1/32','v_upper':'1/4','band_separation_lower':'1/2','leakage_operator_norm_upper':'1/2'},
         'scaled_matrix_nnz':{'H0_times4':a.nnz,'T':t.nnz,'Pi_times4':p.nnz},
         'commutator_row_norm_bounds':bounds,'positive_shift':8*a_hop,
         'lie_trotter_coefficient':first,'strang_coefficient':second,
         'shifted_error_tau_one':{str(k):second/(k*k) for k in (4,8,16,32,64)},
         'arithmetic':'signed Fock permutations exact integer sparse; bounded products and row sums'}
    print(json.dumps(out,default=str,indent=2,sort_keys=True))
if __name__=='__main__':main()
