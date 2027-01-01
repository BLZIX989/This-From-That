#!/usr/bin/env python3
"""Exact 2-site/1-link local algebra in the unreduced gauge representation.
X contains four matched spin exchanges. E4=4 times the electric projector
complement (rho not included). Probe operators are integer multiples.
"""
import numpy as np
from scipy.sparse import coo_matrix,diags,eye

def local():
    n=4*2**8; rows=[([],[],[]) for _ in range(3)]
    def put(k,i,j,a):
        r,c,v=rows[k];r.append(i);c.append(j);v.append(a)
    def idx(b,g):return 4*b+g
    vector=[]
    for b in range(256):
        for g in range(4):
            j=idx(b,g)
            vector.append(2-((b&15).bit_count()))
            for f in range(4):
                a=f;z=4+(f^g)
                if ((b>>a)^(b>>z))&1:
                    put(0,j,j,-2);put(0,idx(b^(1<<a)^(1<<z),g),j,2)
            put(1,j,j,4)
            for h in range(4):put(1,idx(b,g^h),j,-1)
            for a in range(4):
                for z in range(4,8):
                    same=1-2*(((b>>a)^(b>>z))&1)
                    put(2,j,j,same)
                    if same==-1:put(2,idx(b^(1<<a)^(1<<z),g),j,2)
    X,E4,S4=[coo_matrix((np.asarray(v,dtype=np.int64),(r,c)),shape=(n,n)).tocsr()
                 for r,c,v in rows]
    return X,E4,S4,diags(vector,dtype=np.int64,format="csr")

def gauge_perm(left,right):
    return np.array([4*sum(((b>>(4*x+f))&1)<<(4*x+(f^(left if x==0 else right)))
           for x in range(2) for f in range(4))+(g^left^right)
           for b in range(256) for g in range(4)])

def zero(A):return not np.any(A.data)
def check():
    X,E,S,V=local();I=eye(X.shape[0],dtype=np.int64,format="csr")
    for A in (X,E,S,V):
        assert zero(A-A.T)
        for a in range(4):
            for b in range(4):
                p=gauge_perm(a,b);assert zero(A[p,:][:,p]-A)
    assert zero(E@E-4*E)
    assert zero(E@V-V@E) and zero(E@S-S@E)
    # Spectral polynomial for four independent matched exchanges.
    P=I
    for j in range(5):P=P@(X+4*j*I)
    assert zero(P)
    return dict(dimension=X.shape[0],gauge_actions=16,exchange_polynomial_zero=True,
                electric_projector=True,commuting_bare_electric_probes=True)

if __name__=="__main__":print(check())
