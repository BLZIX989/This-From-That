#!/usr/bin/env python3
"""Global strong-port reduction; interval edge matrices and exact integer tests.
Floating eigensolvers and Cholesky factors only propose rational certificates.
"""
import importlib.util,json,sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import product
root=Path(__file__).resolve().parents[1]
s=importlib.util.spec_from_file_location('c5',root/'cont-005/replay.py')
c5=importlib.util.module_from_spec(s);s.loader.exec_module(c5)
cal=c5.cal
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,cg
S=10**7;z=F(34421,10000);cut=F(67,20)
RA=1/(cut-2/(cut-2));RL=1/(cut-RA);xi=cut-1
assert RL==F(20180,56803)
assert xi*xi-3-3*RL*xi==F(406627,22721200)>0
assert F(17,5)-cut==F(1,20)
assert z-cut==F(921,10000)
assert (4+cut)/(4+F(17,5))==F(147,148)
# The strong face is exactly the unordered midpoint triangle, invariant
# under permutation of the three shared coarse facet vertices.
for f,j in enumerate(c5.strong):
    mid=[v for v in c5.fine[c5.p[j]] if v[f]==0]
    assert len(mid)==3 and all(sorted(v)==[0,0,F(1,2),F(1,2)] for v in mid)
    assert len(set(mid))==3
nb=c5.nb
def I(n):return np.eye(n,dtype=np.int64)
def rnd(a):return (a+S//2)//S
def prod(a,b):
    assert a.shape[1]*int(np.max(abs(a)))*int(np.max(abs(b)))<2**62
    return a@b
def cert_old_local(B):
    pi=c5.ix(c5.p);qi=c5.ix(c5.q)
    Q=B[np.ix_(qi,qi)];C=B[np.ix_(qi,pi)]
    M=int(z*S)*I(128)-Q
    R=np.rint(np.linalg.inv(M.astype(float)/S)*S).astype(np.int64)
    assert np.array_equal(R,R.T)
    e=F(32,S)
    de=2*(nb(S*S*I(128)-prod(M,R))/S**2+e*nb(R)/S)
    assert de<F(1,10000)
    # exact rounded products, each contributes <=128/(2S) in norm;
    # symmetrization adds <=128/(2S). ||C0||<=2.
    H0=B[np.ix_(pi,pi)]+rnd(prod(C.T,rnd(prod(R,C))))
    H0=(H0+H0.T+1)//2
    h=9*e+4*de+F(256,S)
    assert h<F(1,1000)
    V0=np.zeros((128,32),dtype=np.int64);k=F(0)
    for f,g in enumerate(c5.groups):
        ix=c5.ix(g);H=H0[np.ix_(ix,ix)]
        ev,V=np.linalg.eigh(H.astype(float)/S)
        V=np.rint(V[:,-8:]*S).astype(np.int64);E=np.rint(ev[-8:]*S).astype(np.int64)
        assert all(F(4,5)<=F(int(v),S)<=6 for v in E)
        d=nb(prod(V.T,V)-S*S*I(8))/S**2
        assert d<F(1,10000)
        r=nb(prod(H,V)-V*E[None,:])/S**2+2*h+12*d
        k=max(k,3*r+d)
        V0[np.ix_(ix,list(range(8*f,8*f+8)))]=V
    # H0 <= 23/10 I +16 V0 V0^T, certified by rational Cholesky residual.
    N=int(F(23,10)*S*S)*I(128)+16*prod(V0,V0.T)-S*H0
    L=np.rint(np.linalg.cholesky(N.astype(float)/S**2-0.01*I(128).astype(float))*S).astype(np.int64)
    assert nb(N-int(F(1,100)*S*S)*I(128)-prod(L,L.T))/S**2<F(1,100)
    assert F(23,10)+16*k*k+h<F(47,20)
@lru_cache(None)
def flag(f):return cal.flag_matrix(f,'standard')
def block(p,q,f):
    chord=cal.dot(cal.sub(p,q),cal.sub(p,q)).sqrt()
    u=cal.scale(cal.sub(cal.qm(cal.qc(q),p),(1,0,0,0)),1/chord)
    sm=cal.spin_real(u);fm=flag(f)
    B=np.empty((8,8),dtype=np.int64)
    for a,b,i,j in product(range(2),range(2),range(4),range(4)):
        v=fm[a][b]*sm[i][j];k=round(v.mid()*S)
        assert (v-F(k,S)).mag()<=F(1,S)
        B[a*4+i,b*4+j]=k
    return B
def assembly(m):
    raw,centers,norms,E,ext=cal.mesh(2*m)
    key=lambda x:tuple(F(v)/sum(abs(w) for w in x) for v in x)
    by={key(x):i for i,x in enumerate(raw)}
    types={};parent={};local={};idsall=[]
    for k,pa in enumerate(c5.c3.slab.intermediate(m,24*m)):
        ids=[by[key(x)] for x in c5.c3.raw_centers(pa,c5.coarse,c5.fine)[4:]]
        idsall.append(ids)
        for a,j in enumerate(ids):
            assert j not in types
            types[j]='s' if a in [c5.p[x] for x in c5.strong] else 'w' if a in c5.p else 'q'
            parent[j]=k;local[j]=a
    assert len(types)==len(raw)==512*m**3
    assert Counter(types.values())=={'s':64*m**3,'w':192*m**3,'q':256*m**3}
    counts=Counter(tuple(sorted((types[i],types[j]))) for i,j,_ in ext if parent[i]!=parent[j])
    assert counts=={('s','s'):32*m**3,('w','w'):96*m**3}
    parents=[np.zeros((256,256),dtype=np.int64) for _ in idsall]
    rr=[];cc=[];dd=[]
    for a,b,f in E:
        A=block(centers[a],centers[b],tuple(f))
        if parent[a]==parent[b]:
            i,j=local[a],local[b];M=parents[parent[a]]
            M[8*j:8*j+8,8*i:8*i+8]=A
            M[8*i:8*i+8,8*j:8*j+8]=A.T
        v,w=np.nonzero(A)
        rr.extend((8*b+v).tolist());cc.extend((8*a+w).tolist());dd.extend(A[v,w].tolist())
        rr.extend((8*a+w).tolist());cc.extend((8*b+v).tolist());dd.extend(A[v,w].tolist())
    B=coo_matrix((np.array(dd,dtype=np.int64),(rr,cc)),shape=(8*len(raw),)*2).tocsr()
    si=c5.ix(sorted(i for i in types if types[i]=='s'))
    di=c5.ix(sorted(i for i in types if types[i]!='s'))
    D=B[di,:][:,di];Fmat=B[di,:][:,si]
    # Exact actual entries up to 1/S, maximum degree 4 gives error <=32/S.
    e=F(32,S)
    proposed=eigsh(D.astype(float)/S,k=1,which='LA',tol=1e-8,v0=np.random.default_rng(42).normal(size=len(di)))[1][:,0]
    v=np.rint(proposed*S).astype(np.int64)
    assert 32*int(np.max(abs(D.data)))*int(np.max(abs(v)))<2**62
    Dv=D@v;ray=F(sum(int(a)*int(b) for a,b in zip(v,Dv)),S*sum(int(a)**2 for a in v))-e
    # A deliberately fixed, conservative Rayleigh floor, not an eigensolver claim.
    assert ray>F(3),float(ray)
    # Original CONT-005 projector complement: verify every parent on m=1;
    # m=2 uses every parent as well, giving exact assembled finite bounds.
    for b in parents:cert_old_local(b)
    # Nonlocal self-energy: for one retained channel use CG as proposal,
    # verify exact residual with uniform 1/(z-cut) <=11.
    # Search only non-neighbor parent ports, ruling out nearest-parent support.
    # Coarse parent neighbors map from exterior fine links.
    neigh={k:set() for k in range(len(idsall))}
    for a,b,f in ext:
        if parent[a]!=parent[b]:
            neigh[parent[a]].add(parent[b]);neigh[parent[b]].add(parent[a])
    rootparent=parent[si[0]//8]
    candidates=[i for i,v0 in enumerate(si) if parent[v0//8]!=rootparent and parent[v0//8] not in neigh[rootparent]]
    assert candidates
    M=int(z*S)*eye(len(di),format='csr',dtype=np.int64)-D
    f0=Fmat[:,0].toarray().ravel()
    x,info=cg(M.astype(float)/S,f0.astype(float)/S,rtol=1e-11,maxiter=500)
    assert info==0
    x0=np.rint(x*S).astype(np.int64)
    assert 40*int(np.max(abs(M.data)))*int(np.max(abs(x0)))+S*int(np.max(abs(f0)))<2**62
    res=S*f0-M@x0
    # l2 <= l1 exact residual, sharp enough for this witness.
    # use exact squared norm upper by rational ceiling sqrt for rounding error
    from math import isqrt
    def normceil(v):return F(isqrt(sum(int(a)**2 for a in v))+1,S)
    ex=11*(normceil(res)/S+e*(1+normceil(x0)))
    selferr=2*ex+e*normceil(x0)
    assert 32*int(np.max(abs(Fmat.data)))*int(np.max(abs(x0)))<2**62
    y=Fmat.T@x0
    w=max(abs(F(int(y[j]),S*S)) for j in candidates)
    # Certified for a basis column and a non-neighbor parent; conservative threshold.
    assert w-selferr>F(1,10000),(m,float(w),float(selferr))
    return {'mesh':m,'fine_real_dimension':len(raw)*8,'retained_real_dimension':len(si),'eliminated_real_dimension':len(di),'strong_edges':counts[('s','s')],'weak_edges':counts[('w','w')],'actual_unitary_edge_blocks':len(E),'D_rayleigh_lower':'3','D_uniform_upper':'67/20','old_projector_parent_checks':len(parents),'old_projector_assembled_upper_at_z0':'67/20','nonneighbor_self_energy_entry_lower':'1/10000'}
def main():
    out={'scope':'unchanged radial-affine CAL standard spin-flag reference; all-mesh strong-port analytic bound; old face projector finite certificates only','z0':str(z),'uniform_D_upper':'67/20','local_leaf_bound':str(RL),'positive_polynomial_margin':str(xi*xi-3-3*RL*xi),'certificates':[assembly(m) for m in (1,2)]}
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
