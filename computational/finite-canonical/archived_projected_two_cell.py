"""Exact signed Fock gauge projection for archived four-flag two-cell benchmark.
A one-link V4 connection is fixed to identity. Residual diagonal V4 is imposed
on matter; link electric averaging becomes a relative translation on cell 1.
All eigensolves are numerical, with residual checks. No particle identities assigned.
"""
import itertools, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import json
U=kappa=1.; a=.3
def states(n): return [sum(1<<i for i in c) for c in itertools.combinations(range(16),n)]
def translate(b,g,which):
    p=[i//8*8+2*((i%8//2)^g)+i%2 if i//8 in which else i for i in range(16)]
    l=[p[i] for i in range(16) if b>>i&1]
    return sum(1<<i for i in l), (-1)**sum(l[i]>l[j] for i in range(len(l)) for j in range(i+1,len(l)))
def create(b,j):
    if b>>j&1:return None
    return b|(1<<j),(-1)**((b&((1<<j)-1)).bit_count())
def annih(b,j):
    if not b>>j&1:return None
    return b^(1<<j),(-1)**((b&((1<<j)-1)).bit_count())
def prepare(n):
    B=states(n); idx={b:i for i,b in enumerate(B)}; seen=set()
    r=[];c=[];v=[]; d=0
    for b in B:
        if b in seen:continue
        orbit={}
        for g in range(4):
            t,s=translate(b,g,(0,1));orbit[t]=orbit.get(t,0)+s
        seen.update(orbit)
        norm=np.sqrt(sum(x*x for x in orbit.values()))
        if norm:
            for t,s in orbit.items():
                if s:r.append(idx[t]);c.append(d);v.append(s/norm)
            d+=1
    P=sp.coo_matrix((v,(r,c)),shape=(len(B),d)).tocsr()
    assert np.max(np.abs((P.T@P-sp.eye(d)).data),initial=0)<1e-12
    r=[];c=[];v=[]
    for j,b in enumerate(B):
        bad=sum(((b>>(2*f))&3) in (0,3) for f in range(8))
        r.append(j);c.append(j);v.append(U/2*bad+kappa) # subtract atomic half-filled constant
        for g in range(4):
            t,s=translate(b,g,(1,));r.append(idx[t]);c.append(j);v.append(-kappa*s/4)
        for i in range(8):
            for dest,src in ((i,i+8),(i+8,i)):
                q=annih(b,src)
                if q:
                    t=create(q[0],dest)
                    if t:r.append(idx[t[0]]);c.append(j);v.append(a*q[1]*t[1])
    H=sp.coo_matrix((v,(r,c)),shape=(len(B),len(B))).tocsr()
    assert np.max(np.abs((H-H.T).data),initial=0)<1e-12
    Hp=P.T@H@P
    assert np.max(np.abs((H@P-P@Hp).data),initial=0)<1e-12
    return B,idx,P,Hp
def act_sources(B,v,target,add):
    Bt,idx,Pt,Ht=target
    W=np.zeros((len(Bt),4))
    for i,b in enumerate(B):
        if abs(v[i])<1e-18:continue
        for x in range(2):
            for spin in range(2):
                for f in range(4):
                    t=(create if add else annih)(b,8*x+2*f+spin)
                    if t:W[idx[t[0]],2*x+spin]+=v[i]*t[1]/2
    Wp=Pt.T@W
    assert np.linalg.norm(W-Pt@Wp)<1e-10
    return Wp
def low(H,k):
    E,V=eigsh(H,k=k,which='SA',tol=1e-12,v0=np.random.default_rng(123).normal(size=H.shape[0]))
    o=np.argsort(E);E=E[o];V=V[:,o]
    residual=np.linalg.norm(H@V-V*E,axis=0)
    return E,V,residual
def data(E):return np.round(E,14).tolist()
base=prepare(8);up=prepare(9);down=prepare(7)
E,V,err=low(base[3],4);E0=E[0]
assert E[1]-E[0]>1e-6
psi=base[2]@V[:,0]
result=dict(U=U,kappa=kappa,a=a,physical_dimensions={str(n):x[3].shape[0] for n,x in [(8,base),(9,up),(7,down)]},
            ground_energy=float(E0),ground_low=data(E),ground_max_residual=float(max(err)))
for label,target,add in [('addition',up,True),('removal',down,False)]:
    W=act_sources(base[0],psi,target,add)
    G=W.T@W; K=target[3]-E0*sp.eye(target[3].shape[0])
    M=W.T@(K@W)
    vals,S=np.linalg.eigh(G); V1=W@S@np.diag(1/np.sqrt(vals))
    R=V1.T@(K@V1); ev,vec=np.linalg.eigh(R); X=V1@vec
    rms=np.linalg.norm(K@X-X*ev,axis=0)
    eo,vo,eoerr=low(target[3],12)
    residues=np.sum((vo.T@W)**2,axis=1)
    result[label]=dict(gram_eigenvalues=data(vals),ritz_energies=data(ev),ritz_residual_norms=data(rms),
      exact_low_numerical_energies=data(eo-E0),low_eigenpair_max_residual=float(max(eoerr)),
      source_residues=data(residues),gram=G.tolist())
# Pair source experiment: symmetric and antisymmetric neutral spatial orbitals,
# each with microscopic spin up/down. These are the source Ritz doublets,
# not identified quark/lepton or exact single-fermion poles.
B10,idx10,P10,H10=prepare(10)
W10=np.zeros((len(B10),4))
for i,b in enumerate(base[0]):
    z=psi[i]
    if abs(z)<1e-18:continue
    for sig,tau in itertools.product(range(2),repeat=2):
        for x,f in itertools.product(range(2),range(4)):
            t=create(b,8*x+2*f+tau)
            if not t:continue
            for y,g in itertools.product(range(2),range(4)):
                w=create(t[0],8*y+2*g+sig)
                if w:W10[idx10[w[0]],2*sig+tau]+=z*t[1]*w[1]*(-1)**x/8
W10p=P10.T@W10
assert np.linalg.norm(W10-P10@W10p)<1e-10
G2=W10p.T@W10p; gv,gu=np.linalg.eigh(G2)
assert gv.min()>0
V2=W10p@gu@np.diag(1/np.sqrt(gv))@gu.T
F2=P10@V2
D=np.array([sum(((b>>(2*f))&3)==3 for f in range(8)) for b in B10])
C=U*F2.T@(D[:,None]*F2)
sing=np.array([0,1,-1,0])/np.sqrt(2)
Ps=np.outer(sing,sing); Pt=np.eye(4)-Ps
delta=np.trace(Ps@C)-np.trace(Pt@C)/3
result['pair_source']={'physical_dimension_N10':H10.shape[0],
    'gram_eigenvalues':data(gv),'isometry_defect':float(np.linalg.norm(V2.T@V2-np.eye(4))),
    'contact_matrix':C.tolist(),'singlet_contact':float(np.trace(Ps@C)),
    'mean_triplet_contact':float(np.trace(Pt@C)/3),'delta_ST':float(delta),
    'spin_block_defect':float(np.linalg.norm(C-(np.trace(Ps@C)*Ps+np.trace(Pt@C)/3*Pt)))}
print(json.dumps(result,indent=2))
