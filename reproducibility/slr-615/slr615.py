#!/usr/bin/env python3
"""Exact scalar normalization calculations for the fixed-exchange four-flag model.

The four-site OPEN patch counterexample tests only the relaxed local energy and
Marshall-sign constraints. It is not an N=4 periodic ground-state example.
The periodic finite intervals reuse the independently certified SLR-613 ground states.
"""
from pathlib import Path
from fractions import Fraction as Q
import argparse,csv,importlib.util,itertools,json
import numpy as np
from scipy.sparse import coo_matrix

HERE=Path(__file__).resolve().parent
TRIAL_ENERGY=-Q(4)-Q(1233,289)
# C=(1/32) sum sign [D4_z,[X_x,D4_y]], each term shifted to fit an open 4-site patch.
TERMS=[]
for y in (-1,0,1):
    for z in range(min(0,y)-1,max(0,y)+2):
        a=min(0,y,z)
        TERMS.append((-a,y-a,z-a,(-1)**(y+z)))

def patch():
    bits=np.array([sum(1<<j for j in c) for c in itertools.combinations(range(16),8)],dtype=np.int64)
    idx=np.full(1<<16,-1,dtype=np.int64);idx[bits]=np.arange(len(bits));dim=len(bits)
    def edge(x,matched):
        pairs=[(4*x+a,4*(x+1)+b) for a in range(4) for b in ([a] if matched else range(4))]
        r=[];c=[];v=[];diag=np.zeros(dim,dtype=np.int64)
        for i,j in pairs:
            different=((bits>>i)^(bits>>j))&1;mask=different.astype(bool)
            diag+= -2*different if matched else 1-2*different
            r.append(idx[bits[mask]^(1<<i)^(1<<j)]);c.append(np.flatnonzero(mask));v.append(np.full(mask.sum(),2,dtype=np.int64))
        r.append(np.arange(dim));c.append(np.arange(dim));v.append(diag)
        return coo_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(dim,dim)).tocsr()
    X=[edge(x,True) for x in range(3)];D4=[edge(x,False) for x in range(3)]
    C=None
    for a,b,c,s in TERMS:
        B=X[a]@D4[b]-D4[b]@X[a];B.eliminate_zeros()
        T=s*(D4[c]@B-B@D4[c]);T.eliminate_zeros()
        C=T if C is None else C+T
    C.eliminate_zeros()
    E=sum(X)
    # Marshall sign on even sites (site 0 and site 2).
    sign=np.array([(-1)**int(int(x&0x0f0f).bit_count()) for x in bits],dtype=np.int64)
    C=C.multiply(sign[:,None]).multiply(sign[None,:]).tocsr()
    E=E.multiply(sign[:,None]).multiply(sign[None,:]).tocsr()
    assert (C-C.T).nnz==0 and (E-E.T).nnz==0
    assert int(np.max(abs(C).sum(axis=1)))==17536 # ||C/32|| <= 548 by row bound and SU(2)
    return C,E,bits

def exact_rayleigh(C,E,w):
    # Bounds on array entries ensure int64 matrix-vector dot products cannot overflow.
    assert len(w)==C.shape[0] and np.issubdtype(w.dtype,np.integer)
    assert np.min(w)>=0 and np.max(w)<=10**5 and np.any(w)
    for A in (C,E):
        bound=int(np.max(abs(A).sum(axis=1)))*len(w)*int(np.max(w))**2
        assert bound<2**63
    Z=int(w@w)
    return Q(int(w@(C@w)),32*Z),Q(int(w@(E@w)),3*Z)

def generate(C,E):
    # Float trial generation only; verification below is exact integer arithmetic.
    A=C.astype(float)/32+16*E.astype(float)/3
    shift=float(np.max(np.asarray(abs(A).sum(axis=1))))
    rng=np.random.default_rng(11)
    best=None
    for run in range(3):
        v=np.abs(rng.normal(size=C.shape[0])) if run==0 else np.zeros(C.shape[0])
        if run==1:v[np.argmin(A.diagonal())]=1
        if run==2:v[rng.integers(len(v))]=1
        v/=np.linalg.norm(v)
        for _ in range(350):
            w=np.maximum(shift*v-A@v,0);w/=np.linalg.norm(w)
            if np.linalg.norm(w-v)<1e-8:break
            v=w
        # Try integer witnesses with increasingly many nonzero components.
        order=np.argsort(v)[::-1]
        for num in [32,64,128,256,512,1024,2048,len(v)]:
            w=np.zeros(len(v),dtype=np.int64);w[order[:num]]=np.rint(v[order[:num]]/v.max()*1000).astype(np.int64)
            c,e=exact_rayleigh(C,E,w)
            if c<0 and e<TRIAL_ENERGY and e>=-12:
                cand=(np.count_nonzero(w),w,c,e)
                if best is None or cand[0]<best[0]:best=cand
                break
    assert best is not None
    return best[1]

def positive_dimer_mixture(C,E,bits):
    # Same two-dimer product as SLR-612; average the two translations.
    w=[]
    for b in bits:
        k=1
        for x in (0,2):
            n0=((int(b)>>(4*x))&15).bit_count()
            n1=((int(b)>>(4*(x+1)))&15).bit_count()
            k*=16 if (n0,n1)==(0,4) else 1 if (n0,n1)==(1,3) else 0
        w.append(k)
    w=np.array(w,dtype=np.int64);lut={int(b):i for i,b in enumerate(bits)}
    p=np.array([lut[((int(b)<<4)&65535)|(int(b)>>12)] for b in bits])
    a=exact_rayleigh(C,E,w);b=exact_rayleigh(C,E,w[p])
    return tuple((x+y)/2 for x,y in zip(a,b))

def translation_obstruction(C,E,bits):
    # Averaging four translates produces a cyclic invariant positive density.
    lut={int(b):i for i,b in enumerate(bits)}
    p=np.array([lut[((int(b)<<4)&65535)|(int(b)>>12)] for b in bits])
    assert np.array_equal(p[p[p[p]]],np.arange(len(bits)))
    with np.load(HERE/'results/translation_witness.npz',allow_pickle=False) as data:
        quotients=[]
        for name in ('negative','positive'):
            w=data[name];r=[]
            for _ in range(4):
                r.append(exact_rayleigh(C,E,w));w=w[p]
            quotients.append(tuple(sum(x[j] for x in r)/4 for j in range(2)))
    (cn,en),(cp,ep)=quotients
    assert cn<0<cp
    alpha=cp/(cp-cn);cz=alpha*cn+(1-alpha)*cp;ez=alpha*en+(1-alpha)*ep
    assert 0<alpha<1 and cz==0 and -12<=ez<TRIAL_ENERGY
    return dict(negative_C=str(cn),negative_E=str(en),positive_C=str(cp),positive_E=str(ep),
                negative_weight=str(alpha),C_exact=str(cz),E_exact=str(ez),E=float(ez),
                scope="Cyclically translation-averaged spin patch; no SU(2) singlet constraint or ground-state stability asserted.")
def obstruction(generate_new=False):
    C,E,bits=patch()
    path=HERE/'results/patch_witness.npz'
    if generate_new:
        w=generate(C,E);np.savez_compressed(path,w=w)
    else:
        with np.load(path,allow_pickle=False) as data:w=data['w']
    c,e=exact_rayleigh(C,E,w)
    assert -12<=e<TRIAL_ENERGY and c<0
    # If desired, symmetrize the density over residual flag translations;
    # the two invariant operators retain exactly the same expectations.
    for g in range(4):
        translated=np.array([sum(((int(b)>>(4*x+f))&1)<<(4*x+(f^g)) for x in range(4) for f in range(4)) for b in bits])
        # combinations order is not increasing; dictionary gives exact permutation.
        lookup={int(b):j for j,b in enumerate(bits)}
        p=np.array([lookup[int(b)] for b in translated])
        assert (C[p,:][:,p]-C).nnz==0 and (E[p,:][:,p]-E).nnz==0
    cp,ep=positive_dimer_mixture(C,E,bits)
    assert cp==36 and ep==TRIAL_ENERGY
    alpha=cp/(cp-c)
    cz=alpha*c+(1-alpha)*cp
    ez=alpha*e+(1-alpha)*ep
    assert 0<alpha<1 and cz==0 and -12<=ez<TRIAL_ENERGY
    return dict(zero_mixture_negative_weight=str(alpha),zero_mixture_C=str(cz),
        zero_mixture_E=str(ez),zero_mixture_E_float=float(ez),
        positive_dimer_C=str(cp),positive_dimer_E=str(ep),
        dimension=int(len(w)),nonzero=int(np.count_nonzero(w)),terms=len(TERMS),
        C_exact=str(c),E_exact=str(e),C=float(c),E=float(e),
        energy_threshold=str(TRIAL_ENERGY),positive_cone=True,patch_norm_upper=548,
        scope="Open patch relaxation; no translation consistency or ground-state stability asserted.")

def previous():
    path=HERE.parent/'slr-613-exact/slr613.py'
    spec=importlib.util.spec_from_file_location('exact613',path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

def finite_intervals():
    mod=previous();X,P,S,V,o,states,sign=mod.matrices(4)
    w=4//o
    rows=[]
    for rho in (9,64):
        with np.load(HERE.parent/'slr-613-exact/results'/f'witness_rho{rho}.npz',allow_pickle=False) as data:
            witness={k:data[k] for k in data.files}
        u,Z,ell,e,g,d,res=mod.bounds_ground(X+rho*P,None,o,witness)
        su=mod.imv(S,u);xu=mod.imv(X,u)
        sxsu=mod.imv(S,mod.imv(X,su))
        ssxu=mod.imv(S,mod.imv(S,xu))
        xssu=mod.imv(X,mod.imv(S,su))
        num=[2*a-b-c for a,b,c in zip(sxsu,ssxu,xssu)]
        center=Q(mod.dot(w,u,num),512*Z)
        err=2*548*d
        lo,hi=center-err,center+err
        assert lo>0
        scale=10**9
        low=Q(lo.numerator*scale//lo.denominator,scale)
        high=Q(-((-hi.numerator*scale)//hi.denominator),scale)
        rows.append(dict(N=4,rho=rho,lower_exact=str(low),upper_exact=str(high),lower=float(low),upper=float(high),center=float(center),ground_transfer_error=float(err)))
    return rows

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--generate',action='store_true');ap.add_argument('--patch-only',action='store_true')
    a=ap.parse_args()
    r=obstruction(a.generate)
    C,E,bits=patch();rh=translation_obstruction(C,E,bits)
    (HERE/'results/translation_obstruction.json').write_text(json.dumps(rh,indent=2)+'\n');print(rh,flush=True)
    (HERE/'results/patch_obstruction.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
    if not a.patch_only:
        rows=finite_intervals()
        with (HERE/'results/finite_scalar_intervals.csv').open('w',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');wr.writeheader();wr.writerows(rows)
        print(rows,flush=True)

def finite_witness_check(n):
    """Exact sparse verification of D4 g >= 4 gamma g, before orbit reduction.
    Proof generalizes analytically to every even n>=8 (also n=4).
    """
    from collections import defaultdict
    from math import comb
    assert n%2==0 and (n>=8 or n==4)
    q=n//2
    g={}
    if q%2==0:
        b=sum(15<<(4*x) for x in range(n) if (x//2)%2==1)
        g[b]=1; gamma=4*n
    else:
        # Special dimer at sites 0,1; remaining dimers alternate fully polarized.
        base=sum(15<<(4*x) for x in range(2,n) if (x//2)%2==0)
        for a in itertools.combinations(range(8),4):
            special=sum(1<<j for j in a)
            g[base|special]=12//comb(4,(special&15).bit_count())
        gamma=4*n-26
    out=defaultdict(int)
    for b,w in g.items():
        assert b.bit_count()==2*n
        for x in range(n):
            y=(x+1)%n;sign=(-1)**x
            sx=4-2*((b>>(4*x))&15).bit_count();sy=4-2*((b>>(4*y))&15).bit_count()
            out[b]+=sign*sx*sy*w
            for a in range(4):
                for c in range(4):
                    i,j=4*x+a,4*y+c
                    if ((b>>i)^(b>>j))&1:out[b^(1<<i)^(1<<j)]-=2*sign*w
    assert gamma>0
    assert all(v>=4*gamma*g.get(b,0) for b,v in out.items())
    return dict(N=n,gamma=gamma,support=len(g),image_support=len(out))

if __name__=='__main__':main()
