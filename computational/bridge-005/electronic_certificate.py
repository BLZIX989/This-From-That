"""Bridge 005: exact signed-Fock and rational atomic traces; optional numerical diagnostics.
Full FM.18 proofs are analytical. The executable two-cell benchmark is the
archived one-orbit-per-cell truncation (16 modes, half filling), with one V4 link.
No electroweak identification. NumPy/SciPy needed for sparse integer and numerical matrices.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter, defaultdict
from pathlib import Path
import argparse, json, math
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigvalsh

HERE=Path(__file__).resolve().parent
checks=0
def check(q):
    global checks
    assert q
    checks+=1

def states(nm,n):
    return [sum(1<<i for i in c) for c in combinations(range(nm),n)]
def action(b,i,create):
    if bool(b&(1<<i))==create:return None
    return b^(1<<i), (-1)**((b&((1<<i)-1)).bit_count())
def hop(b,src,dst):
    a=action(b,src,False)
    if a is None:return None
    t=action(a[0],dst,True)
    return None if t is None else (t[0],a[1]*t[1])
def permute(b,perm):
    l=[perm[i] for i in range(len(perm)) if b>>i&1]
    return sum(1<<i for i in l),(-1)**sum(x>y for i,x in enumerate(l) for y in l[i+1:])
def perm(g,h=None):
    if h is None:return [2*((i//2)^g)+i%2 for i in range(8)]
    return [8*(i//8)+2*((i%8//2)^(g if i<8 else h))+i%2 for i in range(16)]
def mat(B,fn):
    ix={b:i for i,b in enumerate(B)}
    r,c,v=[],[],[]
    for j,b in enumerate(B):
        for t,w in fn(b):
            if w:r.append(ix[t]);c.append(j);v.append(w)
    return sp.coo_matrix((np.asarray(v,dtype=np.int64),(r,c)),shape=(len(B),len(B))).tocsr()
def zero(A):
    A=A.tocsr();A.eliminate_zeros()
    return A.nnz==0
def maxabs(A):return float(np.max(np.abs(A.data),initial=0))
def diag(B,f):return sp.diags([f(b) for b in B],format='csr',dtype=np.int64)
def charge(b):return (b&0x5555).bit_count()-(b&0xaaaa).bit_count() # 2M
def bad(b,nflags):return sum((b>>(2*f)&3) in (0,3) for f in range(nflags))
def mul(A,B):
    C=Counter()
    for (n,m),v in A.items():
        for (p,q),w in B.items():C[n+p,m+q]+=v*w
    return {k:v for k,v in C.items() if v}
def power(A,n):
    R={(0,0):F(1)}
    for _ in range(n):R=mul(R,A)
    return R
def add(A,B,scaleA=F(1),scaleB=F(1)):
    C=Counter()
    for k,v in A.items():C[k]+=scaleA*v
    for k,v in B.items():C[k]+=scaleB*v
    return {k:v for k,v in C.items() if v}
def polynomials(u,flags):
    A=power({(0,0):u,(1,1):F(1),(1,-1):F(1),(2,0):u},flags)
    B=power({(0,0):u*u,(2,2):F(-1),(2,-2):F(-1),(4,0):u*u},flags//2)
    return A,B,add(A,B,F(1,4),F(3,4)),add(A,B,F(1,4),F(-1,4))
def evalpoly(P,t,x):return sum(v*t**n*x**m for (n,m),v in P.items())
def signed_local_trace(u,g):
    P=Counter(); pp=perm(g)
    for b in range(256):
        b2,sg=permute(b,pp)
        if b2==b:P[b.bit_count(),charge(b)]+=sg*u**bad(b,4)
    return {k:v for k,v in P.items() if v}

def atomic_check():
    u,z=F(1,2),F(1,3)
    A,B,d0,d1=polynomials(u,4)
    check(A==signed_local_trace(u,0))
    for g in (1,2,3):check(B==signed_local_trace(u,g))
    check(all(v>=0 for p in (d0,d1) for v in p.values()))
    # Local 24-flag trace restores FM.28 when unpolarized and grand canonical.
    for U in (F(1,7),F(1,2),F(9,10),F(1)):
        a,b,d,e=polynomials(U,24)
        check(evalpoly(a,F(1),F(1))==(2+2*U)**24)
        check(evalpoly(b,F(1),F(1))==(2*(1-U*U))**12)
        check(all(v>=0 for p in (d,e) for v in p.values()))
    P=add(mul(d0,d0),mul(d1,d1),F(1),3*z)
    hist={m:v for (n,m),v in P.items() if n==8}
    # Independent signed global half-filled trace of P_diag e^-beta H0.
    # P_diag=1/4 sum_g R_x(g)R_y(g);
    # exp(-beta HE)=z I+(1-z)/4 sum_h R_y(h).
    trace=Counter()
    local=[[permute(b,perm(g)) for g in range(4)] for b in range(256)]
    B8=states(16,8)
    for b in B8:
        l=b&255;r=b>>8;coef=F(0)
        for g in range(4):
            bl,sl=local[l][g]
            if bl!=l:continue
            br,sr=local[r][g]
            if br==r:coef+=z*sl*sr/4
            for h in range(4):
                br,sr=local[r][g^h]
                if br==r:coef+=(1-z)*sl*sr/16
        trace[charge(b)]+=coef*u**bad(b,8)
    hist2={m:v for m,v in trace.items() if v}
    check(hist==hist2)
    check(all(hist[m]==hist[-m] and hist[m]>0 for m in hist))
    check(hist[8]==hist[-8]==1)
    def moments(x):
        Z=sum(v*x**m for m,v in hist.items())
        M=sum(F(m,2)*v*x**m for m,v in hist.items())/Z
        M2=sum(F(m*m,4)*v*x**m for m,v in hist.items())/Z
        return Z,M,M2-M*M
    Z,M,var=moments(F(2)); Z0,M0,var0=moments(F(1))
    check(M>0 and var>0 and M0==0 and var0>0)
    # A second exact independent comparison: rank = trace at u=z=x=1.
    a,b,d,e=polynomials(F(1),4)
    rank=sum(v for (n,m),v in add(mul(d,d),mul(e,e),F(1),F(3)).items() if n==8)
    check(rank==sum(int(v) for v in [rank]) and rank==3270)
    return dict(u=str(u),z=str(z),x='2',basis=len(B8),physical_rank=int(rank),
                spin_weights_2M={str(m):str(v) for m,v in sorted(hist.items())},
                Z=str(Z),M=str(M),variance_M=str(var),Z_h0=str(Z0),variance_M_h0=str(var0),
                M_decimal=float(M),variance_M_h0_decimal=float(var0),
                normalized_slope='Gamma_s/log(2)=M, beta=1,kq=kl=log(2),h=2log(2),s=0')

def sparse_checks():
    B=list(range(256)); eye=sp.eye(256,dtype=np.int64,format='csr')
    cs=[]
    for s in (0,1):
        cs.append(mat(B,lambda b:[t for f in range(4) if (t:=action(b,2*f+s,False)) is not None]))
    for i,j in product(range(2),repeat=2):
        check(zero(cs[i]@cs[j]+cs[j]@cs[i]))
        check(zero(cs[i]@cs[j].T+cs[j].T@cs[i]-(4*eye if i==j else 0*eye)))
    for g in range(4):
        R=mat(B,lambda b:[permute(b,perm(g))])
        for c in cs:check(zero(R@c-c@R))
    B=states(16,8); n=len(B)
    ident=sp.eye(n,dtype=np.int64,format='csr')
    P4=sum((mat(B,lambda b,g=g:[permute(b,perm(g,g))]) for g in range(4)),start=0)
    E4=4*ident-sum((mat(B,lambda b,g=g:[permute(b,perm(0,g))]) for g in range(4)),start=0)
    U2=diag(B,lambda b:bad(b,8))
    Nright=diag(B,lambda b:(b>>8).bit_count())
    M2=diag(B,charge)
    Tplus=mat(B,lambda b:[t for i in range(8) if (t:=hop(b,i,i+8)) is not None])
    Tminus=Tplus.T.tocsr()
    T=Tplus+Tminus
    Sx2=mat(B,lambda b:[t for i in range(16) if (t:=hop(b,i,i^1)) is not None])
    Cflip=mat(B,lambda b:[permute(b,[i^1 for i in range(16)])])
    check(zero(P4@P4-4*P4));check(zero(P4-P4.T))
    for A in (E4,U2,Tplus,Tminus,Nright,M2,Sx2):
        check(zero(P4@A-A@P4))
    for A in (E4,U2,Tplus,Tminus):
        check(zero(M2@A-A@M2));check(zero(Sx2@A-A@Sx2))
    check(zero(Nright@Tplus-Tplus@Nright-Tplus))
    check(zero(Nright@Tminus-Tminus@Nright+Tminus))
    check(zero(Nright@(Tplus-Tminus)-(Tplus-Tminus)@Nright-T))
    check(zero(Cflip@M2+M2@Cflip));check(zero(Cflip@T-T@Cflip))
    for A in (E4,U2,M2):check(zero(Nright@A-A@Nright))
    rank=int(P4.diagonal().sum()//4)
    return dict(full_half_filled_dimension=n,projected_rank=rank,
                ward='[Ny,T+]=T+, [Ny,T-]=-T-, [Ny,[Ny,T]]=T',
                car='2b normalized integer certificate: {2b_s,(2b_t)^*}=4 delta_st I',
                all_integer=True)

def numeric():
    # Full half-filled projected one-orbit two-cell Gibbs trace: all nine
    # magnetization sectors, five diagonalized and four obtained by spin flip.
    # Not a rigorous interval enclosure. Source-independent spectra reused.
    a_values=(0.,.05,.1,.3);beta=1.; rows=[]
    dims={}; energies={a:{} for a in a_values}
    for nup in range(4,9):
        B=[sum(1<<(2*i) for i in up)+sum(1<<(2*i+1) for i in dn)
           for up,dn in product(combinations(range(8),nup),combinations(range(8),8-nup))]
        ix={b:i for i,b in enumerate(B)}
        seen=set();r=[];c=[];v=[];d=0
        for b in B:
            if b in seen:continue
            orbit=Counter()
            for g in range(4):
                t,s=permute(b,perm(g,g));orbit[t]+=s
            seen.update(orbit)
            norm=math.sqrt(sum(q*q for q in orbit.values()))
            if norm:
                for t,q in orbit.items():
                    if q:r.append(ix[t]);c.append(d);v.append(q/norm)
                d+=1
        P=sp.coo_matrix((v,(r,c)),shape=(len(B),d)).tocsr()
        assert maxabs(P.T@P-sp.eye(d))<1e-12
        H0=diag(B,lambda b:bad(b,8))/2+sp.eye(len(B))-sum((mat(B,lambda b,g=g:[permute(b,perm(0,g))]) for g in range(4)),start=0)/4
        T=mat(B,lambda b:[t for i in range(8) for src,dst in ((i,i+8),(i+8,i)) if (t:=hop(b,src,dst)) is not None])
        H0p=P.T@H0@P;Tp=P.T@T@P
        assert maxabs(H0@P-P@H0p)<1e-12 and maxabs(T@P-P@Tp)<1e-12
        m=nup-4;dims[m]=d;dims[-m]=d
        for a in a_values:
            H=(H0p+a*Tp).toarray();E=eigvalsh(H,check_finite=True)
            assert abs(E.sum()-np.trace(H))<1e-8
            energies[a][m]=E;energies[a][-m]=E
        print('numerical sector M=',m,'projected dimension=',d,flush=True)
    for a in a_values:
        for s in (0.,.37,1.):
            # kq=kl=.5, h^2=1-s; slope 2*kq*kl*beta*<M>/h.
            h=math.sqrt(1-s)
            Z=Z1=Z2=0.
            for m,E in energies[a].items():
                t=float(np.exp(-beta*E+beta*h*m).sum());Z+=t;Z1+=m*t;Z2+=m*m*t
            mean=Z1/Z;var=Z2/Z-mean*mean
            slope=.5*mean/h if h else .5*var
            assert slope>0
            rows.append(dict(a=a,s=s,h=h,M=mean,variance_M=var,Gamma_s=slope))
    return dict(U=1,kappa=1,beta=beta,kq=.5,kl=.5,sector_dimensions=dims,
                physical_rank=sum(dims.values()),rows=rows,
                scope='floating point diagnostic of full benchmark Gibbs trace, not a full geometry')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--numerical',action='store_true');ap.add_argument('--output',type=Path,default=HERE/'electronic_results.json');args=ap.parse_args()
    out=dict(atomic=atomic_check(),integer_Fock=sparse_checks(),exact_assertions=checks)
    check(out['atomic']['physical_rank']==out['integer_Fock']['projected_rank'])
    out['exact_assertions']=checks
    if args.numerical:out['numerical']=numeric()
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps(out,indent=2,sort_keys=True),flush=True)
if __name__=='__main__':main()
