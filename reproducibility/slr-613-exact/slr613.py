#!/usr/bin/env python3
"""Exact rational finite paired-response certificates for the unchanged four-flag ring.
Float64 supplies trial vectors and a spanning tree only; all certified inequalities
are evaluated on integer/rational data. Default N=4, rho=9,64.
"""
import argparse, csv, itertools, math, sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.sparse.linalg import eigsh, LinearOperator, cg

HERE=Path(__file__).resolve().parent
ZL=Q(5,6); THRESH=Q(36,425); SCALE=10**16

def matrices(n):
    assert n==4 # sqrt(N)=2, exact rational probes
    table=[[sum(((b>>f)&1)<<(f^g) for f in range(4)) for b in range(16)] for g in range(4)]
    def shift(b,g,start=0):
        for x in range(start,n):
            t=4*x;b=(b&~(15<<t))|(table[g][(b>>t)&15]<<t)
        return b
    def orbit(b):return {shift(b,g) for g in range(4)}
    reps=[]; canon={}
    for occ in itertools.combinations(range(4*n),2*n):
        b=sum(1<<i for i in occ)
        if b not in canon:
            o=orbit(b);a=min(o)
            for c in o:canon[c]=a
            reps.append(a)
    reps=sorted(set(reps));states=[(b,h) for b in reps for h in range(4)]
    lookup={s:i for i,s in enumerate(states)}
    orbs=np.array([len(orbit(b)) for b,h in states],dtype=np.int64)
    sign=np.array([(-1)**sum(((b>>(4*x))&15).bit_count() for x in range(0,n,2)) for b,h in states])
    d=len(states); raw=[([],[],[]) for _ in range(3)]
    def add(which,i,b,h,amp):
        j=lookup[canon[b],h]
        rr,cc,aa=raw[which];rr.append(j);cc.append(i);aa.append(int(amp*sign[i]*sign[j]))
    vt=[]
    for i,(b,h) in enumerate(states):
        vt.append(sum((-1)**x*(2-((b>>(4*x))&15).bit_count()) for x in range(n)))
        for x in range(n):
            y=(x+1)%n
            for f in range(4):
                a=4*x+f;z=4*y+(f^h if x==n-1 else f)
                if ((b>>a)^(b>>z))&1:
                    add(0,i,b,h,-8);add(0,i,b^(1<<a)^(1<<z),h,8)
            add(1,i,b,h,4)
            for g in range(4):add(1,i,shift(b,g,x+1),h^g,-1)
            for f in range(4):
                a=4*x+f;sa=1-2*((b>>a)&1)
                for t in range(4):
                    z=4*y+t;sz=1-2*((b>>z)&1)
                    add(2,i,b,h,(-1)**x*sa*sz)
                    if sa!=sz:add(2,i,b^(1<<a)^(1<<z),h,2*(-1)**x)
    arr=[]
    for r,c,a in raw:
        A=coo_matrix((np.array(a,dtype=np.int64),(r,c)),shape=(d,d)).tocsr()
        A.eliminate_zeros();arr.append(A)
    X,P,S=arr
    # Exact weighted symmetry: the integer representation is self-adjoint
    # for inner product sum 4/orbit_i times x_i y_i.
    from scipy.sparse import diags
    W=diags(4//orbs,dtype=np.int64)
    for A in (X,P,S):
        assert (W@A-(W@A).T).nnz==0
    return X,P,S,np.array(vt,dtype=np.int64),orbs,states,sign

def imv(A,x):
    return [sum(int(k)*x[int(j)] for j,k in zip(A.indices[A.indptr[i]:A.indptr[i+1]],A.data[A.indptr[i]:A.indptr[i+1]])) for i in range(A.shape[0])]

def dot(w,x,y):return sum(int(k)*a*b for k,a,b in zip(w,x,y))
def sqrt_up(q,scale=10**20):
    assert q>=0
    a=q.numerator*scale**2;b=q.denominator
    t=math.isqrt(a//b)
    return Q(t+(t*t*b<a),scale)

def bounds_ground(A,trial,o,witness):
    # u approximates signed ground in D coordinates, D_i=sqrt(orbit_i).
    if "u" in witness:u=[int(x) for x in witness["u"]]
    else:
        u=[max(1,round(float(a)*math.sqrt(int(g))*SCALE)) for a,g in zip(abs(trial),o)]
        witness["u"]=np.asarray(u,dtype=np.int64)
    assert len(u)==A.shape[0] and min(u)>0
    w=4//o; Au=imv(A,u); Z=dot(w,u,u)
    energies=[Q(a,4*b) for a,b in zip(Au,u)]
    ell=min(energies); e=Q(dot(w,u,Au),4*Z)
    shift=e-ell
    # A/4 has off-diagonal nonpositive entries. Ground-state transform at
    # u yields L=H-diag(local_energy) with exact null vector u.
    co=A.tocoo()
    mask=(co.row!=co.col)
    assert np.all(co.data[mask]<0)
    rr,cc=co.row[mask],co.col[mask]; vals=co.data[mask]
    if "edges" not in witness:
        uf=np.asarray(u,dtype=float)
        # Floating ranking chooses a tree; the exact edge certificate is independent.
        weights=vals.astype(float)*uf[rr]*uf[cc]/o[rr]
        tree=minimum_spanning_tree(coo_matrix((weights,(rr,cc)),shape=A.shape).tocsr()).tocoo()
        witness["edges"]=np.stack([tree.row,tree.col],axis=1).astype(np.int32)
    edges=witness["edges"]
    assert edges.shape==(len(u)-1,2)
    adj=[[] for _ in u]
    for i,j in edges:
        i,j=int(i),int(j);a=int(A[i,j]);assert a<0
        adj[i].append((j,Q(-a*u[i]*u[j],int(o[i])*Z)))
        adj[j].append((i,Q(-a*u[i]*u[j],int(o[i])*Z)))
    pi=[int(k)*x*x for k,x in zip(w,u)]
    root=max(range(len(u)),key=pi.__getitem__); order=[root]
    parent=[-1]*len(u);parent[root]=root
    conduct=[None]*len(u)
    for i in order:
        for j,c in adj[i]:
            if parent[j]<0:parent[j]=i;conduct[j]=c;order.append(j)
    assert len(order)==len(u)
    # Exact upward rounding per term prevents explosive common denominators.
    denom=10**12; total=0; subtree=pi[:]
    for j in reversed(order[1:]):
        p=subtree[j];q=Q(p*(Z-p),Z*Z)/conduct[j]
        total+=(q.numerator*denom+q.denominator-1)//q.denominator
        subtree[parent[j]]+=p
    assert subtree[root]==Z and total>0
    g=Q(denom,total)
    assert g>shift
    r=[e.denominator*a-4*e.numerator*b for a,b in zip(Au,u)]
    norm=sqrt_up(Q(dot(w,r,r),Z*(4*e.denominator)**2))
    d=Q(3,2)*norm/(g-shift) # sqrt(2)<3/2; certified ground vector norm error
    return u,Z,ell,e,g,d,norm

def response(A,probe,div,u,Z,ell,e,g,d,o,rho,which,witness,steps=5000):
    w=4//o
    # probe is exact integer operator, divided by div, in signed D coordinates
    F=probe(u); kd=4*ell.denominator
    def ki(x):return [ell.denominator*a-4*ell.numerator*b for a,b in zip(imv(A,x),x)]
    den=36*kd**2
    def bi(x):return [36*a+25*kd**2*b for a,b in zip(ki(ki(x)),x)]
    # numerical trial y for B y=f. Ground energy shift uses rigorous lower endpoint ell.
    key="Y_"+which
    if key in witness:
        Y=[int(a) for a in witness[key]];info=0
    else:
        D=np.sqrt(o); Af=A.astype(float).multiply(D[None,:]).multiply(1/D[:,None]).tocsr()/4
        def k(x):return Af@x-float(ell)*x
        def b(x):return k(k(x))+float(ZL**2)*x
        f=np.array(F,dtype=float)/D/SCALE
        y,info=cg(LinearOperator(A.shape,matvec=b,dtype=float),f,rtol=1e-12,atol=0,maxiter=steps)
        # Even a nonconverged trial is valid; exact residual decides the enclosure.
        Y=[round(float(a)*float(g0)*SCALE) for a,g0 in zip(y,D)]
        witness[key]=np.asarray(Y,dtype=np.int64)
    assert len(Y)==len(u)
    KF=ki(F);KY=ki(Y);BY=bi(Y)
    RR=[den*a-b for a,b in zip(F,BY)]
    common=Z*div**2
    m=Q(dot(w,F,KF),common*kd)
    q=Q(2*dot(w,KF,Y),common*kd)-Q(dot(w,KY,BY),common*kd*den)
    residual2=Q(dot(w,RR,RR),common*den**2)
    # exact K'=H-ell >=0; quadratic error bounded by ||r||²/(2 lambda)
    qhi=q+residual2/(2*ZL)
    O=4 if which=="vector" else 12
    width=max(Q(4*(16+rho)),4*rho-ell)
    m_err=O**2*(2*width*d+(e-ell))
    q_err=O**2*(d/ZL+(e-ell)/ZL**2)
    assert m>m_err
    lower=max(Q(0),(q-q_err)/(m+m_err))
    upper=min(1/ZL**2,(qhi+q_err)/(m-m_err))
    assert lower<=upper
    return dict(M1=float(m),F_trial=float(q/m),F_lower=lower,F_upper=upper,
                quadratic_residual=float(residual2/(2*ZL*m)),cg_info=int(info))

def solve(n,rho,model,witness=None):
    X,P,S,V,o,states,sign=model
    A=X+rho*P;A.eliminate_zeros()
    witness={} if witness is None else witness
    ground=None
    if "u" not in witness:
        D=np.sqrt(o)
        H=A.astype(float).multiply(D[None,:]).multiply(1/D[:,None]).tocsr()/4
        eg,vg=eigsh(H,k=1,which="SA",tol=1e-13,v0=np.ones(len(o)))
        ground=vg[:,0];ground*=np.sign(ground.sum())
        assert min(ground)>0
    u,Z,ell,e,g,d,r=bounds_ground(A,ground,o,witness)
    v=response(A,lambda u:[int(a)*b for a,b in zip(V,u)],2,u,Z,ell,e,g,d,o,rho,"vector",witness)
    s=response(A,lambda u:imv(S,u),8,u,Z,ell,e,g,d,o,rho,"scalar",witness)
    lo=v["F_lower"]-16*s["F_upper"]-THRESH
    hi=v["F_upper"]-16*s["F_lower"]-THRESH
    # Print outward-rounded decimal intervals, not nearest rounding.
    def down(x):return str(Q(x.numerator*10**12//x.denominator,10**12))
    def up(x):return str(Q(-((-x.numerator*10**12)//x.denominator),10**12))
    row=dict(N=n,rho=rho,dimension=len(o),ground_E_lower=down(ell),ground_E_upper=up(e),
             tree_gap_lower=down(g),ground_vector_error_upper=up(d),ground_residual_upper=up(r),
             Fv_lower=down(v["F_lower"]),Fv_upper=up(v["F_upper"]),Fs_lower=down(s["F_lower"]),Fs_upper=up(s["F_upper"]),
             delta_lower=down(lo),delta_upper=up(hi),p_difference_lower=down(Q(425,576)*lo),
             M1v=v["M1"],M1s=s["M1"],quad_v=v["quadratic_residual"],quad_s=s["quadratic_residual"],cg_v=v["cg_info"],cg_s=s["cg_info"])
    return row,witness

def archived():
    with (HERE.parent/"slr-611/results/responses.csv").open() as h: rows=list(csv.DictReader(h))
    by={}
    for r in rows:by.setdefault((int(r["N"]),int(r["rho"])),{})[r["channel"]]=r
    result=[]
    for (n,rho),a in sorted(by.items()):
        v,s=a["vector_staggered"],a["scalar"]
        d=Q(v["F"])-Q(v["conditional_error"])-16*(Q(s["F"])+Q(s["conditional_error"]))-THRESH
        result.append(dict(N=n,rho=rho,delta_conditional=float(d),p_difference_conditional=float(Q(425,576)*d)))
    return result

def save(p,rows):
    with p.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n");w.writeheader();w.writerows(rows)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rho",nargs="+",type=int,default=[9,64])
    ap.add_argument("--out",type=Path,default=HERE/"results")
    ap.add_argument("--archive-only",action="store_true");ap.add_argument("--replay",action="store_true",help="Read committed exact trial arrays rather than eigensolving");a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    save(a.out/"archive.csv",archived())
    if not a.archive_only:
        model=matrices(4); rows=[]
        for rho in a.rho:
            assert rho>0
            if a.replay:
                with np.load(HERE/"results"/f"witness_rho{rho}.npz",allow_pickle=False) as w:
                    witness={k:w[k] for k in w.files}
            else:witness=None
            row,witness=solve(4,rho,model,witness);rows.append(row);print(row,flush=True)
            if not a.replay:np.savez_compressed(a.out/f"witness_rho{rho}.npz",**witness)
        save(a.out/"certified_N4.csv",rows)
