#!/usr/bin/env python3
"""CONT-007: direct exterior transport and metric-normalized ground-core test.
All claims use exact affine/interval arithmetic and rational residual bounds.
"""
import importlib.util,json,sys
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import isqrt
root=Path(__file__).resolve().parents[1]
s=importlib.util.spec_from_file_location('c6',root/'cont-006/replay.py')
c6=importlib.util.module_from_spec(s);s.loader.exec_module(c6)
c5,cal=c6.c5,c6.cal
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,splu
S=c6.S
e=F(32,S)
def key(x):return tuple(F(v)/sum(abs(w) for w in x) for v in x)
def iv_norm(v):
    return cal.dot(v,v).sqrt()
def qlink(p,q):
    return cal.scale(cal.sub(cal.qm(cal.qc(q),p),(1,0,0,0)),1/iv_norm(cal.sub(p,q)))
def squared_norm(v):return sum(int(a)**2 for a in v.ravel())
def ceilnorm(v,scale=S):return F(isqrt(squared_norm(v))+1,scale)
def floor_norm(v,scale=S):return F(isqrt(squared_norm(v)),scale)
def rowcol(a):
    assert max(a.shape)*int(np.max(abs(a)))<2**62
    return max(int(np.max(np.sum(abs(a),axis=0))),int(np.max(np.sum(abs(a),axis=1))))
def prod(a,b):
    assert a.shape[1]*int(np.max(abs(a)))*int(np.max(abs(b)))<2**62
    return a@b
def rnd(a):return (a+S//2)//S
def sparseprod(a,b):
    assert int(np.diff(a.indptr).max())*int(np.max(abs(a.data)))*int(np.max(abs(b)))<2**62
    return a@b
def sparse_B(mesh):
    raw,p,n,E,ext=mesh
    rr=[];cc=[];dd=[]
    for a,b,f in E:
        A=c6.block(p[a],p[b],tuple(f));v,w=np.nonzero(A)
        rr.extend((8*b+v).tolist());cc.extend((8*a+w).tolist());dd.extend(A[v,w].tolist())
        rr.extend((8*a+w).tolist());cc.extend((8*b+v).tolist());dd.extend(A[v,w].tolist())
    return coo_matrix((np.array(dd,dtype=np.int64),(rr,cc)),shape=(8*len(raw),)*2).tocsr()
def vertices(raw,j,m):
    r=raw[4*(j//4):4*(j//4)+4];s=tuple(sum(v[i] for v in r) for i in range(4))
    return [tuple((F(5*x,16)-y)/4/m for x,y in zip(s,v)) for v in r]
def mapping(m,C,Fine):
    raw,p,_,E,ext=C;raw2,p2,_,E2,ext2=Fine
    by={key(x):i for i,x in enumerate(raw)};by2={key(x):i for i,x in enumerate(raw2)}
    perm={};strong={}
    for pa in c5.c3.slab.intermediate(m,24*m):
        r=c5.c3.raw_centers(pa,c5.coarse,c5.fine)
        for i,j in enumerate(c5.strong):
            a=by[key(r[i])];b=by2[key(r[4+c5.p[j]])]
            assert a not in strong
            strong[a]=b
            vc=vertices(raw,a,m);vf=vertices(raw2,b,2*m)
            # coarse labels -> fine labels by midpoint opposite each vertex
            f=a%4;g=b%4
            face=[v for k,v in enumerate(vc) if k!=f]
            pi=[]
            for k,v in enumerate(vc):
                if k==f:pi.append(g)
                else:
                    u,w=[u for u in face if u!=v]
                    mid=tuple((x+y)/2 for x,y in zip(u,w));pi.append(vf.index(mid))
            assert sorted(pi)==list(range(4));perm[a]=tuple(pi)
    assert len(strong)==len(raw) and len(set(strong.values()))==len(raw)
    # all exterior fine strong edges have a corresponding coarse exterior edge.
    ed={}
    for a,b,f in ext2:
        ed[a,b]=f;ed[b,a]=tuple(f.index(i) for i in range(4))
    upper=F(0);lower=F(0);count=0
    for a,b,f in ext:
        i,j=strong[a],strong[b];g=ed[i,j]
        assert all(g[perm[a][k]]==perm[b][f[k]] for k in range(4))
        # raw vectors have scale 16m and 32m respectively.
        assert cal.sub(raw2[i],raw2[j])==cal.sub(raw[a],raw[b])
        u=qlink(p[a],p[b]);v=qlink(p2[i],p2[j]);d=iv_norm(cal.sub(u,v))
        lower=max(lower,d.l);upper=max(upper,d.u);count+=1
    return strong,perm,count,lower,upper
def approx_eigen(B):
    val,V=eigsh(B.astype(float)/S,k=1,which='LA',tol=1e-11,v0=np.random.default_rng(42).normal(size=B.shape[0]))
    t=int(round(float(val[0])*S));v=np.rint(V[:,0]*S).astype(np.int64)
    gram=F(squared_norm(v),S*S);assert F(999,1000)<gram<F(1001,1000)
    r=sparseprod(B,v)-t*v
    rho=ceilnorm(r,S*S)+e*ceilnorm(v)
    # proposal residual divided by true norm <= twice residual
    return t,v,rho
def metric_ground_test(C,Fine,strong,perm):
    B=sparse_B(C);Bf=sparse_B(Fine)
    tb,v,rho=approx_eigen(B);tf,vf,rhof=approx_eigen(Bf)
    assert F(335,100)<F(tb,S)<F(336,100)
    assert F(341,100)<F(tf,S)<F(342,100)
    assert 2*rho<F(1,10000) and 2*rhof<F(1,10000)
    # MID-001H beta2 upper bounds < 2.9877 and 3.3534, respectively.
    assert F(tb,S)-F(29877,10000)>F(1,3)
    assert F(tf,S)-F(16767,5000)>F(1,20)
    # finite standard eigenspace gap: spectral inclusion identifies beta at mesh 2
    beta_error=2*rhof
    # compare exact normalized original-ground state, not merely the proposal.
    # ||Pground_perp v||<=3 rho; norm drift <= | ||v||^2-1 |.
    vnormerr=abs(F(squared_norm(v),S*S)-1)
    grounderr=6*rho+vnormerr
    si=c5.ix([strong[a] for a in range(len(C[0]))])
    di=c5.ix(sorted(set(range(len(Fine[0])))-set(strong.values())))
    D=Bf[di,:][:,di];Fm=Bf[di,:][:,si];P=Bf[si,:][:,si]
    # canonical gauge bridge: common radial spin frame, opposite-midpoint flag labels.
    x0=np.empty_like(v)
    for a in range(len(C[0])):
        fm=c6.flag(perm[a]);J=np.zeros((8,8),dtype=np.int64)
        for i,j,k in product(range(2),range(2),range(4)):
            t=round(fm[i][j].mid()*S);assert (fm[i][j]-F(t,S)).mag()<=F(1,S)
            J[4*i+k,4*j+k]=t
        x0[8*a:8*a+8]=rnd(prod(J,v[8*a:8*a+8,None])).ravel()
    # block flag error <=2/S; per coordinate rounding <1/S
    xerr=grounderr+F(2,S)*ceilnorm(v)+F(isqrt(len(v))+1,S)
    # Solve all columns of the complement graph, then check exact residual.
    M=tf*eye(len(di),format='csr',dtype=np.int64)-D
    Y0=np.rint(splu(M.astype(float).tocsc()/S).solve(Fm.toarray().astype(float)/S)*S).astype(np.int64)
    residual=S*Fm.toarray()-sparseprod(M,Y0)
    assert F(tf,S)-beta_error-F(67,20)>F(1,16)
    # tighter upper norm using approximate Gram exact product; row/col safe
    YY=prod(Y0.T,Y0)
    y0norm=F(isqrt(rowcol(YY))+1,S)
    dy=16*(F(rowcol(residual),S*S)+e+(e+beta_error)*y0norm)
    G0=S*c6.I(len(si))+rnd(YY)
    ge=(2*y0norm+dy)*dy+F(len(si),2*S)
    Fy=sparseprod(Fm.T.tocsr(),Y0)
    H0=P.toarray()+rnd(Fy);H0=(H0+H0.T+1)//2
    S0=tf*c6.I(len(si))-H0
    se=beta_error+e+2*dy+e*y0norm+F(len(si),S)
    # Propose a positive symmetric square root and check its squared residual.
    w,V=np.linalg.eigh(G0.astype(float)/S);assert w[0]>0
    H=np.rint((V*np.sqrt(w))@V.T*S).astype(np.int64); H=(H+H.T+1)//2
    # certify H/S > 1/2 with a rational Cholesky factor.
    L=np.rint(np.linalg.cholesky(H.astype(float)/S-0.6*np.eye(len(si)))*S).astype(np.int64)
    assert F(rowcol(S*H-int(F(3,5)*S*S)*c6.I(len(si))-prod(L,L.T)),S*S)<F(1,10)
    he=(ge+F(rowcol(prod(H,H)-S*G0),S*S))*F(2,3)
    # Sylvester bound uses H0>=1/2 and true G^1/2>=1.
    w0=np.rint(np.linalg.solve(H.astype(float)/S,x0.astype(float)/S)*S).astype(np.int64)
    wr=ceilnorm(prod(H,w0[:,None]).ravel()-S*x0,S*S)
    we=wr+xerr+he*ceilnorm(w0)
    # exact lower quadratic form for true G^(-1/2) x, whose norm <=1.
    q=F(sum(int(a)*int(b) for a,b in zip(w0,prod(S0,w0[:,None]).ravel())),S**3)
    sn=F(rowcol(S0),S)
    err=se+sn*we*(2+we)
    print('metric test',float(F(tf,S)),float(rho),float(rhof),'Y',float(y0norm),float(dy),'G',float(ge),'S',float(se),'he',float(he),'we',float(we),'q',float(q),'err',float(err),file=sys.stderr,flush=True)
    # Bound is dimensionless; physical quadratic reference clock on fine is 4.
    assert q-err>F(3,10), (float(q),float(err))
    return {'mesh':1,'coarse_dimension':len(v),'fine_dimension':len(vf),'metric_ground_rayleigh_lower':'3/10','quadratic_clock_defect_lower':'6/5'}
def main():
    assert F(1,2)-F(75,8*40)>F(1,4)
    assert F(75,2)+F(5,16)<38
    assert F(35)*F(5,16)+400*80*F(7,4)+20*20*F(7,4)<57000
    assert F(1,16)/3/8==F(1,384)
    transport=[];ground=None
    for m in (1,2,3,4):
        C=cal.mesh(m);Fine=cal.mesh(2*m)
        strong,perm,k,l,u=mapping(m,C,Fine)
        print(m,k,float(l),float(u),file=sys.stderr,flush=True)
        # Conservative fixed upper and lower bands are rational, no fit.
        lo,hi={1:(74,75),2:(53,54),3:(34,35),4:(25,26)}[m]
        assert F(lo,1000)<l<=u<F(hi,1000)
        transport.append({'mesh':m,'exterior_pairs':k,'exact_affine_half_displacements':k,'exact_flag_intertwiners':k,'spin_defect_lower':str(F(lo,1000)),'spin_defect_upper':str(F(hi,1000))})
        if m==1:ground=metric_ground_test(C,Fine,strong,perm)
    print(json.dumps({'scope':'common radial spin frame and opposite-midpoint flag identification; direct exterior links; exact finite original ground metric test','transport':transport,'ground':ground},indent=2,sort_keys=True))
if __name__=='__main__':main()
