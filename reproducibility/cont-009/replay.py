#!/usr/bin/env python3
"""Periodic actual REC-E tangent, dyadic Bloch folding, and metric-adapted response.
Interval blocks inherited from MID-E; floating eigenvectors/solves propose exact witnesses only.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys,json
from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations
from math import isqrt
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'mid-001e'))
import replay as e
S=e.S; err=F(32,S)
raw,edges=e.periodic_edges()
cells=list(product((0,1),repeat=3)); perms=list(permutations(range(3)))
def vlist(p,r=(0,0,0)):
    x=np.array(r);vs=[tuple(x)]
    for i in p:x=x.copy();x[i]+=1;vs.append(tuple(x))
    return vs
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def normceil(v,scale=S):
    rr=sum(int(x.real)**2+int(x.imag)**2 for x in v.ravel())
    return F(isqrt(rr)+1,scale)
def dot(x,y,scale=S*S):
    return F(sum(int(a.real)*int(b.real)+int(a.imag)*int(b.imag) for a,b in zip(x.ravel(),y.ravel())),scale)
def ij(a):return complex(1j**(a%4))
def fill(B,x,y,Q):
    B[4*y:4*y+4,4*x:4*x+4]+=Q
    B[4*x:4*x+4,4*y:4*y+4]+=Q.conj().T
def tangent_blocks(z):
    return [(x,y,s,e.standard_block(z,e.D@(raw[x]-raw[y]-16*np.array(s)),f,1)) for x,y,s,f in edges]
def fiber(blocks,k):
    B=np.zeros((96,96),complex)
    for x,y,s,Q in blocks:fill(B,x,y,Q*ij(sum(a*b for a,b in zip(k,s))))
    e.exact_c(B);assert np.array_equal(B,B.conj().T)
    return B
def supercell(blocks,q):
    B=np.zeros((768,768),complex)
    for r in cells:
        for x,y,s,Q in blocks:
            w=add(r,s);r2=tuple(a%2 for a in w);t=tuple(a//2 for a in w)
            fill(B,24*cells.index(r)+x,24*cells.index(r2)+y,Q*ij(sum(a*b for a,b in zip(q,t))))
    e.exact_c(B);assert np.array_equal(B,B.conj().T)
    return B
def alias_matrix(k):
    V=np.zeros((768,96),complex)
    for i,r in enumerate(cells):V[96*i:96*(i+1)]=np.eye(96)*ij(-sum(a*b for a,b in zip(k,r)))
    return V
def exact_mv(B,v):
    if hasattr(B,'indptr'):
        nz=int(np.diff(B.indptr).max()); a=int(np.max(np.abs(B.data.real))+np.max(np.abs(B.data.imag)))
    else:
        nz=int(np.max(np.count_nonzero(B,axis=1)));a=int(np.max(np.abs(B.real))+np.max(np.abs(B.imag)))
    b=int(np.max(np.abs(v.real))+np.max(np.abs(v.imag)))
    assert nz*a*b<2**52
    out=B@v;e.exact_c(out);return out
def portmap():
    fine=[vlist(p,r) for r in cells for p in perms]
    out={};parents=[]
    for i,p in enumerate(perms):
        cv=vlist(p)
        parent=[j for j,w in enumerate(fine) if all(v[p[0]]>=v[p[1]]>=v[p[2]] for v in w)]
        assert len(parent)==8;parents.extend(parent)
        for a in range(4):
            face=[v for j,v in enumerate(cv) if j!=a]
            mids={add(v,w) for j,v in enumerate(face) for w in face[j+1:]}
            hit=[(j,b) for j in parent for b in range(4) if set(fine[j][:b]+fine[j][b+1:])==mids]
            assert len(hit)==1
            j,b=hit[0]; pi=[]
            for l,v in enumerate(cv):
                if l==a:pi.append(b)
                else:
                    u,w=[x for x in face if x!=v];pi.append(fine[j].index(add(u,w)))
            assert sorted(pi)==list(range(4))
            out[4*i+a]=(4*j+b,tuple(pi))
    assert len(set(parents))==48 and len(set(a for a,_ in out.values()))==24
    return out
PORT=portmap()
si=[4*PORT[a][0]+j for a in range(24) for j in range(4)]
di=sorted(set(range(768))-set(si))
assert len(si)==96 and len(di)==672
def compare_alias(blocks,q,ks,upper):
    B=supercell(blocks,q)
    V=[]
    for k in ks:
        v=alias_matrix(k);M=fiber(blocks,k)
        # Products use Gaussian integers: a V column has 8 nonzero roots of unity;
        # a row has 1. Each term is <=2*S, no partial sum near 2^53.
        assert np.array_equal(B@v,v@M)
        assert np.array_equal(v.conj().T@v,8*np.eye(96))
        for w in V:assert not np.any(v.conj().T@w)
        V.append(v)
        h=int(e.upper(M[None],err)[0])
        cut=upper if not (q==(0,0,0) and k!=(2,2,2)) else F(33,10)
        assert F(h,e.H)<cut,(k,F(h,e.H))
    assert len(V)*96==768
    return B
def graph_symmetry():
    rev=(3,2,1,0)
    def inv(x):return 4*perms.index(tuple(reversed(perms[x//4])))+3-x%4
    directed={(x,y,s):f for x,y,s,f in edges}
    for x,y,s,f in edges:directed[y,x,tuple(-a for a in s)]=tuple(f.index(j) for j in range(4))
    assert len(directed)==96
    for (x,y,s),f in directed.items():
        t=tuple(-v for v in s);g=tuple(rev[f[rev[j]]] for j in range(4))
        assert directed[inv(x),inv(y),t]==g
        assert np.array_equal(e.D@(raw[inv(x)]-raw[inv(y)]-16*np.array(t)), -e.D@(raw[x]-raw[y]-16*np.array(s)))
        assert e.p.parity(f)==-e.p.parity(perms[x//4]+(3,))*e.p.parity(perms[y//4]+(3,))
    return len(directed)
def rounded_complex(X):
    # stable nearest integer proposal, residual checked explicitly by caller for products
    return np.rint(X.real)+1j*np.rint(X.imag)
def proposal_ground(B):
    w,V=np.linalg.eigh(B/S);tt=[int(round(float(a)*S)) for a in w[-2:]]
    V=rounded_complex(V[:,-2:]*S);x=V[:,-1];t=tt[-1]
    n=dot(x,x);assert F(999,1000)<n<F(1001,1000)
    ray=dot(x,exact_mv(B,x),S**3)/n
    assert ray-err>F(34421,10000)
    # Upper complement by subtracting a rank-two matrix: exact products of 2 Gaussian integers.
    assert 4*S*S<2**53
    Q=V@V.conj().T;e.exact_c(Q)
    proj=rounded_complex(Q/S)
    E=Q-S*proj;e.exact_c(E)
    assert np.max(np.abs(E.real))<=S and np.max(np.abs(E.imag))<=S
    ep=F(192,S)
    # rank <=2 update to original true B. Rounded projection error <=192/S.
    h=int(e.upper((B-2*proj)[None],F(0))[0]);assert F(h,e.H)+err+2*ep<3
    # Even rank at time-reversal-invariant momentum, exactly two eigenvalues above 3.
    gram=V.conj().T@V-S*S*np.eye(2);e.exact_c(gram)
    ge=normceil(gram,S*S);assert ge<F(1,100)
    rs=[]
    for j in range(2):
        r=normceil(exact_mv(B,V[:,j])-tt[j]*V[:,j],S*S)+err*normceil(V[:,j])
        rs.append(r);assert F(tt[j],S)-3>F(2,5) and 2*r<F(1,1000)
    rho=max(rs)
    dx=10*rho+abs(n-1) # normalized top projection; conservative
    dp=10*rho+ge # ||VV*/S²-P_true|| via rank equality and polar
    return x,ray,t,2*rho,dx,proj,dp+ep
def derivatives(blocks,d):
    B1=np.zeros((96,96),complex);B2=B1.copy()
    for x,y,s,Q in blocks:
        p=ij(2*sum(s));j=sum(a*b for a,b in zip(d,s))
        assert abs(j)<=2
        fill(B1,x,y,1j*j*p*Q);fill(B2,x,y,-j*j*p*Q)
    return B1,B2
def curvature(blocks,B,x,t,db,dx,proj,dp,d):
    B1,B2=derivatives(blocks,d)
    A=t*np.eye(96)-B+proj
    b=exact_mv(B1,x)
    y=rounded_complex(np.linalg.solve(A/S,b/(S*S))*S)
    yn=normceil(y);xn=normceil(x)
    dy=3*(normceil(b-exact_mv(A,y),S*S)+2*dx+2*err*xn+(db+err+dp)*yn)
    val=dot(x,exact_mv(B2,x),S**3)+2*dot(b,y,S**3)
    ve=4*dx*(2+dx)+4*err*xn*xn+2*(2*dy+2*dx*yn+2*err*xn*yn)
    return val-ve,val+ve
def aligned(x):
    Y=np.empty_like(x)
    for a in range(24):
        f=e.p.flag_matrix(PORT[a][1],'standard')
        J=np.zeros((4,4),complex)
        for i,j,k in product(range(2),repeat=3):
            t=round(f[i][j].mid()*S)
            assert (f[i][j]-F(t,S)).mag()<=F(1,S)
            J[2*i+k,2*j+k]=t
        y=exact_mv(J,x[4*a:4*a+4])
        Y[4*a:4*a+4]=np.rint(y.real/S)+1j*np.rint(y.imag/S)
    # for exact normalized proposal v, ||v-x/S||<=|norm^2-1|; norm <=2.
    return Y,abs(dot(x,x)-1)+F(10,S)+F(2*isqrt(96)+2,S)
def response(B,x,dx,z):
    P=csr_matrix(B[np.ix_(si,si)])
    Fm=csr_matrix(B[np.ix_(di,si)])
    D=csr_matrix(B[np.ix_(di,di)])
    # Check actual port coupling counts and strong matching in integer templates;
    # exact F*F=3I and norm bound inherited from geometric elimination.
    fx=exact_mv(Fm,x)
    from scipy.sparse import eye
    X=int(z*S)*eye(len(di),format='csr',dtype=complex)-D
    yp=spsolve(X/S,fx/(S*S))
    y=np.rint(yp.real*S)+1j*np.rint(yp.imag*S)
    xn=normceil(x);yn=normceil(y)
    dy=20*(normceil(fx-exact_mv(X,y),S*S)+2*dx+err*(xn+yn))
    ext=dot(x,exact_mv(P,x),S**3);exte=err*xn*xn+dx*(2+dx)
    sigma=dot(fx,y,S**3);se=2*dy+2*dx*yn+err*xn*yn
    metric=1+dot(y,y);me=dy*(2*yn+dy)
    val=z-ext-sigma;ve=exte+se
    assert metric-me>1
    qlo=(val-ve)/(metric+me);qhi=(val+ve)/(metric-me)
    assert val-ve>0
    return {'self_energy':(sigma-se,sigma+se),'metric':(metric-me,metric+me),'schur':(val-ve,val+ve),'quotient':(qlo,qhi)}
def actual_links(m):
    # Recurrent patch at alternating p: b_1,b_3=sqrt(m) grow while normalized values vanish.
    b=np.array([m//2-isqrt(m),isqrt(m),m//2-isqrt(m),isqrt(m)],dtype=np.int64)
    assert sum(b)==m and min(b)>2
    z=(1,0,1,0);count=0;worst=F(0)
    c=e.p;I=c.I
    for fac in (1,2):
        for x,y,s,_ in edges:
            a=tuple(map(int,16*fac*b+e.D@raw[x]))
            w=tuple(map(int,16*fac*b+e.D@(raw[y]+16*np.array(s))))
            assert min(a)>0 and min(w)>0 and sum(a)==sum(w)==16*fac*m
            u=c.scale(a,1/I(c.dot(a,a)).sqrt());v=c.scale(w,1/I(c.dot(w,w)).sqrt())
            d=c.sub(u,v)
            U=c.scale(c.sub(c.qm(c.qc(v),u),(1,0,0,0)),1/c.dot(d,d).sqrt())
            v0=c.qm(c.qc(z),c.sub(a,w))[1:]
            V=(I(0),)+c.scale(v0,1/I(c.dot(v0,v0)).sqrt())
            r=c.sub(U,V);bound=c.dot(r,r)
            # Interval squares of signed differences may have tiny negative lower endpoints.
            ub=I(0,bound.u).sqrt().u
            worst=max(worst,ub);count+=1
    print('actual links',m,float(worst),file=sys.stderr)
    return count,worst
def main():
    assert graph_symmetry()==96
    assert 1+F(500,491)**2*F(57,100)<F(8,5)
    assert (F(121,50)-F(9,10000)*F(8,5))/F(8,5)>F(3,2)
    anchors=[(1,0,1,0),(64,1,64,1)]
    ks_pi=list(product((1,3),repeat=3));ks_zero=list(product((0,2),repeat=3))
    results=[]
    bins={'canonical':{'self_energy':(1080,1105),'metric':(2480,2510),'schur':(1340,1370),'quotient':(530,550)},
          'staggered':{'self_energy':(990,1020),'metric':(1530,1570),'schur':(2420,2460),'quotient':(1550,1600)}}
    for anchor in anchors:
        blocks=tangent_blocks(anchor)
        coarse=fiber(blocks,(2,2,2));v,ray,t,db,dxg,proj,dp=proposal_ground(coarse)
        pi=compare_alias(blocks,(2,2,2),ks_pi,F(10,3))
        zero=compare_alias(blocks,(0,0,0),ks_zero,F(3443,1000))
        x,dx=aligned(v);dx+=dxg
        record={}
        for name,B in [('canonical',pi),('staggered',zero)]:
            data=response(B,x,dx,F(3443,1000))
            record[name]={}
            for k,(lo,hi) in data.items():
                a,b=map(lambda t:F(t,1000),bins[name][k])
                assert a<lo<=hi<b,(anchor,name,k,float(lo),float(hi))
                record[name][k]=[str(a),str(b)]
        for d in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]:
            lo,hi=curvature(blocks,coarse,v,t,db,dxg,proj,dp,d)
            a,b=(F(-53,1000),F(-48,1000)) if sum(d)==1 else (F(-154,1000),F(-148,1000))
            assert a<lo<=hi<b,(anchor,d,float(lo),float(hi))
        results.append({'anchor':anchor,'coarse_top_rank_complex':2,'coarse_edge_interval':['34421/10000','3443/1000'],'coarse_complement_upper':'3','anti_periodic_fine_upper':'10/3','periodic_non_pi_alias_upper':'33/10','folding_gap_lower':'3263/30000','diagonal_hessian_interval':['-53/1000','-48/1000'],'pair_sum_contraction_interval':['-154/1000','-148/1000'],'negative_hessian_form_bounds':['7/500','111/1000'],'generalized_responses_at_z_3443_1000':record})
    links=[]
    for m in (64,256,1024,4096):
        k,u=actual_links(m); bound={64:F(33,100),256:F(15,100),1024:F(7,100),4096:F(34,1000)}[m]
        assert k==96 and u<bound
        links.append({'mesh':m,'coarse_and_fine_links':k,'strict_spin_defect_upper':str(bound)})
    print(json.dumps({'scope':'two actual recurrent periodic tangent anchors; local actual link sequences; no physical global ground-core theorem','tangent_fibers':results,'actual_links':links,'directed_symmetry_checks':96,'alias_matrix_identities':32,'phase_only_local_edge_rayleigh_lower':'3/2'},indent=2,sort_keys=True))
if __name__=='__main__':main()
