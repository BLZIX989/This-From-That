#!/usr/bin/env python3
"""Complete finite template + parameter-grid spectral certificates for MID-E.
Floating-point operations propose matrices and factors; integer enclosures,
verified exact integer products and rational residual inequalities certify.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["OMP_NUM_THREADS"]="1"
import importlib.util
from pathlib import Path
import json,sys
from fractions import Fraction as Fq
from collections import defaultdict
from itertools import product,permutations,combinations
import numpy as np
from templates import D,templates,standard_templates
spec=importlib.util.spec_from_file_location("prior",Path(__file__).resolve().parents[1]/"mid-001c/replay.py")
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
I=p.I
S=10**7;Tscale=10**7;H=10**5;NGRID=64
def grid(F,n):
    out=[]
    for a in product(range(n+1),repeat=len(F)-1):
        if sum(a)>n:continue
        z=np.zeros(4,dtype=np.int64);z[list(F)]=(*a,n-sum(a));out.append(z)
    return np.array(out)
def vec(z,d):
    d=np.array(d,dtype=np.int64)
    return z[:,0,None]*d[None,1:]-d[0]*z[:,1:]-np.cross(z[:,1:],d[None,1:])
def exact_c(a):
    assert a.dtype==np.complex128 and np.all(np.isfinite(a))
    assert np.all(a.real==np.rint(a.real)) and np.all(a.imag==np.rint(a.imag))
def imatrix(z,ring,sg):
    B=np.zeros((len(z),32,32),complex)
    diag,edges=ring
    for i in diag:B[:,2*i,2*i]=B[:,2*i+1,2*i+1]=S
    for x,y,d in edges:
        v=vec(z,d);N=np.sum(v*v,axis=1)
        assert np.all(N>0) and int(N.max())*(S+2)**2<2**63
        mag=np.abs(v);k=np.rint(S*mag/np.sqrt(N)[:,None]).astype(np.int64)
        assert np.all(k<=S)
        sq=S*S*mag*mag
        assert np.all(np.maximum(k-1,0)**2*N[:,None]<=sq)
        assert np.all(sq<=(k+1)**2*N[:,None])
        a,b,c=(sg*np.sign(v)*k).T
        q=np.zeros((len(z),2,2),complex);q[:,0,0]=1j*a;q[:,1,1]=-1j*a
        q[:,0,1]=b+1j*c;q[:,1,0]=-b+1j*c
        B[:,2*y:2*y+2,2*x:2*x+2]=q
        B[:,2*x:2*x+2,2*y:2*y+2]=q.conj().transpose(0,2,1)
    exact_c(B);return B
def upper(B,eps):
    exact_c(B);dim=B.shape[1];m=B/S
    assert np.finfo(np.float64).nmant==52 and Tscale*Tscale%S==Tscale*Tscale%H==0
    h=np.ceil(np.linalg.eigvalsh(m)[:,-1]*H).astype(np.int64)+3
    v=(h-2)/H
    C=np.linalg.cholesky(v[:,None,None]*np.eye(dim)-m)
    C=np.rint(C.real*Tscale)+1j*np.rint(C.imag*Tscale);exact_c(C)
    cr=C.real.astype(np.int64);ci=C.imag.astype(np.int64)
    # Exact squared row norms with signed-int64 bound.
    assert int(max(np.abs(cr).max(),np.abs(ci).max()))**2*2*dim<2**63
    norm=int(np.max(np.sum(cr*cr+ci*ci,axis=2)))
    maxentry=int(max(np.abs(B.real).max(),np.abs(B.imag).max()))
    # Cauchy-Schwarz controls every real and imaginary integer partial sum,
    # including intermediate products, in a complex row dot product.
    assert norm+int(np.abs(h-2).max())*(Tscale*Tscale//H)+maxentry*(Tscale*Tscale//S)<2**53
    G=C@C.conj().transpose(0,2,1);exact_c(G)
    target=(h-2)[:,None,None]*(Tscale*Tscale//H)*np.eye(dim,dtype=complex)-B*(Tscale*Tscale//S)
    exact_c(target);R=target-G;exact_c(R)
    # Every component < 2**53; sum of 2*dim such integers fits int64.
    assert 2*dim*2**53<2**63
    rr=np.abs(R.real.astype(np.int64))+np.abs(R.imag.astype(np.int64))
    residual=int(np.max(np.sum(rr,axis=2)))
    assert Fq(residual,Tscale*Tscale)+eps<Fq(2,H)
    return h
def upper_grid():
    T=templates();byF=defaultdict(list)
    for (F,rr),ap in T.items():byF[F].append((rr,ap))
    out={};total=0
    for F,R in sorted(byF.items(),key=lambda kv:(-len(kv[0]),kv[0])):
        G=grid(F,NGRID);U={}
        for ring in sorted(set(r for rr,_ in R for r in rr)):
            # The witness normal is orthogonal to d, equals +1 on F,
            # and has norm <=2, giving ||Im(bar z d)|| >= ||d||/2.
            for x,y,d in ring[1]:
                assert any(sum(a*b for a,b in zip(nv,d))==0 for nv in product(*[(1,) if i in F else (-1,0,1) for i in range(4)]))
            for sg in (-1,1):
                U[ring,sg]=np.concatenate([upper(imatrix(G[i:i+256],ring,sg),Fq(12,S)) for i in range(0,len(G),256)])
        maxh=max(int((U[rr[0],sg]+U[rr[1],sg]).max()) for rr,ap in R for sg in (-1,1))
        assert Fq(maxh,2*H)<=Fq(3439,1000),(F,maxh)
        count=len(G)*len(U);total+=count
        out[str(F)]={'templates':len(R),'grid_nodes':len(G),'signed_ring_matrices':count}
        print(F, count, 'certified',file=sys.stderr,flush=True)
    assert len(T)==123 and total==360286
    return {'grid_denominator':NGRID,'templates':len(T),'signed_ring_matrices':total,'grid_pair_upper':'3439/1000','parameter_strata':out}

flags={f:p.flag_matrix(f,'standard') for f in permutations(range(4))}
def standard_block(z,d,f,sg):
    v=tuple(map(int,vec(np.array([z],dtype=np.int64),d)[0]))
    assert any(v)
    norm=I(sum(t*t for t in v)).sqrt()
    a,b,c=[sg*I(t)/norm for t in v]
    re=((I(0),b),(-b,I(0)));im=((a,c),(c,-a))
    Q=np.empty((4,4),complex)
    for i,j,k,l in product(range(2),repeat=4):
        r=flags[f][i][j]*re[k][l];s=flags[f][i][j]*im[k][l]
        xr=round(r.mid()*S);yi=round(s.mid()*S)
        assert (r-Fq(xr,S)).mag()<=Fq(1,S) and (s-Fq(yi,S)).mag()<=Fq(1,S)
        Q[2*i+k,2*j+l]=complex(xr,yi)
    return Q
def axis_matrix(z,ring,sg):
    B=np.zeros((1,64,64),complex);diag,edges=ring
    for x in diag:B[0,4*x:4*x+4,4*x:4*x+4]=S*np.eye(4)
    for x,y,d,f in edges:
        Q=standard_block(z,d,f,sg)
        B[0,4*y:4*y+4,4*x:4*x+4]=Q
        B[0,4*x:4*x+4,4*y:4*y+4]=Q.conj().T
    return B
def axis_upper():
    T=standard_templates(p);total=0;out={}
    for i in range(4):
        z=np.eye(4,dtype=np.int64)[i];U={};maxh=0
        for (F,rr),ap in T.items():
            if i not in F:continue
            for sg in (-1,1):
                for r in rr:
                    if (r,sg) not in U:U[r,sg]=int(upper(axis_matrix(z,r,sg),Fq(32,S))[0])
                maxh=max(maxh,U[rr[0],sg]+U[rr[1],sg])
        assert Fq(maxh,2*H)<=Fq(3439,1000)
        out[str(i)]=len(U);total+=len(U)
    assert total==56
    return {'standard_axis_pair_upper':'3439/1000','signed_ring_matrices':total,'coordinate_axes':out}
def standard_grid_matrix(z,ring,sg):
    B=np.zeros((len(z),64,64),complex);diag,edges=ring
    for x in diag:B[:,4*x:4*x+4,4*x:4*x+4]=S*np.eye(4)
    for x,y,d,f in edges:
        v=vec(z,d);N=np.sum(v*v,axis=1)
        assert np.all(N>0) and int(N.max())*(S+2)**2<2**63
        mag=np.abs(v);k=np.rint(S*mag/np.sqrt(N)[:,None]).astype(np.int64)
        assert np.all(k<=S)
        sq=S*S*mag*mag
        assert np.all(np.maximum(k-1,0)**2*N[:,None]<=sq) and np.all(sq<=(k+1)**2*N[:,None])
        a,b,c=(sg*np.sign(v)*k).T
        qre=np.zeros((len(z),2,2),dtype=np.int64);qim=qre.copy()
        qre[:,0,1]=b;qre[:,1,0]=-b;qim[:,0,0]=a;qim[:,1,1]=-a;qim[:,0,1]=c;qim[:,1,0]=c
        fl=np.array([[round(t.mid()*S) for t in row] for row in flags[f]],dtype=np.int64)
        assert np.max(np.abs(fl))<=S
        assert all((flags[f][i][j]-Fq(int(fl[i,j]),S)).mag()<=Fq(1,S) for i,j in product(range(2),repeat=2))
        # Each tensor component has error <= 3/S: two input errors
        # bounded by 1/S, then nearest-integer product rounding.
        Q=((fl[None,:,None,:,None]*qre[:,None,:,None,:]+S//2)//S).reshape(-1,4,4)
        Q=Q+1j*((fl[None,:,None,:,None]*qim[:,None,:,None,:]+S//2)//S).reshape(-1,4,4)
        B[:,4*y:4*y+4,4*x:4*x+4]=Q;B[:,4*x:4*x+4,4*y:4*y+4]=Q.conj().transpose(0,2,1)
    return B
def standard_nonalternating_upper():
    T=standard_templates(p);out={};total=0
    for F0 in ((0,1),(0,3),(1,2),(2,3)):
        G=grid(F0,NGRID);U={};maxh=0
        for (F,rr),ap in T.items():
            if not set(F0)<=set(F):continue
            for sg in (-1,1):
                for r in rr:
                    if (r,sg) not in U:
                        for x,y,d,_ in r[1]:
                            assert any(sum(a*b for a,b in zip(nv,d))==0 for nv in product(*[(1,) if i in F0 else (-1,0,1) for i in range(4)]))
                        U[r,sg]=upper(standard_grid_matrix(G,r,sg),Fq(96,S))
                maxh=max(maxh,int((U[rr[0],sg]+U[rr[1],sg]).max()))
        assert Fq(maxh,2*H)<=Fq(34397,10000),(F0,maxh)
        out[str(F0)]=len(U)*len(G);total+=len(U)*len(G)
    err=Fq(24,5*NGRID**2);bound=Fq(34397,10000)+err
    assert bound<Fq(3441,1000)<Fq(34421,10000)
    return {'standard_grid_pair_upper':'34397/10000','interpolation_error':str(err),'standard_nonalternating_limit_local_upper':str(bound),'signed_ring_matrices':total,'strata':out}
def periodic_edges():
    base={}
    for i,perm in enumerate(permutations(range(3))):
        x=np.zeros(3,dtype=int);vs=[tuple(x)]
        for j in perm:x=x.copy();x[j]+=1;vs.append(tuple(x))
        base[i]=tuple(vs)
    edges=[]
    for a,vs in base.items():
        for i,j in combinations(range(4),2):edges.append((4*a+i,4*a+j,(0,0,0),p.trans(i,j)))
    for a,vs in base.items():
        for i in range(4):
            fac=set(vs)-{vs[i]};matches=[]
            for shift in product(range(-1,2),repeat=3):
                for b,ws in base.items():
                    if a==b and not any(shift):continue
                    full=tuple(tuple(x+y for x,y in zip(w,shift)) for w in ws)
                    if len(fac&set(full))==3:
                        j=next(j for j,w in enumerate(full) if w not in fac)
                        matches.append((4*a+i,4*b+j,shift,p.projectivity(vs,full)))
            assert len(matches)==1
            x,y,d,f=matches[0]
            if (x,y,d)<(y,x,tuple(-v for v in d)):edges.append(matches[0])
    assert len(edges)==48
    raw=[]
    for vs in base.values():
        v=np.array(vs,dtype=np.int64);raw.extend(5*v.sum(axis=0)-4*v)
    return np.array(raw),edges
def standard_lower():
    z=np.array([1,0,1,0],dtype=np.int64);raw,edges=periodic_edges();B=np.zeros((96,96),complex)
    for x,y,shift,f in edges:
        d=D@(raw[x]-raw[y]-16*np.array(shift,dtype=np.int64))
        phase=(-1 if sum(shift)%2 else 1)
        Q=standard_block(z,d,f,phase)
        B[4*y:4*y+4,4*x:4*x+4]+=Q
        B[4*x:4*x+4,4*y:4*y+4]+=Q.conj().T
    exact_c(B);assert np.all(B==B.conj().T)
    _,V=np.linalg.eigh(B/S);v=np.rint(V[:,-1].real*S)+1j*np.rint(V[:,-1].imag*S)
    exact_c(v)
    a=int(max(np.abs(B.real).max(),np.abs(B.imag).max()));b=int(max(np.abs(v.real).max(),np.abs(v.imag).max()))
    assert 2*int(np.max(np.count_nonzero(B,axis=1)))*a*b<2**53
    w=B@v;exact_c(w)
    num=sum(int(x.real)*int(y.real)+int(x.imag)*int(y.imag) for x,y in zip(v,w));den=sum(int(x.real)**2+int(x.imag)**2 for x in v)
    assert den>0 and Fq(num,S*den)-Fq(32,S)>Fq(34421,10000)
    return {'periodic_terminal_cells':24,'edge_orbits':len(edges),'standard_bloch_lower':'34421/10000','phase':'all pi','affine_anchor_direction':[1,0,1,0]}
def main():
    u=upper_grid();l=standard_lower();a=axis_upper();e=standard_nonalternating_upper()
    interpolation=Fq(48,5*NGRID**2);limit=Fq(u['grid_pair_upper'])+interpolation;gap=Fq(l['standard_bloch_lower'])-limit
    assert limit==Fq(110123,32000) and gap==Fq(121,160000)>0
    print(json.dumps({'upper_grid':u,'lower_bloch':l,'axis':a,'nonalternating_edges':e,'interpolation_operator_error':str(interpolation),'trivial_sign_limit_upper':str(limit),'gap_lower':str(gap)},indent=2,sort_keys=True))
if __name__=='__main__':main()
