#!/usr/bin/env python3
"""Exact residual verification of selected face subspaces and their leakage.
Floating inverse/eigenvectors merely propose rational certificates."""
import importlib.util,json,sys,gzip
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations,product
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('c4',root/'cont-004/replay.py')
c4=importlib.util.module_from_spec(spec);spec.loader.exec_module(c4)
c3,cal=c4.c3,c4.cal
import numpy as np
S=cal.S;T=10**7;z=F(34421,10000)
D=S*S*T;DG=D*T
def nb(a):return F(c4.normbound(a))
def ident(n):return np.eye(n,dtype=np.int64).astype(object)
def ix(cells):return [8*a+j for a in cells for j in range(8)]
coarse,fine,P,support,pure=c3.local()
p=[a for a,s in enumerate(support) if len(s)==1];q=[a for a,s in enumerate(support) if len(s)>1]
groups=[[p.index(a) for a in p if support[a][0]==f] for f in range(4)]
faces=defaultdict(list)
for a,t in enumerate(fine):
    for f in combinations(t,3):faces[tuple(sorted(f))].append(a)
edges={tuple(sorted(v)) for v in faces.values() if len(v)==2}
adj={a:{b if a==c else c for c,b in edges if a in (c,b)} for a in range(32)}
leaves={a for a in q if len(adj[a]&set(q))==1}
A=set.union(*(adj[a]&set(q) for a in leaves));B=set(q)-A-leaves
assert len(leaves)==len(A)==4 and len(B)==8
assert all(len(adj[a]&A)==1 and len(adj[a]&B)==0 for a in leaves)
assert all(len(adj[a]&leaves)==1 and len(adj[a]&B)==2 and not adj[a]&A for a in A)
assert all(len(adj[a]&A)==1 and len(adj[a]&B)==2 for a in B)
strong=[]
for g in groups:
    assert len(g)==4 and sorted(len(adj[p[a]]&set(q)) for a in g)==[1,1,1,3]
    s=next(a for a in g if len(adj[p[a]]&set(q))==3);strong.append(s)
    assert all(adj[p[a]]&set(q)<=leaves for a in g if a!=s)
    assert len(set.union(*(adj[p[a]]&set(q) for a in g if a!=s)))==3
    assert all(tuple(sorted((p[a],p[b]))) not in edges for a,b in combinations(g,2))
assert F(13,4)-2/F(5,4)==F(33,20)
assert F(13,4)-F(20,33)==F(349,132)
assert F(4,9)-F(132,349)==F(208,3141)
assert F(132,349)<F(2,5)<F(4,9)
def certify(Bmat,tag,archive):
    pi=ix(p);qi=ix(q)
    Q=Bmat[np.ix_(qi,qi)];C=Bmat[np.ix_(qi,pi)]
    M=int(z*S)*np.eye(len(qi),dtype=np.int64)-Q
    R=np.rint(np.linalg.inv(M.astype(float)/S)*T).astype(np.int64)
    assert np.array_equal(R,R.T)
    assert len(qi)*int(np.max(abs(M)))*int(np.max(abs(R)))+S*T<2**63
    e=F(32,S)
    de=2*(nb(S*T*np.eye(len(qi),dtype=np.int64)-M@R)/(S*T)+e*nb(R)/T)
    assert de<F(1,10000)
    he=9*e+4*de
    ge=9*(2*e+2*de)
    assert he<F(1,1000) and ge<F(1,100)
    C=C.astype(object);R=R.astype(object)
    H=C.T@R@C+Bmat[np.ix_(pi,pi)].astype(object)*(S*T)
    RC=R@C;G=DG*ident(len(pi))+RC.T@RC
    W=np.zeros((128,32),dtype=object);pd=F(0);gd=F(0)
    # Local face response and graph metric: interval-enclosed rounded matrices.
    for f,g in enumerate(groups):
        i=ix(g);Hf=H[np.ix_(i,i)];Gf=G[np.ix_(i,i)]
        eig,V=np.linalg.eigh(Hf.astype(float)/D)
        V=np.rint(V[:,-8:]*T).astype(np.int64).astype(object)
        ev=np.rint(eig[-8:]*T).astype(np.int64).astype(object)
        assert all(F(4,5)<=F(int(v),T)<=6 for v in ev)
        d=nb(V.T@V-T*T*ident(8))/(T*T)
        assert d<F(1,10000)
        r=nb((Hf@V)*T-D*V*ev[None,:])/(D*T*T)+2*he+12*d
        # Exact polar-corrected columns: residual plus Sylvester estimate
        # with gap >=1/3; projector-angle identity.
        pd=max(pd,3*r+3*d);gd=max(gd,d)
        W[np.ix_(i,list(range(8*f,8*f+8)))]=V
        # Store rational midpoint blocks with a conservative certified error.
        # Round exactly to 1e6; added spectral norm error <= 16e-6.
        roundmat=lambda X,den:[[round(F(int(v)*10**6,den)) for v in row] for row in X]
        archive.append({'case':tag,'face':f,'scale':10**6,'self_energy':roundmat(Hf,D),'graph_metric':roundmat(Gf,DG)})
        assert he+F(16,10**6)<F(1,1000) and ge+F(16,10**6)<F(1,100)
    L=(T*T*ident(128)-W@W.T)@H@W
    err=he+9*gd+10*pd
    assert nb(Bmat[np.ix_(pi,pi)])<=8*S # stronger exact norm <=2 follows from max degree 2
    denom=D*T**3
    best=max(sum(int(v)**2 for v in L[:,j]) for j in range(32))
    assert F(best,denom**2)>(F(1,4)+err)**2,(tag,float(err),float(F(best,denom**2))**.5)
    return {'case':tag,'face_rank_real':8,'face_count':4,'inverse_error_upper':'1/10000','archived_self_energy_error_upper':'1/1000','archived_graph_metric_error_upper':'1/100','leakage_lower':'1/4'}
def actual():
    for m in (1,2):
        raw,centers,norms,E,_=cal.mesh(2*m)
        key=lambda x:tuple(F(v)/sum(abs(w) for w in x) for v in x)
        by={key(x):i for i,x in enumerate(raw)}
        ad=defaultdict(list)
        for a,b,f in E:ad[a].append((b,f))
        parents=list(c3.slab.intermediate(m,24*m))
        for k in sorted({0,len(parents)//3,len(parents)//2,len(parents)-1}):
            ids=[by[key(x)] for x in c3.raw_centers(parents[k],coarse,fine)[4:]]
            loc={a:i for i,a in enumerate(ids)}
            le=[(loc[a],loc[b],f) for a in ids for b,f in ad[a] if b in loc]
            assert {tuple(sorted((a,b))) for a,b,_ in le}==edges
            yield cal.adjacency([raw[a] for a in ids],[centers[a] for a in ids],le,'standard'),f'm{m}-parent{k}'
            if m==1 and k==0:
                # Tangent along translations of this ordered affine template.
                centers0=[raw[a] for a in ids]
                I=cal.I;u=tuple(I(t)/I(2).sqrt() for t in (-1,0,-1,0))
                Bt=np.zeros((256,256),dtype=np.int64)
                for a,b,f in le:
                    dif=cal.sub(centers0[a],centers0[b])
                    # The unnormalized u0 u0^t/2 projector is rational.
                    u0=(-1,0,-1,0)
                    t=cal.sub(dif,cal.scale(u0,F(cal.dot(u0,dif),2)))
                    assert cal.dot(t,t)>0
                    t=cal.scale(t,1/I(cal.dot(t,t)).sqrt())
                    quat=cal.qm(cal.qc(u),t)
                    sm=cal.spin_real(quat);fm=cal.flag_matrix(f,'standard')
                    for l,n,i,j in product(range(2),range(2),range(4),range(4)):
                        v=fm[l][n]*sm[i][j];k0=round(v.mid()*S)
                        assert (v-F(k0,S)).mag()<=F(1,S)
                        r=(b*2+l)*4+i;c=(a*2+n)*4+j
                        Bt[r,c]=Bt[c,r]=k0
                yield Bt,'tangent-alternating-support'
def main():
    a=[];cert=[certify(b,tag,a) for b,tag in actual()]
    # Archive exact midpoint arrays, or verify them against fresh certified intervals.
    path=Path(__file__).resolve().parents[2]/'research/CONT/005/face-matrices.json.gz'
    if '--write-matrices' in sys.argv:
        path.write_bytes(gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0))
    else:
        old=json.loads(gzip.decompress(path.read_bytes()))
        assert len(a)==len(old)
        for x,y in zip(a,old):
            for key in ('case','face','scale'):assert x[key]==y[key]
            for key in ('self_energy','graph_metric'):
                # Exact rounding is expected; allow only one-unit entry drift.
                assert max(abs(i-j) for r,s in zip(x[key],y[key]) for i,j in zip(r,s))<=1
    print(json.dumps({'scope':'standard reference; unnormalized face self-energy selection at fixed z; not physical low-energy closure','z':str(z),'rank_gap':'208/3141','threshold':'2/5','template':{'strong_per_face':1,'weak_per_face':3,'leaves':4,'A':4,'B':8},'certificates':cert,'archived_faces':len(a)},indent=2,sort_keys=True))
if __name__=='__main__':main()
