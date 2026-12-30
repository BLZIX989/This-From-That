"""Exact integer signed-Fock tests and rational coefficients for TFT-BRIDGE-006.
Run: python orbit_certificate.py [--output path]. SciPy, NumPy required.
All numerical claims are finite; tests do not replace the analytical proof.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import factorial,prod
from pathlib import Path
import argparse,json
import numpy as np
import scipy.sparse as sp
checks=0
def ck(x):
    global checks
    assert x
    checks+=1
def fall(n,j): return prod(range(n-j+1,n+1))
@lru_cache(None)
def stir(n,k):
    if n==k==0:return 1
    if k<=0 or n<=0:return 0
    return stir(n-1,k-1)+k*stir(n-1,k)
def cumulant(F,n):
    return sum(Q((-1)**(k-1)*factorial(k-1)*stir(n,k)*fall(F,k),fall(2*F,k)) for k in range(1,min(n,F)+1))
def coeff(F,d,W):return -cumulant(F,2*d+2)*W/Q(2*factorial(2*d+1))
def basis(F):return [sum(1<<i for i in c) for c in combinations(range(2*F),F)]
def hop(b,i,j):
    if not (b>>i&1) or (b>>j&1):return None
    s=(-1)**((b&((1<<i)-1)).bit_count());b^=1<<i
    s*=(-1)**((b&((1<<j)-1)).bit_count())
    return b^(1<<j),s
def matrix(B,fn):
    ix={b:i for i,b in enumerate(B)};r=[];c=[];v=[]
    for j,b in enumerate(B):
        for b2,s in fn(b):
            r.append(ix[b2]);c.append(j);v.append(s)
    return sp.coo_matrix((np.array(v,dtype=np.int64),(r,c)),shape=(len(B),len(B))).tocsr()
def diagonal(B,fn):return sp.diags([fn(b) for b in B],format='csr',dtype=np.int64)
def permute(b,p):
    l=[p[i] for i in range(len(p)) if b>>i&1]
    return sum(1<<i for i in l),(-1)**sum(x>y for i,x in enumerate(l) for y in l[i+1:])
def tr(A):return int(A.diagonal().sum())
def spin2(B,V,axis='z'):
    if axis=='z':return diagonal(B,lambda b:sum(((b>>(2*f))&1)-((b>>(2*f+1))&1) for f in V))
    return matrix(B,lambda b:[t for f in V for s in range(2) if (t:=hop(b,2*f+s,2*f+(s^1))) is not None])
def hopping(B,edges):
    return matrix(B,lambda b:[t for i,j in edges for u,v in [(i,j),(j,i)] for s in range(2) if (t:=hop(b,2*u+s,2*v+s)) is not None])
def trace_words(T,X,Y,max_n,P=None):
    m=T.shape[0];D={(0,0):sp.eye(m,format='csr',dtype=np.int64)}
    out=[]
    for n in range(1,max_n+1):
        R={}
        for (i,j),A in D.items():
            for k,l,B in ((0,0,T),(1,0,X),(0,1,Y)):
                if i+k>1 or j+l>1:continue
                v=(i+k,j+l);vA=A@B
                R[v]=R[v]+vA if v in R else vA
        D=R
        A=D.get((1,1));out.append(0 if A is None else (tr(A) if P is None else int(P.multiply(A.T).sum())))
    return out
def path_cert(F,edges,X,Y,d,tag):
    B=basis(F);T=hopping(B,edges);Z=spin2(B,X);Wz=spin2(B,Y);Wx=spin2(B,Y,'x'); n=2*d+2
    words=trace_words(T,Z,Wz,n); orth=trace_words(T,Z,Wx,n)
    K=np.zeros((F,F),dtype=np.int64)
    for i,j in edges:K[i,j]+=1;K[j,i]+=1
    G=np.linalg.matrix_power(K,d);weight=int(sum(G[i,j]**2 for i in X for j in Y))
    actual=-Q(words[-1],4*len(B)*factorial(n))
    ck(all(v==0 for v in words[:-1]));ck(all(v==0 for v in orth));ck(actual==coeff(F,d,weight))
    return dict(case=tag,F=F,d=d,states=len(B),walk_weight=weight,raw_trace_words=words,orthogonal_words=orth,coefficient=str(actual))
def projected_two_cell():
    F=8;B=basis(F); T=hopping(B,[(f,f+4) for f in range(4)])
    X=spin2(B,range(4));Y=spin2(B,range(4,8));Yx=spin2(B,range(4,8),'x')
    P4=sum((matrix(B,lambda b,g=g:[permute(b,[2*((i//2%4)^g)+i%2+8*(i//8) for i in range(16)])]) for g in range(4)),start=0)
    ck(tr(P4)==4*3270)
    for A in [T,X,Y,Yx]:
        R=P4@A-A@P4;R.eliminate_zeros();ck(R.nnz==0)
    z=trace_words(T,X,Y,4,P4);o=trace_words(T,X,Yx,4,P4)
    ck(z[:3]==[0,0,0]);ck(o==[0,0,0,0])
    C=-Q(z[3],4*tr(P4)*factorial(4));ck(C>0)
    return dict(physical_dimension=3270,projected_unnormalized_trace_words=z,orthogonal=o,coefficient=str(C),decimal=float(C),note='Gauge-fixed tree, residual diagonal projector; full-rank formula does not apply.')
def main():
    rows=[]
    for N in (600,1198,2394,4786,9570):
        F=24*N
        L4=cumulant(F,4)
        ck(L4==-Q(F*F,2*(2*F-1)*(2*F-3)))
        a=coeff(F,1,4);ck(a==Q(F*F,6*(2*F-1)*(2*F-3)))
        vals=[coeff(F,d,4) for d in range(1,5)]
        ck(all(v*((-1)**(d+1))>0 for d,v in enumerate(vals,1)))
        rows.append(dict(N=N,F=F,adjacent=str(a),coefficients_per_W4=[str(v) for v in vals],decimals=[float(v) for v in vals]))
    tests=[path_cert(2,[(0,1)],[0],[1],1,'one edge'),path_cert(3,[(0,1),(1,2)],[0],[2],2,'length two'),path_cert(4,[(0,1),(1,2),(2,3)],[0],[3],3,'length three'),path_cert(4,[(0,1),(1,3),(0,2),(2,3)],[0],[3],2,'two geodesics')]
    tree=projected_two_cell()
    # W(theta)=|1+exp(i theta)|^2=2+2cos(theta) for the diamond.
    # W(0)=4 and W''(0)=-2 from the ordered walk-pair differences.
    ck(sum((p-q)**2 for p in (0,1) for q in (0,1))==2)
    # Explicit singlet/triplet identity on the singly occupied two-spin space.
    Sx=np.array([[0,1],[1,0]]);Sy=np.array([[0,-1j],[1j,0]]);Sz=np.diag([1,-1])
    sing4=np.eye(4,dtype=complex)-sum(np.kron(A,A) for A in (Sx,Sy,Sz))
    v=np.array([0,1,-1,0]);ck(np.array_equal(sing4,2*np.outer(v,v)));ck(np.array_equal(sing4@sing4,4*sing4))
    return dict(checks=checks,actual_geometries=rows,independent_signed_fock=tests,projected_two_cell=tree,phase_diamond=dict(W0=4,W_second=-2),status='exact rational and integer finite certificates; analytical proof in manuscript')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path(__file__).with_name('orbit_results.json'));a=p.parse_args()
    r=main();a.output.write_text(json.dumps(r,indent=2)+'\n');print(f"{r['checks']} exact assertions passed");print('projected two-cell',r['projected_two_cell']);print('actual coefficients',[(x['N'],x['adjacent'],x['decimals'][0]) for x in r['actual_geometries']])
