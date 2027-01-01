#!/usr/bin/env python3
"""Replay chat SLR-A01/263--266 finite benchmarks, not electronic matching.
Run: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 replay.py > results.json
Requires Python 3, numpy, scipy, sympy. No source Hamiltonian changes.
"""
import json, platform
from fractions import Fraction as F
import numpy as np
import scipy
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, cg, LinearOperator
import sympy as sy

out={"versions":{"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,"sympy":sy.__version__}}
# Exact elementary inequalities and finite spectral counterexample.
E,L=sy.symbols("E L", positive=True)
f=L**2/(E**2+L**2)
assert sy.factor((L**2/4-E**2*f**2)*(E**2+L**2)**2-L**2*(E**2-L**2)**2/4)==0
assert sy.factor((2*E**2/L**2-(1-f**2))*L**2*(E**2+L**2)**2-E**4*(2*E**2+3*L**2))==0
x=sy.symbols("x")
assert sy.series((1+x)*(4+x)/(6+3*x),x,0,3).removeO()==F(2,3)+x/2-x*x/12
# For A=1/N, mu=A/N delta_N: M1/A=1, M-1/A=1/N^2, M0/A=1/N.
# Add invisible soft Hamiltonian state at E=1 if desired; no density matrix element.
out["counterexample"]=[{"N":n,"M1_over_A":"1","M0_over_A":str(F(1,n)),"Mminus1_over_A":str(F(1,n*n)),"p_R_2":int(n<=2)} for n in [4,6,12,24]]
# Reference regulator grid, dimensionless hbar=c=chi=D=1.
k=np.linspace(.003,3,1000); w=np.linspace(0,3,301)[:,None]
ref=[]
for h in [.6,.3,.15,.075,.0375]:
    q=2*np.sin(k*h/2)/h
    ch=q*q/(w*w+q*q); exact=k*k/(w*w+k*k)
    ref.append(dict(h=h,max_relative_dispersion_error=float(np.max(1-q/k)),max_absolute_susceptibility_error=float(np.max(abs(ch-exact)))))
assert all(3.7<a["max_relative_dispersion_error"]/b["max_relative_dispersion_error"]<4.1 for a,b in zip(ref,ref[1:]))
out["reference_regulator"]=ref
C=np.array([[2.,.4,.1],[.4,1.,.2],[.1,.2,4.]])
ev,U=np.linalg.eigh(C); Iminus=(U*ev**(-.5))@U.T
norm=Iminus@C@Iminus
assert np.linalg.norm(norm-np.eye(3),2)<1e-12
out["reference_sectors"]={"C_eigenvalues":ev.tolist(),"normalized_D_eigenvalues":np.linalg.eigvalsh(norm).tolist(),"norm_error":float(np.linalg.norm(norm-np.eye(3),2))}
mom={r:F(3,4)*F(3,2)**r for r in [-5,-3,-1,0,1,3]}
assert mom[0]**2==mom[-1]*mom[1] and mom[3]/mom[1]==F(9,4)
out["reference_moments_k_1_5"]={str(r):str(m) for r,m in mom.items()}
# Twisted spin-two comparator, NOT four-flag matter-electric or original electronic model.
s=2; m=np.arange(-s,s+1,dtype=float)
Z=sp.diags(m,format="csr"); P=sp.diags(np.sqrt(s*(s+1)-m[:-1]*(m[:-1]+1)),-1,format="csr")
X=(P+P.T)/2; I=sp.eye(5,format="csr")
def term(N,ops):
    a=sp.csr_matrix([[1.]])
    for j in range(N): a=sp.kron(a,ops.get(j,I),format="csr")
    return a
spin=[]
for N in [4,6]:
    H=sp.csr_matrix((5**N,5**N)); O=H.copy()
    coeff=np.cos(np.pi*np.arange(N)/N); coeff/=np.linalg.norm(coeff)
    for j in range(N):
        q=(j+1)%N; sig=-1 if q==0 else 1
        H+=term(N,{j:Z,q:Z})+sig*(term(N,{j:P,q:P.T})+term(N,{j:P.T,q:P}))/2
        O+=coeff[j]*term(N,{j:X})
    eig,V=eigsh(H,k=2,which="SA",tol=1e-11,v0=np.sin(np.arange(5**N)+.3)); E0=eig[0]; g=V[:,0]
    b=O@g; b-=g*np.vdot(g,b); K=H-E0*sp.eye(H.shape[0]); Kb=K@b
    m0=np.vdot(b,b).real; m1=np.vdot(b,Kb).real; m3=np.vdot(Kb,K@Kb).real
    lam=4*np.sin(np.pi/(2*N))**2
    assert 77/1156*lam<=m1<=4*lam and m3<=9216*lam
    # Projected inverse for J=N; rank-one lift removes exact ground zero.
    Kphys=N*K
    op=LinearOperator(K.shape,matvec=lambda z:Kphys@z+g*np.vdot(g,z),dtype=float)
    sol,info=cg(op,b,rtol=1e-11,atol=0,maxiter=5000)
    residual=float(np.linalg.norm(op@sol-b)); assert info==0 and residual<1e-8
    inv=float(np.vdot(b,sol).real); A=N*s*s*lam
    ratio=float(m0*m0/(inv*N*m1)); assert 0<ratio<=1+1e-8
    spin.append(dict(N=N,dimension=5**N,E0_J1=float(E0),gap_to_second_J1=float(eig[1]-E0),
      ground_residual=float(np.linalg.norm(H@g-E0*g)),M0=float(m0),M1_J1=float(m1),M3_J1=float(m3),
      M3_over_M1_JN=float(N*N*m3/m1),M1_over_lambda_J1=float(m1/lam),A_JN=float(A),
      Mminus1_JN=inv,Mminus1_over_A=inv/A,M0_over_A=float(m0/A),M1_over_A=float(N*m1/A),
      single_pole_diagnostic=ratio,projected_solve_residual=residual))
out["spin2_twisted_comparator"]=spin
# Distinguishable path model chat convention L=D-A, K=-2L (not exclusion sector).
pairs=[]
for N in [4,8,12]:
    Lap=sp.diags([np.r_[1.,np.full(N-2,2.),1.],-np.ones(N-1),-np.ones(N-1)],[0,-1,1],format="csr")
    K=-2*Lap
    def model(p):
        H=sp.csr_matrix((N**p,N**p)); eye=sp.eye(N,format="csr")
        for j in range(p):
            a=sp.csr_matrix([[1.]])
            for l in range(p): a=sp.kron(a,K if l==j else eye,format="csr")
            H+=a
        xs=np.sort(np.indices((N,)*p).reshape(p,-1),axis=0)
        return H,np.sum(xs[1::2]-xs[::2],axis=0)
    H2,V2=model(2); H4,V4=model(4)
    for rho in [.25,1.,4.]:
        e2=eigsh(H2+sp.diags(rho*V2),k=1,which="SA",return_eigenvectors=False,tol=1e-10,v0=np.ones(N**2)+np.sin(np.arange(N**2)))[0]
        e4=eigsh(H4+sp.diags(rho*V4),k=1,which="SA",return_eigenvectors=False,tol=1e-10,v0=np.ones(N**4)+np.sin(np.arange(N**4)))[0]
        B=2*e2-e4; assert B>0
        pairs.append(dict(N=N,rho=rho,E2=float(e2),E4=float(e4),binding=float(B)))
out["distinguishable_path_comparator"]=pairs
print(json.dumps(out,indent=2,sort_keys=True))
