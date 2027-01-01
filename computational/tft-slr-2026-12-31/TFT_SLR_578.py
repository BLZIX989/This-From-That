import argparse,csv
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator,gmres
from scipy.linalg import eigh_tridiagonal
from TFT_SLR_571 import setup

def run(rhos,freqs,out):
 X,E,P,D=setup(4); n,p=P.shape
 def q(v):return v-P@(P.T@v)
 def op(n,f):return LinearOperator((n,n),matvec=f,dtype=complex)
 def solve(A,b):
  u,i=gmres(A,b,rtol=1e-9,atol=1e-12,restart=60,maxiter=100)
  if i:raise RuntimeError(i)
  return u
 rows=[]
 for rho in rhos:
  H=X+rho*E; ev,U=eigsh(H,k=2,which='SA',tol=1e-12,v0=np.random.default_rng(42).normal(size=n)); i=np.argmin(ev); e=ev[i]; o=U[:,i]; assert abs(ev[0]-ev[1])>1e-8
  f=D@o; f-=o*(o@f); m0=f@f
  v=f/np.sqrt(m0); prev=np.zeros(n); beta=0; vs=[]; aa=[]; bb=[]
  for j in range(100):
   vs.append(v); w=H@v-e*v-beta*prev; a=v@w; w-=a*v
   for _ in range(2):
    for u in vs:w-=u*(u@w)
   beta=np.linalg.norm(w); aa.append(a)
   if beta<1e-11 or j==99:break
   bb.append(beta);prev,v=v,w/beta
  en,Uq=eigh_tridiagonal(aa,bb); weights=m0*Uq[0]**2; m1=en@weights
  for freq in freqs:
   z=1j*freq
   def K(v):return H@v-e*v+o*(o@v)-z*v
   B=op(n,lambda v:q(K(q(v)))+P@(P.T@v))
   def R(v):return q(solve(B,q(v)))
   fq=q(f).astype(complex); y=R(fq); b=P.T@(f-K(y))
   S=op(p,lambda v:P.T@(K(P@v)-K(R(K(P@v)))))
   u=solve(S,b); rec=P@u+R(f-K(P@u)); full=solve(op(n,K),f.astype(complex))
   # Real symmetric matrices: use transpose, not conjugate transpose.
   red=b.T@u; bg=fq.T@y; direct=f@full; err=abs(direct-red-bg); quad=np.sum(weights/(en-z))
   row=dict(N=4,rho=rho,omega_energy=freq,chi=2*direct.real,chi_reduced=2*red.real,chi_Q=2*bg.real,complex_error=err,residual=np.linalg.norm(K(rec)-f),quadrature_error=abs(quad-direct),M0=m0,M1=m1,p_C20=np.sum((en*weights)[en<=5])/m1,visible_ritz=min(en[weights/m0>1e-4]))
   assert err<1e-7 and row['quadrature_error']<1e-7
   print(row,flush=True);rows.append(row)
 with open(out,'w',newline='') as fp:
  w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--rho',type=float,nargs='+',default=[9,64]);a.add_argument('--freq',type=float,nargs='+',default=[0,1,5,10]);a.add_argument('--out',default='TFT_SLR_578_results.csv');v=a.parse_args();run(v.rho,v.freq,v.out)
