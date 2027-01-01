import TFT_SLR_492 as t
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, cg, LinearOperator
import argparse,csv

def run(N,rhos):
 p=7**np.arange(N-1,-1,-1); st=np.arange(7**N); ds=(st[:,None]//p)%7; st=st[np.asarray(t.m)[ds].sum(1)==0]; ds=(st[:,None]//p)%7; idx=np.full(7**N,-1);idx[st]=np.arange(len(st))
 A=B=C=O=D=sp.csr_matrix((len(st),len(st)))
 for x in range(N):
  e=[x,(x+1)%N]; ax=t.embed(t.a,e,N,st,idx); A=A+ax; B=B+t.embed(t.b,e,N,st,idx); C=C+t.embed(t.c,e,N,st,idx)+t.embed(t.c3,[x,(x+1)%N,(x+2)%N],N,st,idx); O=O+(-1)**x*t.embed(t.p0,[x],N,st,idx)/np.sqrt(N); D=D+(-1)**x*ax/np.sqrt(N)
 for rho in rhos:
  H=A-B/rho+C/rho**2; ev,vec=eigsh(H,k=2,which='SA',tol=1e-11,v0=np.random.default_rng(42).normal(size=len(st))); o=vec[:,0]; E=ev[0]; F=np.column_stack([O@o,D@o]); F-=np.outer(o,o@F); K=LinearOperator(H.shape,matvec=lambda v:H@v-E*v+o*(o@v)); sol=[]
  for f in F.T:
   u,info=cg(K,f,rtol=1e-10,atol=1e-13); assert info==0; sol.append(u)
  chi=2*F.T@np.column_stack(sol); M=F.T@F; M1=F.T@(H@F-E*F); print(N,rho,'chi',chi.ravel(),'coh',chi[0,1]**2/(chi[0,0]*chi[1,1]),'M0',M.diagonal(),'harmonic_d',N*2*M[1,1]/chi[1,1],'eig',np.linalg.eigvalsh(chi),'res',np.linalg.norm(H@o-E*o),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=4);p.add_argument('--rho',type=float,nargs='+',default=[8,16,32,64]);a=p.parse_args();run(a.N,a.rho)
