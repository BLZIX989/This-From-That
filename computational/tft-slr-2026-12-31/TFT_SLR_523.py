import TFT_SLR_492 as t
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import argparse

def run(N,rhos):
 p=7**np.arange(N-1,-1,-1); st=np.arange(7**N); ds=(st[:,None]//p)%7; st=st[np.asarray(t.m)[ds].sum(1)==0]; ds=(st[:,None]//p)%7; idx=np.full(7**N,-1);idx[st]=np.arange(len(st))
 A=B=C=sp.csr_matrix((len(st),len(st))); ns=[];bs=[]
 for x in range(N):
  e=[x,(x+1)%N]; ax=t.embed(t.a,e,N,st,idx); A=A+ax; B=B+t.embed(t.b,e,N,st,idx); C=C+t.embed(t.c,e,N,st,idx)+t.embed(t.c3,[x,(x+1)%N,(x+2)%N],N,st,idx); ns.append(t.embed(t.p0,[x],N,st,idx));bs.append(ax)
 for rho in rhos:
  H=A-B/rho+C/rho**2; ev,vec=eigsh(H,k=3,which='SA',tol=1e-11); o=vec[:,0]; print('N,rho,E0,gap,residual',N,rho,ev[0],ev[1]-ev[0],np.linalg.norm(H@o-ev[0]*o),flush=True)
  for m in [1,N//2]:
   phase=np.exp(2j*np.pi*m*np.arange(N)/N)/np.sqrt(N)
   for name,f in [('scalar',sum(z*(a@o) for z,a in zip(phase,ns))),('bond',sum(z*(a@o) for z,a in zip(phase,bs))),('spin',(np.asarray(t.m)[ds]@phase)*o)]:
    f-=o*np.vdot(o,f); norm=np.linalg.norm(f); u=f/norm; prev=np.zeros_like(u); beta=0; vs=[]; aa=[];bb=[]
    for _ in range(100):
     vs.append(u);w=H@u-ev[0]*u-beta*prev;al=np.vdot(u,w).real;w-=al*u
     for v in vs:w-=v*np.vdot(v,w)
     bn=np.linalg.norm(w);aa.append(al)
     if bn<1e-10:break
     bb.append(bn);prev,u,beta=u,w/bn,bn
    T=np.diag(aa)+np.diag(bb[:len(aa)-1],1)+np.diag(bb[:len(aa)-1],-1); en,z=np.linalg.eigh(T); w=norm**2*abs(z[0])**2; ok=en>1e-9; en=en[ok];w=w[ok]; M=[sum(w*en**r) for r in [-1,0,1,3]]; vis=en[w>1e-4*norm**2]; print(m,name,'d',N*min(vis),'M0',M[1],'chi',2*M[0]/N,'p20',sum(w[en<=20/N]*en[en<=20/N])/M[2],'eta',M[2]**2/(M[0]*M[3]),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=4);p.add_argument('--rho',type=float,nargs='+',default=[16,32,64,128]);a=p.parse_args();run(a.N,a.rho)
