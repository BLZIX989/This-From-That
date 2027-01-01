import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import product
from math import sqrt
import argparse
# local V4 orbit basis, ordered by down count
orbits=[]; seen=set()
for b in range(16):
 if b in seen: continue
 o=sorted({sum(((b>>f)&1)<<(f^g) for f in range(4)) for g in range(4)})
 seen.update(o);orbits.append(o)
orbits.sort(key=lambda o:bin(o[0]).count('1'))
U=np.zeros((16,7)); m=[]
for i,o in enumerate(orbits): U[o,i]=1/sqrt(len(o));m.append(2-bin(o[0]).count('1'))
U=sp.csr_matrix(U); U2=sp.kron(U,U,format='csr'); U3=sp.kron(U2,U,format='csr')
# basis uses site 0 as most significant digit
X=[]
for g in range(4):
 a=np.zeros((256,256))
 for b in range(256):
  for f in range(4):
   i=4+f;j=f^g
   if ((b>>i)^(b>>j))&1:a[b,b]-=2;a[b^(1<<i)^(1<<j),b]+=2
 X.append(sp.csr_matrix(a))
A=sum(X)/4; B=sum(x@x for x in X)/4-A@A
C=sum(x@x@x for x in X)/4-(A@B+B@A)*1.5-A@A@A
# C = <X^3> - A^3 - 3/2{A,B}
proj=lambda u,a:(u.T@a@u).tocsr()
a,b,c=[proj(U2,t) for t in (A,B,C)]
I=sp.eye(16,format='csr'); Al=sp.kron(A,I,format='csr');Ar=sp.kron(I,A,format='csr')
Bl=sp.kron(B,I,format='csr');Br=sp.kron(I,B,format='csr')
cl=sum(sp.kron(x-A,I,format='csr')@Ar@sp.kron(x-A,I,format='csr') for x in X)/4-(Bl@Ar+Ar@Bl)/2
cr=sum(sp.kron(I,x-A,format='csr')@Al@sp.kron(I,x-A,format='csr') for x in X)/4-(Br@Al+Al@Br)/2
c3=proj(U3,cl+cr)
# local singlet projector via symmetric Dicke states
W=np.zeros((16,5))
for d in range(5):
 ids=[i for i in range(16) if bin(i).count('1')==d]; W[ids,d]=1/sqrt(len(ids))
p0=sp.eye(7)-U.T@sp.csr_matrix(W@W.T)@U
print('local carrier',m,'singlet trace',p0.diagonal().sum(),'connected C3 Frobenius',np.linalg.norm(c3.toarray()))
def embed(op,sites,N,states,index):
 k=len(sites); co=op.tocsc(); powers=7**np.arange(N-1,-1,-1); digits=(states[:,None]//powers)%7
 local=digits[:,sites]@ (7**np.arange(k-1,-1,-1)); rr=[];cc=[];vv=[]
 for j in range(7**k):
  cols=np.flatnonzero(local==j)
  if not len(cols):continue
  for p in range(co.indptr[j],co.indptr[j+1]):
   i=co.indices[p];v=co.data[p]
   if abs(v)<1e-12:continue
   delta=sum(((i//7**(k-1-t))%7-(j//7**(k-1-t))%7)*powers[s] for t,s in enumerate(sites))
   rows=index[states[cols]+delta]; ok=rows>=0
   rr.extend(rows[ok]);cc.extend(cols[ok]);vv.extend([v]*sum(ok))
 return sp.csr_matrix((vv,(rr,cc)),shape=(len(states),)*2)
def run(N,rhos):
 allst=np.arange(7**N); powers=7**np.arange(N-1,-1,-1); digits=(allst[:,None]//powers)%7; states=allst[np.asarray(m)[digits].sum(1)==0]; idx=np.full(7**N,-1);idx[states]=np.arange(len(states));
 A0=B0=C0=D0=sp.csr_matrix((len(states),)*2)
 for x in range(N):
  sites=[x,(x+1)%N]; A0=A0+embed(a,sites,N,states,idx);B0=B0+embed(b,sites,N,states,idx);C0=C0+embed(c,sites,N,states,idx)+embed(c3,[x,(x+1)%N,(x+2)%N],N,states,idx);D0=D0+embed(p0,[x],N,states,idx)
 for rho in rhos:
  H=A0-B0/rho+C0/rho**2; e,v=eigsh(H,k=2,which='SA',tol=1e-10);o=v[:,0]; q=np.asarray(m)[(states[:,None]//powers)%7]@np.exp(2j*np.pi*np.arange(N)/N)/(2*sqrt(N)); f=q*o;f-=o*np.vdot(o,f); norm=np.linalg.norm(f); u=f/norm; prev=np.zeros_like(u); beta=0; vs=[]; aa=[];bb=[]
  for _ in range(80):
   vs.append(u); w=H@u-e[0]*u-beta*prev; al=np.vdot(u,w).real;w-=al*u
   for t in vs:w-=t*np.vdot(t,w)
   bn=np.linalg.norm(w);aa.append(al)
   if bn<1e-10:break
   bb.append(bn);prev,u,beta=u,w/bn,bn
  T=np.diag(aa)+np.diag(bb[:len(aa)-1],1)+np.diag(bb[:len(aa)-1],-1); en,z=np.linalg.eigh(T); weights=norm**2*abs(z[0])**2; ok=(en>1e-9)&(weights>1e-4*norm**2); positive=en>1e-9; enp=en[positive];wp=weights[positive]; moments=[sum(wp*enp**r) for r in (-1,1,3)]; print('N',N,'rho',rho,'dim',len(states),'E0',e[0],'defect',o@(D0@o)/N,'Nvisible',N*min(en[ok]),'chi_phys',2*moments[0]/N,'eta',moments[1]**2/(moments[0]*moments[2]),'p_C20',sum(wp[enp<=20/N]*enp[enp<=20/N])/moments[1], 'residual',np.linalg.norm(H@o-e[0]*o))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=4);p.add_argument('--rho',type=float,nargs='+',default=[16,32,64,128]);args=p.parse_args();run(args.N,args.rho)
