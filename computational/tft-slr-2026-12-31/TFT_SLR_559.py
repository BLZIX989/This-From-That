import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh,cg,LinearOperator
from tft_solver import build
N=4
X,states=build(N,0,8); H1,_=build(N,1,8); E=H1-X
idx={v:i for i,v in enumerate(states)}
def shift(b,g):return sum(((b>>(4*x+f))&1)<<(4*x+(f^g)) for x in range(N) for f in range(4))
can={};orb={}
for b,h in states:
 o={shift(b,g) for g in range(4)};orb[b]=len(o);can.update({c:b for c in o})
r=[];c=[];v=[]
for i,(b,h) in enumerate(states):
 d=0
 for x in range(N):
  s=(-1)**x/2
  for f in range(4):
   for g in range(4):
    a=4*x+f;z=4*((x+1)%N)+g
    if ((b>>a)^(b>>z))&1:
     d-=s/2; q=can[b^(1<<a)^(1<<z)];r.append(idx[q,h]);c.append(i);v.append(s/2*np.sqrt(orb[b]/orb[q]))
 r.append(i);c.append(i);v.append(d)
D=coo_matrix((v,(r,c)),shape=X.shape).tocsr();assert np.max(abs((D-D.T).data),initial=0)<1e-10
for rho in [6,7,8,9,10,12,16,32,64]:
 H=X+rho*E; ev,V=eigsh(H,k=2,which='SA',tol=1e-11);ix=np.argsort(ev);e=ev[ix[0]];o=V[:,ix[0]];assert abs(ev[0]-ev[1])>1e-8
 f=D@o;f-=o*(o@f);K=LinearOperator(H.shape,matvec=lambda v:H@v-e*v+o*(o@v));u,info=cg(K,f,rtol=1e-10);assert info==0
 chi=2*f@u;print(rho,e,chi,8*(f@f)/chi,np.linalg.norm(H@o-e*o),flush=True)
