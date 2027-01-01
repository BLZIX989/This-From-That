import numpy as np,itertools
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import cg,LinearOperator,expm_multiply
from math import comb
bs=[sum(1<<i for i in c) for c in itertools.combinations(range(16),8)]; ix={b:i for i,b in enumerate(bs)}; n=len(bs)
Xs=[]
for x in range(4):
 row=[]
 for g in range(4):
  rr=[];cc=[];vv=[]
  for i,b in enumerate(bs):
   d=0
   for f in range(4):
    a=4*x+f; z=4*((x+1)%4)+(f^g)
    if ((b>>a)^(b>>z))&1:
     d-=2;rr.append(ix[b^(1<<a)^(1<<z)]);cc.append(i);vv.append(2)
   rr.append(i);cc.append(i);vv.append(d)
  row.append(coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsr())
 Xs.append(row)
H=sum(sum(row)/4 for row in Xs); B=sum(sum(A@A for A in row)/4-(sum(row)/4)@(sum(row)/4) for row in Xs)
v=np.array([(-1.)**(r:=((b&0xf0f).bit_count()))/(3*comb(8,r)) for b in bs]); q=np.array([sum((1j)**x*(2-((b>>(4*x))&15).bit_count()) for x in range(4))/4 for b in bs]); f=q*v
b0=v@(B@v); b1=np.vdot(f,B@f)/np.vdot(f,f); print('b0,b1',b0,b1,flush=True)
K=H+36*eye(n); rhs=B@v-b0*v
u,info=cg(LinearOperator((n,n),matvec=lambda x:K@x+v*np.dot(v,x)),rhs,rtol=1e-12); print('cg',info,np.linalg.norm(K@u-rhs),flush=True)
r=(K-5*eye(n))@(q*u)-(B@f)+b1*f
# residual first order centered, physical energy J=4, tau=.1
val=np.vdot(r,expm_multiply(-.4*(K-5*eye(n)),r)).real/(25*np.vdot(f,f).real)
print('variance coefficient',val,flush=True)
