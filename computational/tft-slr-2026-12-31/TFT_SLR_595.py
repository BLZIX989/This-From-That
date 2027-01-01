import numpy as np,csv
from scipy.sparse.linalg import eigsh,gmres,LinearOperator
from TFT_SLR_571 import setup
from tft_solver import build

def run():
 rows=[]
 for N in [2,4]:
  X,E,P,D=setup(N); _,states=build(N,0,2*N); n=len(states)
  spin=np.array([sum((-1)**x*(2-bin((b>>(4*x))&15).count('1')) for x in range(N))/np.sqrt(N) for b,h in states])
  for rho in [9,64]:
   H=X+rho*E; ev,U=eigsh(H,k=2,which='SA',tol=1e-12); i=np.argmin(ev); e=ev[i]; o=U[:,i]; assert abs(ev[0]-ev[1])>1e-8
   for name,f in [('scalar',D@o),('vector',spin*o)]:
    f=f-o*(o@f); m0=f@f
    if m0<1e-14:continue
    K=lambda v:H@v-e*v
    m1=f@K(f)
    for L in [5.,20.]:
     u=L/N; A=LinearOperator((n,n),matvec=lambda v:K(v)-1j*u*v,dtype=complex)
     sol,info=gmres(A,f.astype(complex),rtol=1e-11,atol=1e-13); assert info==0
     res=np.linalg.norm(f-A@sol); T=(f@sol).real/(N*N*m1); err=np.sqrt(m0)*res/(N*L*m1); C=20
     row=dict(N=N,rho=rho,channel=name,dimension=n,Lambda=L,M0=m0,M1=m1,T=T,error_bound=err,p_lower=max(0,L*L/C**2*((C*C+L*L)*(T-err)-1)),p_upper=min(1,(C*C+L*L)*(T+err)),ground_residual=np.linalg.norm(K(o)))
     print(row,flush=True);rows.append(row)
 with open('TFT_SLR_595_results.csv','w',newline='') as fp:
  w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run()
