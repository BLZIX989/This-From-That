"""Numerical (not interval-certified) actual 10-edge spin-2 loop, pi twist.
Tree gauge: seam Rz(pi); no constant -4 per bond included.
The basis is exact integer magnetic occupation; eigensolvers and resolvents are floating point.
Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python loop_response.py.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as la
from pathlib import Path
import json,time
N=10; S=2; P=5**np.arange(N,dtype=np.int32); L=5**N
ALL=np.arange(L,dtype=np.int32)
SUM=np.zeros(L,np.int8)
for p in P:SUM+=((ALL//p)%5).astype(np.int8)-2
def build(m,twist=True):
 b=ALL[SUM==m]; D=((b[:,None]//P)%5).astype(np.int8)-2
 ix=np.full(L,-1,np.int32);ix[b]=np.arange(len(b),dtype=np.int32)
 diag=np.sum(D*np.roll(D,-1,axis=1),axis=1,dtype=np.int32)
 rows=[np.arange(len(b),dtype=np.int32)];cols=[rows[0]];vals=[diag.astype(float)]
 for i in range(N):
  j=(i+1)%N
  for u,v in [(i,j),(j,i)]:
   z=np.flatnonzero((D[:,u]<2)&(D[:,v]>-2)).astype(np.int32)
   dst=ix[b[z]+P[u]-P[v]]
   coeff=np.sqrt((2-D[z,u])*(3+D[z,u])*(2+D[z,v])*(3-D[z,v]))/2
   # promote BEFORE products (4 factors <=36, safe int8 actually can be 36)
   rows.append(dst);cols.append(z);vals.append(coeff*(-1 if twist and i==N-1 else 1))
 H=sp.coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(b),len(b))).tocsr()
 return b,D,ix,H
def solve(m,k=2):
 b,D,ix,H=build(m); e,U=la.eigsh(H,k=k,which='SA',tol=2e-10,ncv=max(20,2*k+2),v0=np.random.default_rng(303+m).normal(size=len(b)))
 o=np.argsort(e);e=e[o];U=U[:,o];r=[float(np.linalg.norm(H@U[:,i]-e[i]*U[:,i])) for i in range(k)]
 print('sector',m,len(b),e,r,flush=True)
 return b,D,ix,H,e,U,r
def proj_solve(H,E,b,g=None):
 if g is None:A=H-E*sp.eye(H.shape[0],format='csr')
 else:
  def mv(x):return H@x-E*x+g*np.dot(g,x)
  A=la.LinearOperator(H.shape,matvec=mv,dtype=float)
  b=b-g*np.dot(g,b)
 w,info=la.cg(A,b,rtol=2e-10,atol=1e-12,maxiter=2000)
 return w,int(info),float(np.linalg.norm(A@w-b))
def main():
 t=time.time(); b,D,ix,H,e,U,r=solve(0,3); E=e[0];g=U[:,0].copy(); del U
 # Translation seam sign: shift occupations right, rotate transported spin at site 0 by pi.
 dst=ix[(b%P[-1])*5+b//P[-1]]; sign=(-1.)**D[:,-1]
 Tg=np.empty_like(g);Tg[dst]=sign*g; trans=float(np.dot(g,Tg))
 # axial response column containing all ten sites
 z=D[:,0]*g; w,info,res=proj_solve(H,E,z,g)
 cz=2*(D.T@(g*w)); del H,w,ix
 # transverse: S_j^+ g, use magnetization +1. time reversal maps opposite sector.
 b1,D1,ix1,H1,e1,U1,r1=solve(1,2);del U1,D1
 def raise_vec(j):
  ok=D[:,j]<2; v=np.zeros(len(b1));v[ix1[b[ok]+P[j]]]=np.sqrt((2-D[ok,j])*(3+D[ok,j]))*g[ok];return v
 y=raise_vec(0); w,info1,res1=proj_solve(H1,E,y)
 cx=np.array([np.dot(raise_vec(j),w) for j in range(N)])
 del H1,w,ix1
 # twisted translation maps S^x through sign at seam; fill using signed shift.
 T=np.roll(np.eye(N),1,axis=0);T[0,-1]=-1
 X=np.column_stack([np.linalg.matrix_power(T,j)@cx for j in range(N)])
 Z=np.column_stack([np.roll(cz,j) for j in range(N)])
 ans={'N':N,'spin':S,'twist':'pi','energy_no_constant':float(E),'M0_Ritz':e.tolist(),'M0_residual':r,'M1_Ritz':e1.tolist(),'M1_residual':r1,'magnetic_translation_overlap':trans,'longitudinal_column':cz.tolist(),'transverse_column':cx.tolist(),'axial_eigenvalues':np.linalg.eigvalsh((Z+Z.T)/2).tolist(),'transverse_eigenvalues':np.linalg.eigvalsh((X+X.T)/2).tolist(),'symmetry_defects':[float(np.linalg.norm(Z-Z.T)),float(np.linalg.norm(X-X.T))],'CG_info':[info,info1],'CG_residual':[res,res1],'sector_comparison':[],'seconds':time.time()-t}
 out=Path(__file__).with_name('loop_response_results.json');out.write_text(json.dumps(ans,indent=2)+'\n'); print(json.dumps(ans,indent=2),flush=True)
 # Sectors |M|>=11 excluded by H >= -60+M²/5 and exact Neel trial -40.
 for m in range(2,11):
  bb,DD,ii,HH,ee,UU,rr=solve(m,1)
  ans['sector_comparison'].append({'M':m,'ritz':float(ee[0]),'residual':rr[0]});del bb,DD,ii,HH,ee,UU
  ans['seconds']=time.time()-t;out.write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':main()
