"""Exact finite susceptibility and holonomy tests for TFT-BRIDGE-007.
Run from repo root: python computational/bridge-007/source_selection_certificate.py
Requires SymPy; original Bridge 003 geometry helpers (same repo) or --geometry-dir.
"""
import argparse,sys,json
from pathlib import Path
from itertools import product, permutations
from math import comb,gcd
from functools import reduce
from collections import deque
import sympy as s
checks=0
def ck(x):
 global checks
 assert x
 checks+=1
def basis(n,m):return [x for x in product(range(-2,3),repeat=n) if sum(x)==m]
def gram(b):return s.diag(*[s.prod(s.Rational(1,comb(4,2+x)) for x in a) for a in b])
def matrix(b,edges):
 idx={a:i for i,a in enumerate(b)};H=s.zeros(len(b))
 for i,a in enumerate(b):
  for u,v in edges:
   H[i,i]+=a[u]*a[v]
   for p,q in [(u,v),(v,u)]:
    if a[p]<2 and a[q]>-2:
     c=list(a);c[p]+=1;c[q]-=1
     H[idx[tuple(c)],i]+=s.Rational((2-a[p])*(2+a[q]),2)
 return H
def raised(b0,b1,psi,n):
 ix={a:i for i,a in enumerate(b1)};V=s.zeros(len(b1),n)
 for k,a in enumerate(b0):
  for i in range(n):
   if a[i]<2:
    c=list(a);c[i]+=1
    V[ix[tuple(c)],i]+=(2-a[i])*psi[k]
 return V
def complete_balanced(k):
 # K_{k,k} ground is maximal sublattice (spin J=2k) singlet.
 n=2*k;J=2*k;E=-J*(J+1);edges=[(i,j) for i in range(k) for j in range(k,n)]
 b0,b1=basis(n,0),basis(n,1);G0,G1=gram(b0),gram(b1)
 psi=s.Matrix([(-1)**(J-sum(x[:k]))*s.Rational(s.prod(comb(4,2+m) for m in x),comb(2*J,J+sum(x[:k]))) for x in b0])
 H0=matrix(b0,edges);H1=matrix(b1,edges)
 ck(H0*psi==E*psi);ck(H0.T*G0==G0*H0);ck(H1.T*G1==G1*H1)
 norm=(psi.T*G0*psi)[0];V=raised(b0,b1,psi,n)
 ck(V*s.ones(n,1)==s.zeros(len(b1),1))
 K=H1-E*s.eye(len(b1));sol=K.inv()*V
 ck(K*sol==V)
 C=s.simplify(V.T*G1*sol/norm)
 eta=s.Matrix([1]*k+[-1]*k);D=s.diag(*eta);M=D*C*D
 ck(C==C.T);ck(C*s.ones(n,1)==s.zeros(n,1));ck(C.rank()==n-1)
 ck(all(x>0 for x in M));ck(C*eta==sum(M[0,:])*eta)
 if k==1:ck(C==s.Matrix([[4,-4],[-4,4]]))
 return dict(graph=f'K{k},{k}',m0_dimension=len(b0),m1_dimension=len(b1),E0=E,chi=[[str(x) for x in row] for row in C.tolist()],eigenvalues={str(x):int(m) for x,m in C.eigenvals().items()},selected_vector=list(map(int,eta)),ground_norm=str(norm))
# Exact quaternion arithmetic in Z[phi], phi^2=phi+1. Scale factors
# are real and irrelevant to the SO(3) flatness test. No rounded coordinates.
Z=(0,0);ONE=(1,0)
def ad(a,b):return (a[0]+b[0],a[1]+b[1])
def ng(a):return (-a[0],-a[1])
def mu(a,b):return (a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def qcon(a):return (a[0],ng(a[1]),ng(a[2]),ng(a[3]))
def qsub(a,b):return tuple(ad(x,ng(y)) for x,y in zip(a,b))
def qmul(a,b):
 out=[Z]*4
 # Hamilton quaternion multiplication
 tab=[[(0,1),(1,1),(2,1),(3,1)],[(1,1),(0,-1),(3,1),(2,-1)],[(2,1),(3,-1),(0,-1),(1,1)],[(3,1),(2,1),(1,-1),(0,-1)]]
 for i in range(4):
  for j in range(4):
   k,sg=tab[i][j];v=mu(a[i],b[j]);out[k]=ad(out[k],v if sg==1 else ng(v))
 return tuple(out)
def compress(q):
 g=reduce(gcd,(abs(x) for a in q for x in a))
 return tuple((a//g,b//g) for a,b in q) if g else q
def geometry_test(gdir):
 sys.path.insert(0,str(gdir))
 from geometry_base import regular,chain,graph,even,sign,dot
 from twisted_certificate import V4,comp,projectivity
 verts=set()
 for i in range(4):
  for sg in [-1,1]:
   v=[Z]*4;v[i]=(2*sg,0);verts.add(tuple(v))
 verts.update(tuple((sg,0) for sg in ss) for ss in product([-1,1],repeat=4))
 for ss in product([-1,1],repeat=3):
  v=(sign((0,1),ss[0]),sign(ONE,ss[1]),sign((-1,1),ss[2]),Z)
  for p in permutations(range(4)):
   if even(p):verts.add(tuple(v[i] for i in p))
 verts=sorted(verts);ck(len(verts)==120)
 S4=list(permutations(range(4)));orb={};reps=[]
 for p in S4:
  if p not in orb:
   i=len(reps);reps.append(p)
   for h in V4:orb[comp(h,p)]=i
 ck(len(reps)==6)
 base=regular();rows=[];lift=None
 for k in (1,2,4,8,16):
  tets=chain(base,k);adj,_,_=graph(tets);N=len(tets);A=[set() for _ in range(6*N)]
  for x,nb in enumerate(adj):
   for y in nb:
    if x<y:
     p=projectivity(tets[x],tets[y])
     for i,f in enumerate(reps):
      j=orb[comp(p,f)];u=6*x+i;v=6*y+j
      A[u].add(v);A[v].add(u)
  col=[-1]*len(A);col[0]=0;parent=[-1]*len(A);parent[0]=0;todo=[0]
  for x in todo:
   for y in sorted(A[x]):
    if col[y]<0:col[y]=1-col[x];parent[y]=x;todo.append(y)
    else:ck(col[x]!=col[y])
  ck(len(todo)==6*N);ck(col.count(0)==col.count(1)==3*N)
  rows.append(dict(N=N,lift_nodes=6*N,edges=sum(map(len,A))//2,bipartition=[col.count(0),col.count(1)]))
  if k==1:lift=(A,parent,tets)
 A,parent,tets=lift
 # For regular tetrahedra the center is proportional to the vertex sum,
 # all sums have equal squared norm; this matches normalized circumcenters.
 cs=[tuple(reduce(ad,(verts[i][d] for i in t),Z) for d in range(4)) for t in tets]
 ck(len(set(dot(v,v) for v in cs))==1)
 def edge(x,y):
  return compress(qmul(qcon(cs[y]),qsub(cs[x],cs[y])))
 def pathroot(u):
  a=[u]
  while u!=0:u=parent[u];a.append(u)
  return a
 def cycle(u,v):
  a=pathroot(u);b=pathroot(v);anc=set(a);w=next(x for x in b if x in anc)
  return a[:a.index(w)+1]+list(reversed(b[:b.index(w)]))
 witness=None;tested=0
 for u,nb in enumerate(A):
  for v in sorted(nb):
   if u>=v or parent[u]==v or parent[v]==u:continue
   p=cycle(u,v);q=(ONE,Z,Z,Z)
   ck(all(y in A[x] for x,y in zip(p,p[1:]+p[:1])))
   for x,y in zip(p,p[1:]+p[:1]):q=compress(qmul(edge(x//6,y//6),q))
   tested+=1
   if any(a!=Z for a in q[1:]):
    witness=dict(lift_cycle=p,base_cycle=[v//6 for v in p],length=len(p),quaternion_Zphi=[list(a) for a in q],note='real scalar normalization suppressed; nonzero imaginary part implies nonidentity SO(3) holonomy')
    break
  if witness:break
 return dict(geometry_rows=rows,nonflat_witness=witness,cycles_tested=tested)
def main():
 p=argparse.ArgumentParser();p.add_argument('--geometry-dir',type=Path,default=Path(__file__).resolve().parents[1]/'bridge-003');p.add_argument('--output',type=Path,default=Path(__file__).with_name('source_selection_results.json'));a=p.parse_args()
 d=[complete_balanced(k) for k in (1,2)]
 g=geometry_test(a.geometry_dir)
 result=dict(exact_assertions=checks,finite_susceptibility=d,geometry=g)
 a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
