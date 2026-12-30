"""Exact based holonomy axis obstruction for TFT-BRIDGE-008.
Run from repo root: python computational/bridge-008/holonomy_axes.py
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
 for k in (1,):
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
 witnesses=[];tested=0
 for u,nb in enumerate(A):
  for v in sorted(nb):
   if u>=v or parent[u]==v or parent[v]==u:continue
   p=list(reversed(pathroot(u)))+pathroot(v)
   q=(ONE,Z,Z,Z)
   ck(p[0]==p[-1]==0 and all(y in A[x] for x,y in zip(p,p[1:])))
   for x,y in zip(p,p[1:]):q=compress(qmul(edge(x//6,y//6),q))
   tested+=1
   if not any(a!=Z for a in q[1:]):continue
   w=dict(lift_walk=p,length=len(p)-1,quaternion_Zphi=q)
   if not witnesses:witnesses.append(w);continue
   a=witnesses[0]['quaternion_Zphi'][1:];b=q[1:]
   cross=tuple(ad(mu(a[(i+1)%3],b[(i+2)%3]),ng(mu(a[(i+2)%3],b[(i+1)%3]))) for i in range(3))
   if any(c!=Z for c in cross):witnesses.append(w);break
  if len(witnesses)==2:break
 ck(len(witnesses)==2)
 a,b=[w['quaternion_Zphi'][1:] for w in witnesses]
 orth=reduce(ad,(mu(x,y) for x,y in zip(a,b)),Z)
 ck(orth==Z and all(w['quaternion_Zphi'][0]==Z for w in witnesses))
 return dict(geometry_rows=rows,root=0,witnesses=witnesses,cross_Zphi=cross,dot_Zphi=orth,cycles_tested=tested,exact_assertions=checks)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--geometry-dir',type=Path,default=Path(__file__).resolve().parents[1]/'bridge-003');a=p.parse_args()
 r=geometry_test(a.geometry_dir);Path(__file__).with_name('holonomy_axes_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
