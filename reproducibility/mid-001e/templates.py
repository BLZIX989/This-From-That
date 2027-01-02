import itertools as it
from collections import defaultdict,Counter
import numpy as np
from math import gcd
from functools import reduce
D=np.array([[1,0,0],[-1,1,0],[0,-1,1],[0,0,-1]],dtype=int)
E=np.eye(3,dtype=int)
def prim(v):
 g=reduce(gcd,map(abs,v));assert g
 return tuple(int(x)//g for x in v)
def cell(a,perm):
 x=np.zeros(3,dtype=int);vs=[tuple(a)]
 for h in perm:x+=E[h];vs.append(tuple(a+D@x))
 return tuple(vs)
def ring(a,perm,j):
 root=cell(a,perm);x=np.array(root[j]);y=np.array(root[j+2])
 h,k=perm[j:j+2];c=next(t for t in range(3) if t not in (h,k))
 cells=[]
 for s in it.product(*[(-1,1) if x[t]==y[t]==0 else (1,) for t in range(4)]):
  for i,l in [(h,k),(k,h)]:
   for vs in [cell(x,(i,l,c)),cell(x-D@E[c],(c,i,l))]:
    if min(min(v) for v in vs)<0:continue
    cells.append(tuple(tuple(int(v[t])*s[t] for t in range(4)) for v in vs))
 assert len(cells)==4 and len(set(cells))==4,(a,perm,j,len(cells))
 cells.sort()
 raw=[];faces=defaultdict(list);edges=[];diag=[]
 for b,vs in enumerate(cells):
  ctr=5*np.sum(vs,axis=0)
  raw.extend(ctr-4*np.array(vs))
  for i,l in it.combinations(range(4),2):edges.append((4*b+i,4*b+l))
  for i in range(4):
   fac=set(vs)-{vs[i]}
   if tuple(x) in fac and tuple(y) in fac:faces[tuple(sorted(fac))].append(4*b+i)
   else:diag.append(4*b+i)
 for f,inc in faces.items():
  assert len(inc)==2
  edges.append(tuple(sorted(inc)))
 assert len(edges)==28 and len(diag)==8
 return tuple(sorted(diag)),tuple((u,v,prim(raw[u]-raw[v])) for u,v in sorted(edges))
def templates():
 T={}
 for a in it.product(range(4),repeat=4):
  F=tuple(i for i,x in enumerate(a) if x==3)
  if not F:continue
  for perm in it.permutations(range(3)):
   if min(min(v) for v in cell(np.array(a),perm))<0:continue
   r0,r1=(ring(np.array(a),perm,j) for j in (0,1))
   rr=tuple(sorted((r0,r1)));key=(F,rr)
   T.setdefault(key,(a,perm))
 return T
def standard_ring(a,perm,j,p):
    """Same four-cell star as ring(), augmented by the exact flag maps."""
    root=cell(a,perm);x=np.array(root[j]);y=np.array(root[j+2])
    h,k=perm[j:j+2];c=next(t for t in range(3) if t not in (h,k))
    cells=[]
    for s in it.product(*[(-1,1) if x[t]==y[t]==0 else (1,) for t in range(4)]):
        for i,l in [(h,k),(k,h)]:
            for vs in [cell(x,(i,l,c)),cell(x-D@E[c],(c,i,l))]:
                if min(min(v) for v in vs)<0:continue
                cells.append(tuple(tuple(int(v[t])*s[t] for t in range(4)) for v in vs))
    assert len(cells)==4 and len(set(cells))==4
    cells.sort();raw=[];faces=defaultdict(list);edges=[];diag=[]
    for b,vs in enumerate(cells):
        ctr=5*np.sum(vs,axis=0);raw.extend(ctr-4*np.array(vs))
        for i,l in it.combinations(range(4),2):edges.append((4*b+i,4*b+l,p.trans(i,l)))
        for i in range(4):
            fac=set(vs)-{vs[i]}
            if tuple(x) in fac and tuple(y) in fac:faces[tuple(sorted(fac))].append(4*b+i)
            else:diag.append(4*b+i)
    for f,inc in faces.items():
        assert len(inc)==2
        u,v=sorted(inc);edges.append((u,v,p.projectivity(cells[u//4],cells[v//4])))
    out=tuple(sorted(diag)),tuple((u,v,prim(raw[u]-raw[v]),f) for u,v,f in sorted(edges))
    assert (out[0],tuple((u,v,d) for u,v,d,_ in out[1]))==ring(a,perm,j)
    return out

def standard_templates(p):
    T={}
    for a in it.product(range(4),repeat=4):
        F=tuple(i for i,x in enumerate(a) if x==3)
        if not F:continue
        for perm in it.permutations(range(3)):
            if min(min(v) for v in cell(np.array(a),perm))<0:continue
            rr=tuple(sorted(standard_ring(np.array(a),perm,j,p) for j in (0,1)))
            T.setdefault((F,rr),(a,perm))
    return T
