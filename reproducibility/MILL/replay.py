#!/usr/bin/env python3
"""Exact finite tests. Not proof of a continuum limit or a Millennium closure."""
import itertools as it
import json
from fractions import Fraction as Q
from pathlib import Path

# Arithmetic in Z[phi], phi^2=phi+1. Vertices scaled by 2.
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def mul(x,y): return (x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def neg(x): return (-x[0],-x[1])
O=(0,0); ONE=(1,0)
def dot(x,y):
 a=O
 for u,v in zip(x,y):a=add(a,mul(u,v))
 return a
def parity(p):return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))%2
def poly600():
 verts=set()
 for i in range(4):
  for s in [-2,2]:verts.add(tuple((s,0) if j==i else O for j in range(4)))
 for s in it.product([-1,1],repeat=4):verts.add(tuple((j,0) for j in s))
 for signs in it.product([-1,1],repeat=3):
  a=[O,(signs[0],0),(0,signs[1]),(-signs[2],signs[2])]
  for p in it.permutations(range(4)):
   if not parity(p):verts.add(tuple(a[i] for i in p))
 verts=sorted(verts);assert len(verts)==120 and all(dot(x,x)==(4,0) for x in verts)
 return len(verts),[(i,j) for i,j in it.combinations(range(len(verts)),2) if dot(verts[i],verts[j])==(0,2)]
def gf2rank(columns):
 basis={}
 for x in columns:
  while x:
   i=x.bit_length()-1
   if i in basis:x^=basis[i]
   else:basis[i]=x;break
 return len(basis)
def complex3(n,edges):
 adj=[set() for _ in range(n)]
 for a,b in edges:adj[a].add(b);adj[b].add(a)
 tri=[(a,b,c) for a,b in edges for c in sorted(adj[a]&adj[b]) if c>b]
 tet=[(a,b,c,d) for a,b,c in tri for d in sorted(adj[a]&adj[b]&adj[c]) if d>c]
 faces=[[(i,) for i in range(n)],edges,tri,tet]
 ranks=[]; bounds=[]
 for k in range(1,4):
  ix={v:i for i,v in enumerate(faces[k-1])}
  bs=[{ix[s[:j]+s[j+1:]]:(-1)**j for j in range(k+1)} for s in faces[k]]
  ranks.append(gf2rank([sum(1<<j for j in b) for b in bs])); bounds.append(bs)
 for k in (1,2):
  for b in bounds[k]:
   comp={}
   for i,s in b.items():
    for j,t in bounds[k-1][i].items():comp[j]=comp.get(j,0)+s*t
   assert not any(comp.values())
 # prove connected dual and top cycle, giving upper bound rank d3 <= T-1.
 incidence=[[] for _ in tri]
 for i,b in enumerate(bounds[2]):
  for j,s in b.items():incidence[j].append((i,s))
 assert all(len(l)==2 for l in incidence)
 nbr=[[] for _ in tet]
 for ((i,s),(j,t)) in incidence:nbr[i].append((j,-s*t));nbr[j].append((i,-s*t))
 orient={0:1};queue=[0]
 for i in queue:
  for j,s in nbr[i]:
   val=orient[i]*s
   if j in orient:assert orient[j]==val
   else:orient[j]=val;queue.append(j)
 assert len(orient)==len(tet)
 f=list(map(len,faces));assert ranks==[f[0]-1,f[1]-f[0]+1,f[3]-1]
 # integer ranks >= GF2 ranks; d^2=0 plus connected oriented top cycle yield matching upper bounds.
 assert sum((-1)**i*x for i,x in enumerate(f))==0
 return {'f_vector':f,'boundary_ranks_Q':ranks,'betti_Q':[1,0,0,1],'signed_boundary_squared_zero':True,'oriented_top_cycle':True}
def counts(p,a,b):
 assert (4*a**3+27*b*b)%p
 return 1+sum((y*y-x*x*x-a*x-b)%p==0 for x in range(p) for y in range(p))
def run():
 out={}
 # finite gauge average for a Z2 action on a two element orbit
 P=[[Q(1,2)]*2 for _ in range(2)]
 assert [[sum(P[i][k]*P[k][j] for k in range(2)) for j in range(2)] for i in range(2)]==P
 out['YM']={'projector':'[[1/2,1/2],[1/2,1/2]]','idempotent':True,'scope':'finite Z2 example, not compact simple continuum'}
 # Galerkin antisymmetric transfer with exact rational amplitudes, plus explicit Fourier triad geometry
 k,l,m=(1,0,0),(0,1,0),(-1,-1,0)
 u,v,w=(0,1,1),(1,0,1),(1,-1,0)
 ip=lambda x,y:sum(a*b for a,b in zip(x,y))
 assert tuple(sum(x) for x in zip(k,l,m))==(0,0,0)
 assert all(ip(a,b)==0 for a,b in [(k,u),(l,v),(m,w)])
 # triad advection contribution cancels in pairs by divergence-free dot identity
 K=[k,l,m];V=[u,v,w]
 transfers=[ip(V[i],K[j])*ip(V[j],V[k]) for i,j,k in it.permutations(range(3))]
 assert sum(transfers)==0
 out['NS']={'wavevectors':K,'polarizations':V,'six_transfer_terms':transfers,'sum':sum(transfers)}
 e1=[0,1,1,2];e2=[1,1,2,2];z=Q(1,10)
 Z=lambda a:sum(z**x for x in a)
 assert Z(e1)>Z(e2)
 out['PNP']={'energy_sat':e1,'energy_unsat':e2,'Z_sat':str(Z(e1)),'Z_unsat':str(Z(e2)),'scope':'exact partition functions; enumeration not polynomial algorithm'}
 a,b,x,y=Q(2),Q(3),Q(1,2),Q(1,3)
 d=(a+b)*(a*x*x+b*y*y)-(a*x+b*y)**2
 assert d==a*b*(x-y)**2>0
 out['RH']={'two_atom_hankel_determinant':str(d),'scope':'positive finite measure, not zeta realization'}
 p5=complex3(5,list(it.combinations(range(5),2)))
 p16=complex3(8,[(i,j) for i,j in it.combinations(range(8),2) if i//2!=j//2])
 n,e=poly600();p600=complex3(n,e)
 assert [x['f_vector'] for x in (p5,p16,p600)]==[[5,10,10,5],[8,24,32,16],[120,720,1200,600]]
 out['HC']={'simplicial_complexes':{'5-cell':p5,'16-cell':p16,'600-cell':p600},'scope':'rational homology of boundary complexes, not projective algebraic cycles'}
 out['PC']={'same_boundary_complexes':'HC','round_R3_V2_over_pi4':864,'scope':'exact sphere scaling, known boundary sphere topology not inferred from Betti numbers'}
 out['BSD']={'curve':'y^2=x^3-x','local_counts':[{'p':p,'N':counts(p,-1,0),'a_p':p+1-counts(p,-1,0)} for p in [3,5,7,11,13,17,19]],'scope':'good-prime point counts, no analytic rank'}
 # Exact scalar signed holonomy cycle bound: r=1, alpha=4, d<=N-1.
 for N in [3,4,8,16,32,64,128]:
  actual_bound=Q(1,2*N*((N-1)+3*Q(2*N-1,4)))
  assert N*N*actual_bound>=Q(1,2*(1+Q(9,4)))
 out['LSR']={'signed_cycle_alpha':4,'uniform_scaled_lower_bound':str(Q(1,2*(1+Q(9,4)))),'checked_N':[3,4,8,16,32,64,128],'sector_scalar_counterexample':[1,4],'scope':'exact bound arithmetic, not original-law refinement'}
 return out
if __name__=='__main__':
 print(json.dumps(run(),sort_keys=True,indent=2))
