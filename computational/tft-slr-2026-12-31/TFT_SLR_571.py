#!/usr/bin/env python3
"""Exact static Feshbach response, including complementary source term."""
import argparse,csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh,cg,LinearOperator
from tft_solver import build

def setup(N):
 X,states=build(N,0,2*N); H1,_=build(N,1,2*N); E=H1-X
 idx={v:i for i,v in enumerate(states)}
 def shift(b,g,x):return (b&~(15<<(4*x)))|sum(((b>>(4*x+f))&1)<<(4*x+(f^g)) for f in range(4))
 def canon(b):
  o=[]
  for g in range(4):
   c=b
   for x in range(N):c=shift(c,g,x)
   o.append(c)
  return min(o),len(set(o))
 # zero electric orbit under independent local flag shifts and holonomy shifts
 keys={}; labels=[]; weights=[]
 for b,h in states:
  key=tuple(min((shift(b,g,x)>>(4*x))&15 for g in range(4)) for x in range(N))
  labels.append(keys.setdefault(key,len(keys)));weights.append(canon(b)[1])
 weights=np.array(weights,float); labels=np.array(labels); weights=np.sqrt(weights/np.bincount(labels,weights=weights)[labels])
 P=coo_matrix((weights,(np.arange(len(states)),labels)),shape=(len(states),len(keys))).tocsr()
 assert np.linalg.norm((E@P).data)<1e-10
 r=[];c=[];v=[]
 for i,(b,h) in enumerate(states):
  d=0; ob=canon(b)[1]
  for x in range(N):
   s=(-1)**x/np.sqrt(N)
   for f in range(4):
    for g in range(4):
     a=4*x+f;z=4*((x+1)%N)+g
     d+=s*(.25 if ((b>>a)^(b>>z))&1==0 else -.25)
     if ((b>>a)^(b>>z))&1:
      q,oq=canon(b^(1<<a)^(1<<z));r.append(idx[q,h]);c.append(i);v.append(s*.5*np.sqrt(ob/oq))
  r.append(i);c.append(i);v.append(d)
 D=coo_matrix((v,(r,c)),shape=X.shape).tocsr()
 assert np.max(abs((D-D.T).data),initial=0)<1e-10
 return X,E,P,D

def run(N,rhos,out):
 X,E,P,D=setup(N); n=X.shape[0]; p=P.shape[1]; print('dimensions',n,p,flush=True)
 def q(v):return v-P@(P.T@v)
 rows=[]
 for rho in rhos:
  H=X+rho*E; ev,U=eigsh(H,k=2,which='SA',tol=1e-12,v0=np.random.default_rng(42).normal(size=n)); ix=np.argsort(ev); e=ev[ix[0]]; o=U[:,ix[0]]; assert ev[ix[1]]-e>1e-8
  f=D@o;f-=o*(o@f)
  # Rank-one ground lift makes the full operator strictly positive; exact Schur reduction of lifted K.
  def K(v):return H@v-e*v+o*(o@v)
  def solve(op,b):
   u,info=cg(op,b,rtol=2e-11,atol=1e-13,maxiter=2000)
   if info:raise RuntimeError(info)
   return u
  full=solve(LinearOperator((n,n),matvec=K),f)
  Qop=LinearOperator((n,n),matvec=lambda v:q(K(q(v)))+P@(P.T@v))
  def R(v):return q(solve(Qop,q(v)))
  fq=q(f); y=R(fq); b=P.T@(f-K(y))
  def S(v):
   w=K(P@v);return P.T@(w-K(R(w)))
  u=solve(LinearOperator((p,p),matvec=S),b)
  direct=2*f@full; reduced=2*b@u; background=2*fq@y
  rec=P@u+R(f-K(P@u)); err=abs(direct-reduced-background)
  row=dict(N=N,rho=rho,ground=e,chi_full=direct,chi_reduced=reduced,chi_Q=background,error=err,reconstruction_residual=np.linalg.norm(K(rec)-f),ground_P_weight=np.linalg.norm(P.T@o)**2)
  assert err<1e-7; print(row,flush=True);rows.append(row)
 with open(out,'w',newline='') as fp:
  w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--N',type=int,default=4,choices=[4]);a.add_argument('--rho',type=float,nargs='+',default=[8,9,10,16,64]);a.add_argument('--out',default='TFT_SLR_571_results.csv');v=a.parse_args();run(v.N,v.rho,v.out)
