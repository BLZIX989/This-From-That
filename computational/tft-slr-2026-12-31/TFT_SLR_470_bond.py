import numpy as np
import sympy as s
from math import comb
# Exact integer arithmetic, 8 spin-half flags, no intermediate spin truncation.
X=[]
for g in range(4):
 a=np.zeros((256,256),dtype=np.int64)
 for b in range(256):
  for f in range(4):
   j=4+(f^g)
   if ((b>>f)^(b>>j))&1:
    a[b,b]-=2;a[b^(1<<f)^(1<<j),b]+=2
 X.append(a)
A4=sum(X); M16=4*sum(x@x for x in X); B16=M16-A4@A4
C128=32*sum(x@x@x for x in X)-2*(A4@M16+M16@A4)+2*A4@A4@A4-(B16@A4+A4@B16)
U=np.zeros((256,25),dtype=np.int64)
for b in range(256):
 p=bin(b&15).count('1');q=bin(b>>4).count('1');U[b,5*p+q]=1
G=s.diag(*[s.Rational(1,comb(4,p)*comb(4,q)) for p in range(5) for q in range(5)])
def block(M,scale):return G*s.Matrix(U.T@M@U)/scale
L=block(A4,4)+4*s.eye(25); B=block(B16,16); M=block(B16@B16,256)-B*B; C=block(C128,128)
ls=[-6,-5,-3,0,4]; rows=[]
for j,l in enumerate(ls):
 P=s.eye(25)
 for k in ls:
  if k!=l:P=P*(L-k*s.eye(25))/(l-k)
 vals=[s.trace(P*T)/(2*j+1) for T in (B,M,C)]
 assert all(P*T==v*P for T,v in zip((B,M,C),vals))
 rows.append(vals);print(j,l,*vals)
x=s.Symbol('L')
for i,name in enumerate(['B','mixing norm','C']):print(name,s.factor(s.interpolate([(l,rows[j][i]) for j,l in enumerate(ls)],x)))
