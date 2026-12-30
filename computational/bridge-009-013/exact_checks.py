import sympy as s
from itertools import combinations
from pathlib import Path
spin=2
Splus=s.zeros(5)
for m in range(-2,2): Splus[m+3,m+2]=s.sqrt(6-m*(m+1))
Sminus=Splus.T
S=[(Splus+Sminus)/2,(Splus-Sminus)/(2*s.I),s.diag(*range(-2,3))]
I=s.eye(5)
A=[s.kronecker_product(x,I) for x in S]; B=[s.kronecker_product(I,x) for x in S]
zero=s.zeros(25)
def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),zero)
def cross(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
H=dot(A,B); C=cross(A,B)
def comm(x,y): return x*y-y*x
def eq(X,Y):
    return all(s.simplify(z)==0 for z in X-Y)
# A homogeneous quadratic identity is determined by unit vectors and their pair sums.
unit=[s.eye(6)[:,i] for i in range(6)]
probes=unit+[u+v for u,v in combinations(unit,2)]
for x in probes:
    u=s.Matrix(x[:3]);v=s.Matrix(x[3:]);d=u-v
    O=dot(u,A)+dot(v,B)
    assert eq(comm(H,O),s.I*dot(d,C))
    rhs=-(d.dot(d))*H+dot(d,A)*dot(d,B)+dot(u.cross(v),C)
    assert eq(comm(O,comm(H,O)),rhs)
print('PASS: exact spin-2 single and double commutators, 21 polynomial coefficient probes')
for N in (4,6,8,10):
    L=s.zeros(N)
    for i in range(N):
        j=(i+1)%N
        L[i,i]+=1;L[j,j]+=1
        L[i,j]-=(-1 if i==N-1 else 1);L[j,i]=L[i,j]
    z=s.symbols('z')
    # Characteristic polynomial of signed cycle: 2[T_N((2-z)/2)+1] for even N.
    assert s.expand(L.charpoly(z).as_expr()-2*(s.chebyshevt(N,(2-z)/2)+1))==0
    print(f'PASS: N={N} antiperiodic connection characteristic polynomial')
