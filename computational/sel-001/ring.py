import numpy as np
from functools import reduce
from math import factorial
s=2
d=2*s+1
m=np.arange(-s,s+1,dtype=float)
p=np.diag(np.sqrt(s*(s+1)-m[:-1]*(m[:-1]+1)),-1)
S=[(p+p.T)/2,(p-p.T)/(2j),np.diag(m)]
def local(n,i,j,a):
    return reduce(np.kron,[S[a] if k in (i,j) else np.eye(d) for k in range(n)])
def run(n):
    H=np.zeros((d**n,d**n),complex)
    T=H.copy()
    for i in range(n):
        for a in range(3):
            X=local(n,i,(i+1)%n,a)
            H+=X
            T+=X*(-1 if i==n-1 and a<2 else 1)
    e=np.linalg.eigvalsh(H)
    t=np.linalg.eigvalsh(T)
    for k in range(1,n+1):
        actual=np.mean(t**k)-np.mean(e**k)
        expected=-factorial(n)*2**n*4 if k==n else 0
        assert np.isclose(actual,expected,atol=1e-7,rtol=1e-10),(n,k,actual)
    print(n, e[0],t[0],np.mean(t**n)-np.mean(e**n))
if __name__=='__main__':
    for n in (3,4): run(n)
