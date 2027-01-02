"""Exact rational residual Schur bounds, inertia and gauge-null variational reduction."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'exact-certificates'))
from exact import Q,matrix,symmetric,transpose,mm,mv,quad,eye,affine,psd,rational

def scale(a,k): return [[k*x for x in r] for r in a]
def add(a,b): return affine(a,b,Q(1))
def sub(a,b): return affine(a,b,Q(-1))
def zero(a):return all(x==0 for row in a for x in row)
def inertia(a):
    """Exact congruence inertia (negative,zero,positive), including zero pivots."""
    a=symmetric(a);counts=[0,0,0]
    while a:
        n=len(a);p=next((i for i in range(n) if a[i][i]),None)
        if p is None:
            pair=next(((i,j) for i in range(n) for j in range(i+1,n) if a[i][j]),None)
            if pair is None:counts[1]+=n;break
            p,j=pair
            # replace basis vector e_p by e_p+e_j (invertible shear)
            b=[row[:] for row in a]
            for k in range(n):
                if k!=p:b[p][k]=b[k][p]=a[p][k]+a[j][k]
            b[p][p]=2*a[p][j]
            a=b
        d=a[p][p];counts[0 if d<0 else 2]+=1
        idx=[i for i in range(n) if i!=p]
        a=[[a[i][j]-a[i][p]*a[p][j]/d for j in idx] for i in idx]
    return tuple(counts)

def schur_bounds(a,b,c,z,gamma,Gamma):
    """A - B C^-1 B^T enclosed using trial Z, where B is r x q and Z is q x r."""
    a=symmetric(a);b=matrix(b);c=symmetric(c);z=matrix(z)
    gamma,Gamma=map(rational,(gamma,Gamma))
    if gamma<=0 or gamma>Gamma:raise ValueError('invalid complement bounds')
    if not psd(affine(c,eye(len(c)),-gamma))['psd'] or not psd(affine(scale(c,-1),eye(len(c)),Gamma))['psd']:
        raise ValueError('complement enclosure not certified')
    if len(b)!=len(a) or len(b[0])!=len(c) or len(z)!=len(c) or len(z[0])!=len(a):raise ValueError('block shape')
    r=sub(transpose(b),mm(c,z));rr=mm(transpose(r),r)
    u=sub(add(mm(b,z),transpose(mm(b,z))),mm(transpose(z),mm(c,z)))
    base=sub(a,u)
    lo=affine(base,rr,-1/gamma);hi=affine(base,rr,-1/Gamma)
    return {'lo':lo,'hi':hi,'residual':r,'negative_count_interval':[inertia(hi)[0],inertia(lo)[0]]}

def singular_reduce(a,b,c,u,n):
    """Gauge-null quotient: U,N complete independent orthogonal bases of range/kernel C.
    If B N!=0, return an explicit affine descent direction; otherwise reduce exactly.
    """
    a=symmetric(a);b=matrix(b);c=symmetric(c);u=matrix(u);n=matrix(n)
    k=len(c)
    if len(b)!=len(a) or len(b[0])!=k or len(u)!=k or len(n)!=k or len(u[0])+len(n[0])!=k:
        raise ValueError('invalid quotient dimensions')
    if not zero(mm(c,n)) or not zero(mm(transpose(u),n)):raise ValueError('invalid kernel decomposition')
    for v in [u,n]:
        if psd(mm(transpose(v),v)).get('rank')!=len(v[0]):raise ValueError('dependent basis')
    d=mm(transpose(u),mm(c,u))
    if psd(d).get('rank')!=len(d):raise ValueError('complement must be positive')
    bn=mm(b,n)
    if not zero(bn):
        i,j=next((i,j) for i,row in enumerate(bn) for j,x in enumerate(row) if x)
        direction=[-n[k][j]*(1 if bn[i][j]>0 else -1) for k in range(len(n))]
        return {'status':'unbounded','retained':i,'direction':direction,'linear_coefficient':2*mv(b,direction)[i]}
    # Use exact solve on the positive complement; no pseudoinverse approximation.
    rhs=mm(transpose(u),transpose(b))
    z=solve(d,rhs)
    lift=scale(mm(u,z),Q(-1))
    reduced=add(a,mm(b,lift))
    return {'status':'reduced','hessian':reduced,'lift':lift,'inertia':inertia(reduced)}

def solve(a,b):
    a=matrix(a);b=matrix(b);n=len(a)
    if len(a[0])!=n or len(b)!=n:raise ValueError('invalid solve')
    aug=[x+y for x,y in zip(a,b,strict=True)]
    for j in range(n):
        k=next((k for k in range(j,n) if aug[k][j]),None)
        if k is None:raise ValueError('singular system')
        aug[j],aug[k]=aug[k],aug[j];p=aug[j][j]
        aug[j]=[x/p for x in aug[j]]
        for k in range(n):
            if k!=j:
                x=aug[k][j]
                aug[k]=[v-x*w for v,w in zip(aug[k],aug[j],strict=True)]
    z=[r[n:] for r in aug]
    assert mm(a,z)==b
    return z
