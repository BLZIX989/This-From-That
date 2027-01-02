"""Small dense exact-rational certificates (no binary floating arithmetic).
A rejection witness is explicit. Large sparse systems need a different backend.
"""
from fractions import Fraction as Q

def rational(x):
    if isinstance(x, (float, bool)):
        raise TypeError("use integer, Fraction or exact rational string")
    return Q(x)

def matrix(a):
    out = [[rational(x) for x in row] for row in a]
    if not out or not out[0] or any(len(row) != len(out[0]) for row in out):
        raise ValueError("nonempty rectangular matrix required")
    return out

def symmetric(a):
    a = matrix(a)
    if len(a) != len(a[0]) or any(a[i][j] != a[j][i] for i in range(len(a)) for j in range(i)):
        raise ValueError("symmetric matrix required")
    return a

def transpose(a): return list(map(list, zip(*a)))
def dot(a,b): return sum((x*y for x,y in zip(a,b,strict=True)), Q(0))
def mv(a,v): return [dot(row,v) for row in a]
def mm(a,b): return [[dot(row,col) for col in transpose(b)] for row in a]
def quad(a,v): return dot(v,mv(a,v))
def eye(n): return [[Q(i==j) for j in range(n)] for i in range(n)]
def affine(a,b,k,eps=0):
    if len(a)!=len(b) or len(a[0])!=len(b[0]): raise ValueError("shape mismatch")
    return [[x+k*y+(eps if i==j else 0) for j,(x,y) in enumerate(zip(r,s,strict=True))]
            for i,(r,s) in enumerate(zip(a,b,strict=True))]

def psd(a):
    """Exact symmetric PSD by pivoted congruence; rank if PSD, else witness."""
    a=symmetric(a)
    def solve(a):
        n=len(a)
        if not n: return 0,None
        for i in range(n):
            if a[i][i]<0:
                return None,[Q(j==i) for j in range(n)]
        for i in range(n):
            if a[i][i]==0:
                for j in range(n):
                    if a[i][j]!=0:
                        w=[Q(0)]*n
                        w[i]=-(a[j][j]+1)/(2*a[i][j]);w[j]=Q(1)
                        return None,w
        p=next((i for i in range(n) if a[i][i]>0),None)
        if p is None: return 0,None
        idx=[i for i in range(n) if i!=p]
        c=[a[p][i] for i in idx]
        schur=[[a[i][j]-a[p][i]*a[p][j]/a[p][p] for j in idx] for i in idx]
        rank,w=solve(schur)
        if w is None: return rank+1,None
        z=[Q(0)]*n
        z[p]=-dot(c,w)/a[p][p]
        for i,x in zip(idx,w,strict=True): z[i]=x
        return None,z
    rank,w=solve(a)
    if w is not None:
        val=quad(a,w)
        if val>=0: raise ArithmeticError("invalid negative witness")
        return {"psd":False,"witness":w,"quadratic_form":val}
    return {"psd":True,"rank":rank}

def realify(real,imag):
    """Hermitian R+iI -> real symmetric block [[R,-I],[I,R]]."""
    r=symmetric(real);s=matrix(imag);n=len(r)
    if len(s)!=n or len(s[0])!=n or any(s[i][j]!=-s[j][i] for i in range(n) for j in range(n)):
        raise ValueError("imaginary part must be skew-symmetric")
    return [r[i]+[-x for x in s[i]] for i in range(n)]+[s[i]+r[i] for i in range(n)]

def generalized_lower_bound(h,g,bound):
    h=symmetric(h);g=symmetric(g);bound=rational(bound)
    t=psd(g)
    if not t["psd"] or t["rank"]!=len(g):
        raise ValueError("positive definite metric required")
    return psd(affine(h,g,-bound))

def complete_complement_gap(h,ground,complement,g):
    """Certify a real symmetric full-space gap with explicit complete bases.
    Ground and complement are matrices of columns. Both subspaces nonempty.
    """
    h=symmetric(h);u=matrix(ground);v=matrix(complement);g=rational(g)
    n=len(h)
    if len(u)!=n or len(v)!=n or len(u[0])+len(v[0])!=n or g<=0:
        raise ValueError("complete nonempty bases and positive candidate gap required")
    for x in (u,v):
        r=psd(mm(transpose(x),x))
        if not r["psd"] or r["rank"]!=len(x[0]): raise ValueError("dependent basis")
    if any(x for row in mm(h,u) for x in row): raise ValueError("ground basis is not in kernel")
    if any(x for row in mm(transpose(u),v) for x in row): raise ValueError("bases not orthogonal")
    return generalized_lower_bound(mm(transpose(v),mm(h,v)),mm(transpose(v),v),g)

def exp_bracket(x,n):
    """For x>=0 and integer n>x: (1-x/n)^n <= exp(-x) <= (1+x/n)^(-n)."""
    x=rational(x)
    if not isinstance(n,int) or isinstance(n,bool) or n<=0 or x<0 or n<=x:
        raise ValueError("require integer n>x>=0")
    return (1-x/n)**n, 1/(1+x/n)**n

def gram_decay(g0,gt,g,t,n=64,eps=0):
    """Three-way rational test of Gt <= exp(-g*t)G0 + eps I.
    Does not establish source density, completeness, or continuum convergence.
    """
    g,t,eps=map(rational,(g,t,eps))
    if g<=0 or t<=0 or eps<0: raise ValueError("positive gap/time and nonnegative error required")
    g0=symmetric(g0);gt=symmetric(gt)
    if not psd(g0)["psd"] or not psd(gt)["psd"]: raise ValueError("both Grams must be PSD")
    lo,hi=exp_bracket(g*t,n)
    lower=psd(affine([[-x for x in row] for row in gt],g0,lo,eps))
    if lower["psd"]: return {"status":"certified","exp_lower":lo,"exp_upper":hi}
    upper=psd(affine([[-x for x in row] for row in gt],g0,hi,eps))
    if not upper["psd"]:
        return {"status":"refuted","exp_lower":lo,"exp_upper":hi,"witness":upper["witness"],
                "upper_quadratic_form":upper["quadratic_form"]}
    return {"status":"inconclusive","exp_lower":lo,"exp_upper":hi}

def gram_decay_adaptive(g0,gt,g,t,n=16,max_n=4096,eps=0):
    """Double rational bracket resolution until decision or explicit cap."""
    x=rational(g)*rational(t)
    if not isinstance(n,int) or not isinstance(max_n,int) or n<=0 or max_n<n:
        raise ValueError("positive integer bracket limits required")
    while n<=x and n<max_n:
        n=min(2*n,max_n)
    if n<=x: raise ValueError("bracket cap must exceed g*t")
    trace=[]
    while True:
        r=gram_decay(g0,gt,g,t,n,eps)
        trace.append({"n":n,"status":r["status"],"exp_lower":r["exp_lower"],"exp_upper":r["exp_upper"]})
        if r["status"]!="inconclusive" or n==max_n:
            return {**r,"n":n,"attempts":trace}
        if 2*n>max_n:
            # Only doubling preserves the explicit nesting proof; stop if cap prevents it.
            return {**r,"n":n,"attempts":trace}
        n*=2
