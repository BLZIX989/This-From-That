"""Exact symbolic/rational checks accompanying TFT GRSM bridge manuscript.
Not a Lean proof, continuum existence proof, or numerical claim about nature.
Requires Python 3 and SymPy. No external data or network.
"""
import itertools as it
import sympy as s
from fractions import Fraction as F
from math import comb

def check(name, predicate):
    if not bool(predicate):
        raise AssertionError(name)
    print("PASS", name)

# B001: oriented simplex chain complex, exact integer matrices
for n in (3,4,5,6):
    faces={k:list(it.combinations(range(n),k+1)) for k in range(n)}
    d={}
    for k in range(n-1):
        d[k]=s.zeros(len(faces[k+1]),len(faces[k]))
        for i,face in enumerate(faces[k+1]):
            for j in range(k+2):
                d[k][i,faces[k].index(face[:j]+face[j+1:])]=(-1)**j
    for k in range(n-2):
        check(f"B001 n={n} d{k+1}d{k}=0",d[k+1]*d[k]==s.zeros(d[k+1].rows,d[k].cols))
    check(f"B001 n={n} graph Laplacian",d[0].T*d[0]==n*s.eye(n)-s.ones(n))

# B002: representative link covariance and ordered Wilson loop on finite group
X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1); I=s.eye(2)
g=[I,X,Z]; U=[Z,X,X*Z]
W=U[2]*U[1]*U[0]
Up=[g[(i+1)%3]*U[i]*g[i].inv() for i in range(3)]
check("B002 loop transforms by conjugation", Up[2]*Up[1]*Up[0]==g[0]*W*g[0].inv())

# B003: V4 acting regularly by XOR with the group-averaged projector.
M=[]
for j in range(4):
    M.append(s.Matrix(4,4,lambda r,c:int(r==c^j)))
P=sum(M,s.zeros(4))/4
check("B003 V4 projection",P*P==P and P.T==P and P.rank()==1)
H=3*s.eye(4)-M[1]-M[2]-M[3]
check("B003 invariant Hamiltonian commutation",H*P==P*H)

# B004: symbolic double commutator and rational exact example with r=e^{-s}
e1,e2,e3,r=s.symbols('e1 e2 e3 r',real=True)
H=s.diag(e1,e2,e3); R=s.Matrix(3,3,lambda i,j:s.Symbol(f'r{i}{j}'))
double=H*(H*R-R*H)-(H*R-R*H)*H
check("B004 symbolic double commutator", all(s.expand(double[i,j]-(H[i,i]-H[j,j])**2*R[i,j])==0 for i in range(3) for j in range(3)))
E=[0,1,1,3]
p,q=s.symbols('p q',positive=True)
check("B004 semigroup monomial factors (integer energy differences)",all(s.expand(p**((x-y)**2)*q**((x-y)**2)-(p*q)**((x-y)**2))==0 for x in E for y in E))
Fmat=s.Matrix(4,4,lambda i,j:s.Rational(1,2)**((E[i]-E[j])**2))
check("B004 Gaussian Schur matrix example PSD", all(Fmat.extract(J,J).det()>=0 for n in range(1,5) for J in it.combinations(range(4),n)))

# B005: direct and relaxed Hessian with exact rational coefficients
A=s.diag(3,4); D=s.diag(2,5); C=s.Matrix([[1,2],[0,1]])
S=A-C.T*D.inv()*C
x,y=s.symbols('x y'); qv=s.Matrix([x,y])
bv=-D.inv()*C*qv
energy=(qv.T*A*qv+2*bv.T*C*qv+bv.T*D*bv)[0]/2
check("B005 exact reduced Hessian",s.hessian(energy,(x,y))==S)
check("B005 directional positivity not full positivity",s.eye(2)-s.diag(0,2)**2==s.diag(1,-3))

# B006: construct Ward-null quadratic K with a nontrivial b component
D=s.diag(2,3); C=s.Matrix([[2,1],[1,0]])
S=s.diag(0,4); A=S+C.T*D.inv()*C
Rq=s.Matrix([1,0]); Rb=-D.inv()*C*Rq
check("B006 full gauge-null vector",A*Rq+C.T*Rb==s.zeros(2,1) and C*Rq+D*Rb==s.zeros(2,1))
check("B006 reduced Ward vector",(A-C.T*D.inv()*C)*Rq==s.zeros(2,1))

# B007: counterexample to convergence of critical points under C0 convergence alone.
n=s.Symbol('n',positive=True,integer=True); u=s.Symbol('u',real=True)
check("B007 C0-only counterexample",s.diff(u+s.sin(n*u)/n,u).subs(u,s.pi/n)==0 and s.diff(u,u)==1)

# B008: exact permutation-symmetric spectrum in degree-preserving tangent.
for n in (4,5,6,7,8):
    edges=list(it.combinations(range(n),2))
    U=s.Matrix(n,len(edges),lambda i,j:int(i in edges[j]))
    check(f"B008 n={n} vertex Gram",U*U.T==(n-2)*s.eye(n)+s.ones(n))
    P=s.eye(len(edges))-U.T*(U*U.T).inv()*U
    check(f"B008 n={n} tangent projector",P*P==P and U*P==s.zeros(n,len(edges)) and P.rank()==n*(n-3)//2)
    a,b,c=F(7,3),F(1,5),F(2,7)
    W=s.Matrix(len(edges),len(edges),lambda i,j:a if i==j else b if len(set(edges[i])&set(edges[j]))==1 else c)
    check(f"B008 n={n} scalar response",W*P==(a-2*b+c)*P)

# B009: minimize squared log-eigenvalues symbolically, verify archived 8,2,2 floor.
t,L=s.symbols('t L',real=True)
obj=(t+3*L)**2+2*(t+L)**2
opt=s.solve(s.diff(obj,t),t)[0]
check("B009 exact relative metric floor", opt==-5*L/3 and s.expand(obj.subs(t,opt)-s.Rational(8,3)*L**2)==0)

# B010: rational positive spectral contribution in two probe channels
W=[s.Matrix([[2,1],[1,1]]),s.Matrix([[1,0],[0,3]])]; E=[F(3,2),F(5,2)]; d=min(E)
chi=sum((2*w/s.Rational(e.numerator,e.denominator) for w,e in zip(W,E)),s.zeros(2))
slope=sum((2*w/s.Rational(e.numerator,e.denominator)**3 for w,e in zip(W,E)),s.zeros(2))
bound=chi/s.Rational(d.numerator,d.denominator)**2-slope
check("B010 spectral derivative lower/upper PSD",all(A[0,0]>=0 and A[1,1]>=0 and A.det()>=0 for A in (slope,bound)))
m=lambda j: sum(F(1,2)*e**(-j) for e in (F(5),F(10)))
check("FM.26 exact inverse moment variance",m(1)*m(5)/m(3)**2-1==F(2,9))

# B012: general anomaly cancellation (with sterile right-handed neutrino).
N,q,h,l=s.symbols('N q h l')
cubic=2*N*q**3+N*(-q-h)**3+N*(-q+h)**3+2*l**3+(-l+h)**3+(-l-h)**3
grav=2*N*q+N*(-q-h)+N*(-q+h)+2*l+(-l+h)+(-l-h)
check("B012 general cubic anomaly",s.expand(cubic+6*h*h*(N*q+l))==0)
check("B012 general gravitational sum",s.expand(grav)==0)
check("B012 alternate odd color family",all((n+1)%2==0 and cubic.subs({N:n,q:s.Rational(1,2*n),h:s.Rational(1,2),l:-s.Rational(1,2)})==0 for n in (3,5,7,9)))
check("B012 trace index equality forces N=3",s.solve((N+1)/2-2,N)==[3])

# B013: neutral matrix and Higgs radial expansion.
g,gY,v,lam,z=s.symbols('g gY v lam z',real=True)
M=v*v*s.Matrix([[g*g,-g*gY],[-g*gY,gY*gY]])/4
check("B013 massless photon eigenvector",M*s.Matrix([gY,g])==s.zeros(2,1))
check("B013 Z mass eigenvector",s.simplify(M*s.Matrix([g,-gY])-v*v*(g*g+gY*gY)*s.Matrix([g,-gY])/4)==s.zeros(2,1))
V=-lam*v*v*(v+z)**2/2+lam*(v+z)**4/4
check("B013 Higgs mass curvature",s.expand(s.diff(V,z,2).subs(z,0)-2*lam*v*v)==0)

# B015: mixed covariance sign is not fixed, at beta=1, rho=I/2.
# H(delta,theta)=delta*Z +/- theta*Z, zero source; direct H_delta,theta=0.
rho=s.eye(2)/2
for sign in (-1,1):
    km=s.trace(rho*Z*(sign*Z))
    check(f"B015 mixed Hessian commuting example sign={sign}",-km==-sign)

# B016: positive term under symmetric B with B=+/-1, and chain rule.
tau,G,delta=s.symbols('tau G delta',positive=True)
hs=s.sqrt(tau**2-4*delta/G)
check("B016 alignment chain derivative",s.simplify(s.diff(hs,delta)+2/(G*hs))==0)

# B017: finite auxiliary trace factor with a unitary matrix.
sigma=s.diag(s.Rational(1,3),s.Rational(2,3))
check("B017 auxiliary invariant trace",s.trace(X*sigma*X.T)==1)

# B018: exact one-state complement, compare actual scalar error against bound.
a=F(1,20); B=F(2); g=F(3); E=F(1,8); d=abs(E)+abs(a)*B
Fesh=-a*a*B*B/(g+a*B-E)
second=-a*a*B*B/g
check("B018 finite resolvent remainder example",abs(Fesh-second)<=a*a*B*B*d/(g*(g-d)))
print("All exact symbolic/rational checks passed; B011 and B014 are analytic variational derivations, not kernel-checked.")
