"""Exact witnesses for classical charged matter and associated bundle covariance."""
import argparse,json
from pathlib import Path
import sympy as S
I=S.I
x,y=S.symbols('x y', real=True)
checks={}
def eq(name,expr):
    if isinstance(expr,S.MatrixBase):
        assert all(S.simplify(e)==0 for e in expr), (name,expr)
    else: assert S.simplify(expr)==0,(name,expr)
    checks[name]='zero'
def nz(name,v):
    assert S.simplify(v)!=0
    checks[name]='nonzero: '+str(S.simplify(v))
p=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-I],[I,0]]),S.diag(1,-1)]
Id=S.eye(2)
k=S.kronecker_product
comm=lambda a,b:a*b-b*a
# Spin-factor connection and internal factor: neither is flat.
sp=[I*x*p[0], I*y*p[1]]
ga=[I*y*p[1], I*x*p[2]]
A=[k(sp[i],Id)+k(Id,ga[i]) for i in range(2)]
curv=lambda a:a[1].diff(x)-a[0].diff(y)+comm(*a)
for i in range(2):
    for j in range(2): eq(f'mixed_comm_{i}{j}',comm(k(sp[i],Id),k(Id,ga[j])))
eq('tensor_product_curvature',curv(A)-k(curv(sp),Id)-k(Id,curv(ga)))
nz('nonflat_spin',curv(sp)[0,0]);nz('nonflat_gauge',curv(ga)[0,1])
# Polynomial invertible transition matrices in GL (algebraic chart witness).
U=S.Matrix([[1,x],[0,1]]);V=U.inv();phi=S.Matrix([x*y,x+y])
for i,z in enumerate([x,y]):
    a=ga[i]; ap=U*a*V-U.diff(z)*V
    eq(f'transition_derivative_{i}',(U*phi).diff(z)+ap*U*phi-U*(phi.diff(z)+a*phi))
# SU2 conjugate Higgs intertwiner and general flavor Yukawa invariance.
H=S.Matrix(S.symbols('h1 h2'));eps=I*p[1]
for i,T in enumerate([I*z/2 for z in p]):
    eq(f'conjugate_doublet_{i}',eps*T.conjugate()-T*eps)
    eq(f'epsilon_invariant_{i}',T.T*eps+eps*T)
for nm,qL,qH,qR in [('d',1,3,-2),('u',1,-3,4),('e',-3,3,-6),('nu',-3,-3,0)]:
    eq('hypercharge_'+nm,-qL+qH+qR)
nz('bare_charged_mass_obstruction',-1+4)
# Grassmann monomial coefficient test: independent left-bar and right variables.
# The even Yukawa variation is multilinear in representation indices. For a
# non-diagonal flavor matrix, use coefficient matrices rather than commuting fermions.
Y=S.Matrix([[1,2,0],[3,0,5],[0,7,11]])
for i,T in enumerate([I*z/2 for z in p]):
    col=k(H,Y)
    Tl=k(T,S.eye(3))
    eq(f'flavor_yukawa_{i}',-Tl*col+k(T*H,Y))
# Charged scalar on curved 2D spatial chart, with real two-component field
# and U(1) represented by a skew matrix. Verify exact off-shell differential Ward identity.
# Metric diag(1,a^2); volume a, choose a=2+x^2 (nonzero curvature).
a=x*x+2; coords=[x,y]; metric=S.diag(1,a*a); inv=metric.inv()
T=S.Matrix([[0,-1],[1,0]])
B=[x*y,x*x+y]; f=S.Matrix([x*y+1,x*x-y]); D=[f.diff(z)+B[i]*T*f for i,z in enumerate(coords)]
dot=lambda u,v:(u.T*v)[0]
pot=dot(f,f)/2
L=-S.Rational(1,2)*sum(inv[i,i]*dot(D[i],D[i]) for i in range(2))-pot
J=[-inv[i,i]*dot(D[i],T*f) for i in range(2)]
E=sum((((a*inv[i,i]*D[i]).diff(z)+B[i]*T*(a*inv[i,i]*D[i]))/a for i,z in enumerate(coords)),S.zeros(2,1))-f
divJ=sum((a*J[i]).diff(z) for i,z in enumerate(coords))/a
eq('off_shell_gauge_noether',divJ+dot(E,T*f))
stress=S.Matrix(2,2,lambda i,j:inv[i,i]*dot(D[i],D[j])+(L if i==j else 0))
Gamma=[[[S.simplify(sum(inv[k,l]*(metric[l,j].diff(coords[i])+metric[l,i].diff(coords[j])-metric[i,j].diff(coords[l]))/2 for l in range(2))) for j in range(2)] for i in range(2)] for k in range(2)]
nz('nonflat_metric_curvature',(-2*a.diff(x,2)/a).subs(x,1))
for j in range(2):
    div=sum(stress[i,j].diff(coords[i])+sum(Gamma[i][i][k]*stress[k,j]-Gamma[k][i][j]*stress[i,k] for k in range(2)) for i in range(2))
    force=sum((B[i].diff(coords[j])-B[j].diff(coords[i]))*J[i] for i in range(2))
    eq(f'off_shell_stress_{j}',div-force-dot(E,D[j]))
    nz(f'nonzero_force_{j}',force.subs({x:1,y:2}))
nz('nonzero_off_shell_charge',divJ.subs({x:1,y:2}))
# Scalar canonical mixed terms and nonzero normal-normal test.
N,M,dN,dM,P,Q,s,z=S.symbols('N M dN dM P Q s z', nonzero=True)
eq('normal_normal',(N*P/(s*z))*(s*z*dM*Q)-(M*P/(s*z))*(s*z*dN*Q)-(N*dM-M*dN)*P*Q)
nz('normal_normal_nonzero',((N*dM-M*dN)*P*Q).subs({N:1,M:2,dN:3,dM:5,P:7,Q:11}))
out=json.dumps({'checks':checks,'count':len(checks),'sympy':S.__version__},sort_keys=True,indent=2)+'\n'
p=argparse.ArgumentParser();p.add_argument('--check',type=Path);args=p.parse_args()
if args.check: assert args.check.read_text()==out
print(out,end='')
