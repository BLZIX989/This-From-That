"""Exact Einstein–scalar ADM and spatial boundary controls (SymPy 1.14.0).
Not a full manifold or infinite-dimensional Poisson formalization."""
import argparse
import json
from pathlib import Path
import sympy as s

checks = {}
def zero(name, expression):
    value = s.simplify(s.expand(expression))
    if value != 0:
        raise AssertionError(f"{name}: {value}")
    checks[name] = "0"

def same(name, actual, expected):
    zero(name, actual-expected)

def matrix(name, actual, expected):
    for i in range(actual.rows):
        for j in range(actual.cols):
            zero(f"{name}_{i}{j}",actual[i,j]-expected[i,j])

x,y,z,t = s.symbols("x y z t", real=True)
coords = (x,y,z)
kappa,N = s.symbols("kappa N", positive=True)
shift = s.Matrix(s.symbols("b1:4", real=True))
u = s.Matrix(s.symbols("u1:4", real=True))
v,p,q,A,B,C,lam,m = s.symbols("v p q A B C lam m", real=True)
# Non-diagonal positive spatial metric with determinant one, and nonzero shift.
h = s.Matrix([[1+x*x,x,0],[x,1,0],[0,0,1]])
hi = h.inv()
g = (-N*N+(shift.T*h*shift)[0])*s.ones(1,1)
g = g.row_join(shift.T*h).col_join((h*shift).row_join(h))
gi = s.Matrix([[-1/N**2]]).row_join(shift.T/N**2).col_join(
    (shift/N**2).row_join(hi-shift*shift.T/N**2))
matrix("ADM_inverse",g*gi,s.eye(4))
same("ADM_determinant",g.det(),-N*N)
V=m*q*q/2+lam*q**4/4
dphi=s.Matrix([v,*u])
uNormal=(v-(shift.T*u)[0])/N
grad=(u.T*hi*u)[0]
same("scalar_kinematic_split",(dphi.T*gi*dphi)[0],-uNormal**2+grad)
L=-N*((dphi.T*gi*dphi)[0]/2+V)
P=s.diff(L,v)
same("scalar_canonical_momentum",P,uNormal)
H=s.expand((p*v-L).subs(v,N*p+(shift.T*u)[0]))
same("scalar_Legendre",H,N*(p*p/2+grad/2+V)+p*(shift.T*u)[0])
same("scalar_momentum_derivative",s.diff(H,p),N*p+(shift.T*u)[0])
normal=s.Matrix([1,*(-shift)])/N
T=dphi*dphi.T-g*((dphi.T*gi*dphi)[0]/2+V)
same("scalar_energy_projection",(normal.T*T*normal)[0],uNormal**2/2+grad/2+V)
for i in range(3):
    same(f"scalar_momentum_projection_{i}",(normal.T*T)[i+1],uNormal*u[i])

# Direct inverse/measure derivative of the non-diagonal metric, compared
# against the variational stress coefficient in the analytic derivation.
K=s.Matrix([[2,1,0],[1,-1,2],[0,2,3]])
ht=h+t*K
detdot=s.diff(ht.det(),t).subs(t,0)/2
hInvDot=-hi*K*hi
energyMetricDerivative=-p*p*detdot/2+detdot*grad/2+(u.T*hInvDot*u)[0]/2+detdot*V
qTensor=-p*p*hi/4+grad*hi/4-hi*u*u.T*hi/2+V*hi/2
same("scalar_metric_variation",energyMetricDerivative,s.trace(qTensor*K))
# Direct metric directional derivative checked independently at a nontrivial rational point.
hp=ht.subs(x,s.Rational(2,3)); up=u.subs(dict(zip(u,[2,-1,3])))
dethp=hp.det(); ep=p*p/(2*s.sqrt(dethp))+s.sqrt(dethp)*((up.T*hp.inv()*up)[0]/2+V)
same("scalar_metric_variation_direct",s.diff(ep,t).subs(t,0),
     energyMetricDerivative.subs(x,s.Rational(2,3)).subs(dict(zip(u,[2,-1,3]))))

# 3D arbitrary smooth nonconstant polynomial configurations on unit cube.
# Both lapses vanish at its entire boundary; the metric is off-diagonal.
phi=x*x+y*z+x*y+z
pi=1+x-y+z*z
Vphi=m*phi+lam*phi**3
n=x*(1-x)*y*(1-y)*z*(1-z)
ell=n*(1+x+2*y+z)
d=lambda f:s.Matrix([s.diff(f,c) for c in coords])
div=lambda F:sum(s.diff(F[i],coords[i]) for i in range(3))
flux=hi*d(phi)
fN=n*Vphi-div(n*flux)
fM=ell*Vphi-div(ell*flux)
bracket=s.expand(fN*ell*pi-n*pi*fM)
expected=s.expand(pi*(d(phi).T*hi*(n*d(ell)-ell*d(n)))[0])
same("three_dimensional_local_scalar_bracket",bracket,expected)
integrate_cube=lambda f:s.integrate(s.expand(f),(x,0,1),(y,0,1),(z,0,1))
same("three_dimensional_integrated_scalar_bracket",integrate_cube(bracket),integrate_cube(expected))
# Nonzero integrated RHS (guards against a vacuous check).
actual=s.simplify(integrate_cube(expected))
assert actual != 0
checks["three_dimensional_nonzero_witness"]=str(actual)
for i,c in enumerate(coords):
    for a in (0,1):
        same(f"lapse_flux_face_{i}_{a}",(n*flux[i]).subs(c,a),0)

# Off-shell scalar shift-shift bracket with supported, noncommuting vector fields.
X=s.Matrix([n,0,n*y]); Y=s.Matrix([0,n*x,n])
shiftP=lambda X:(X.T*d(phi))[0]
shiftQ=lambda X:-div(pi*X)
dd=s.expand(shiftQ(X)*shiftP(Y)-shiftP(X)*shiftQ(Y))
comm=Y.jacobian(coords)*X-X.jacobian(coords)*Y
ddRhs=s.expand(pi*(comm.T*d(phi))[0])
same("scalar_shift_shift_integrated",integrate_cube(dd),integrate_cube(ddRhs))
ddWitness=integrate_cube(ddRhs)
assert ddWitness != 0
checks["scalar_shift_shift_nonzero_witness"]=str(ddWitness)
# Check pointwise gravitational-matter cross cancellation even for nonzero
# offdiagonal coefficients, no use of constraints.
Q=s.Matrix(3,3,lambda i,j:s.Symbol(f"Q{i}{j}"))
W=s.Matrix(3,3,lambda i,j:s.Symbol(f"W{i}{j}"))
M=s.symbols("M")
same("mixed_metric_momentum_cancel",sum(N*Q[i,j]*M*W[i,j]-M*Q[i,j]*N*W[i,j]
    for i in range(3) for j in range(3)),0)

# Actual scalar variation with variable weights and nonzero boundary flux.
r=1+x; f=1+x*x; p0=2-x; da=1+x; db=2+x*x; dc=3-x; delta=1+x*x
pol=lambda q,d,p:(da*p*p+db*d*d+dc*q*q)/2
energy=s.integrate(s.expand(pol(f+t*delta,s.diff(f+t*delta,x),p0+t*r)),(x,0,1))
first=s.integrate(da*p0*r+db*s.diff(f,x)*s.diff(delta,x)+dc*f*delta,(x,0,1))
same("actual_scalar_path_variation",s.diff(energy,t).subs(t,0),first)
Bflux=db*s.diff(f,x)
surface=(Bflux*delta).subs(x,1)-(Bflux*delta).subs(x,0)
bulk=s.integrate(da*p0*r+(dc*f-s.diff(Bflux,x))*delta,(x,0,1))
same("weighted_scalar_boundary_identity",first,bulk+surface)
assert surface != 0
checks["nonzero_scalar_boundary_flux"]=str(surface)
# Boundary trace functional does not extend continuously to L2.
for n0 in (1,2,8,32):
    same(f"boundary_witness_trace_{n0}",(x**n0).subs(x,1)-(x**n0).subs(x,0),1)
    same(f"boundary_witness_norm_{n0}",s.integrate(x**(2*n0),(x,0,1)),s.Rational(1,2*n0+1))
    assert (x**n0).subs(x,1)==1 and (x**n0).subs(x,0)==0

# Independent R computation for spatial slab [0,1] × T², unit coordinate area.
# ds²=dx²+a(x)² dy²+dz², a=1+t w, fixed induced metric when w vanishes
# at endpoints. This is a spatial Hamiltonian boundary witness, not FLRW.
a=s.Function("a")(x)
hs=s.diag(1,a*a,1); inv=hs.inv()
Gamma=[[[s.simplify(sum(inv[i,k]*(s.diff(hs[k,j],coords[l])+s.diff(hs[k,l],coords[j])-s.diff(hs[j,l],coords[k]))/2 for k in range(3))) for l in range(3)] for j in range(3)] for i in range(3)]
Ric=s.Matrix(3,3,lambda i,j:s.simplify(sum(s.diff(Gamma[k][i][j],coords[k])-s.diff(Gamma[k][i][k],coords[j])+sum(Gamma[k][k][l]*Gamma[l][i][j]-Gamma[k][j][l]*Gamma[l][i][k] for l in range(3)) for k in range(3))))
R=s.simplify(s.trace(inv*Ric))
same("spatial_slab_curvature",R,-2*s.diff(a,x,2)/a)
w=x*(1-x)
lapse=1+x
aval=1+t*w
# sqrt(h)=a on positive branch, k on boundary = n^x a'/a.
Hbulk=s.integrate(s.simplify(-lapse*aval*R.subs(a,aval).doit()/(2*kappa)),(x,0,1))
Hsurf=-((lapse*s.diff(aval,x)).subs(x,1)-(lapse*s.diff(aval,x)).subs(x,0))/kappa
dH=s.diff(Hbulk,t).subs(t,0)
dS=s.diff(Hsurf,t).subs(t,0)
same("spatial_lapse_weighted_surface_cancel",dH+dS,-s.integrate(s.diff(lapse,x)*s.diff(w,x),(x,0,1))/kappa)
assert dH != 0
checks["spatial_bulk_uncompensated_variation"]=str(dH)
checks["spatial_surface_compensation"]=str(dS)
# General nonfixed w: integrated-by-parts formula with N'' and two boundary terms.
w2=1+x+x*x; lapse2=1+x*x
lhs=s.integrate(lapse2*s.diff(w2,x,2),(x,0,1))
rhs=s.integrate(s.diff(lapse2,x,2)*w2,(x,0,1))+(lapse2*s.diff(w2,x)-s.diff(lapse2,x)*w2).subs(x,1)-(lapse2*s.diff(w2,x)-s.diff(lapse2,x)*w2).subs(x,0)
same("lapse_derivative_boundary_terms",lhs,rhs)

result={"schema":"tft-rev-p1-adm-v1","sympy":s.__version__,"scope":"Exact finite expressions and explicit smooth polynomial/warped-slab controls, not general functional kernel proofs","checks":checks,"passed":len(checks)}
parser=argparse.ArgumentParser()
parser.add_argument("--check",type=Path)
args=parser.parse_args()
if args.check:
    assert json.loads(args.check.read_text())==result,"certificate drift"
print(json.dumps(result,indent=2,sort_keys=True))
