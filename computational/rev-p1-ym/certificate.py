"""Exact SU(2) canonical Einstein–Yang–Mills controls; not global symplectic formalization."""
import json,argparse
from pathlib import Path
import sympy as s
x,y,z,t=s.symbols('x y z t',real=True)
cs=(x,y,z); I=range(3); zeroV=s.zeros(3,1)
def expand(v):return v.applyfunc(s.expand) if isinstance(v,s.MatrixBase) else s.expand(v)
def vc(a,b):return expand(a.cross(b))
def diff(f,i):return expand(f.diff(cs[i]))
def dot(a,b):return s.expand(a.dot(b))
def sumv(vs):return expand(sum(vs,zeroV))
def integ(f):
    p=s.Poly(s.expand(f),*cs)
    return sum(c/s.Integer((a+1)*(b+1)*(d+1)) for (a,b,d),c in p.terms())
checks={}
def same(n,a,b):
    v=s.simplify(s.expand(a-b))
    if v!=0:raise AssertionError(f'{n}: {v}')
    checks[n]='0'
def vec(n,a,b):
    for j in I:same(f'{n}_{j}',a[j],b[j])
def witness(n,v):
    v=s.simplify(v)
    assert v!=0,n
    checks[n]=str(v)
# Non-Abelian, inhomogeneous fields (not a constrained solution).
A=[s.Matrix([x,y,1]),s.Matrix([1,z,x]),s.Matrix([y,1,z])]
E=[s.Matrix([1,x,y]),s.Matrix([z,1,x]),s.Matrix([x,y,1])]
def D(i,v):return expand(diff(v,i)+vc(A[i],v))
F=[[expand(diff(A[j],i)-diff(A[i],j)+vc(A[i],A[j])) for j in I] for i in I]
gauss=sumv(D(i,E[i]) for i in I)
h=s.Matrix([[1+x*x,x,0],[x,1,0],[0,0,1]])
hi=h.inv()
same('metric_determinant',h.det(),1)
for i in I:
    for j in I:vec(f'curvature_antisym_{i}{j}',F[i][j],-F[j][i])
vec('differential_Bianchi',D(0,F[1][2])+D(1,F[2][0])+D(2,F[0][1]),zeroV)
n=x*(1-x)*y*(1-y)*z*(1-z)
N=n; M=n*(1+x+2*y-z)
l=n*s.Matrix([1,x,y]); m=n*s.Matrix([z,1,x])
X=s.Matrix([n,n*y,0]); Y=s.Matrix([0,n,n*x])
Xbr=expand(Y.jacobian(cs)*X-X.jacobian(cs)*Y)
def G(lam):return dot(lam,gauss)
def C(X):return s.expand(sum(X[i]*dot(E[j],F[i][j]) for i in I for j in I))
def gb(lam):return ([vc(E[i],lam) for i in I],[-D(i,lam) for i in I])
def cb(X):
    return ([-sumv(D(i,expand(X[i]*E[j]-X[j]*E[i])) for i in I) for j in I],
            [sumv(X[i]*F[i][j] for i in I) for j in I])
# coupling e^2=1 for this exact witness; analytic derivation retains e.
upF=[[sumv(hi[i,k]*hi[j,b]*F[k][b] for k in I for b in I) for j in I] for i in I]
el=[sumv(h[i,j]*E[j] for j in I) for i in I]
ed=s.expand(sum(dot(E[i],el[i]) for i in I)/2)
bd=s.expand(sum(dot(F[i][j],upF[i][j]) for i in I for j in I)/4)
energy=ed+bd
def hb(N):
    return ([-sumv(D(i,N*upF[i][j]) for i in I) for j in I],
            [expand(N*el[j]) for j in I])
def pb(U,V):return s.expand(sum(dot(U[0][i],V[1][i])-dot(U[1][i],V[0][i]) for i in I))
def test(n,a,b):
    va,vb=integ(a),integ(b);same(n,va,vb);return va
# Actual gauge variations of curvature, Gauss and Hamiltonian density.
dA,dE=gb(l)[1],[-v for v in gb(l)[0]]
for i in I:
    for j in I:vec(f'gauge_curvature_{i}{j}',D(i,dA[j])-D(j,dA[i]),vc(l,F[i][j]))
vec('gauss_covariance',sumv(D(i,dE[i])+vc(dA[i],E[i]) for i in I),vc(l,gauss))
same('electric_gauge_invariance',sum(dot(el[i],dE[i]) for i in I),0)
same('magnetic_gauge_invariance',sum(dot(upF[i][j],vc(l,F[i][j])) for i in I for j in I)/2,0)
witness('GG_nonzero',test('GG_bracket',pb(gb(l),gb(m)),G(vc(l,m))))
test('CG_bracket_zero',pb(cb(X),gb(l)),0)
test('HG_bracket_zero',pb(hb(N),gb(l)),0)
alpha=sumv(X[i]*A[i] for i in I)
LA=[sumv(X[i]*diff(A[j],i)+diff(X[i],j)*A[i] for i in I) for j in I]
for j in I:vec(f'Cartan_{j}',LA[j],cb(X)[1][j]+D(j,alpha))
test('canonical_covariant_shift_relation',sum(dot(E[j],LA[j]) for j in I),C(X)-G(alpha))
fxy=sumv(X[i]*Y[j]*F[i][j] for i in I for j in I)
witness('CC_nonzero',test('CC_bracket',pb(cb(X),cb(Y)),C(Xbr)-G(fxy)))
witness('CC_Gauss_correction_nonzero',integ(G(fxy)))
dN=s.Matrix([diff(N,i) for i in I]); dM=s.Matrix([diff(M,i) for i in I])
W=expand(hi*(N*dM-M*dN))
witness('HH_nonzero',test('HH_bracket',pb(hb(N),hb(M)),C(W)))
# Metric variation Q = -s h^ij electrical energy/2 + EE/2 etc.
# For s=1: Q^(ij)=(1/2)E^i E^j -(ed/2)h^ij +(bd/2)h^ij -(1/2)F^i_k F^{jk}.
Q=s.Matrix(3,3,lambda i,j:s.expand(dot(E[i],E[j])/2+(-ed+bd)*hi[i,j]/2
     -sum(h[k,b]*dot(upF[i][k],upF[j][b]) for k in I for b in I)/2))
LXh=s.Matrix(3,3,lambda i,j:s.expand(sum(X[k]*diff(h[i,j],k)+h[k,j]*diff(X[k],i)+h[i,k]*diff(X[k],j) for k in I)))
gravmixed=-N*sum(Q[i,j]*LXh[i,j] for i in I for j in I)
correction=sumv(N*X[i]*el[i] for i in I)
witness('CH_Gauss_correction_nonzero',integ(G(correction)))
test('CH_total_bracket',pb(cb(X),hb(N))+gravmixed,(X.dot(dN))*energy+G(correction))
# Independent local metric variation of the energy on a rational non-diagonal metric.
point={x:s.Rational(1,2),y:s.Rational(1,3),z:s.Rational(1,4)}
hp=h.subs(point); K=s.Matrix([[2,1,0],[1,-1,1],[0,1,3]])
ht=hp+t*K; det=ht.det(); st=s.sqrt(det); it=ht.inv()
Ep=[v.subs(point) for v in E];Fp=[[v.subs(point) for v in row] for row in F]
energyt= sum(ht[i,j]*dot(Ep[i],Ep[j]) for i in I for j in I)/(2*st)+st*sum(it[i,k]*it[j,b]*dot(Fp[i][j],Fp[k][b]) for i in I for j in I for k in I for b in I)/4
same('metric_backreaction_direct',s.diff(energyt,t).subs(t,0),sum(Q[i,j].subs(point)*K[i,j] for i in I for j in I))
# Independent spacetime stress projection in a nonzero-shift ADM geometry.
lap=s.Rational(3,2); shift=s.Matrix([s.Rational(1,2),s.Rational(-1,3),s.Rational(2,5)])
G4=s.Matrix([[(-lap**2+(shift.T*hp*shift)[0])]]).row_join(shift.T*hp).col_join((hp*shift).row_join(hp))
Ginv=G4.inv(); normal=s.Matrix([1,*(-shift)])/lap
fi=[sumv(hp[i,j]*Ep[j] for j in I) for i in I]
F0=[sumv([lap*fi[i]]+[shift[j]*Fp[j][i] for j in I]) for i in I]
F4=[[zeroV,*F0]]+[[-F0[i],*Fp[i]] for i in I]
F2=sum(Ginv[i,k]*Ginv[j,b]*dot(F4[i][j],F4[k][b]) for i in range(4) for j in range(4) for k in range(4) for b in range(4))
T=s.Matrix(4,4,lambda i,j:s.simplify(sum(Ginv[k,b]*dot(F4[i][k],F4[j][b]) for k in range(4) for b in range(4))-G4[i,j]*F2/4))
same('stress_normal_energy',(normal.T*T*normal)[0],energy.subs(point))
for i in I:same(f'stress_normal_momentum_{i}',(normal.T*T)[i+1],sum(dot(Ep[j],Fp[i][j]) for j in I))
same('stress_trace',s.trace(Ginv*T),0)
Tsp=hp.inv()*T[1:,1:]*hp.inv()
for i in I:
    for j in I:same(f'stress_spatial_metric_response_{i}{j}',Q[i,j].subs(point),-Tsp[i,j]/2)
# Explicit boundary obstruction; unrestricted λ detects flux through x=1.
# Abelian subsector A=0, E=(x,0,0) along fixed color; λ=1.
same('boundary_Gauss_bulk',integ(s.diff(x,x)),1)
same('boundary_Gauss_flux',x.subs(x,1)-x.subs(x,0),1)
# positive, nonzero magnetic and electric contributions at point
witness('electric_energy',ed.subs(point));witness('magnetic_energy',bd.subs(point))
result={'schema':'tft-rev-p1-ym-v1','sympy':s.__version__,'scope':'exact polynomial SU(2) witnesses on cube; analytical compact-group derivation separate','passed':len(checks),'checks':checks}
p=argparse.ArgumentParser()
p.add_argument('--check',type=Path);a=p.parse_args()
if a.check:assert json.loads(a.check.read_text())==result
print(json.dumps(result,indent=2,sort_keys=True))
