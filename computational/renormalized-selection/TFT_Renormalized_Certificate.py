"""TFT-CAL-002. Exact gauge-orbit and finite matching checks;
numerical continuum Gaussian and thermal calculations; no fitted constants.
Requires Python, sympy, scipy, mpmath, numpy.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb, pi, log, sqrt, expm1
from collections import Counter
from itertools import product
import json
import sympy as sp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import mpmath as mp
out=Path(__file__).resolve().parent
checks={}
def ck(name,test,exact=True,**detail):
    if not bool(test): raise AssertionError(name)
    checks[name]={"pass":True,"exact":exact,**detail}
I=sp.I
g=sp.Rational(13,20); gy=sp.Rational(9,25)
vq=sp.sqrt(3)/2; vl=sp.Rational(1,2)
sigma=[sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-I],[I,0]]),sp.diag(1,-1)]
gens=[g*s/2 for s in sigma]+[gy*sp.eye(2)/2]
def cplx_to_real(w):
    return sp.Matrix([sp.simplify(t) for z in w for t in (sp.re(z),sp.im(z))])
def orbit(q,l):
    return sp.Matrix.hstack(*[cplx_to_real(I*t*q).col_join(cplx_to_real(I*t*l)) for t in gens])
def cplx(q):return cplx_to_real(q)
p,z=sp.symbols('p z', positive=True)
mass_info={}
for name,l,rank in [('aligned',sp.Matrix([0,vl]),3),('misaligned',sp.Matrix([vl,0]),4)]:
    q=sp.Matrix([0,vq])
    K=orbit(q,l); M=sp.simplify(K.T*K)
    H=sp.diag(2*cplx(q)*cplx(q).T,2*cplx(l)*cplx(l).T)
    ck(name+'_hessian_orbit_zero',H*K==sp.zeros(8,4))
    ck(name+'_orbit_rank',K.rank()==rank)
    ck(name+'_scalar_hessian_rank',H.rank()==2)
    ck(name+'_scalar_hessian_spectrum',H.eigenvals()=={sp.Rational(3,2):1,sp.Rational(1,2):1,0:6})
    A=g*g/4; B=gy*gy/4
    ck(name+'_trace',sp.trace(M)==3*A+B)
    DD=sp.simplify(A*B-sum(M[i,3]**2 for i in range(3)))
    ck(name+'_delta',DD==(0 if name=='aligned' else sp.Rational(41067,16000000)))
    ck(name+'_gauge_determinant',sp.expand((p*sp.eye(4)+M).det()-(p+A)**2*(p*(p+A+B)+DD))==0)
    # Use exact rational values of the gauge parameter and momentum; independent
    # analytic determinant identity applies for all p>0 and xi>0.
    for P,XI in [(sp.Rational(2),sp.Rational(1,3)),(sp.Rational(7,5),sp.Rational(11,7)),(sp.Rational(5),sp.Rational(2))]:
        ghost=(P*sp.eye(4)+XI*M).det()
        scalar=(P*sp.eye(8)+H+XI*K*K.T).det()
        # scalar = base scalar determinant * ghost / P**4
        ck(f'{name}_scalar_ghost_identity_{P}_{XI}',sp.simplify(scalar*P**4-(P*sp.eye(8)+H).det()*ghost)==0)
        # squared nontransverse partition determinant ratio leaves base scalar / p^4 times xi^-4
        long=(P/XI*sp.eye(4)+M).det()
        ck(f'{name}_full_nonthree_cancel_{P}_{XI}',sp.simplify(long*scalar*P**4*XI**4-ghost**2*(P*sp.eye(8)+H).det())==0)
    # Yukawa columns (tilde H, H), choose unequal nonzero y_u,y_d
    def yuk(h):
        tilde=sp.Matrix([sp.conjugate(h[1]),-sp.conjugate(h[0])])
        return sp.Matrix.hstack(2*tilde,3*h)/sp.sqrt(2)
    for tag,h in [('q',q),('l',l)]:
        Y=yuk(h)
        v=sp.simplify((h.H*h)[0])
        ck(name+'_fermion_'+tag,sp.simplify(Y.H*Y-sp.diag(2*v,sp.Rational(9,2)*v))==sp.zeros(2))
    mass_info[name]={"matrix":str(M),"rank":rank,"delta":str(DD)}
# User's double-commutator: exact matrix elements and population preservation.
es=[F(1),F(3),F(5)]
rho=sp.Matrix([[sp.Rational(1,2),sp.Rational(1,10),0],[sp.Rational(1,10),sp.Rational(1,3),sp.Rational(1,20)],[0,sp.Rational(1,20),sp.Rational(1,6)]])
HH=sp.diag(*es); comm=HH*rho-rho*HH; dc=HH*comm-comm*HH
ck('dephasing_population_invariance',all(dc[i,i]==0 for i in range(3)))
ck('dephasing_energy_invariance',sp.trace(HH*dc)==0)
ck('dephasing_matrix_element',(dc-sp.Matrix(3,3,lambda i,j:(es[i]-es[j])**2*rho[i,j]))==sp.zeros(3))
# Detailed balance example reweights, while pure dephasing cannot.
a,b=F(1),F(99); gg,bb=b/(a+b),a/(a+b)
ck('stationary_rate_balance',a*gg==b*bb and gg==F(99,100))
# Exact finite subtracted-log bracket.
counts=Counter(sum(q) for q in product([0,2,4,2],repeat=4))
d=F(41067,16000000); S=F(5521,40000)
ck('grid_multiplicities',all(counts[2*j]==comb(8,j) for j in range(9)))
lower=upper=F(0)
for j in range(1,9):
    x=d/(2*j*(2*j+S)); w=F(3*counts[2*j],2)
    ck('small_x_'+str(j),0<x<1)
    lower+=w*(x*x/2-x**3/3)
    upper+=w*(x*x/2-x**3/3+x**4/4)
lo,hi=lower/(256*d),upper/(256*d)
ck('finite_threshold_bracket',F(4544312,10**12)<lo<hi<F(4544314,10**12))
ck('finite_c4e-6_fails',F(4,10**6)*256*d<lower)
ck('finite_c5e-6_passes',F(5,10**6)*256*d>upper)
# Continuum: CW expression after subtracting aligned slope (no scheme constant).
S=float(S); d=float(d)
def eig(delta):
    lp=(S+sqrt(max(0,S*S-4*delta)))/2
    return lp,delta/lp
def xl(x): return x*x*log(x/S) if x>0 else 0.
def rem(delta):
    lp,lm=eig(delta)
    return 3/(64*pi*pi)*(xl(lp)+xl(lm)+delta)
def rem_integral(delta):
    # Radial 4d integral, subtract exactly before integration.
    def integrand(p):
        if p==0: return 0.
        x=delta/(p*p*(p*p+S))
        val=( -x*x/2+x**3/3-x**4/4+x**5/5 if abs(x)<1e-4 else np.log1p(x)-x)
        return p**3*val
    return 3/(16*pi*pi)*quad(integrand,0,np.inf,epsabs=1e-13,epsrel=1e-9)[0]
R0=rem(d)
ck('continuum_radial_integral_matches_closed',abs(R0-rem_integral(d))<2e-12,False)
def J(y):
    if y==0:return -pi**4/45
    return quad(lambda x:x*x*log(-expm1(-sqrt(x*x+y))) if x else 0.,0,75,epsabs=2e-12,epsrel=2e-12)[0]
def therm(delta,T):
    if T==0:return 0.
    lp,lm=eig(delta)
    return 3*T**4/(2*pi*pi)*(J(lp/T**2)+J(lm/T**2)-J(S/T**2)-J(0))
rows=[]
for T in [0,.01,.025,.05,.06380320842,.075,.1,.15,.2,.3,.5,1]:
    t=therm(d,T)
    if T: ck('thermal_positive_'+str(T),t>0,False)
    rows.append({"T_over_v":T,"thermal":t,"relative_cR0":R0+t,"critical_cR":-(R0+t)/d})
root=brentq(lambda T:R0+therm(d,T),.01,.2,xtol=1e-14)
# Independent multiprecision quadrature for the crossing and residual.
mp.mp.dps=45
Sm=mp.mpf(5521)/40000; dm=mp.mpf(41067)/16000000
lpm=(Sm+mp.sqrt(Sm**2-4*dm))/2; lmm=dm/lpm
Rm=3/(64*mp.pi**2)*(lpm**2*mp.log(lpm/Sm)+lmm**2*mp.log(lmm/Sm)+dm)
def Jm(y):
    if y==0:return -mp.pi**4/45
    return mp.quad(lambda x:x*x*mp.log(-mp.expm1(-mp.sqrt(x*x+y))) if x else 0,[0,1,5,20,mp.inf])
def thm(T):return 3*T**4/(2*mp.pi**2)*(Jm(lpm/T**2)+Jm(lmm/T**2)-Jm(Sm/T**2)-Jm(0))
rootm=mp.findroot(lambda T:Rm+thm(T),(mp.mpf(".06"),mp.mpf(".07")))
ck('independent_thermal_crossing',abs(float(rootm)-root)<1e-10,False)
# Haar invariant pushforward x=delta/d is uniform; conditional tolerance.
# Compute finite volume probabilities at T/v=.1 with c_R=0. Omega=beta V3.
# Avoid assigning an atom to exact alignment.
from numpy.polynomial.legendre import leggauss
nodes,weights=leggauss(120)
def probability(eta,omega,T,cR=0):
    def segment(a,b):
        xs=(a+b)/2+(b-a)/2*nodes
        v=np.array([cR*(d*x)+rem(d*x)+therm(d*x,T) for x in xs])
        return (b-a)/2*np.sum(weights*np.exp(-omega*v))
    a=segment(0,eta); b=segment(eta,1)
    return a/(a+b)
haar=[]
for omega in [0,1e5,1e6,1e7,1e8]:
    pr=probability(.01,omega,.1)
    haar.append({"Omega_v4":omega,"P_tolerance_0.01":float(pr)})
ck('haar_zero_weight_measure',abs(haar[0]['P_tolerance_0.01']-.01)<1e-12,False)
result={"exact_checks":sum(x["exact"] for x in checks.values()),"numerical_checks":sum(not x["exact"] for x in checks.values()),"checks":checks,
 "mass_matrices":mass_info,
 "finite_bracket":{"lower_exact":str(lo),"upper_exact":str(hi),"lower_display":float(lo),"upper_display":float(hi)},
 "continuum":{"subtracted_remainder":str(Rm),"critical_cR_0":str(-Rm/dm),"thermal_crossing_cR0":str(rootm),"thermal_rows":rows,"haar_tolerance":haar}}
(out/'TFT_Renormalized_Results.json').write_text(json.dumps(result,indent=2)+"\n")
print(f"{result['exact_checks']} exact checks; {result['numerical_checks']} numerical checks")
print(json.dumps(result['continuum'],indent=2))
print('finite matched coefficient bracket',float(lo),float(hi))
