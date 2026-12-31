"""Exact symbolic controls for the conditional two-state collective model."""
import argparse, json
from pathlib import Path
import sympy as S
d,g,r,Z=S.symbols('Delta g r Z', positive=True)
x,J=S.symbols('x J', real=True)
k=d/(2*g**2)
F=d/2*(1-S.sqrt(1-x**2/g**2))-r*k*x**2/2
E=(d-S.sqrt(d*d+4*g*g*J*J))/2
v=g*S.sqrt(1-1/r**2)
# Use exact substitutions at stationary radius; sqrt(1-v^2/g^2)=1/r.
checks={}
def check(name,expr):
    assert S.simplify(expr)==0, (name,expr)
    checks[name]='zero'
phi=-S.diff(E,J)
jj=d*x/(2*g**2*S.sqrt(1-x*x/g**2))
check('source_stationarity', S.diff(F,x)+r*k*x-jj)
check('curvature_inverse', S.diff(F,x,2)+r*k-k/(1-x*x/g**2)**S.Rational(3,2))
check('linear_susceptibility', -S.diff(E,J,2).subs(J,0)-1/k)
check('vacuum_stationarity',S.diff(F,x).subs(x,v))
check('vacuum_radius',v**2-g**2*(1-1/r**2))
check('vacuum_depth',F.subs(x,v)+d*(r-1)**2/(4*r))
m2=k*r**3*v**2/g**2
check('radial_mass',S.diff(F,x,2).subs(x,v)-m2)
check('radial_cubic',S.diff(F,x,3).subs(x,v)*v-3*r**2*m2)
check('radial_quartic',S.diff(F,x,4).subs(x,v)*v**2-3*r**2*(5*r**2-4)*m2)
for n in range(1,9):
    check(f'Catalan_{n}',S.diff(F+r*k*x*x/2,x,2*n).subs(x,0)/S.factorial(2*n)-d*S.catalan(n-1)/(4**n*g**(2*n)))
check('normalized_cubic', (S.diff(F,x,3).subs(x,v)/Z**S.Rational(3,2))*(S.sqrt(Z)*v)-3*r**2*m2/Z)
check('normalized_quartic', S.diff(F,x,4).subs(x,v)/Z**2*(S.sqrt(Z)*v)**2-3*r**2*(5*r**2-4)*m2/Z)
w=S.symbols('w',real=True)
check('inverse_dynamical',1/(2*g*g*d/(d*d-w*w))-(k-w*w/(2*g*g*d)))
# Actual two-site product witness for a specified benchmark interaction, not canonical TFT.
p,q,t=S.symbols('p q t', real=True)
F2=F.subs(r,0).subs(x,p)+F.subs(r,0).subs(x,q)-t*p*q
H=S.hessian(F2,(p,q)).subs({p:0,q:0})
check('two_site_symmetric_mode',(H*S.Matrix([1,1])-(k-t)*S.Matrix([1,1]))[0])
check('two_site_antisymmetric_mode',(H*S.Matrix([1,-1])-(k+t)*S.Matrix([1,-1]))[0])
check('two_site_trace',S.trace(H)-2*k)
# radial Hessian: three tangent modes, one radial mode
a,b,c,h=S.symbols('a b c h',real=True)
rho=S.sqrt(a*a+b*b+c*c+h*h)
H4=S.hessian(F.subs(x,rho),(a,b,c,h)).subs({a:0,b:0,c:0,h:v})
for i in range(4):
    for j in range(4):
        check(f'radial_hessian_{i}_{j}',H4[i,j]-(m2 if i==j==3 else 0))
n,s,z,pi,u,G,V=S.symbols('N s z pi u G V', nonzero=True)
vel=pi/(s*z)
check('normal_legendre', pi*(n*vel+u) -(n*s*z*vel**2/2-n*s*(G+V))-(n*(pi**2/(2*s*z)+s*(G+V))+pi*u))
result={'checks':checks,'count':len(checks),'sympy':S.__version__}
out=json.dumps(result,sort_keys=True,indent=2)+'\n'
ap=argparse.ArgumentParser();ap.add_argument('--check',type=Path);args=ap.parse_args()
if args.check: assert args.check.read_text()==out
print(out,end='')
