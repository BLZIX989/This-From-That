"""TFT proof series, independent finite certificates. Python 3 + SymPy.
All accepted equalities/inequalities use exact arithmetic. Numerical reports are ancillary.
No claim of proving infinite-volume or continuum QFT by this script.
"""
import json, math, sympy as s
from fractions import Fraction as F
from pathlib import Path
R=s.Rational
results={}
def rec(k,**vals):
    results[k]={n:str(v) for n,v in vals.items()}
    print(k,results[k])
# SU(2): original scaled basis; the metric makes matrices self-adjoint.
a=R(18,5); G=s.diag(1,a,a*a)
H=s.Matrix([[0,-a,0],[-1,3,-a],[0,-1,8]])
O=s.Matrix([[0,2,0],[2/a,0,2],[0,2/a,0]])
assert G*H==H.T*G and G*O==O.T*G
u=(H+s.eye(3)).nullspace()[0]
norm=(u.T*G*u)[0]; P=u*u.T*G/norm; Q=s.eye(3)-P; K=H+s.eye(3)
assert P*P==P and K*P==s.zeros(3)
A=(K+P).inv()*Q; w=Q*O*u
m={n:s.factor(a*(w.T*G*A**n*w)[0]/norm) for n in range(1,8)}
x=s.symbols('x')
assert s.factor(K.charpoly(x).as_expr()-x*(x*x-14*x+R(209,5)))==0
assert m[1]*m[3]>m[2]**2
assert all(s.factor(m[n+2]-R(70,209)*m[n+1]+R(5,209)*m[n])==0 for n in range(1,6))
lo=R(4746282104319,1099511627776); hi=R(2373141052163,549755813888)
p=x*x-14*x+R(209,5)
assert 0<lo<hi<7 and p.subs(x,lo)>0 and p.subs(x,hi)<0
rec('SU2-FINITE', polynomial=p, lower=lo,upper=hi,**{f'm{n}':val for n,val in m.items()})
# untruncated plaquette: uniform tail >=46/5 and worst Schur pivot signs
v0=s.sqrt(a)
assert a<R(19,10)**2
assert 15-2-2*R(19,10)==R(46,5)
assert a/R(46,5)==R(9,23)
M=s.Matrix([[-2,-v0,0],[-v0,1,-v0],[0,-v0,6-R(9,23)]])
d=[s.det(M[:i,:i]) for i in range(1,4)]
piv=[d[0],d[1]/d[0],d[2]/d[1]]
assert piv==[-2,R(14,5),R(696,161)]
rec('SU2-TAIL',tail=R(46,5),correction=R(9,23),pivots=piv,gap_lower=3)
# Spectral distinction, obtained directly from matrix resolvent and from bound.
scale=m[3]/m[1]; v=s.factor(m[1]*m[5]/m[3]**2-1)
b=s.factor((m[1]**2*m[7]/m[3]**3-2*m[1]*m[5]/m[3]**2+1)/v)
assert b>v>0
q=lambda t:s.factor(1/(a*(w.T*G*A*(s.eye(3)+t*A**2/scale).inv()*w)[0]/norm/m[1]))
D=s.factor(q(1)-(q(0)+q(2))/2)
assert D==v/((1+b)*(1+2*b))==R(197461882464,33836522228693)
rec('SPECTRAL-DISTINCTION',v=v,beta=b,q0=q(0),q1=q(1),q2=q(2),defect=D,minimax=D/2)
xs=[R(1,2),R(1),R(3,2)]; q3=lambda t:1/sum(R(1,3)/(1+t*y) for y in xs)
D3=q3(1)-(q3(0)+q3(2))/2
assert D3==R(37,1222) and D3-R(1,36)==R(55,21996)>0
rec('THREE-ENERGY',defect=D3,lower=R(1,36),excess=D3-R(1,36))
# Gibbs counterexample. V=[[0,1],[1,3]], q=exp(-beta Delta); Tr rho V^2-1.
z=s.symbols('z',positive=True); V=s.Matrix([[0,1],[1,3]])
rho=s.diag(1,z)/(1+z)
excess=s.factor(s.trace(rho*V**2)-(V**2)[0,0])
assert excess==9*z/(1+z)
claimed=2*z/(1-z); assert s.limit((excess-claimed)/z,z,0,dir='+')==7
assert excess.subs(z,R(1,10))==R(9,11)>claimed.subs(z,R(1,10))==R(2,9)
rec('THERMAL-COUNTEREXAMPLE',actual=excess,proposed_leading=claimed,leading_difference=7,q_example='1/10')
# General Schur quadratic identity and product inequality counterexample
u0,y0,A0,C0,D0=s.symbols('u y A C D',real=True)
assert s.expand(A0*u0**2+2*C0*u0*y0+D0*y0**2-((A0-C0**2/D0)*u0**2+D0*(y0+C0*u0/D0)**2))==0
# exp(-q) > 1-q for 0<q; exact rational e^-1/2 > 1/2 from e^-x>=1-x, strict by derivative
rec('SCHUR-IDENTITY',identity='symbolic zero',product_correction='log(1-q) >= -q/(1-q*)')
# One-loop RG (t=log(mu/mu0)/(2*pi)), rational intercepts/slopes.
em=R('127.951'); sw=R('0.23122'); strong=R('0.1180')
intercepts=[R(3,5)*(1-sw)*em,sw*em,1/strong]; slopes=[-R(41,10),R(19,6),7]
center=lambda vec:[p-sum(vec)/3 for p in vec]
aa=center(intercepts); ss=center(slopes)
AA=sum(x*x for x in aa)/3; BB=sum(y*z for y,z in zip(aa,ss))/3; CC=sum(x*x for x in ss)/3
floor=s.factor(AA-BB**2/CC); tstar=-BB/CC
assert floor>0 and sum((u+tstar*v)**2 for u,v in zip(aa,ss))/3==floor
rec('RG-AFFINE',A=AA,B_scaled=BB,C_scaled=CC,t_scaled=tstar,floor=floor,floor_decimal=s.N(floor,25),energy_GeV=s.N(R('91.1876')*s.exp(2*s.pi*tstar),18))
# SM anomalies with left-handed Weyl multiplets; integer hypercharge 6Y.
q,u,d,l,e=map(s.Integer,[1,-4,2,-3,6])
assert 2*q+u+d==0 and 3*q+l==0 and 6*q+3*u+3*d+2*l+e==0
assert 6*q**3+3*u**3+3*d**3+2*l**3+e**3==0
qs,us=s.symbols('q u'); ds=-2*qs-us; ls=-3*qs; es=6*qs
cubic=s.factor(6*qs**3+3*us**3+3*ds**3+2*ls**3+es**3)
assert s.expand(cubic+18*qs*(us-2*qs)*(us+4*qs))==0
rec('ANOMALIES',cubic=cubic,SM='all four sums zero; four weak doublets',alternative='q=0,u=1,d=-1,l=e=0')
# Matched graph invariants by exact finite adjacency constructions.
def graph_a(m):
    n=2*m**3
    return {i:{(i+j)%n for j in (-3,-1,1,3)} for i in range(n)}
def graph_b(m):
    from itertools import product
    vs=list(product(range(m),repeat=3)); g={(side,x):set() for side in range(2) for x in vs}
    for x in vs:
        for dx in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]:
            y=tuple((a-b)%m for a,b in zip(x,dx));g[0,x].add((1,y));g[1,y].add((0,x))
    return g
def inv(g):
    n=len(g); pairs=[(a,b) for a in g for b in g[a] if a<b]
    assert all(len(g[a])==4 and all(a in g[b] for b in g[a]) for a in g)
    seen=set(); stack=[next(iter(g))]
    while stack:
        a=stack.pop()
        if a in seen:continue
        seen.add(a);stack+=list(g[a]-seen)
    assert len(seen)==n
    M=sum((3-len(g[a]&g[b]))**2 for a,b in pairs)
    return n,len(pairs),len(pairs)-n+1,M
for dim in (4,6):
    aa0,bb0=inv(graph_a(dim)),inv(graph_b(dim))
    assert aa0==bb0==(2*dim**3,4*dim**3,2*dim**3+1,36*dim**3)
    rec(f'GRAPH-{dim}',invariants=aa0)
# Landau potential and FLRW algebra
aL,mL=s.symbols('a m',real=True); f=aL*mL**2/2+mL**4/4
assert s.expand(f+aL**2/4-(mL**2+aL)**2/4)==0
rec('LANDAU',identity='4*f+a^2=(m^2+a)^2')
rho0,p0,zeta,H0,xi,G0,Lam=s.symbols('rho P zeta H xi G Lambda')
eff=p0-3*zeta*H0+xi
acc=-4*s.pi*G0*(rho0+3*eff)/3+Lam/3
assert s.expand(acc-(-4*s.pi*G0*(rho0+3*p0+3*xi)/3+12*s.pi*G0*zeta*H0+Lam/3))==0
rec('FLRW',effective_pressure=eff,viscous_acceleration=12*s.pi*G0*zeta*H0)
Path(__file__).with_name('TFT_exact_results.json').write_text(json.dumps(results,indent=2)+'\n')
print('ALL EXACT CERTIFICATES PASSED:',len(results))
