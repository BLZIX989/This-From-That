#!/usr/bin/env python3
"""Exact symbolic checks of conditional bridges. No microscopic fit or continuum simulation."""
import json
from fractions import Fraction as Q
from pathlib import Path
import sympy as s

results={}
def check(name, value):
    if not bool(value):
        raise AssertionError(name)
    results[name]=True
    print("PASS",name)

# T01: an exact positive reference kinetic block on a physical quotient.
Z=s.Matrix([[3,1],[1,2]])
f=s.diag(-1,2,3,4)
blocks={(i,j):Z*f[i,j] for i in range(4) for j in range(4)}
def common_symbol(blocks):
    A=-blocks[0,0]; inv=A.inv()
    return all(inv*K==s.eye(A.rows)*s.trace(inv*K)/A.rows for K in blocks.values())
check("T01 common symbol accepts factorized blocks", common_symbol(blocks))
bad=dict(blocks);bad[1,1]=Z*2+s.diag(1,0)
check("T01 common symbol rejects species-dependent block", not common_symbol(bad))
g=s.sqrt(abs(f.det()))*f.inv()
check("R80 densitized metric reconstruction", s.simplify(s.sqrt(abs(g.det()))*g.inv()-f)==s.zeros(4))
D=s.symbols("D",integer=True,positive=True)
check("R108-R109 conditional two-polarization dimension", s.solve(D*(D-3)/2-2,D)==[4])

# T02 ordered q,u,d,l,e,h: Yukawa invariance and mixed anomaly constraints.
A=s.Matrix([[1,1,0,0,0,1],[1,0,1,0,0,-1],[0,0,0,1,1,-1],
            [3,0,0,1,0,0],[6,3,3,2,1,0]])
v=s.Matrix([1,-4,2,-3,6,3])
check("T02 five independent constraints", A.rank()==5 and len(A.nullspace())==1 and A*v==s.zeros(5,1))
y=tuple(Q(int(i),6) for i in v);q,u,d,l,e,h=y
check("SU3 cubic anomaly", 2-1-1==0)
check("SU3 squared hypercharge", 2*q+u+d==0)
check("SU2 squared hypercharge", 3*q+l==0)
multiplicities=(6,3,3,2,1)
check("cubic hypercharge", sum(m*x**3 for m,x in zip(multiplicities,y))==0)
check("mixed gravitational hypercharge", sum(m*x for m,x in zip(multiplicities,y))==0)
check("SU2 doublet parity", (3+1)%2==0)
results["minimal_family_hypercharges"]=[str(x) for x in y]

# T03: given e^c, theta=k*pi/3. Test every possible combination of centers.
reps=[(1,1,1),(-1,0,-4),(-1,0,2),(0,1,-3),(0,0,6),(0,1,3)]
kernel=[]
for a in range(3):
    for b in range(2):
        for k in range(6):
            if all((Q(color*a,3)+Q(weak*b,2)+Q(n*k,6)).denominator==1
                   for color,weak,n in reps):
                kernel.append((a,b,k))
check("T03 maximal common central kernel", set(kernel)=={(k%3,k%2,k) for k in range(6)})
results["center_kernel_integer_triples"]=kernel

# EW mass matrix, eigenvectors and charge checks.
g2,gY,vh,lam,mu2=s.symbols("g2 gY v lambda mu2",positive=True)
M=vh**2/4*s.Matrix([[g2*g2,-g2*gY],[-g2*gY,gY*gY]])
photon=s.Matrix([gY,g2]); massive=s.Matrix([g2,-gY])
check("P0314 photon eigenmode", s.simplify(M*photon)==s.zeros(2,1))
check("P0314 Z eigenmode", s.simplify(M*massive-vh**2*(g2*g2+gY*gY)/4*massive)==s.zeros(2,1))
check("P0314 orthogonal neutral eigenmodes", photon.dot(massive)==0)
x=s.symbols("h",real=True)
V=-mu2*(vh+x)**2/2+lam*(vh+x)**4/4
check("P0202 Higgs stationarity", s.diff(V,x).subs({x:0,mu2:lam*vh**2})==0)
check("P0202 Higgs mass squared", s.simplify(s.diff(V,x,2).subs({x:0,mu2:lam*vh**2})-2*lam*vh**2)==0)
check("unbroken Q on lower Higgs", -Q(1,2)+h==0)
check("SM electric charges", (Q(1,2)+q,-Q(1,2)+q,Q(1,2)+l,-Q(1,2)+l)==(Q(2,3),Q(-1,3),0,-1))

# One-loop index sums derived from three hypothetical copies, 1 complex doublet.
def coeff(C,fw,sc):return -Q(11,3)*C+Q(2,3)*fw+Q(1,3)*sc
tY=3*sum(m*x*x for m,x in zip(multiplicities,y)); hy=2*h*h
t2=3*(3+1)*Q(1,2);t3=3*(2+1+1)*Q(1,2)
bs=(coeff(0,tY,hy),coeff(2,t2,Q(1,2)),coeff(3,t3,0))
check("SM one-loop b coefficients canonical gY", bs==(Q(41,6),Q(-19,6),Q(-7)))
check("GUT-normalized b1", Q(3,5)*bs[0]==Q(41,10))
results["b_Y_2_3"]=[str(x) for x in bs]

# T05: verify independently via eigenvalue log trace and Frechet log-trace partials.
b,h0=s.symbols("b h0",positive=True)
a,c,d,t,e0,delta,theta=s.symbols("a c d t e delta theta",real=True)
rr=s.sqrt((h0+a*delta+t*theta**2/2)**2+((c+d*delta)*theta)**2)
F=b*e0*delta*theta**2/2-s.log(2*s.cosh(b*rr))
direct=s.diff(F,theta,2,delta).subs({delta:0,theta:0})
z,x=s.symbols("z x",real=True)
L=s.log(2*s.cosh(s.sqrt(z*z+x*x)))
Czz=s.diff(L,z,2).subs({z:-b*h0,x:0})
Cxx=s.diff(L,x,2).subs({z:-b*h0,x:0})
Czxx=s.diff(L,x,2,z).subs({z:-b*h0,x:0})
T=s.tanh(b*h0);sech2=1/s.cosh(b*h0)**2
check("T05 C2 zz", s.simplify(Czz-sech2)==0)
check("T05 C2 xx", s.simplify(Cxx-T/(b*h0))==0)
check("T05 C3 zxx", s.simplify(Czxx-(T/(b*h0)**2-sech2/(b*h0)))==0)
formula=b*e0-b*b*(a*t*Czz+2*c*d*Cxx)+b**3*a*c*c*Czxx
check("T05 exact noncommuting mixed derivative incl contacts", s.simplify(direct-formula)==0)
target=b*e0-b*b*a*sech2*(t+c*c/h0)-b*T*(2*c*d/h0-a*c*c/h0**2)
check("T05 published scalar expression", s.simplify(direct-target)==0)
results["mixed_derivative"]=str(target)
results["scope"]="Symbolic consequences of selected input field content and a specified finite two-state theory; not physical identification or a new Lean kernel check."
Path(__file__).with_name("exact_bridge_results.json").write_text(json.dumps(results,indent=2)+"\n")
