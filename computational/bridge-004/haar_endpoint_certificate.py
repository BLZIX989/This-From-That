"""Rigorous rational enclosure of the continuous SU(2)^3 Haar triangle at h=0.
Gauge-fix two links. Integrate the remaining unit quaternion exactly by
power series with rational moment formulas and explicit uniform tail bounds.
Physical normalization is not asserted; s=det(Q)/(r1*r2).
"""
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
import json
# Interval arithmetic for rational endpoints.
class I:
    def __init__(self,l,h=None):
        self.l=F(l);self.h=self.l if h is None else F(h);assert self.l<=self.h
    @staticmethod
    def co(x):return x if isinstance(x,I) else I(x)
    def __add__(s,t):
        t=I.co(t);return I(s.l+t.l,s.h+t.h)
    __radd__=__add__
    def __neg__(s):return I(-s.h,-s.l)
    def __sub__(s,t):return s+-I.co(t)
    def __rsub__(s,t):return I.co(t)+-s
    def __mul__(s,t):
        t=I.co(t);a=[x*y for x in (s.l,s.h) for y in (t.l,t.h)];return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(s,t):
        t=I.co(t);assert not t.l<=0<=t.h;return s*I(1/t.h,1/t.l)
    def show(s):return {'lower':float(s.l),'upper':float(s.h),'width':float(s.h-s.l)}
def moment(n):
    if n%2:return F(0)
    k=n//2;return F(comb(2*k,k),(k+1)*4**k)
# Exact benchmark retains archived tau, w and beta, symmetrizes kq=kl=tau/2.
tau=F(43,77);k=tau/2;w=F(1,13);beta=F(17,10)
G=F(13,20)**2*F(9,25)**2;r1=F(3,8);r2=F(1,8);delta_scale=G*r1*r2
D0=tau*(tau+3*w)**2;A=D0+4*w**3;lam=4*w**3/A
b=(tau+2*w)**2-w*w
dpar=b/D0;dperp_pref=b/A
assert 0<lam<1 and 0<beta<2
# Exact I_m,p = E[u^m exp(beta*u)/(1-lam*u^2)^p], p=1,2.
# |u|<=1, exp(2)<8 (prove e^2<8 by positive Taylor + geometric tail).
assert sum((F(2)**j/factorial(j) for j in range(9)),F(0))+ (F(2)**9/factorial(9))/(1-F(2,10))<8
N=35;M=18
def integral(m,p):
    assert p in (1,2)
    val=sum((beta**n/factorial(n)*(1 if p==1 else j+1)*lam**j*moment(m+n+2*j)
             for n in range(N+1) for j in range(M+1)),F(0))
    tail=lam**(M+1)/(1-lam) if p==1 else lam**(M+1)*(M+2-(M+1)*lam)/(1-lam)**2
    err=8*tail+8*beta**(N+1)/factorial(N+1)/(1-lam)**p
    return I(val-err,val+err)
ints={(m,p):integral(m,p) for m in range(4) for p in (1,2)}
Z=ints[0,1]
# R(u,nz)=A0+B0*nz²,
# A0=dpar/3+7*dperp/6, B0=(dpar-dperp)/2.
# mean on S²: Rbar=dpar/2+dperp.
# angular joint R*Wz²=(1-u²)*(19*dpar/90+13*dperp/45).
# Derivation: A0/3+B0/5=dpar*(1/9+1/10)+dperp*(7/18-1/10).
Eu=ints[1,1]/Z
Ez2=(ints[0,1]-ints[2,1])/Z/3
ER=(dpar*ints[0,1]/2+dperp_pref*ints[0,2])/Z
ERu=(dpar*ints[1,1]/2+dperp_pref*ints[1,2])/Z
ERz2=(F(19,90)*dpar*(ints[0,1]-ints[2,1])+F(13,45)*dperp_pref*(ints[0,2]-ints[2,2]))/Z
covu=ERu-ER*Eu;covz=ERz2-ER*Ez2
curv=beta/4*Eu-beta**2/4*Ez2
slope=2*k*k*ER
mixed=k*k/2*(-beta*covu+beta**2*covz)
assert slope.l>0 and mixed.h<0
assert mixed.h-mixed.l<F(1,10**16)
# exact leading joint small-beta, small-w coefficient.
var=moment(4)-moment(2)**2
cov=F(1,24)-moment(2)**2
lead_cov_u=2*(F(7,3)*var+cov)
lead_cov_z=2*(F(7,3)*cov+var)
assert (lead_cov_u,lead_cov_z)==(F(1,4),F(1,36))
assert (lead_cov_z-lead_cov_u)/2==F(-1,9)
vals=dict(tau=str(tau),k=str(k),w=str(w),beta=str(beta),lambda_=str(lam),
          normalized_s_alignment=slope.show(),delta_alignment=(slope/delta_scale).show(),
          twist_curvature=curv.show(),mixed_s_theta_theta=mixed.show(),
          mixed_delta_theta_theta=(mixed/delta_scale).show(),
          mean_R=ER.show(),cov_R_W0=covu.show(),cov_R_Wz2=covz.show(),
          exact_rational_intervals={name:[str(x.l),str(x.h)] for name,x in
            {'mean_R':ER,'slope_s':slope,'mixed_s_theta_theta':mixed,'mixed_delta_theta_theta':mixed/delta_scale}.items()},
          asymptotic_coefficient='-k^2/(9*tau^4) times beta^2*w^3',
          exp_order=N,geometric_order=M)
Path(__file__).with_name('haar_endpoint_results.json').write_text(json.dumps(vals,indent=2)+'\n')
print('PASS continuous Haar interval, positivity and strictly negative mixed derivative')
print({key:value for key,value in vals.items() if key!='exact_rational_intervals'})
