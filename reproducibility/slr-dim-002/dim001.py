"""Exact dimension-dependent coefficients and O(N) product heat traces."""
import csv,math
from fractions import Fraction as Q
from pathlib import Path
HERE=Path(__file__).resolve().parent

def vector_floor(d,t):
    t=Q(t);m=(2+t*t)/(1+t*t)
    bond=(4+4*t+t*t)/(1+t*t)
    return Q(4,3)*(bond/2+(d-Q(1,2))*m*m)

def vector_ceiling(d):
    return Q(16*(d+1),3)

def moment_bound(d,l,b,m,rho):
    assert d>=1 and l>=1 and m>=1 and m%2==1
    z=2*d
    # Connected support after r steps, includes at least l+r-1 internal
    # edges if the maximal size l+r is attained.
    count=math.prod((z-1)*(l+r)+1 for r in range(m))
    return 16*b*b*l*(l+m)*count*(16+rho)**(m-1)

def heat(n,tau,L=1):
    h=L/n
    ev=[4*math.sin(math.pi*j/n)**2/h**2 for j in range(n)]
    w=[math.exp(-tau*x) for x in ev]
    return math.fsum(w)/n, 2*tau*math.fsum(x*y for x,y in zip(ev,w))/math.fsum(w)

def spectrum(n,indices,L=1):
    return sum(4*math.sin(math.pi*j/n)**2/(L/n)**2 for j in indices)

def write():
    with (HERE/'results/heat_trace.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['N_per_axis','tau','d_s_1','d_s_3','P_1','P_3','relative_lambda_error_mode_111'])
        for n in (16,32,64,128,256,512,1024):
            tau=1/(8*n);p,ds=heat(n,tau)
            w.writerow([n,tau,ds,3*ds,p,p**3,1-spectrum(n,(1,1,1))/(12*math.pi**2)])
    with (HERE/'results/moment_bounds.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['dimension','rho','vector_M1_lower','vector_M1_upper','scalar_M1_upper','vector_M3_upper','R_for_half_vector_weight'])
        for d in (1,2,3):
            for rho in (9,64):
                a=vector_floor(d,Q(1,10));m3=moment_bound(d,1,2,3,rho)
                # Smallest integer R whose Markov lower bound >=1/2.
                v=2*Q(m3)/a;r=math.isqrt(v.numerator//v.denominator)
                if r*r<v:r+=1
                w.writerow([d,rho,str(a),str(vector_ceiling(d)),moment_bound(d,2,6,1,rho),m3,r])
if __name__=='__main__':write()
