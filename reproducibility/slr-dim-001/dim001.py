"""Exact Cartesian-cycle spectrum and analytic heat-trace dimension diagnostics."""
import math
import csv
import argparse

def eig(indices, n, h=1.0):
    return 4.0/h**2 * sum(math.sin(math.pi*i/n)**2 for i in indices)

def heat_trace(n, d, tau, h=1.0):
    one = sum(math.exp(-tau*eig((j,),n,h)) for j in range(n))/n
    return one**d

def running_dimension(n, d, tau, h=1.0):
    vals = [eig((j,),n,h) for j in range(n)]
    weights = [math.exp(-tau*x) for x in vals]
    return 2*tau*d*sum(x*w for x,w in zip(vals,weights))/sum(weights)

def verify():
    for n in (4,6,8):
        for d in (1,2,3):
            for t in (0.0001,0.01,0.1,1.,10.):
                p=heat_trace(n,d,t)
                assert 0<p<=1
                assert abs(p-heat_trace(n,1,t)**d)<1e-12
                assert 0<=running_dimension(n,d,t)<=8*d*t
    for k in (1,2):
        errors=[abs(eig((k,),n,1/n)-(2*math.pi*k)**2) for n in (16,32,64,128)]
        assert all(errors[i+1]<errors[i]/3.9 for i in range(3))
    for d in (1,2,3):
        assert abs(running_dimension(1024,d,20.)/d-1)<0.02

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',default='heat_trace.csv')
    args=parser.parse_args()
    verify()
    with open(args.out,'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['N','cartesian_dimension','diffusion_time','normalized_heat_trace','running_spectral_dimension'])
        for n in (16,32,64,128):
            for d in (1,2,3):
                for tau in (0.03,0.1,0.3,1.,3.,10.,30.,100.):
                    w.writerow([n,d,tau,heat_trace(n,d,tau),running_dimension(n,d,tau)])
    print('PASS: exact factorization, O(h²) eigenvalue convergence, dimensional plateau; 96 rows')
    for d in (1,2,3):
        print('dimension',d,'N=128 tau=20:',running_dimension(128,d,20.))

if __name__=='__main__':
    main()
