#!/usr/bin/env python3
"""Exact rational kernels, Walsh-frame certificates and finite examples, not a ground solver."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import importlib.util, json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('prior',ROOT/'reproducibility/rec-002g/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.fmodule

def kernel(x): return 3*x*x/((4+x*x)*(1+x*x))
def response(energies,weights,l):
    return sum(w*l*l/(l*l+e*e) for e,w in zip(energies,weights))
def sign(z,v): return 1-2*((z&v).bit_count()%2)

def kernels():
    values=[F(0)]+[F(i,j) for i in range(1,49) for j in (1,2,3,8,16,64)]
    for x in values:
        k=kernel(x)
        assert k==4/(4+x*x)-1/(1+x*x)
        assert 0<=k<=F(1,3) and k<=3*x*x/4
        if x: assert k>0 and k<=3/(x*x)
    checks=0; rows=[]
    # equal first moments: endpoint sequences and a fixed interior sequence
    for n in (1,2,4,8,16,32,64,128):
        Es=[F(1,n),F(1),F(n)]
        W=[F(1),F(1),F(1)]
        a=[response([e],[w],F(2))-response([e],[w],F(1)) for e,w in zip(Es,W)]
        assert a==[kernel(e) for e in Es]
        assert a[0]<=F(3,4*n*n) and a[2]<=F(3,n*n)
        rows.append({'n':n,'soft':str(a[0]),'interior':str(a[1]),'uv':str(a[2])})
        checks+=3
        # explicit rational certified window, C=3; w=1/4, delta=1/6,R=12
        c=F(3); w=F(1,4);delta=F(1,6);R=F(12)
        assert 3*c*delta**2/4<=w/4 and 3*c/R**2<=w/4
        wit=sum(kernel(e)*v for e,v in zip(Es,W))
        if wit>=w:
            mid=sum(v for e,v in zip(Es,W) if delta<=e<=R)
            assert mid>=3*w/2
    return {'pointwise_cases':len(values),'endpoint_cases':checks,'rows':rows}

def walsh_frame_small():
    # each row is a sign vector; exact source-vector correlations (not TFT spectra).
    N=9;r=N.bit_length();M=1<<r
    vec=[[F((i*7+j*3)%11-5,3) for j in range(4)] for i in range(N)]
    Es=[F(1,7),F(2),F(9),F(13)]
    expected=[sum(v[j]**2 for v in vec)/N for j in range(4)]
    vals=[]
    for z in range(M):
        vals.append([sum(sign(z,x+1)*vec[x][j] for x in range(N))**2/N for j in range(4)])
    for i in range(N):
        for j in range(N):
            assert sum(sign(z,i+1)*sign(z,j+1) for z in range(M))==M*(i==j)
    actual=[sum(v[j] for v in vals)/M for j in range(4)]
    assert actual==expected
    for k in range(5):
        assert sum(sum(e**k * v for e,v in zip(Es,row)) for row in vals)/M==sum(e**k*v for e,v in zip(Es,expected))
    # Penalty selection on an illustrative high-energy spectrum with covariance.
    eps=F(1,64); E=256/eps**2
    m0=[eps**2*sum(row) for row in vals];m1=[E*x for x in m0]
    q=sum(m1)/M;C=max(m1)
    assert q>0 and sum(m0)/M<=576*eps**2
    penalty=[x-q*y/(1152*eps**2) for x,y in zip(m1,m0)]
    z=max(range(M),key=penalty.__getitem__)
    assert penalty[z]>=q/2 and m0[z]<=1152*C*eps**2/q
    return {'sites':N,'signs':M,'gram_checks':N*N,'moments_checked':5,'selected_probe':z,
            'scope':'illustrative vector covariance; not actual ground data'}

def geometries():
    bases={'5-cell':list(combinations(range(5),4)),
           '16-cell':[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           '600-cell':g.regular()}
    out={}
    for name,b in bases.items():
        for m in ((1,2,3,4,8) if name=='5-cell' else ((1,2,4) if name=='16-cell' else (1,2))):
            fine,E,adj,_,amp=g.mesh(b,m);N=len(fine);r=N.bit_length();M=1<<r
            assert N<M<2*(N+1) and len(E)==2*N and all(len(row)==4 for row in adj)
            # For every distinct-label link, a nonzero XOR has a coordinate that
            # reverses the product. This certifies pairing over the entire frame.
            for x,y in E:
                v,w=x+1,y+1;d=v^w;bit=d&-d
                assert d and bit<M and sign(bit,v)*sign(bit,w)==-1
            out[f'{name}/m={m}']={'cells':N,'links':len(E),'sign_frame_size':M,'edge_pair_certificates':len(E)}
    return out

def commutator_test():
    # Explicit two-level cross moments: J=sigma_y, B=sigma_x, ground |0>.
    # Z=-i; sign(a)=+1, zeta=1, Q=e, M3(B)=e^3, D2=e^2.
    rows=[]
    for n in (1,2,4,8,16,64,128):
        e=F(1,n);q=e;b3=e**3;d2=e**2
        assert d2**2==q*b3
        # A uniform upper bound B3=1 gives a valid but potentially weak test.
        assert q>=d2**2
        rows.append({'energy':str(e),'Q':str(q),'D2':str(d2),'B3':str(b3)})
    return rows

if __name__=='__main__':
    print(json.dumps({'scope':'Exact rational kernels, Walsh orthogonality and geometry; illustrative covariance and cross measures only. No interacting ground-state computation.',
                      'kernels':kernels(),'small_frame':walsh_frame_small(),'geometries':geometries(),'commutator_cases':commutator_test()},indent=2,sort_keys=True))
