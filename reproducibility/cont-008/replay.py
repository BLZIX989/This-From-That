#!/usr/bin/env python3
"""Scoped CONT-008 replay: exact arithmetic policy checks and actual finite reference witnesses.
Float linear algebra proposes vectors only. All accepted intervals use rational residuals.
"""
import importlib.util, json, sys
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt
import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import cg
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('c7',ROOT/'cont-007/replay.py')
c7=importlib.util.module_from_spec(spec);spec.loader.exec_module(c7)
c6,c5,cal,S,e=c7.c6,c7.c5,c7.cal,c7.S,c7.e
gaps=json.loads((ROOT/'mid-001h/gap-results.json').read_text())
def ip(x,y,scale=S*S):
    return F(sum(int(a)*int(b) for a,b in zip(x,y)),scale)
def span(m,t,v,rho):
    gap=F(t,S)-F(gaps[str(m)]['beta2_interval'][1])
    assert gap>2*rho and 2*rho<F(1,1000)
    return 4*rho/gap+abs(ip(v,v)-1) # unit normalized ground projection
def finite(m):
    C,Fine=cal.mesh(m),cal.mesh(2*m)
    mapping,perm,*_=c7.mapping(m,C,Fine)
    B,Bf=c7.sparse_B(C),c7.sparse_B(Fine)
    tc,v,rho=c7.approx_eigen(B);tf,vf,rhof=c7.approx_eigen(Bf)
    dx=span(m,tc,v,rho)
    span(2*m,tf,vf,rhof)
    assert F(tf,S)-2*rhof>F(17,5)
    x=np.empty_like(v)
    for a in range(len(C[0])):
        fm=c6.flag(perm[a]);J=np.zeros((8,8),dtype=np.int64)
        for i,j,k in product(range(2),range(2),range(4)):
            q=round(fm[i][j].mid()*S);assert (fm[i][j]-F(q,S)).mag()<=F(1,S)
            J[4*i+k,4*j+k]=q
        x[8*a:8*a+8]=c7.rnd(c7.prod(J,v[8*a:8*a+8,None])).ravel()
    dx+=F(2,S)*c7.ceilnorm(v)+F(isqrt(len(v))+1,S)
    xn=c7.ceilnorm(x)
    assert xn<=1+dx
    si=c5.ix([mapping[a] for a in range(len(C[0]))])
    di=c5.ix(sorted(set(range(len(Fine[0])))-set(mapping.values())))
    D=Bf[di,:][:,di];Fmat=Bf[di,:][:,si];P=Bf[si,:][:,si]
    M=tf*eye(len(di),format='csr',dtype=np.int64)-D
    fx=c7.sparseprod(Fmat,x)
    yp,info=cg(M.astype(float)/S,fx.astype(float)/(S*S),rtol=1e-11,maxiter=1000)
    assert info==0
    y=np.rint(yp*S).astype(np.int64)
    yn=c7.ceilnorm(y)
    # residual for nominal rational solve; true RHS and true operator errors
    rs=c7.ceilnorm(fx-c7.sparseprod(M,y),S*S)
    dy=20*(rs+2*dx+e*xn+(e+2*rhof)*yn)
    exterior=ip(x,c7.sparseprod(P,x),S**3)
    exteriorerr=e*xn*xn+dx*(2+dx)
    sigma=ip(fx,y,S**3)
    sigmaerr=2*dy+2*dx*yn+e*xn*yn
    metric=1+ip(y,y)
    metricerr=dy*(2*yn+dy)
    delta=F(tf-tc,S)
    # Coarse exterior edge matrix (same v coordinates).
    Ce=(C[0],C[1],C[2],C[4],C[4])
    Ec=c7.sparse_B(Ce)
    extc=ip(v,c7.sparseprod(Ec,v),S**3)
    ev=span(m,tc,v,rho)
    extcerr=e*c7.ceilnorm(v)**2+ev*(2+ev)
    coarse_internal=F(tc,S)-extc
    internalerr=2*rho+extcerr
    extdiff=extc-exterior
    extdifferr=extcerr+exteriorerr
    raw=F(tf,S)-exterior-sigma
    rawerr=2*rhof+exteriorerr+sigmaerr
    assert metric-metricerr>1
    # Rayleigh of K_c at G^{1/2} x (normalized), not canonical x!
    qlo=max(F(0),raw-rawerr)/(metric+metricerr)
    qhi=(raw+rawerr)/(metric-metricerr)
    print(m,[(nm,float(a),float(b)) for nm,a,b in [('delta',delta,2*(rho+rhof)),('T',coarse_internal,internalerr),('exterior_delta',extdiff,extdifferr),('sigma',sigma,sigmaerr),('metric',metric,metricerr),('raw',raw,rawerr),('generalized',(qlo+qhi)/2,(qhi-qlo)/2)]],file=sys.stderr,flush=True)
    # Broad rational bins are deliberately fixed, not rounded floating-proposal values.
    return dict(mesh=m,values=[(nm,a-b,a+b) for nm,a,b in [('edge_shift',delta,2*(rho+rhof)),('coarse_internal',coarse_internal,internalerr),('exterior_difference',extdiff,extdifferr),('self_energy',sigma,sigmaerr),('metric',metric,metricerr),('raw_schur',raw,rawerr)]]+[('generalized_rayleigh',qlo,qhi)])
def tail_depth(tol,kind):
    # q=6/7 Chebyshev residual: ||R-p|| <=40q^n.
    # Sigma absolute <=120q^n; metric absolute <=4800(q^n+q^(2n)).
    q=F(6,7);r=F(1);n=0
    while (120*r if kind=='self_energy' else 4800*(r+r*r))>tol:
        r*=q;n+=1
    return n
def run():
    assert F(67,64)==1+F(3,64)
    assert F(3,8)==F(3)/(4+4)
    assert F(148)<F(13)**2
    assert F(6,7)==F(13-1,13+1)
    table=[{'tolerance':str(t),'self_energy_degree_plus_one':tail_depth(t,'self_energy'),'metric_degree_plus_one':tail_depth(t,'metric')} for t in (F(1,100),F(1,10000),F(1,1000000))]
    bins={
        1:{'edge_shift':(61,63),'coarse_internal':(2420,2430),'exterior_difference':(-20,-17),'self_energy':(1070,1110),'metric':(2300,2330),'raw_schur':(1360,1400),'generalized_rayleigh':(580,610)},
        2:{'edge_shift':(16,18),'coarse_internal':(2420,2450),'exterior_difference':(-10,2),'self_energy':(990,1180),'metric':(2290,2510),'raw_schur':(1250,1480),'generalized_rayleigh':(500,650)}
    }
    ans=[]
    for m in (1,2):
        d=finite(m);checked={}
        for name,lo,hi in d['values']:
            a,b=map(lambda n:F(n,1000),bins[m][name])
            assert a<lo<=hi<b,(m,name,float(lo),float(hi))
            checked[name]=[str(a),str(b)]
        ans.append({'mesh':m,'fine_mesh':2*m,'strict_rational_enclosures':checked})
    print(json.dumps({'scope':'actual CAL.524 standard-copy original ground v, canonical strong-port alignment; generalized Rayleigh on G^(1/2)x; finite only','tail_depths':table,'ground_decomposition':ans},indent=2,sort_keys=True))
if __name__=='__main__':run()
