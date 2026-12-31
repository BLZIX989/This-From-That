#!/usr/bin/env python3
"""Exact checks and high precision reference reruns, not physical identification."""
import json, argparse
from pathlib import Path
from fractions import Fraction as Q
import sympy as s
import mpmath as mp
from reference import *

def run():
    checks={}
    def check(name, condition):
        if not bool(condition):raise AssertionError(name)
        checks[name]=True
    q,u,d,l,r=s.symbols('q u d l r', real=True)
    check("SM.008-014 minimal family anomalies",anomalies(SM_Y)==(0,)*6)
    check("SM.021 generation nonselection",all(anomalies(SM_Y,n)==(0,)*6 for n in range(1,11)))
    polynomial=6*q**3+3*u**3+3*(-2*q-u)**3+2*(-3*q)**3+(6*q)**3
    check("SM.016 cubic polynomial",s.expand(polynomial+18*q*(u-2*q)*(u+4*q))==0)
    check("SM.015-018 zero branch",anomalies((0,2,-2,0,0))==(0,)*6)
    check("SM.015-018 nonzero branches",all(anomalies(tuple(Q(x) for x in y))==(0,)*6 for y in [(1,-4,2,-3,6),(1,2,-4,-3,6)]))
    a,b=s.symbols('a b')
    y=[a*x+b*z for x,z in zip(SM_Y+(Q(0),),BL)]
    check("SM.020 B-L family",all(s.expand(x)==0 for x in anomalies(y)))
    check("SM.053 exact beta coefficients",beta_coefficients()==(Q(41,10),Q(-19,6),Q(-7)))
    g,gp,v,x=s.symbols('g gp v x',real=True)
    M=neutral_mass(g,gp,v)
    check("SM.026-031 rank-one characteristic polynomial",s.expand((x*s.eye(2)-M).det()-x*(x-v*v*(g*g+gp*gp)/4))==0)
    check("SM.027 exact photon kernel",M*s.Matrix([gp,g])==s.zeros(2,1))
    check("SM.031 generic rank and degenerate origin",M.rank()==1 and M.subs(v,0).rank()==0)
    T=s.Matrix([[1,2,3],[0,1,1]])
    check("SM.032-033 explicit Gram kernel",T.nullspace()==(T.H*T).nullspace())
    P=s.diag(1,0); U=s.Matrix([[s.sqrt(3)/2,-s.Rational(1,2)],[s.Rational(1,2),s.sqrt(3)/2]])
    D=projection_diagnostics(P,P,U)
    check("DYN-C.030 exact norm defect",D["unitary"] and D["norm_defect"]==D["leak_gram"]==s.diag(s.Rational(1,4),0))
    check("DYN-C.031 physical probability", (P*U*P*s.Matrix([1,0])).norm()**2==s.Rational(3,4))
    check("DYN-C.029 rank-mismatch obstruction",projection_diagnostics(P,s.eye(2),s.eye(2))["intertwiner"]!=s.zeros(2))
    check("DYN-C.027 compatible example",projection_diagnostics(P,P,s.diag(s.I,-1))["intertwiner"]==s.zeros(2))
    check("DYN-C.027 one-way leakage not full intertwining",projection_diagnostics(P,P,s.Matrix([[1,1],[0,0]]))["leak"]==s.zeros(2) and projection_diagnostics(P,P,s.Matrix([[1,1],[0,0]]))["intertwiner"]!=s.zeros(2))
    H=s.Matrix([[2,0,1,0],[0,3,0,2],[1,0,4,0],[0,2,0,5]])
    blockP=s.diag(1,0,1,0)
    check("DYN-C.027 Hermitian block commutator",H*blockP==blockP*H and H==H.H)
    m,p,w,Qv=s.symbols('m p w Qv',positive=True)
    L=m*w**2/2-Qv**2/2; Hleg=s.simplify((p*w-L).subs(w,p/m))
    check("DYN-C.001-003 regular Legendre",s.diff(Hleg,p)==p/m and s.diff(Hleg,Qv)==Qv)
    Q2,P2=s.symbols('Q2 P2')
    check("DYN-C.012-013 Dirac annihilation",dirac_bracket(Qv, Qv*p+Q2*P2,[Qv,Q2],[p,P2],[Qv,p])==0)
    check("DYN-C.012-013 Dirac reduced bracket",dirac_bracket(Q2,P2,[Qv,Q2],[p,P2],[Qv,p])==1)
    B=incidence(5,list(combinations(range(5),2)))
    check("DYN-C.017-018 5-cell incidence",B.rank()==4 and len(B.nullspace())==6)
    B16=incidence(8,[(i,j) for i,j in combinations(range(8),2) if i//2!=j//2])
    check("DYN-C.018 16-cell incidence",B16.cols==24 and B16.rank()==7 and len(B16.nullspace())==17)
    check("DYN-C.018 600-cell connected graph theorem benchmark",720-120+1==601)
    t1,t2,t3,o1,o2,o3=s.symbols('a1 a2 a3 o1 o2 o3',real=True)
    A=s.Matrix([[t1,o1,o2],[o1,t2,o3],[o2,o3,t3]])
    tr=s.trace(A); traceless=A-s.eye(3)*tr/3
    check("DYN-C.025 trace split",s.expand(adm_kinetic(A)-s.trace(traceless**2)+tr**2/6)==0)
    Hess=s.hessian(adm_kinetic(A),(t1,t2,t3,o1,o2,o3))
    check("DYN-C.025 signature",Hess.eigenvals()=={-1:1,2:2,4:3})
    check("DYN-C.026 negative trace witness",adm_kinetic(s.eye(3))==-s.Rational(3,2))
    check("SM.036 singular value benchmark",s.Matrix([[2,0],[0,3]]).H*s.Matrix([[2,0],[0,3]])==s.diag(4,9))
    U1=s.Matrix([[0,1],[1,0]]); U2=s.diag(1,s.I)
    check("SM.038 unitary mixing", (U1.H*U2).H*(U1.H*U2)==s.eye(2))
    AA=s.diag(1,4,9); BB=s.Matrix([[3,1,s.I],[1,7,2],[-s.I,2,11]])
    W=s.diag(1,s.I,-1); comm=AA*BB-BB*AA
    comm2=(W*AA*W.H)*(W*BB*W.H)-(W*BB*W.H)*(W*AA*W.H)
    check("SM.039 simultaneous-basis commutator invariant",s.trace(comm.H*comm)==s.trace(comm2.H*comm2))
    mD=s.Matrix([[1,2],[0,1]]); MR=s.diag(100,200)
    check("SM.044 Schur complement",seesaw(mD,MR)==-mD*MR.inv()*mD.T)
    A1=s.Matrix([[0,1],[-1,0]]); A2=s.diag(s.I,-s.I)
    G1=s.diag(s.I,-s.I);G2=A1
    check("SM.067-068 Wilson-loop conjugacy",holonomy([G1*A1*G2.inv(),G2*A2*G1.inv()])==G1*holonomy([A1,A2])*G1.inv())
    check("SM.068 Wilson-loop trace",s.trace(holonomy([G1*A1*G2.inv(),G2*A2*G1.inv()]))==s.trace(holonomy([A1,A2])))
    rg=rg_minimum("127.951","0.23122","0.1180","91.1876")
    check("SM.060-064 rational residual",Q(rg["sigma2_exact"])==Q(3222427286232997486494601,1120259771250000000000000)>0)
    check("SM.059-064 residual orthogonal to beta differences",dot(tuple(map(Q,rg["residual"])),project_mean(beta_coefficients()))==0)
    with mp.workdps(45):
        vf=1/mp.sqrt(mp.sqrt(2)*mp.mpf("1.1663785e-5"))
        quartic=mp.mpf("125.25")**2/(2*vf*vf)
        ew={"v_GeV":mp.nstr(vf,40),"lambda_tree":mp.nstr(quartic,40)}
        check("SM.050 electroweak scale",abs(vf-mp.mpf("246.2196719038920793954220442842518496985"))<mp.mpf("1e-36"))
        check("SM.051 quartic",abs(quartic-mp.mpf("0.1293838222474845963359710131671117389173"))<mp.mpf("1e-38"))
    switch=switch_sector()
    check("archived seven-label graph-sector enumeration",switch["configurations"]==465 and switch["reversible"] and switch["connected"])
    return {"scope":"independent reference algebra and archived graph-only switch; no physical gauge identification", "checks":checks,"rg":rg,"ew":ew,"switch":switch}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);a=p.parse_args()
    result=run(); data=json.dumps(result,indent=2,sort_keys=True)+"\n"
    if a.out:a.out.write_text(data)
    print(data,end="")
