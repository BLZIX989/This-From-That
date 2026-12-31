"""TFT-REV-002: exact fixed-family charges, chiral vertices and stress Ward controls."""
import argparse
import itertools
import json
from pathlib import Path
import sympy as s

def certify():
    checks = {}
    def check(name, condition):
        if not bool(condition):
            raise AssertionError(name)
        checks[name] = True
    def eq(a,b):
        d=a-b
        return all(s.expand(x)==0 for x in d) if isinstance(d,s.MatrixBase) else s.simplify(d)==0
    # All left-handed Weyl fields; conjugate right-handed particles.
    rows=[('Q',3,2,1,1),('uc',3,1,-4,-1),('dc',3,1,2,-1),
          ('L',1,2,-3,0),('ec',1,1,6,0)]
    check('REV.10 Weyl components',sum(c*w for _,c,w,_,_ in rows)==15)
    check('REV.10 SU3 cubic',sum(w*t for _,c,w,_,t in rows if c==3)==0)
    check('REV.10 SU3 squared U1',sum(w*y for _,c,w,y,t in rows if c==3)==0)
    check('REV.10 SU2 squared U1',sum(c*y for _,c,w,y,t in rows if w==2)==0)
    check('REV.10 mixed gravitational',sum(c*w*y for _,c,w,y,t in rows)==0)
    check('REV.10 U1 cubic',sum(c*w*y**3 for _,c,w,y,t in rows)==0)
    check('REV.10 SU2 doublet parity',sum(c for _,c,w,y,t in rows if w==2)==4)
    check('REV.10 Yukawa charge sums',1+3-4==1-3+2==-3-3+6==0)
    q,h,u,d,l,e,n=s.symbols('q h u d l e n',real=True)
    sol=s.solve([q+h+u,q-h+d,l-h+e,3*q+l,
                 6*q+3*u+3*d+2*l+e],(u,d,l,e,h))
    check('REV.11 minimal conditional uniqueness',sol=={u:-4*q,d:2*q,l:-3*q,e:6*q,h:3*q})
    check('REV.11 no Yukawa zero-quark branch',eq((6*q**3+3*u**3+3*d**3+2*l**3+e**3).subs({q:0,d:-u,l:0,e:0}),0))
    soln=s.solve([q+h+u,q-h+d,l-h+e,l+h+n,3*q+l],(u,d,l,e,n))
    check('REV.12 sterile solution',soln=={u:-q-h,d:h-q,l:-3*q,e:h+3*q,n:3*q-h})
    check('REV.12 sterile SU3 mixed',eq((2*q+u+d).subs(soln),0))
    check('REV.12 sterile gravity',eq((6*q+3*u+3*d+2*l+e+n).subs(soln),0))
    check('REV.12 sterile cubic',eq((6*q**3+3*u**3+3*d**3+2*l**3+e**3+n**3).subs(soln),0))
    bl=s.Matrix([s.Rational(1,3),-s.Rational(1,3),-s.Rational(1,3),-1,1,1,0])
    Y=s.Matrix([s.Rational(1,6),-s.Rational(2,3),s.Rational(1,3),-s.Rational(1,2),1,0,s.Rational(1,2)])
    check('REV.12 independent Y and B-L basis',eq(2*h*Y+(3*q-h)*bl,s.Matrix([q,-q-h,h-q,-3*q,h+3*q,3*q-h,h])))
    check('REV.12 Majorana neutrality',s.solve(2*(3*q-h),h)==[3*q])
    # Central phases in units 2pi/6; e^c fixes r to six roots.
    multiplets=rows+[('H',1,2,3,0)]
    kernel=[(a,b,r) for a,b,r in itertools.product(range(3),range(2),range(6))
            if all((2*a*t+3*b*(w==2)+r*y)%6==0 for _,c,w,y,t in multiplets)]
    check('REV.13 center kernel exhaustive',set(kernel)=={(r%3,r%2,r) for r in range(6)})
    subgroups=[]
    for mask in range(1,64):
        A={r for r in range(6) if mask>>r&1}
        if 0 in A and all((a-b)%6 in A for a in A for b in A):
            subgroups.append(sorted(A))
    check('REV.13 subgroup alternatives',sorted(map(len,subgroups))==[1,2,3,6])
    I=s.I
    pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
    T=[P/2 for P in pauli]
    check('REV.14 SU2 normalization',all(eq(s.trace(a*b),s.Rational(int(i==j),2)) for i,a in enumerate(T) for j,b in enumerate(T)))
    E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[j,:]
    G=[(E(0,1)+E(1,0))/2, -I*(E(0,1)-E(1,0))/2,
       s.diag(1,-1,0)/2,(E(0,2)+E(2,0))/2,-I*(E(0,2)-E(2,0))/2,
       (E(1,2)+E(2,1))/2,-I*(E(1,2)-E(2,1))/2,s.diag(1,1,-2)/(2*s.sqrt(3))]
    for label, gens in [('SU2',T),('SU3',G)]:
        check('REV.14 '+label+' Hermitian traceless',all(eq(M.H,M) and eq(s.trace(M),0) for M in gens))
        check('REV.14 '+label+' Lie closure',all(eq((A*B-B*A).applyfunc(s.simplify),sum((2*s.trace((A*B-B*A)*C)*C for C in gens),s.zeros(A.rows)).applyfunc(s.simplify))
                  for A in gens for B in gens))
    check('REV.14 SU3 normalization',all(eq(s.trace(a*b),s.Rational(int(i==j),2)) for i,a in enumerate(G) for j,b in enumerate(G)))
    check('REV.14 antifundamental representation',all(eq((-a.conjugate())*(-b.conjugate())-(-b.conjugate())*(-a.conjugate()),(a*b-b*a).conjugate()) for a in G for b in G))
    charges={'uL':s.Rational(1,2)+Y[0],'dL':-s.Rational(1,2)+Y[0],
             'nuL':s.Rational(1,2)+Y[3],'eL':-s.Rational(1,2)+Y[3],
             'uR':-Y[1],'dR':-Y[2],'eR':-Y[4]}
    check('REV.15 electric charges and vectorlike photon',list(charges.values())==[s.Rational(2,3),-s.Rational(1,3),0,-1,s.Rational(2,3),-s.Rational(1,3),-1])
    g,gp=s.symbols('g gp',positive=True)
    W1,W2,W3,B=s.symbols('W1 W2 W3 B',real=True)
    A,Z,Wp,Wm=s.symbols('A Z Wp Wm')
    D=s.sqrt(g**2+gp**2); sw=gp/D; cw=g/D
    neutral=(g*T[2]*W3+gp*Y[0]*s.eye(2)*B).subs({W3:sw*A+cw*Z,B:cw*A-sw*Z})
    check('REV.15 neutral vertex',all(eq(x,0) for x in neutral-(g*sw*(T[2]+Y[0]*s.eye(2))*A+g/cw*(T[2]-sw**2*(T[2]+Y[0]*s.eye(2)))*Z)))
    charged=g*(T[0]*W1+T[1]*W2).subs({W1:(Wp+Wm)/s.sqrt(2),W2:I*(Wp-Wm)/s.sqrt(2)})
    check('REV.15 charged vertex',eq(charged,g/s.sqrt(2)*s.Matrix([[0,Wp],[Wm,0]])))
    # Covariant derivative and scalar contact vertex, arbitrary doublet data.
    x,y,z,w,dx,dy,dz,dw=s.symbols('x y z w dx dy dz dw',real=True)
    phi=s.Matrix([x+I*y,z+I*w]); dphi=s.Matrix([dx+I*dy,dz+I*dw])
    U,V=s.symbols('U V',real=True)
    M=U*T[0]+V*T[2]
    Dphi=dphi-I*M*phi
    kinetic=-(Dphi.H*Dphi)[0]
    expansion=-(dphi.H*dphi)[0]+I*(dphi.H*M*phi)[0]-I*(phi.H*M*dphi)[0]-(phi.H*M*M*phi)[0]
    check('REV.14 scalar covariant derivative action',eq(kinetic,expansion))
    check('REV.14 scalar seagull Hessian',all(eq(s.diff(kinetic,A,B),-(phi.H*(TA*TB+TB*TA)*phi)[0]) for A,TA in [(U,T[0]),(V,T[2])] for B,TB in [(U,T[0]),(V,T[2])]))
    Om=s.symbols('o0:3',real=True); dOm=s.symbols('do0:3',real=True)
    O=sum((a*A for a,A in zip(Om,T)),s.zeros(2))
    dO=sum((a*A for a,A in zip(dOm,T)),s.zeros(2))
    deltaM=dO+I*(O*M-M*O)
    deltaDphi=I*dO*phi+I*O*dphi-I*deltaM*phi-I*M*(I*O*phi)
    check('REV.14 gauge covariance infinitesimal',eq(deltaDphi,I*O*Dphi))
    # One arbitrary Lorentz-pair curvature: Lie algebra expansion of F².
    av=s.Matrix(s.symbols('av0:3',real=True)); bv=s.Matrix(s.symbols('bv0:3',real=True))
    fv=s.Matrix(s.symbols('fv0:3',real=True))
    Ac=sum((v*Tj for v,Tj in zip(av,T)),s.zeros(2))
    Bc=sum((v*Tj for v,Tj in zip(bv,T)),s.zeros(2))
    F0=sum((v*Tj for v,Tj in zip(fv,T)),s.zeros(2))
    curved=F0-I*g*(Ac*Bc-Bc*Ac)
    C=av.cross(bv)
    check('REV.14 Yang Mills curvature',eq(curved,sum(((fv[j]+g*C[j])*T[j] for j in range(3)),s.zeros(2))))
    check('REV.14 Yang Mills cubic quartic',eq(-s.trace(curved*curved)/2,-(fv.dot(fv)+2*g*fv.dot(C)+g*g*C.dot(C))/4))
    # Exact free/tree-level Fourier Ward contractions, metric -+++.
    eta=s.diag(-1,1,1,1)
    p=s.Matrix(s.symbols('p0:4',real=True)); pp=s.Matrix(s.symbols('r0:4',real=True))
    k=pp-p; P=pp+p
    dot=lambda x,y:(x.T*eta*y)[0]
    a=dot(p,p); b=dot(pp,pp); d=dot(p,pp)
    m2,e0=s.symbols('m2 e0',real=True)
    check('REV.16 scalar current Ward',eq(dot(k,e0*P),e0*(b-a)))
    stress=pp*p.T+p*pp.T-eta*(d+m2)
    check('REV.17 scalar stress Ward',eq(k.T*eta*stress,(b+m2)*p.T-(a+m2)*pp.T))
    check('REV.17 scalar diagonal shell',eq(stress.subs(dict(zip(pp,p))),2*p*p.T-eta*(a+m2)))
    # Clifford -2 eta, slash uses the opposite metric to give the usual
    # positive-energy Dirac convention; mass shell p²=-m².
    gamma=[s.diag(1,1,-1,-1)]+[s.BlockMatrix([[s.zeros(2),M],[-M,s.zeros(2)]]).as_explicit() for M in pauli]
    check('REV.18 Clifford convention',all(eq(x*y+y*x,-2*eta[i,j]*s.eye(4)) for i,x in enumerate(gamma) for j,y in enumerate(gamma)))
    slash=lambda v:sum((-(eta*v)[j]*gamma[j] for j in range(4)),s.zeros(4))
    gamma5=I*gamma[0]*gamma[1]*gamma[2]*gamma[3]
    PL=(s.eye(4)-gamma5)/2; PR=(s.eye(4)+gamma5)/2
    check('REV.18 chirality projectors',eq(PL**2,PL) and eq(PR**2,PR) and eq(PL*PR,s.zeros(4)) and eq(PL+PR,s.eye(4)) and all(eq(G*PL,PR*G) for G in gamma))
    check('REV.18 fermion inverse square',eq(slash(p)**2,-a*s.eye(4)))
    check('REV.18 electromagnetic Ward',eq(e0*slash(k),e0*(slash(pp)-slash(p))))
    fvertex=[[ (gamma[i]*P[j]+gamma[j]*P[i])/4 for j in range(4)] for i in range(4)]
    check('REV.18 fermion stress contraction',all(eq(sum(((eta*k)[i]*fvertex[i][j] for i in range(4)),s.zeros(4)),(-slash(k)*P[j]+gamma[j]*(b-a))/4) for j in range(4)))
    # Maxwell/gauge-boson bilinear stress: on-shell Ward via Maxwell equations.
    v=s.Matrix(s.symbols('v0:4',real=True)); vp=s.Matrix(s.symbols('w0:4',real=True))
    F=p*v.T-v*p.T; Gf=pp*vp.T-vp*pp.T
    Tfg=F*eta*Gf.T+Gf*eta*F.T-eta*s.trace(eta*F*eta*Gf.T)/2
    EF=p.T*eta*F; EG=pp.T*eta*Gf
    check('REV.19 gauge stress Ward',eq(k.T*eta*Tfg,EG*eta*F.T-EF*eta*Gf.T))
    check('REV.19 gauge stress trace',eq(s.trace(eta*Tfg),0))
    # A conserved improvement can change the measured source vertex.
    xi=s.symbols('xi',real=True)
    imp=xi*(k*k.T-eta*dot(k,k))
    check('REV.20 improvement Ward',eq(k.T*eta*imp,s.zeros(1,4)))
    check('REV.20 improvement nonunique',imp.subs(dict(zip(pp,[0,1,0,0]))).subs(dict(zip(p,[0,0,0,0])))[0,0]==xi)
    return {'checkpoint':'TFT-REV-002','sympy':s.__version__,'checks':checks,
            'assertions':len(checks),'integer_hypercharges':{row[0]:row[3] for row in multiplets},
            'electric_charges':{k:str(v) for k,v in charges.items()},'central_kernel':kernel,
            'central_subgroups':sorted(subgroups,key=len),'minimal_family_weyl_components':15,
            'scope':'fixed reference representations; classical/tree-level vertices and anomaly coefficients; no microscopic identification'}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--check',type=Path)
    p.add_argument('--write',type=Path)
    args=p.parse_args()
    result=certify()
    data=json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.write: args.write.write_text(data)
    if args.check and args.check.read_text()!=data: raise SystemExit('certificate mismatch')
    print(f"{result['checkpoint']}: {result['assertions']} exact checks PASS (SymPy {s.__version__})")
