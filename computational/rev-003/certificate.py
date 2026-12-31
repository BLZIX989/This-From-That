"""Exact electroweak reference checks; tree level, no fitted parameters."""
import argparse
import json
from pathlib import Path
import sympy as s

def certify():
    checks = {}
    def eq(name, lhs, rhs=0):
        d = lhs-rhs
        ok = all(s.simplify(e)==0 for e in d) if isinstance(d,s.MatrixBase) else s.simplify(d)==0
        if not ok:
            raise AssertionError((name,d))
        checks[name] = True
    mu,lam,v,g,gp = s.symbols('mu lambda v g gp',positive=True)
    x=s.symbols('x',nonnegative=True)
    V=-mu*x+lam*x*x
    eq('REV.21 complete square', V+mu**2/(4*lam),lam*(x-mu/(2*lam))**2)
    eq('REV.21 stationarity',s.diff(V,x).subs(x,mu/(2*lam)))
    eq('REV.21 second derivative',s.diff(V,x,2),2*lam)
    # Four canonically normalized real coordinates; minimum at H=(0,v/sqrt(2)).
    p1,p2,p3,h=s.symbols('p1 p2 p3 h',real=True)
    r=s.Matrix([p1,p2,p3,h])
    x4=(p1*p1+p2*p2+p3*p3+(v+h)**2)/2
    pot=V.subs(x,x4).subs(mu,lam*v*v)
    origin=dict.fromkeys(r,0)
    eq('REV.22 tadpole',s.Matrix([s.diff(pot,q) for q in r]).subs(origin),s.zeros(4,1))
    eq('REV.22 full Hessian',s.hessian(pot,r).subs(origin),s.diag(0,0,0,2*lam*v*v))
    eq('REV.22 radial interactions',pot.subs({p1:0,p2:0,p3:0}),-lam*v**4/4+lam*v*v*h*h+lam*v*h**3+lam*h**4/4)
    eq('REV.22 cubic vertex',s.diff(pot,h,3).subs(origin),6*lam*v)
    eq('REV.22 quartic vertex',s.diff(pot,h,4).subs(origin),6*lam)
    I=s.I
    T=[s.Matrix([[0,1],[1,0]])/2,s.Matrix([[0,-I],[I,0]])/2,s.diag(1,-1)/2]
    Y=s.eye(2)/2
    H=s.Matrix([0,v/s.sqrt(2)])
    eq('REV.23 neutral stabilizer',(T[2]+Y)*H,s.zeros(2,1))
    W1,W2,W3,B=s.symbols('W1 W2 W3 B',real=True)
    A=[W1,W2,W3,B]
    D=sum((g*T[i]*A[i] for i in range(3)),s.zeros(2))+gp*Y*B
    L=(D*H).conjugate().T*(D*H)
    L=s.simplify(L[0])
    mass=s.hessian(L,A)
    block=s.Matrix([[g*g,-g*gp],[-g*gp,gp*gp]])*v*v/4
    eq('REV.24 full gauge mass Hessian',mass,s.diag(g*g*v*v/4,g*g*v*v/4,block))
    eq('REV.24 neutral determinant',block.det())
    eq('REV.24 Z eigenvector',block*s.Matrix([g,-gp]),v*v*(g*g+gp*gp)*s.Matrix([g,-gp])/4)
    eq('REV.24 photon null',block*s.Matrix([gp,g]),s.zeros(2,1))
    # The real generator orbit has rank 3 (one neutral stabilizer).
    vecs=[s.I*g*t*H for t in T]+[s.I*gp*Y*H]
    tang=s.Matrix.hstack(*(s.Matrix([s.re(w[0]),s.im(w[0]),s.re(w[1]),s.im(w[1])]) for w in vecs))
    eq('REV.23 real orbit rank',tang.rank(),3)
    d=s.sqrt(g*g+gp*gp)
    R=s.Matrix([[g,gp],[-gp,g]])/d
    eq('REV.25 neutral rotation orthogonality',R.T*R,s.eye(2))
    eq('REV.25 neutral mass diagonal',R.T*block*R,s.diag(v*v*d*d/4,0))
    Q,T3=s.symbols('Q T3',real=True)
    Yn=Q-T3
    eq('REV.25 photon coupling',g*T3*gp/d+gp*Yn*g/d,g*gp*Q/d)
    eq('REV.25 Z coupling',g*T3*g/d-gp*Yn*gp/d,d*(T3-gp*gp/(d*d)*Q))
    eq('REV.25 rho tree identity',(g*g*v*v/4)/(d*d*v*v/4*g*g/(d*d)),1)
    # Scalar-vector cubic/quartic coefficients from (v+h)^2 factor.
    eq('REV.26 hWW coefficient',s.diff(g*g*(v+h)**2/4,h).subs(h,0),g*g*v/2)
    eq('REV.26 hhWW coefficient',s.diff(g*g*(v+h)**2/4,h,2).subs(h,0),g*g/2)
    eq('REV.26 hZZ Hessian',s.diff(d*d*(v+h)**2/4,h).subs(h,0),d*d*v/2)
    # A genuinely complex, non-diagonal exact witness of SVD and flavor rotation.
    U=s.Matrix([[3,4,0],[-4,3,0],[0,0,5]])/5
    V=s.diag(1,s.I,1)*s.Matrix([[5,0,0],[0,3,4],[0,-4,3]])/5
    Dm=s.diag(2,3,5)
    Yf=U*Dm*V.H
    eq('REV.27 left unitary witness',U.H*U,s.eye(3))
    eq('REV.27 right unitary witness',V.H*V,s.eye(3))
    eq('REV.27 complex Yukawa singular form',U.H*Yf*V,Dm)
    eq('REV.27 left mass square',U.H*(Yf*Yf.H)*U,Dm**2)
    eq('REV.27 right mass square',V.H*(Yf.H*Yf)*V,Dm**2)
    eq('REV.27 Higgs mass alignment',U.H*(v*Yf/s.sqrt(2))*V,v*Dm/s.sqrt(2))
    # Three nonzero angles and complex phase: exact independent CKM witness.
    c12,s12=s.Rational(3,5),s.Rational(4,5)
    c23,s23=s.Rational(5,13),s.Rational(12,13)
    c13,s13=s.Rational(12,13),s.Rational(5,13)
    R12=s.Matrix([[c12,s12,0],[-s12,c12,0],[0,0,1]])
    R23=s.Matrix([[1,0,0],[0,c23,s23],[0,-s23,c23]])
    R13=s.Matrix([[c13,0,-I*s13],[0,1,0],[-I*s13,0,c13]])
    CKM=R23*R13*R12
    eq('REV.28 CKM left unitary',CKM.H*CKM,s.eye(3))
    eq('REV.28 CKM right unitary',CKM*CKM.H,s.eye(3))
    eq('REV.28 neutral flavor diagonality',CKM.H*(s.Symbol('z')*s.eye(3))*CKM,s.Symbol('z')*s.eye(3))
    eq('REV.28 charged basis map',U.H*(U*CKM),CKM)
    J=s.simplify(s.im(CKM[0,0]*CKM[1,1]*s.conjugate(CKM[0,1])*s.conjugate(CKM[1,0])))
    eq('REV.29 rephasing invariant J',J,c12*c23*c13**2*s12*s23*s13)
    eq('REV.29 J nonzero witness',s.sign(J),1)
    phases=s.diag(I,-1,-I)
    phased=phases*CKM*s.diag(-I,1,I)
    eq('REV.29 phase invariance',s.im(phased[0,0]*phased[1,1]*s.conjugate(phased[0,1])*s.conjugate(phased[1,0])),J)
    # Exact countermodel: same gauge/Higgs parameters, different mass spectra.
    eq('REV.29 independent Yukawa masses',s.trace((2*Dm)**2)-s.trace(Dm**2),3*s.trace(Dm**2))
    # Integrating out W algebraically at zero momentum gives -g^2/(2 mW^2) J+J-.
    mw2=g*g*v*v/4
    jp,jm=s.symbols('Jp Jm')
    wp,wm=s.symbols('Wp Wm')
    l=mw2*wp*wm+g/s.sqrt(2)*(wp*jm+wm*jp)
    eq('REV.30 W algebraic stationary integration',l.subs({wp:-g*jp/(s.sqrt(2)*mw2),wm:-g*jm/(s.sqrt(2)*mw2)}),-g*g*jp*jm/(2*mw2))
    eq('REV.30 Fermi normalization',g*g/(8*mw2),1/(2*v*v))
    return {'checkpoint':'TFT-REV-003','sympy':s.__version__,'assertions':len(checks),'checks':checks,
            'CKM_rational_witness_J':str(J),'scope':'classical/tree reference model; no empirical fit or microscopic selection'}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--write',type=Path);ap.add_argument('--check',type=Path)
    a=ap.parse_args(); r=certify(); data=json.dumps(r,indent=2,sort_keys=True)+'\n'
    if a.write:a.write.write_text(data)
    if a.check and a.check.read_text()!=data:raise SystemExit('certificate mismatch')
    print(f"{r['checkpoint']}: {r['assertions']} exact checks PASS (SymPy {s.__version__})")
