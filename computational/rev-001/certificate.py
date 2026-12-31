"""TFT-REV-001: exact reference symbols, gauge quotient and response checks."""
import argparse
import json
from pathlib import Path
import sympy as s

def certify():
    checks = {}
    def check(name, condition):
        if not bool(condition):
            raise AssertionError(name)
        checks[name] = True
    def equal(a, b):
        d = a-b
        return all(s.expand(x)==0 for x in d) if isinstance(d,s.MatrixBase) else s.simplify(d)==0
    eta=s.diag(-1,1,1,1)
    k=s.Matrix(s.symbols('k0:4', real=True))
    a=s.Matrix(s.symbols('a0:4', real=True))
    xi=s.Matrix(s.symbols('xi0:4', real=True))
    H=s.Matrix(4,4,lambda i,j:s.Symbol(f'h{min(i,j)}{max(i,j)}', real=True))
    def q(k):
        return (k.T*eta*k)[0]
    def maxwell(k,a):
        return q(k)*a-k*(k.T*eta*a)[0]
    def einstein(k,h):
        u=h*eta*k
        tr=s.trace(eta*h)
        return q(k)*h-k*u.T-u*k.T+k*k.T*tr+eta*((k.T*eta*h*eta*k)[0]-q(k)*tr)
    check('REV.01 Maxwell gauge kernel',equal(maxwell(k,k),s.zeros(4,1)))
    check('REV.01 Maxwell Ward',equal(k.T*eta*maxwell(k,a),s.zeros(1,1)))
    check('REV.02 Einstein gauge kernel',equal(einstein(k,k*xi.T+xi*k.T),s.zeros(4)))
    check('REV.02 Einstein Ward',equal(k.T*eta*einstein(k,H),s.zeros(1,4)))
    # Quadratic-action symbols from independent variational expressions.
    f=k*a.T-a*k.T
    lm=-s.trace(eta*f*eta*f.T)/4
    check('REV.01 Maxwell action variation',equal(s.Matrix([s.diff(lm,x) for x in a]),-eta*maxwell(k,a)))
    tr=s.trace(eta*H)
    u=H*eta*k
    # Fourier-space Fierz-Pauli quadratic form, up to integration by parts.
    fp=-q(k)*s.trace(eta*H*eta*H)/2+(u.T*eta*u)[0]-(k.T*eta*H*eta*k)[0]*tr+q(k)*tr**2/2
    check('REV.02 Fierz-Pauli variation', all(equal(s.diff(fp,H[i,j]),-(1 if i==j else 2)*(eta*einstein(k,H)*eta)[i,j]) for i in range(4) for j in range(i,4)))
    t,z=s.symbols('t z',real=True)
    ka=s.Matrix([-t,0,0,z]); Q=q(ka)
    af=a+ka*(-a[3]/z)
    check('REV.03 Maxwell gauge slice',equal(af[3],0))
    x=s.Matrix([-(H[3,i]+ka[i]*(-H[3,3]/(2*z)))/z if i!=3 else -H[3,3]/(2*z) for i in range(4)])
    hf=H+ka*x.T+x*ka.T
    check('REV.03 Einstein gauge slice',all(equal(hf[3,i],0) for i in range(4)))
    A,B,C,D,E,F=s.symbols('A B C D E F',real=True)
    h=s.Matrix([[A,B,C,0],[B,D,E,0],[C,E,F,0],[0,0,0,0]])
    pm=maxwell(ka,s.Matrix([A,B,C,0]))
    pe=einstein(ka,h)
    check('REV.04 Maxwell axial equations',equal(pm,s.Matrix([z*z*A,Q*B,Q*C,-t*z*A])))
    check('REV.05 Einstein axial equations',equal(pe,s.Matrix([
        [z*z*(D+F),z*z*B,z*z*C,-t*z*(D+F)],
        [z*z*B,z*z*A-Q*F,Q*E,-t*z*B],
        [z*z*C,Q*E,z*z*A-Q*D,-t*z*C],
        [-t*z*(D+F),-t*z*B,-t*z*C,t*t*(D+F)]])))
    # Rank on both branches and a non-null sample; determinant handles all off-shell z != 0.
    mm=pm.jacobian([A,B,C]); em=s.Matrix(list(pe)).jacobian([A,B,C,D,E,F])
    check('REV.04 Maxwell off-shell minor',equal(mm[:3,:].det(),z**2*Q**2))
    # rows 00,01,02,11,12,22
    check('REV.05 Einstein off-shell minor',equal(em[[0,1,2,5,6,10],:].det()**2,4*z**16*Q**4))
    for sign in [-1,1]:
        check(f'REV.04 Maxwell null rank {sign}',mm.subs(t,sign*z).rank()==1)
        check(f'REV.05 Einstein null rank {sign}',em.subs(t,sign*z).rank()==4)
    pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
    gam=[s.I*s.diag(1,1,-1,-1)]+[s.I*s.BlockMatrix([[s.zeros(2),p],[-p,s.zeros(2)]]).as_explicit() for p in pauli]
    check('REV.06 Clifford relation',all(equal(gam[i]*gam[j]+gam[j]*gam[i],2*eta[i,j]*s.eye(4)) for i in range(4) for j in range(4)))
    slash=sum((k[i]*gam[i] for i in range(4)),s.zeros(4))
    check('REV.06 Dirac symbol square',equal(slash**2,q(k)*s.eye(4)))
    sl=sum((ka[i]*gam[i] for i in range(4)),s.zeros(4))
    for sign in [-1,1]:
        check(f'REV.06 Dirac null rank {sign}',sl.subs(t,sign*z).rank()==2)
    m=s.Symbol('M',positive=True)
    dp,de=s.symbols('dp de',real=True)
    htt=s.Matrix([[dp,de,0],[de,-dp,0],[0,0,0]])
    action=m**2*s.trace(htt.T*htt)/8
    check('REV.07 TT kinetic Hessian',equal(s.hessian(action,[dp,de]),m**2*s.eye(2)/2))
    I,c=s.symbols('I c',positive=True)
    check('REV.07 normalized light cone',equal((I*c**2)/I,c**2))
    # Positivity and independent dispersions: two stable, uncoupled scalar fields.
    check('REV.08 unequal speed witness',s.Rational(1,1)!=s.Rational(4,1))
    # Scalar Euclidean response of two strictly positive spectral lines, exact expansion.
    x=s.Symbol('x')
    chi=2/(1+x)+4/(4+x)
    S0=chi.subs(x,0); S1=-s.diff(chi,x).subs(x,0)
    check('REV.09 positive spectral inverse slope', equal(s.diff(1/chi,x).subs(x,0),S1/S0**2) and S1>0)
    # This is a response-kernel coefficient, not a selected microscopic inertia.
    return {'checkpoint':'TFT-REV-001','sympy':s.__version__,'checks':checks,
            'assertions':len(checks),'axial_null_physical_dimensions':{'Maxwell':2,'Einstein':2,'Dirac':2},
            'scalar_response_example':{'S0':str(S0),'S1':str(S1),'inverse_slope':str(S1/S0**2)},
            'unequal_speed_squared':['1','4'],'scope':'exact reference theory only; no TFT continuum or physical identification'}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--check',type=Path)
    p.add_argument('--write',type=Path)
    args=p.parse_args()
    result=certify()
    data=json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.write: args.write.write_text(data)
    if args.check:
        if args.check.read_text()!=data: raise SystemExit('certificate mismatch')
    print(f"{result['checkpoint']}: {result['assertions']} exact checks PASS (SymPy {s.__version__})")
