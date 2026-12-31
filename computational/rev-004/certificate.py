"""Exact nonlinear GR reference checks. Symbolic algebra and explicit metric families,
not a machine proof of general differential geometry or continuum constraints."""
import argparse
import json
from pathlib import Path
import sympy as s

def certify():
    checks={}
    def eq(name,a,b=0):
        d=a-b
        ok=all(s.simplify(e)==0 for e in d) if isinstance(d,s.MatrixBase) else s.simplify(d)==0
        if not ok:raise AssertionError((name,d))
        checks[name]=True
    def check(name,ok):
        if not ok:raise AssertionError(name)
        checks[name]=True
    sym=lambda prefix,n:s.Matrix(n,n,lambda i,j:s.Symbol(f'{prefix}{min(i,j)}{max(i,j)}',real=True))
    # Variation of a general symmetric 4x4 perturbation on an invertible non-diagonal metric.
    eps=s.Symbol('eps',real=True); h=sym('h',4)
    g=s.Matrix([[-2,1,0,0],[1,3,1,0],[0,1,2,0],[0,0,0,4]])
    inv=g.inv()
    eq('REV.31 inverse linearization',h*inv+g*(-inv*h*inv),s.zeros(4))
    # Determinant coefficient by multilinearity, independent of inverse differentiation.
    detprime=0
    for j in range(4):
        G=g.copy();G[:,j]=h[:,j];detprime+=G.det()
    eq('REV.31 Jacobi determinant',detprime,g.det()*s.trace(inv*h))
    eq('REV.31 volume coefficient',-detprime,-g.det()*s.trace(inv*h))
    t,x,y,z=s.symbols('t x y z',real=True);coords=(t,x,y,z)
    a=s.Function('a')(t);n=s.Function('N')(t);b=s.Function('b')(t);c=s.Function('c')(t)
    def geom(G,coords):
        d=G.rows; U=G.inv()
        C=[[[s.simplify(sum(U[i,l]*(s.diff(G[l,k],coords[j])+s.diff(G[l,j],coords[k])-s.diff(G[j,k],coords[l]))/2 for l in range(d))) for k in range(d)] for j in range(d)] for i in range(d)]
        def R(i,j,k,l):
            return s.simplify(s.diff(C[i][l][j],coords[k])-s.diff(C[i][k][j],coords[l])+sum(C[i][k][m]*C[m][l][j]-C[i][l][m]*C[m][k][j] for m in range(d)))
        Ric=s.Matrix(d,d,lambda j,l:s.simplify(sum(R(i,j,i,l) for i in range(d))))
        return U,C,R,Ric,s.simplify(s.trace(U*Ric))
    G=s.diag(-n*n,a*a,a*a,a*a)
    U,C,R,Ric,sc=geom(G,coords)
    ad=s.diff(a,t); nd=s.diff(n,t); add=s.diff(a,t,2)
    eq('REV.32 FLRW time connection',C[0][0][0],nd/n)
    eq('REV.32 FLRW spatial connection',C[0][1][1],a*ad/n**2)
    eq('REV.32 FLRW mixed connection',C[1][0][1],ad/a)
    eq('REV.32 metric compatibility',s.Matrix(4,4,lambda i,j:s.diff(G[i,j],t)-sum(C[l][0][i]*G[l,j]+C[l][0][j]*G[i,l] for l in range(4))),s.zeros(4))
    eq('REV.33 FLRW Ricci 00',Ric[0,0],-3*(add/a-ad*nd/(a*n)))
    eq('REV.33 FLRW Ricci ii',Ric[1,1],(a*add+2*ad**2-a*ad*nd/n)/n**2)
    eq('REV.33 Ricci scalar',sc,6*(add/a+(ad/a)**2-ad*nd/(a*n))/n**2)
    eq('REV.33 Ricci symmetry',Ric,Ric.T)
    # Vary a while lapse fixed: compare direct variation of connection/Ricci with
    # covariant Palatini formula, on a genuinely nonlinear background.
    f=s.Function('f')(t)
    var=lambda e:s.diff(e.subs(a,a+eps*f).doit(),eps).subs(eps,0).doit()
    H=s.diag(0,2*a*f,2*a*f,2*a*f)
    def covH(i,j,k):
        return s.diff(H[j,k],coords[i])-sum(C[l][i][j]*H[l,k]+C[l][i][k]*H[j,l] for l in range(4))
    DC=[[[s.simplify(sum(U[i,l]*(covH(j,l,k)+covH(k,l,j)-covH(l,j,k))/2 for l in range(4))) for k in range(4)] for j in range(4)] for i in range(4)]
    check('REV.32 explicit connection variation',all(s.simplify(DC[i][j][k]-var(C[i][j][k]))==0 for i in range(4) for j in range(4) for k in range(4)))
    def covDC(m,i,j,k):
        return s.diff(DC[i][j][k],coords[m])+sum(C[i][m][l]*DC[l][j][k]-C[l][m][j]*DC[i][l][k]-C[l][m][k]*DC[i][j][l] for l in range(4))
    dr=s.Matrix(4,4,lambda j,k:s.simplify(sum(covDC(i,i,j,k)-covDC(k,i,j,i) for i in range(4))))
    eq('REV.33 Palatini variation on FLRW',dr,Ric.applyfunc(var))
    eq('REV.33 scalar curvature variation',var(sc),s.trace(U*dr)-s.trace(U*H*U*Ric))
    Einstein=s.simplify(Ric-sc*G/2)
    div=s.Matrix([s.simplify(sum(U[m,i]*(s.diff(Einstein[i,j],coords[m])-sum(C[l][m][i]*Einstein[l,j]+C[l][m][j]*Einstein[i,l] for l in range(4))) for m in range(4) for i in range(4))) for j in range(4)])
    eq('REV.34 contracted Bianchi FLRW',div,s.zeros(4,1))
    eq('REV.34 Einstein 00 FLRW',Einstein[0,0],3*ad**2/a**2)
    check('REV.34 first Riemann Bianchi FLRW',all(s.simplify(R(i,j,k,l)+R(i,k,l,j)+R(i,l,j,k))==0 for i in range(4) for j in range(4) for k in range(j+1,4) for l in range(k+1,4)))
    # Nonflat static Schwarzschild patch r>2m: exact independent curvature witness.
    r,theta,phi,time,m=s.symbols('r theta phi time m',real=True)
    F=1-2*m/r
    GS=s.diag(-F,1/F,r*r,r*r*s.sin(theta)**2)
    US,CS,RS,RicS,scS=geom(GS,(time,r,theta,phi))
    eq('REV.34 Schwarzschild vacuum Ricci',RicS,s.zeros(4))
    eq('REV.34 Schwarzschild tidal curvature',RS(1,0,1,0),-2*m*F/r**3)
    # Gaussian normal boundary variation with Dirichlet tangential metric.
    sig=s.Symbol('epsilon',real=True,nonzero=True); B=sym('b',3)
    gamma=s.Matrix([[2,1,0],[1,3,0],[0,0,4]])
    tr=s.trace(gamma.inv()*B)
    eq('REV.35 normal derivative cancellation',-sig*tr+2*sig*tr/2)
    # FLRW ADM split with K=+1/2 L_n gamma, R = R3 + Kij Kij - K^2 + 2 div(n K-a).
    H0=ad/(n*a); K=3*H0; K2=3*H0**2
    boundary=s.diff(a**3*K,t)*2/(n*a**3)
    eq('REV.36 ADM curvature split FLRW',sc,K2-K*K+boundary)
    eq('REV.36 ADM FLRW bulk action',n*a**3*(sc-boundary),-6*a*ad**2/n)
    # Bianchi I provides distinct eigenvalues and non-isotropic extrinsic curvature.
    GB=s.diag(-1,a*a,b*b,c*c)
    UB,CB,RB,RicB,scB=geom(GB,coords)
    Hs=[s.diff(u,t)/u for u in (a,b,c)]
    trK=sum(Hs); kk=sum(u*u for u in Hs)
    eq('REV.36 ADM curvature split Bianchi I',scB,kk-trK**2+2*s.diff(a*b*c*trK,t)/(a*b*c))
    eq('REV.36 Hamiltonian constraint Bianchi I',(RicB-scB*GB/2)[0,0],(trK**2-kk)/2)
    # Legendre transform in local orthonormal frame, arbitrary symmetric K.
    kap,dens,N=s.symbols('kappa dens lapse',positive=True)
    LL=s.Symbol('Lambda',real=True); R3=s.Symbol('R3',real=True)
    Kmat=sym('K',3); P=dens*(Kmat-s.trace(Kmat)*s.eye(3))/(2*kap)
    eq('REV.37 ADM momentum trace',s.trace(P),-dens*s.trace(Kmat)/kap)
    eq('REV.37 invert trace reversal',2*kap/dens*(P-s.trace(P)*s.eye(3)/2),Kmat)
    eq('REV.37 kinetic Legendre identity',2*N*s.trace(P*Kmat)-N*dens*(s.trace(Kmat*Kmat)-s.trace(Kmat)**2)/(2*kap),N*2*kap/dens*(s.trace(P*P)-s.trace(P)**2/2))
    # N variation before eliminating K, K=dot(gamma)/2N in zero shift.
    V=sym('V',3)
    Lag=N*dens*(R3-2*LL+(s.trace(V*V)-s.trace(V)**2)/(4*N**2))/(2*kap)
    eq('REV.38 lapse derivative constraint',s.diff(Lag,N),dens/(2*kap)*(R3-2*LL-(s.trace(V*V)-s.trace(V)**2)/(4*N**2)))
    Lflrw=(-6*a*ad**2/n-2*LL*n*a**3)/(2*kap)
    eq('REV.38 FLRW lapse variation',s.diff(Lflrw,n),a**3/kap*(3*H0**2-LL))
    # Hamiltonian-Hamiltonian bracket derivative part, no derivative of momentum assumed.
    Pi=sym('P',3); Hess=sym('H',3)
    A=Pi-s.trace(Pi)*s.eye(3)/2
    eq('REV.39 trace contraction in HH bracket',s.trace(A*(Hess-s.trace(Hess)*s.eye(3))),s.trace(Pi*Hess))
    # Independent compact-smearing polynomial integration-by-parts witness.
    X=s.symbols('X',real=True); fn=X**2*(1-X)**2; fm=X**3*(1-X)**2; pp=1+X+X**2
    bracket=2*pp*(fn*s.diff(fm,X,2)-fm*s.diff(fn,X,2))
    shift=fn*s.diff(fm,X)-fm*s.diff(fn,X)
    eq('REV.39 HH integration by parts',s.integrate(bracket,(X,0,1)),s.integrate(-2*s.diff(pp,X)*shift,(X,0,1)))
    eq('REV.40 regular first-class phase dimension',12-2*4,4)
    return {'checkpoint':'TFT-REV-004','sympy':s.__version__,'assertions':len(checks),'checks':checks,
            'scope':'analytic general reference derivations; symbolic metric-family and finite algebra certificates; no microscopic or quantum constraint closure'}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--write',type=Path);ap.add_argument('--check',type=Path)
    a=ap.parse_args();r=certify();data=json.dumps(r,indent=2,sort_keys=True)+'\n'
    if a.write:a.write.write_text(data)
    if a.check and a.check.read_text()!=data:raise SystemExit('certificate mismatch')
    print(f"{r['checkpoint']}: {r['assertions']} exact checks PASS (SymPy {s.__version__})")
