"""Exact torsion-free time-gauge spin/triad symplectic witnesses; no functional ADM claim."""
import argparse,json
from pathlib import Path
import sympy as s
I=s.I
def exact():
    checks={}
    def ck(n,x):
        if isinstance(x,s.MatrixBase):assert all(s.simplify(v)==0 for v in x),(n,x)
        else:assert s.simplify(x)==0,(n,x)
        checks[n]=True
    tr=lambda x:s.trace(x)
    skew=lambda x:(x-x.T)/2
    sym=lambda x:(x+x.T)/2
    comm=lambda a,b:a*b-b*a
    E=s.diag(2,3,5); inv=E.inv()
    X=s.Matrix([[1,2,0],[2,0,3],[0,3,-1]])
    Y=s.Matrix([[0,1,2],[1,1,0],[2,0,0]])
    P=s.Matrix([[2,1,0],[1,3,2],[0,2,4]])
    J=s.Matrix([[0,1,-2],[-1,0,3],[2,-3,0]])
    M=X*inv; A=skew(M); S=sym(M)
    # Cartan equation de + omega^a_0 wedge dt + omega^a_b wedge e^b = 0.
    ck('torsion_free_spatial_time',M-S-A);ck('torsion_free_time_spatial',S-S.T);ck('metric_compatibility',A+A.T)
    ck('metric_velocity',X.T*E+E.T*X-2*E.T*S*E)
    Pi=2*E*P+J*inv.T
    ck('momentum_pullback',tr(Pi.T*X)-tr(P*(X.T*E+E.T*X))-tr(J.T*A))
    ck('frame_moment',skew(Pi*E.T)-J)
    R=s.Matrix([[0,1,0],[-1,0,0],[0,0,0]])
    ck('vertical_metric_zero',(R*E).T*E+E.T*R*E)
    ck('vertical_fermion_cancellation',tr(Pi.T*R*E)-tr(J.T*R))
    ck('vertical_connection',skew(R*E*inv)-R)
    # Symmetric positive section E=sqrt(q).
    D=s.Matrix(3,3,lambda i,j:J[i,j]*(1/E[j,j]-1/E[i,i])/(2*(E[i,i]+E[j,j])))
    ck('sylvester',E*D+D*E-sym(J*inv));ck('shift_symmetric',D-D.T)
    ck('pullback_shift_X',tr(D*(E*X+X*E))-tr(J.T*X*inv))
    ck('pullback_shift_Y',tr(D*(E*Y+Y*E))-tr(J.T*Y*inv))
    ck('nonzero_anisotropic_shift',D[0,1]+s.Rational(1,60))
    ck('isotropic_shift',sym(J*s.eye(3)/2))
    q=E.T*E
    Q=lambda p:tr(p*q*p*q)-tr(p*q)**2/2
    ck('shifted_ADM_kinetic',Q(P-D)-Q(P)-Q(D)+2*tr(P*q*D*q)-tr(P*q)*tr(D*q))
    # Derivatives of B = -skew(dE E^{-1}) along constant E section tangents.
    BX=-skew(X*inv); BY=-skew(Y*inv)
    dxBY=skew(Y*inv*X*inv);dyBX=skew(X*inv*Y*inv)
    F=dxBY-dyBX+comm(BX,BY)
    ck('section_curvature',F+comm(sym(X*inv),sym(Y*inv)))
    ck('curvature_skew',F+F.T)
    assert F!=s.zeros(3); checks['nonflat_section']=True
    # Spin-1/2 lift for real 3x3 rotation generator B (cross product).
    sig=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
    def rho(B):return -I/2*sum((B[2,1]*sig[0],B[0,2]*sig[1],B[1,0]*sig[2]),s.zeros(2))
    ck('spin_lift_antihermitian',rho(BX).H+rho(BX));ck('spin_lift_homomorphism',rho(comm(BX,BY))-comm(rho(BX),rho(BY)))
    ck('spin_lift_curvature',rho(dxBY-dyBX)+comm(rho(BX),rho(BY))-rho(F))
    # Explicit exterior algebra, left odd derivatives, even graded bracket.
    def add(*ps):
        d={}
        for p in ps:
            for k,v in p.items():d[k]=s.simplify(d.get(k,0)+v)
        return {k:v for k,v in d.items() if v!=0}
    def mul(p,q):
        d={}
        for a,b in p.items():
            for c,dv in q.items():
                if a&c:continue
                sign=(-1)**sum(1 for i in range(4) for j in range(4) if a>>i&1 and c>>j&1 and i>j)
                k=a|c;d[k]=d.get(k,0)+sign*b*dv
        return add(d)
    def diff(p,i):return {k^(1<<i):v*(-1)**((k&((1<<i)-1)).bit_count()) for k,v in p.items() if k>>i&1}
    def scale(p,c):return add({k:c*v for k,v in p.items()})
    def bil(A):return add({(1<<i)|(1<<(2+j)):A[i,j] for i in range(2) for j in range(2)})
    def br(p,q):
        return scale(add(*(mul(diff(p,2+i),diff(q,i)) for i in range(2)),*(mul(diff(p,i),diff(q,2+i)) for i in range(2))),I)
    AA=rho(BX); BB=rho(BY)
    assert br(bil(AA),bil(BB))==scale(bil(comm(AA,BB)),-I); checks['graded_bilinear_bracket']=True
    alphaX=scale(bil(AA),I);alphaY=scale(bil(BB),I)
    curv=add(scale(bil(rho(dxBY-dyBX)),I),br(alphaX,alphaY))
    assert curv==scale(bil(rho(F)),I) and curv;checks['mechanical_momentum_curvature_bracket']=True
    # Density rescaling: verify actual velocity expression for ordinary commuting
    # coefficient placeholders; ordered odd cancellation is algebraic as density even.
    b,c,db,dc,d,dd=s.symbols('b c db dc d dd',positive=True)
    ck('half_density_kinetic',d*((b/s.sqrt(d))*(dc/s.sqrt(d)-c*dd/(2*d**s.Rational(3,2)))-(db/s.sqrt(d)-b*dd/(2*d**s.Rational(3,2)))*(c/s.sqrt(d)))-(b*dc-db*c))
    return dict(count=len(checks),checks=checks,coframe=str(E),momentum_shift=str(D),connection_curvature=str(F),fermion_curvature_polynomial={str(k):str(v) for k,v in sorted(curv.items())},scope='finite exact witnesses; local time-gauge torsion-free velocity reduction analytical; no full functional normal bracket')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);a=p.parse_args();out=exact()
    if a.check:
        assert out==json.loads(a.check.read_text());print('Replay passed')
    else:print(json.dumps(out,indent=2))
