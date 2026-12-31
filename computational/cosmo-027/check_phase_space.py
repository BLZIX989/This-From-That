"""New exact source pullback and finite FM.18 four-flag projected response.
No length law is supplied; the amplitude and spin-frame parameters are external.
"""
import argparse, ast, json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.sparse import diags
from scipy.sparse.linalg import cg, LinearOperator

def axial():
    z=s.symbols('z',nonzero=True); A=(1+z)/2
    B=s.Matrix([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,A,0,0,0],[1,1,0,2,0,0],[A,0,A,0,2*A,0],[0,A,A,0,0,2*A],[A,A,A,2*A,2*A,2*A]])
    # independent coordinate r = residual in body diagonal length
    P=B[:6,:].inv().row_join(s.zeros(6,1))
    E=s.Matrix([A,A,1,-A,-1,-1,1]) .T
    D=2*(z-1)*s.Matrix([[0,0,0],[0,0,0],[0,0,1],[0,0,0],[1,0,1],[0,1,1],[1,1,1]])
    assert s.simplify(P*B)==s.eye(6)
    assert E*B==s.zeros(1,6) and s.simplify(E*D)==s.zeros(1,3)
    expect=(z-1)/A*s.Matrix([[0,0,0],[0,0,0],[0,0,2],[0,0,0],[1,0,0],[0,1,0]])
    assert s.simplify(P*D-expect)==s.zeros(6,3)
    assert B.subs(z,-1).rank()==3
    frame=B.row_join(s.eye(7)[:,6]); assert s.simplify(frame.det()-8*A**3)==0
    # At z=i, |(z-1)/A|^2=4; pull back x-displacement into COSMO-026 pure gauge shear.
    value=s.simplify(((z-1)/A).subs(z,s.I)*s.conjugate(((z-1)/A).subs(z,s.I)))
    assert value==4
    return dict(chart_det=str(s.factor(frame.det())),nyquist_rank=3,generic_rank=6,quotient_dim=4,axial_residual=[str(x) for x in E],gauge_pullback=str(expect),q_pi_over_2_factor=str(value),
        Ward_C1=str(4*value),Ward_C2=str(-s.Rational(3463,4992)*value),Ward_I2=str(s.Rational(97853,91113984)*value))

def projected():
    # Load definitions only from the preserved archival script; its historical top-level run is untouched.
    path=Path(__file__).resolve().parents[1]/'finite-canonical'/'archived_projected_two_cell.py'
    tree=ast.parse(path.read_text(),filename=str(path))
    stop=next(i for i,x in enumerate(tree.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='base' for t in x.targets))
    ns={};exec(compile(ast.Module(body=tree.body[:stop],type_ignores=[]),str(path),'exec'),ns)
    ns['a']=0.;B,idx,P,H0=ns['prepare'](8)
    ns['a']=1.;B1,_,P1,H1=ns['prepare'](8)
    assert B==B1 and (P-P1).nnz==0
    T=H1-H0; a=.3;H=H0+a*T
    E,V,res=ns['low'](H,2);E0=E[0];psi=V[:,0];gap=E[1]-E0
    assert gap>1e-6 and max(res)<1e-8
    Iop=LinearOperator(H.shape, matvec=lambda x:H@x-E0*x+psi*(psi@x),dtype=float)
    def response(Qpsi):
        centered=Qpsi-psi*(psi@Qpsi)
        x,info=cg(Iop,centered,rtol=1e-11,atol=1e-13,maxiter=2000)
        y,info2=cg(Iop,x,rtol=1e-11,atol=1e-13,maxiter=2000)
        assert info==info2==0
        r1=np.linalg.norm(Iop@x-centered);r2=np.linalg.norm(Iop@y-x)
        assert max(r1,r2)<1e-7
        return dict(variance=float(centered@centered),chi=float(2*centered@x),inertia=float(2*x@y),solve_residuals=[float(r1),float(r2)])
    amp=response(T@psi);amp['first_derivative']=float(psi@(T@psi));amp['static_hessian']=-amp['chi']
    # Spin z rotation on cell 1 preserves diagonal V4 projection.
    g=np.array([sum(((b>>(8+2*f))&1)-((b>>(9+2*f))&1) for f in range(4))/2 for b in B])
    GP=diags(g)@P;G=P.T@GP
    assert np.linalg.norm((GP-P@G).data)<1e-12
    gp=G@psi;w=G@(H@psi)-H@gp # derivative is i*w; response unchanged by multiplying by i
    rot=response(w);rot['direct_contact']=float(2*gp@(H@gp-E0*gp));rot['static_hessian']=rot['direct_contact']-rot['chi']
    assert rot['inertia']>0 and abs(rot['static_hessian'])<1e-8
    # Independent finite difference in amplitude, no fit of response.
    eps=1e-3
    Em=ns['low'](H0+(a-eps)*T,1)[0][0];Ep=ns['low'](H0+(a+eps)*T,1)[0][0]
    amp['finite_difference_hessian']=float((Ep+Em-2*E0)/eps**2)
    assert abs(amp['finite_difference_hessian']-amp['static_hessian'])<1e-3
    return dict(model='archived four-flag V4-gauge-fixed two-cell half-filled comparison, not full 48-mode FM.18',U=1,kappa=1,hopping=a,dimension=H.shape[0],ground_energy=float(E0),gap_ritz=float(gap),ground_residual=float(res[0]),amplitude=amp,spin_frame=rot)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=Path(__file__).with_name('phase_space.json'));args=ap.parse_args()
    out=dict(axial=axial(),projected_response=projected());args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
