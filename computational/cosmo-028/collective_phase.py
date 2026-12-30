"""COSMO-028: exact FD two-state phase space; finite projected collective dynamics.
No metric identification, continuum pole, or interval proof."""
import ast,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.sparse import diags
from scipy.sparse.linalg import cg,LinearOperator
from scipy.linalg import eigh_tridiagonal

def fd_exact():
    q,p,D,g=s.symbols('q p Delta g',real=True,positive=True)
    H=D/2*(1-s.sqrt(1-q*q/g**2)*s.cos(2*g*p))
    V=D/2*(1-s.sqrt(1-q*q/g**2))
    assert s.simplify(H.subs(p,0)-V)==0
    C=s.diff(H,q,2).subs({q:0,p:0});B=s.diff(H,p,2).subs({q:0,p:0})
    assert s.simplify(C*B-D**2)==0
    x,y,z=s.symbols('x y z',real=True)
    # H=Delta/2(1-z), {x,y}=2z, {y,z}=2x, {z,x}=2y.
    assert s.expand(2*x*D*y-2*y*D*x)==0
    return dict(H=str(H),C=str(C),inverse_mass=str(B),frequency_squared=str(s.simplify(C*B)),static_V=str(V))

def projected():
    path=Path(__file__).resolve().parents[1]/'finite-canonical'/'archived_projected_two_cell.py'
    tree=ast.parse(path.read_text(),filename=str(path))
    stop=next(i for i,x in enumerate(tree.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='base' for t in x.targets))
    ns={};exec(compile(ast.Module(body=tree.body[:stop],type_ignores=[]),str(path),'exec'),ns)
    ns['a']=0.;B,idx,P,H0=ns['prepare'](8)
    ns['a']=1.;B1,_,P1,H1=ns['prepare'](8)
    assert B==B1 and (P-P1).nnz==0
    T=H1-H0;H=H0+.3*T
    E,V,res=ns['low'](H,2);E0=E[0];psi=V[:,0];assert max(res)<1e-8
    K=lambda v:H@v-E0*v
    Op=LinearOperator(H.shape,matvec=lambda v:K(v)+psi*(psi@v),dtype=float)
    imbalance=np.array([((b>>8).bit_count()-(b&255).bit_count())/2 for b in B])
    GP=diags(imbalance)@P;Qn=P.T@GP
    assert np.linalg.norm((GP-P@Qn).data)<1e-12
    def diagnostic(Q):
        v=Q@psi;v-=psi*(psi@v)
        u=K(v);w=K(u)
        m0=v@v;m1=v@u;m2=u@u;m3=u@w;m4=w@w
        inv,info=cg(Op,v,rtol=1e-11,atol=1e-13,maxiter=3000);assert info==0
        mminus=v@inv
        omega2=m3/m1
        r=np.linalg.norm(w-omega2*v)
        assert np.isclose(r*r,m4-2*omega2*m2+omega2**2*m0,atol=1e-8)
        # Energy-weighted Cauchy Schwarz: m3*m_(-1) >= m1^2.
        assert m3*mminus>=m1*m1-1e-9
        # Separately evaluate [Q,P] using P=i[H,Q] and projected ground.
        qpsi=Q@psi;p_over_i=H@qpsi-Q@(H@psi)
        bracket=2*qpsi@p_over_i
        assert abs(bracket-2*m1)<1e-8
        # Lanczos spectral quadrature, not exact eigenvalues. Reorthogonalize.
        vs=[];q=v/np.sqrt(m0);a=[];b=[]
        for j in range(24):
            vs.append(q);z=K(q);aa=q@z;a.append(aa)
            z-=sum((t@z)*t for t in vs)
            z-=sum((t@z)*t for t in vs)
            bb=np.linalg.norm(z)
            if bb<1e-11 or j==23:break
            b.append(bb);q=z/bb
        energies,U=eigh_tridiagonal(a,b);weights=m0*U[0]**2
        assert abs(sum(weights)-m0)<1e-9 and abs(sum(energies*weights)-m1)<1e-8
        poles=sorted([(float(e),float(w)) for e,w in zip(energies,weights)],key=lambda t:-t[1])[:5]
        return dict(m_minus1=float(mminus),m0=float(m0),m1=float(m1),m2=float(m2),m3=float(m3),m4=float(m4),
            poisson_bracket=float(bracket),mass=float(1/(2*m1)),stiffness=float(m3/(2*m1*m1)),static_inverse_susceptibility=float(1/(2*mminus)),
            variational_frequency=float(np.sqrt(omega2)),closure_defect=float(r),relative_closure_defect=float(r/np.linalg.norm(w)),moment_determinant=float(m0*m2-m1*m1),largest_lanczos_weighted_nodes=poles,
            inverse_solve_residual=float(np.linalg.norm(Op@inv-v)))
    return dict(model='archived four-flag V4 physical projected comparator, half-filled, U=kappa=1,a=.3',dimension=H.shape[0],ground_energy=float(E0),gap_ritz=float(E[1]-E0),ground_residual=float(res[0]),hopping=diagnostic(T),imbalance=diagnostic(Qn))
if __name__=='__main__':
    out=dict(fd001=fd_exact(),projected=projected())
    Path(__file__).with_name('collective_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
