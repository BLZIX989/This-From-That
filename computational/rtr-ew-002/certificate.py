"""Exact source/interaction identities and archived four-flag numerical diagnostic.
The full ground-state branch is not the product-state reference of EW.02.
"""
import ast, json, argparse
from pathlib import Path
import sympy as s
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg, LinearOperator

ROOT=Path(__file__).resolve().parents[2]
def exact():
    checks={}
    def ck(name,expr):
        assert s.simplify(expr)==0, (name,expr)
        checks[name]=True
    a,U,k,d=s.symbols('a U k d',positive=True)
    # Four allowed moves each way for four flags with opposed spin filling;
    # relative V4 averaging leaves a 1/4 neutral weight, 3/4 excited.
    for sign in (1,-1):
        for j in range(4):
            vec=s.eye(4)[:,j]; P=s.ones(4)/4
            ck(f'neutral_weight_{sign}_{j}',(vec.T*P*vec)[0]-s.Rational(1,4))
            ck(f'charged_weight_{sign}_{j}',(vec.T*(s.eye(4)-P)*vec)[0]-s.Rational(3,4))
    # Actual signed Fock basis on the archived four-flag link.
    # Translation and CAR signs are the same conventions as prepare().
    from collections import defaultdict
    import itertools
    def translate(b,g):
        l=[i if i<8 else 8+2*((i%8//2)^g)+i%2 for i in range(16) if b>>i&1]
        return sum(1<<i for i in l),(-1)**sum(l[i]>l[j] for i in range(len(l)) for j in range(i+1,len(l)))
    def hop(b,dest,src):
        if not b>>src&1 or b>>dest&1:return None
        phase=(-1)**((b&((1<<src)-1)).bit_count()); b^=1<<src
        phase*=(-1)**((b&((1<<dest)-1)).bit_count()); return b|1<<dest,phase
    b=sum(1<<(2*f) for f in range(4))+sum(1<<(8+2*f+1) for f in range(4))
    for sign in (1,-1):
        v={}
        for i in range(8):
            z=hop(b,i+8,i) if sign==1 else hop(b,i,i+8)
            if z:v[z[0]]=z[1]
        w=defaultdict(lambda:s.Rational(0))
        for j,c in v.items():
            for g in range(4):
                t,sg=translate(j,g);w[t]+=s.Rational(c*sg,4)
            ck(f'charge_{sign}_{j}',s.Rational((j>>8).bit_count()-(j&255).bit_count(),2)-sign)
            ck(f'Hubbard_defects_{sign}_{j}',sum(((j>>(2*f))&3) in (0,3) for f in range(8))-2)
        ck(f'actual_hop_norm_{sign}',sum(c*c for c in v.values())-4)
        ck(f'actual_neutral_norm_{sign}',sum(c*c for c in w.values())-1)
        ck(f'actual_charged_norm_{sign}',sum((v.get(j,0)-w[j])**2 for j in set(v)|set(w))-3)
    E=-a*a*sum(w/(gap+sgn*d) for gap,w in [(U,1),(U+k,3)] for sgn in (-1,1))
    C=4*a*a*(1/U**3+3/(U+k)**3)
    ck('source_parity',E-E.subs(d,-d));ck('zero_first_derivative',s.diff(E,d).subs(d,0));ck('second_order_susceptibility',-s.diff(E,d,2).subs(d,0)-C)
    x,y=s.symbols('x y'); H=s.hessian(E.subs(d,y-x),(x,y)).subs({x:0,y:0}); L=s.Matrix([[1,-1],[-1,1]])
    for i in range(2):
        for j in range(2):ck(f'graph_hessian_{i}{j}',H[i,j]+C*L[i,j])
    for i in range(2):ck(f'uniform_null_{i}',(L*s.ones(2,1))[i])
    ck('positive_quadratic_form',(s.Matrix([[x,y]])*L*s.Matrix([x,y]))[0]-(x-y)**2)
    # Exact full-state response extraction derivative and homogeneity.
    t=s.symbols('t', positive=True); chi=s.Function('chi')(t)
    ck('inverse_susceptibility_derivative',s.diff(1/chi,t)+s.diff(chi,t)/chi**2)
    A,B,D=s.symbols('A B D',positive=True); f=1/(A+B+D)
    ck('homogeneity_witness',A*s.diff(f,A)+B*s.diff(f,B)+D*s.diff(f,D)+f)
    return dict(checks=checks,count=len(checks),restricted_second_order_energy=str(E),restricted_susceptibility=str(C))

def numeric():
    path=ROOT/'computational/finite-canonical/archived_projected_two_cell.py'
    tree=ast.parse(path.read_text(),filename=str(path));stop=next(i for i,x in enumerate(tree.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='base' for t in x.targets))
    ns={};exec(compile(ast.Module(body=tree.body[:stop],type_ignores=[]),str(path),'exec'),ns)
    def make(U,k,a):
        ns.update(U=U,kappa=k,a=a);return ns['prepare'](8)
    B,_,P,HU=make(1.,0.,0.);_,_,P2,HE=make(0.,1.,0.);_,_,P3,T=make(0.,0.,1.)
    assert (P-P2).nnz==0 and (P-P3).nnz==0
    Q=P.T@diags([((b>>8).bit_count()-(b&255).bit_count())/2 for b in B])@P
    a=.3; H=HU+HE+a*T; E,V,res=ns['low'](H,4); psi=V[:,0]; e=E[0]; gap=E[1]-e
    assert gap>1e-6 and max(res)<1e-8
    q=float(psi@(Q@psi));v=Q@psi-q*psi
    op=LinearOperator(H.shape,matvec=lambda z:H@z-e*z+psi*(psi@z),dtype=float)
    def solve(z):
        w,info=cg(op,z,rtol=2e-12,atol=1e-14,maxiter=5000);assert info==0
        r=np.linalg.norm(op@w-z);assert r<1e-8
        return w,float(r)
    w,r=solve(v);chi=float(2*v@w);assert chi>0
    vals={}
    for name,W in [('H_U',HU),('H_E',HE),('aT',a*T)]:
        ea=float(psi@(W@psi));pa,rp=solve(-(W@psi-ea*psi)); dc=float(4*(Q@pa-q*pa)@w-2*w@(W@w-ea*w));K=dc/chi**2
        vals[name]=dict(energy=ea,source_susceptibility_scaling_derivative=dc,negative_interaction_curvature=K,response_solve_residual=rp)
    closure=sum(v['negative_interaction_curvature'] for v in vals.values())+1/chi
    assert abs(closure)<1e-8
    # Independent central difference in the hopping scale, recomputing ground and response.
    def susceptibility(scale):
        h=HU+HE+scale*a*T; es,vs,rs=ns['low'](h,2);p=vs[:,0];z=Q@p-p*(p@(Q@p));o=LinearOperator(h.shape,matvec=lambda u:h@u-es[0]*u+p*(p@u),dtype=float);r,info=cg(o,z,rtol=2e-12,atol=1e-14,maxiter=5000);assert info==0
        return float(2*z@r)
    eps=1e-4; fd=(susceptibility(1+eps)-susceptibility(1-eps))/(2*eps); err=abs(fd-vals['aT']['source_susceptibility_scaling_derivative']);assert err<1e-5
    return dict(scope='binary64 diagnostic; no certified spectral enclosure; four-flag identity transporter; full ground branch',dimension=H.shape[0],U=1.,kappa=1.,a=a,ground_energy=float(e),ritz_gap=float(gap),ground_residual=float(max(res)),source_mean=q,chi=chi,inverse_chi=1/chi,source_solve_residual=r,interaction_components=vals,homogeneity_residual=float(closure),hopping_derivative_finite_difference=fd,finite_difference_absolute_discrepancy=err)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--check',type=Path);p.add_argument('--exact-only',action='store_true');args=p.parse_args();out={'exact':exact()}
    if not args.exact_only:out['numerical']=numeric()
    if args.check:
        old=json.loads(args.check.read_text());assert old['exact']==out['exact']
        if not args.exact_only:
            def compare(a,b):
                if isinstance(a,dict):
                    assert a.keys()==b.keys()
                    for k in a:compare(a[k],b[k])
                elif isinstance(a,float):assert np.isclose(a,b,rtol=1e-7,atol=1e-8),(a,b)
                else:assert a==b
            compare(out['numerical'],old['numerical'])
        print('Replay passed')
    else:print(json.dumps(out,indent=2))
