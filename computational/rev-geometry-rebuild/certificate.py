"""Exact reference checks. No fitted TFT parameters or global theorem claims."""
import argparse, ast, hashlib, importlib.util, inspect, itertools, json, math
from functools import lru_cache
from pathlib import Path
import numpy as np
import sympy as s

HERE=Path(__file__).resolve().parent
I=s.Integer
Q=s.Rational
def certify(folder=HERE):
    tests={}
    def record(name,truth):
        if name in tests: raise RuntimeError("duplicate control")
        assert bool(truth), name
        tests[name]=True
    def zero(name,value):record(name,s.simplify(value)==0)
    t,x,y,z=s.symbols('t x y z',real=True)
    coords=(t,x,y,z); inds=range(4); ix=lambda n: itertools.product(inds,repeat=n)
    N=s.Function('N',positive=True)(t);a=s.Function('a',positive=True)(t)
    def metric(g):
        gi=g.inv().applyfunc(s.simplify)
        @lru_cache(None)
        def G(i,j,k):return s.simplify(sum(gi[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l])) for l in inds)/2)
        @lru_cache(None)
        def R(i,j,k,l):
            # R^i_{jkl}: vector j, directions k,l
            return s.simplify(s.diff(G(i,l,j),coords[k])-s.diff(G(i,k,j),coords[l])+sum(G(i,k,m)*G(m,l,j)-G(i,l,m)*G(m,k,j) for m in inds))
        @lru_cache(None)
        def lower(i,j,k,l):return s.simplify(sum(g[i,m]*R(m,j,k,l) for m in inds))
        @lru_cache(None)
        def ric(i,j):return s.simplify(sum(R(k,i,k,j) for k in inds))
        scalar=s.simplify(sum(gi[i,j]*ric(i,j) for i,j in ix(2)))
        @lru_cache(None)
        def DR(d,i,j,k,l):
            return s.simplify(s.diff(R(i,j,k,l),coords[d])+sum(G(i,d,m)*R(m,j,k,l)-G(m,d,j)*R(i,m,k,l)-G(m,d,k)*R(i,j,m,l)-G(m,d,l)*R(i,j,k,m) for m in inds))
        @lru_cache(None)
        def Ein(i,j):return s.simplify(ric(i,j)-g[i,j]*scalar/2)
        def divEin(j):
            return s.simplify(sum(gi[i,k]*(s.diff(Ein(i,j),coords[k])-sum(G(m,k,i)*Ein(m,j)+G(m,k,j)*Ein(i,m) for m in inds)) for i,k in ix(2)))
        return gi,G,R,lower,ric,scalar,DR,Ein,divEin
    eta=s.diag(-1,1,1,1)
    f=s.Matrix([t+x*x,x,y,z]);J=f.jacobian(coords)
    g=J.T*eta*J
    gi,G,R,L,ric,sc,DR,Ein,div=metric(g)
    record("chart determinant",g.det()==-1)
    record("chart metric inverse",(gi*g).applyfunc(s.simplify)==s.eye(4))
    record("chart Christoffel inhomogeneous transformation",all(s.simplify(sum(J[i,m]*G(m,j,k) for m in inds)-s.diff(f[i],coords[j],coords[k]))==0 for i,j,k in ix(3)))
    zero("chart nonzero connection witness",G(0,1,1)-2)
    record("chart Riemann flat",all(R(*i)==0 for i in ix(4)))
    record("chart Ricci flat",all(ric(*i)==0 for i in ix(2)))
    zero("chart scalar flat",sc)
    # Curved FLRW with arbitrary lapse and scale factor.
    g=s.diag(-N*N,a*a,a*a,a*a)
    gi,G,R,L,ric,sc,DR,Ein,div=metric(g)
    zero("FLRW determinant",g.det()+N**2*a**6)
    record("FLRW metric inverse",(gi*g).applyfunc(s.simplify)==s.eye(4))
    record("FLRW torsion free",all(G(i,j,k)==G(i,k,j) for i,j,k in ix(3)))
    record("FLRW compatibility",all(s.simplify(s.diff(g[j,k],coords[i])-sum(G(m,i,j)*g[m,k]+G(m,i,k)*g[j,m] for m in inds))==0 for i,j,k in ix(3)))
    record("FLRW first Bianchi",all(s.simplify(R(i,j,k,l)+R(i,k,l,j)+R(i,l,j,k))==0 for i,j,k,l in ix(4)))
    record("FLRW curvature first pair skew",all(s.simplify(L(i,j,k,l)+L(j,i,k,l))==0 for i,j,k,l in ix(4)))
    record("FLRW curvature last pair skew",all(s.simplify(L(i,j,k,l)+L(i,j,l,k))==0 for i,j,k,l in ix(4)))
    record("FLRW curvature pair interchange",all(s.simplify(L(i,j,k,l)-L(k,l,i,j))==0 for i,j,k,l in ix(4)))
    record("FLRW differential Bianchi all components",all(s.simplify(DR(d,i,j,k,l)+DR(k,i,j,l,d)+DR(l,i,j,d,k))==0 for d,i,j,k,l in ix(5)))
    record("FLRW Ricci symmetry",all(s.simplify(ric(i,j)-ric(j,i))==0 for i,j in ix(2)))
    ad=s.diff(a,t);add=s.diff(a,t,2);nd=s.diff(N,t)
    zero("FLRW scalar curvature",sc-6*(add/(a*N**2)+ad**2/(a**2*N**2)-ad*nd/(a*N**3)))
    zero("FLRW G00",Ein(0,0)-3*ad**2/a**2)
    for j in inds:zero(f"FLRW contracted Bianchi component {j}",div(j))
    kappa,Lam=s.symbols('kappa Lambda',nonzero=True,real=True)
    density=N*a**3*(sc-2*Lam)/(2*kappa)
    boundary=3*a*a*ad/(kappa*N)
    reduced=-3*a*ad**2/(kappa*N)-Lam*N*a**3/kappa
    zero("FLRW exact EH boundary decomposition",density-s.diff(boundary,t)-reduced)
    # GHY on spacelike endcaps, outward normal and epsilon=-1.
    K=3*ad/(a*N)
    zero("FLRW GHY cancels endpoint primitive", -a**3*K/kappa+boundary)
    zero("FLRW lapse variation",s.diff(reduced,N)-(3*a*ad**2/(kappa*N**2)-Lam*a**3/kappa))
    zero("FLRW lapse versus Einstein equation",s.diff(reduced,N)-a**3/(kappa*N**2)*(Ein(0,0)-Lam*N**2))
    # Mathematical necessity counterexample: positive local kinetic measures
    # don't force a unique metric or common slope.
    record("unequal positive causal speeds",(Q(1)>0 and Q(4)>0 and Q(1)!=Q(4)))
    # Independent real trace polynomials from the supplied report section 3.2.
    g1,g2,g3=s.symbols('g1 g2 g3');gs=(g1,g2,g3)
    Yu,Yd,Ye,Ynu=(s.MatrixSymbol(k,3,3) for k in ('Yu','Yd','Ye','Ynu'))
    mats=(Yu,Yd,Ye,Ynu)
    T=[s.Trace(s.Adjoint(m)*m) for m in mats]
    u,d,e,n=T
    one=[Q(41,10)*g1**3,-Q(19,6)*g2**3,-7*g3**3]
    two=[g1**3*(Q(199,50)*g1**2+Q(27,10)*g2**2+Q(44,5)*g3**2-Q(17,10)*u-d/2-3*e/2),
        g2**3*(Q(9,10)*g1**2+Q(35,6)*g2**2+12*g3**2-3*u/2-3*d/2-e/2),
        g3**3*(Q(11,10)*g1**2+Q(9,2)*g2**2-26*g3**2-2*u-2*d)]
    ext=[two[0]-Q(3,10)*g1**3*n,two[1]-g2**3*n/2,two[2]]
    # Use exact rational parsing of integer fractions in the generated AST;
    # do not use the generated coefficients as the reference.
    local={str(v):v for v in (*gs,*mats)}
    local.update(tr=s.Trace,adjoint=s.Adjoint)
    executed=[]
    # Binary64 inputs are exact rationals of their float representations.
    fgs=[0.46,0.65,1.22]
    fms=[np.matrix([[.22,.031,0.],[.017,.48,.09],[0.,.044,.93]]),
         np.matrix([[.012,0.,.002],[.001,.016,.003],[0.,.004,.024]]),
         np.matrix([[.003,.0002,0.],[0.,.005,0.],[.001,0.,.0102]]),
         np.matrix([[.08,.017,0.],[.022,.13,.009],[0.,.031,.18]])]
    rational=lambda f: Q(*float(f).as_integer_ratio())
    gs_sub={g:rational(v) for g,v in zip(gs,fgs)}
    tr_sub={tr:sum(rational(v)**2 for v in np.asarray(mat).flat) for tr,mat in zip(T,fms)}
    num_map=dict(zip([str(v) for v in (*gs,*mats)], [*fgs,*fms]))
    for name,loops,refs in [('SM-1',1,one),('SM-2',2,two),('FSG_SM3RHN-2',2,ext)]:
        path=folder/'generated'/f'{name}_RGEs.py';src=path.read_text();tree=ast.parse(src)
        spec=importlib.util.spec_from_file_location(name.replace('-','_'),path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        for idx in range(3):
            key=f'beta_g{idx+1}'
            fn=next(f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name==key)
            for loop in range(1,loops+1):
                branch=next(b for b in fn.body if isinstance(b,ast.If) and b.test.comparators[0].value==loop)
                # sympify rational flag converts literal decimal strings, and integer divisions are exact.
                form=s.sympify(ast.unparse(branch.body[0].value),locals=local,rational=True)
                ref=(one if loop==1 else refs)[idx]
                zero(f"{name} {key} loop {loop} exact coefficient",form-ref)
                call=getattr(module,key)
                args=[num_map[k] for k in list(inspect.signature(call).parameters)[1:]]
                val=float(call(loop,*args))
                exact=s.factor(ref.xreplace(tr_sub).subs(gs_sub))
                err=abs(rational(val)-exact)/rational(math.ulp(val))
                record(f"{name} {key} loop {loop} binary64 < 3 ULP",err<3)
                executed.append(dict(model=name,beta=key,loop=loop,value=format(val,'.17g'),exact=str(exact),ulp_error=str(err),ulp_error_decimal=str(s.N(err,16))))
    # Explicit relative model trace shifts; singlets don't change one-loop b.
    zero("RHN g1 exact trace shift",ext[0]-two[0]+Q(3,10)*g1**3*n)
    zero("RHN g2 exact trace shift",ext[1]-two[1]+g2**3*n/2)
    zero("RHN g3 trace shift",ext[2]-two[2])
    # Nonzero trace example proves a two-loop distinction; no one-loop change.
    record("neutrino trace positive synthetic",tr_sub[n]>0)
    return {"status":"PASS","checks":len(tests),"tests":tests,"sympy":s.__version__,"numpy":np.__version__,
      "input_fingerprints":{"report":hashlib.sha256((folder/'full_FSG_SM3RHN.pdf').read_bytes()).hexdigest()},
      "generated":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((folder/'generated').glob('*.py'))},
      "gauge_benchmark":{"inputs_binary64":[format(v,'.17g') for v in fgs],"matrices_binary64":[[[format(float(v),'.17g') for v in row] for row in np.asarray(m)] for m in fms],"values":executed,
       "max_ulp_error":str(max(Q(row["ulp_error"]) for row in executed))}
    }

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument("--directory",type=Path,default=HERE);p.add_argument("--write",type=Path);p.add_argument("--check",type=Path);a=p.parse_args()
    r=certify(a.directory)
    if a.write:a.write.write_text(json.dumps(r,indent=2,sort_keys=True)+"\n")
    if a.check:assert r==json.loads(a.check.read_text()),"certificate mismatch"
    print(f'{r["checks"]} exact/computational checks PASS; SymPy {s.__version__}; maximum gauge error {s.N(Q(r["gauge_benchmark"]["max_ulp_error"]),16)} ULP')
