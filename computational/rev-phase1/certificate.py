"""Phase I supplement: exact functional and local geometric controls, archived
PyR@TE gauge-export cross-check and demonstrated binary64 error bounds."""
import argparse
import ast
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import re
import zipfile
import sympy as s

ARCHIVE_SHA="57a5f2dedec455ed8e217ddc343a2193ea711a02d7a4f8426d0f95ade8f7fbb0"
BASE="pyrate-master/"
def certify(archive):
    checks={}
    def check(name, condition):
        if not bool(condition):
            raise AssertionError(name)
        checks[name]=True
    def zero(v): return s.simplify(v)==0
    # Exact variation of an interval action. q,h are smooth profiles, not samples.
    x,t,w=s.symbols("x t w",real=True)
    q=x**3-2*x+1; h=x*(1-x)*(2+x)
    p=s.diff(q,x); k=s.diff(h,x)
    integ=lambda expr:s.integrate(s.expand(expr),(x,0,1))
    S=lambda u,v:integ((v**2-w*u**2)/2)
    V=integ(p*k-w*q*h)
    St=S(q+t*h,p+t*k)
    check("REV.42 exact interval variation",zero(St-S(q,p)-t*V-t**2*S(h,k)))
    check("REV.42 actual parameter derivative",zero(s.diff(St,t).subs(t,0)-V))
    check("REV.43 fixed-endpoint integration by parts",zero(V+integ((s.diff(p,x)+w*q)*h)))
    qs=1+2*x
    check("REV.43 stationary free path",zero(s.diff(integ(s.diff(qs+t*h,x)**2/2),t).subs(t,0)))
    # Arbitrary finite symmetric control for Hilbert-space quadratic derivative.
    a,b,c,d,e,f=s.symbols("a b c d e f",real=True)
    M=s.Matrix([[a,b,c],[b,d,e],[c,e,f]])
    y=s.Matrix(s.symbols("y0:3",real=True)); j=s.Matrix(s.symbols("j0:3",real=True))
    quad=lambda z:(z.T*M*z)[0]/2
    check("REV.41 quadratic directional first derivative",zero(s.diff(quad(y+t*j),t).subs(t,0)-(j.T*M*y)[0]))
    check("REV.41 quadratic Hessian",s.hessian(quad(y),list(y))==M)
    # Local curvature and genuine derivatives in two contrasting 4D chart metrics.
    coords=s.symbols("t x y z",real=True)
    def curvature(g,label,expected_R):
        gi=g.inv()
        G=lambda i,j,k: s.simplify(sum(gi[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(4)))
        gam={(i,j,k):G(i,j,k) for i in range(4) for j in range(4) for k in range(4)}
        check(label+" torsion zero", all(zero(gam[i,j,k]-gam[i,k,j]) for i,j,k in gam))
        check(label+" metric compatible", all(zero(s.diff(g[j,k],coords[i])-sum(gam[l,i,j]*g[l,k]+gam[l,i,k]*g[j,l] for l in range(4))) for i,j,k in gam))
        R={}
        for i in range(4):
          for j0 in range(4):
           for m in range(4):
            for n in range(4):
             R[i,j0,m,n]=s.simplify(s.diff(gam[i,n,j0],coords[m])-s.diff(gam[i,m,j0],coords[n])+sum(gam[i,m,l]*gam[l,n,j0]-gam[i,n,l]*gam[l,m,j0] for l in range(4)))
        check(label+" first Bianchi",all(zero(R[i,j0,m,n]+R[i,m,n,j0]+R[i,n,j0,m]) for i,j0,m,n in R))
        ric=s.Matrix(4,4,lambda i,j0:s.simplify(sum(R[k,i,k,j0] for k in range(4))))
        scalar=s.simplify(s.trace(gi*ric))
        check(label+" scalar curvature",zero(scalar-expected_R))
        einstein=ric-g*scalar/2
        E=gi*einstein
        check(label+" contracted Bianchi",all(zero(sum(s.diff(E[i,j0],coords[i])+sum(gam[i,i,k]*E[k,j0]-gam[k,i,j0]*E[i,k] for k in range(4)) for i in range(4))) for j0 in range(4)))
        return {"scalar":str(scalar),"nonzero_Riemann":sum(not zero(v) for v in R.values())}
    metrics={}
    metrics["Rindler_chart"]=curvature(s.diag(-(1+coords[1])**2,1,1,1),"REV.47 flat Rindler",0)
    check("REV.47 Rindler vanishing Riemann",metrics["Rindler_chart"]["nonzero_Riemann"]==0)
    metrics["curved_product"]=curvature(s.diag(-s.exp(2*coords[1]),1,1,1),"REV.47 curved product",-2)
    check("REV.47 curved chart nonzero Riemann",metrics["curved_product"]["nonzero_Riemann"]>0)
    # Actual coordinate gauge shift, and nonabelian connection on a rank-2 module.
    a0=s.Matrix([coords[1]*coords[2],coords[0]**2,coords[1]**3,coords[0]*coords[3]])
    phi=coords[0]*coords[1]*coords[2]+coords[3]**3
    F=lambda a:s.Matrix(4,4,lambda i,j0:s.diff(a[j0],coords[i])-s.diff(a[i],coords[j0]))
    check("REV.44 abelian shifted curvature",F(a0+s.Matrix([s.diff(phi,z) for z in coords]))==F(a0))
    A=s.Matrix([[0,coords[1]],[coords[0],0]])
    B=s.Matrix([[coords[0],1],[0,-coords[0]]])
    psi=s.Matrix([coords[0]*coords[1],coords[0]+coords[1]**2])
    D0=lambda X:s.diff(X,coords[0])+A*X
    D1=lambda X:s.diff(X,coords[1])+B*X
    R0=s.diff(B,coords[0])-s.diff(A,coords[1])+A*B-B*A
    check("REV.45 nonabelian commutator",all(zero(v) for v in D0(D1(psi))-D1(D0(psi))-R0*psi))
    # Exact finite inverse and determinant check as independent directional controls.
    G=s.Matrix([[-2,1,0,0],[1,3,0,0],[0,0,4,1],[0,0,1,5]])
    H=s.Matrix([[1,2,0,0],[2,0,1,0],[0,1,2,0],[0,0,0,1]])
    Gi=G.inv()
    check("REV.46 inverse derivative",all(zero(z) for z in (G+t*H).inv().diff(t).subs(t,0)+Gi*H*Gi))
    check("REV.46 determinant derivative",zero(s.diff((G+t*H).det(),t).subs(t,0)-G.det()*s.trace(Gi*H)))
    # Archive provenance, exact reference SM field content, exported RGE evaluation.
    data=archive.read_bytes()
    check("PyRATE archive SHA256",hashlib.sha256(data).hexdigest()==ARCHIVE_SHA)
    with zipfile.ZipFile(archive) as z:
        comments=z.comment.decode()
        model=z.read(BASE+"models/SM.model").decode()
        rge=z.read(BASE+"doc/SM/PythonOuput/RGEs.py")
    # The PyR@TE dialect contains unquoted tensor expressions later in the file;
    # read just the charge block, preserving exact rational weights.
    fermions=model.split("Fermions: {",1)[1].split("RealScalars:",1)[0]
    def parse_fields(text):
        fields=[]
        for name,gen,body in re.findall(r"(\w+)\s*:\s*\{\s*Gen:\s*(\d+),\s*Qnb:\s*\{([^}]+)\}",text):
            d={k.strip():v.strip() for k,v in (x.split(":") for x in body.split(","))}
            fields.append((name,int(gen),Q(d["U1Y"]),int(d.get("SU2L",1)),int(d.get("SU3c",1))))
        return fields
    fs=parse_fields(fermions)
    check("archive SM fermion content",fs==[("Q",3,Q(1,6),2,3),("L",3,Q(-1,2),2,1),("uR",3,Q(2,3),1,3),("dR",3,Q(-1,3),1,3),("eR",3,Q(-1),1,1)])
    check("archive SM Higgs doublet",bool(re.search(r"H\s*:\s*\{[^\n]*U1Y:\s*1/2,\s*SU2L:\s*2",model)))
    check("archive GUT normalization", "g1 : sqrt(5/3) * g1" in model)
    # One-loop formula is an imported QFT input, not derived by Phase I.
    def indices(y,d2,d3):
        return (Q(3,5)*y*y*d2*d3,Q(d3,2) if d2==2 else Q(0),Q(d2,2) if d3==3 else Q(0))
    fermion_sum=[sum(gen*indices(y,d2,d3)[i] for _,gen,y,d2,d3 in fs) for i in range(3)]
    scalar=indices(Q(1,2),2,1)
    bvals=[-Q(11,3)*adj+Q(2,3)*f+Q(1,3)*h for adj,f,h in zip((0,2,3),fermion_sum,scalar)]
    check("archive representation one-loop b",bvals==[Q(41,10),Q(-19,6),Q(-7)])
    # Execute the unchanged three exported gauge functions from the archive AST.
    tree=ast.parse(rge)
    names=["beta_g1","beta_g2","beta_g3"]
    nodes={n.name:n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names}
    check("archive three gauge functions",set(nodes)==set(names))
    # Only these functions are compiled; all other archived code is not executed.
    def rational_eval(n,env):
        if isinstance(n,ast.Constant) and type(n.value) is int: return Q(n.value)
        if isinstance(n,ast.Name): return env[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,ast.USub): return -rational_eval(n.operand,env)
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="abs" and len(n.args)==1: return abs(rational_eval(n.args[0],env))
        if isinstance(n,ast.BinOp):
            l=rational_eval(n.left,env); r=rational_eval(n.right,env)
            if isinstance(n.op,ast.Add): return l+r
            if isinstance(n.op,ast.Sub): return l-r
            if isinstance(n.op,ast.Mult): return l*r
            if isinstance(n.op,ast.Div): return l/r
            if isinstance(n.op,ast.Pow): return l**int(r)
        raise ValueError(ast.dump(n))
    # These are exact rational benchmark inputs, not a fit to experimental data.
    vals={"g1":Q(46,100),"g2":Q(65,100),"g3":Q(122,100),"yt":Q(93,100),"yb":Q(24,1000),"ytau":Q(102,10000)}
    machine={}
    for i,name in enumerate(names):
        n=nodes[name]
        env=vals
        args=[a.arg for a in n.args.args][1:]
        out={}
        for loop in (1,2):
            clause=n.body[loop-1]
            assert isinstance(clause,ast.If) and isinstance(clause.body[0],ast.Return)
            ret=clause.body[0].value
            exact=rational_eval(ret,env)
            binary={a:Q.from_float(float(v)) for a,v in vals.items()}
            exact_binary=rational_eval(ret,binary)
            # Rational evaluation validates that the source is only an arithmetic expression.
            local={}
            exec(compile(ast.Module(body=[n],type_ignores=[]),"<PyRATE exported gauge function>","exec"),{"__builtins__":{"abs":abs}},local)
            got=local[name](loop,*[float(vals[a]) for a in args])
            err=abs(Q.from_float(got)-exact_binary)
            ulps=err/Q.from_float(math.ulp(got))
            check(f"{name} loop {loop} exact binary64 error <= 8 ulp",ulps<=8)
            if loop==1:
                check(f"{name} archive exact one-loop coefficient",exact==bvals[i]*vals[f"g{i+1}"]**3)
            out[str(loop)]={"exact_decimal_inputs":str(exact),"binary64":repr(got),"exact_binary_input_value":str(exact_binary),
                "error_ulps_exact":str(ulps),"absolute_error_decimal_inputs":str(abs(Q.from_float(got)-exact))}
        machine[name]=out
    # Calibrated Fermi constant, PDG 2024 Eq. (10.8), tree matching only.
    # v^4=1/(2 GF^2). Integer fourth-root bracket certifies the central-input
    # numerical digits, and repeats at +/- quoted standard uncertainty.
    GF=Q("0.000011663788"); sigma=Q("0.000000000006")
    scale=10**18
    def bracket(gf):
        r=Q(scale**4,1)/(2*gf**2)
        n=math.isqrt(math.isqrt(r.numerator//r.denominator))
        lo=Q(n,scale); hi=Q(n+1,scale)
        assert 2*gf**2*lo**4<=1<2*gf**2*hi**4
        def decimal_string(z): return f"{z//scale}.{z%scale:018d}"
        return [decimal_string(n),decimal_string(n+1)]
    v=bracket(GF); range_v=[bracket(GF+sigma)[0],bracket(GF-sigma)[1]]
    check("certified fourth-root brackets",Q(v[0])<Q(v[1]) and Q(range_v[0])<Q(v[0])<Q(v[1])<Q(range_v[1]))
    return {"checkpoint":"TFT-REV-001–004 Phase I functional/geometric supplement",
        "checks":checks,"assertions":len(checks),"sympy":s.__version__,"metrics":metrics,
        "pyrate":{"archive_sha256":ARCHIVE_SHA,"archive_commit_comment":comments,
        "export_sha256":hashlib.sha256(rge).hexdigest(),"one_loop_b":[str(v) for v in bvals],
        "benchmark_inputs":{a:str(v) for a,v in vals.items()},"gauge_export":machine,
        "scope":"archived generated gauge functions, not fresh generation; coefficients exclude the loop denominators"},
        "tree_reference":{"GF_GeV^-2":str(GF),"quoted_standard_uncertainty":str(sigma),
            "v_central_exact_input_GeV":v,"v_conditional_GF_plus_minus_one_sigma_GeV":range_v,
            "scope":"tree-level matching and exact rational bracketing; the ±1 sigma input interval is not a deterministic confidence bound"}}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",type=Path,default=Path("sources/supplied/pyrate/pyrate-master.zip"))
    p.add_argument("--check",type=Path)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    result=certify(a.archive)
    out=json.dumps(result,indent=2,sort_keys=True)+"\n"
    if a.write: a.write.write_text(out)
    if a.check and a.check.read_text()!=out: raise SystemExit("certificate mismatch")
    print(f"Phase I functional/geometric: {result['assertions']} checks PASS (SymPy {s.__version__})")
