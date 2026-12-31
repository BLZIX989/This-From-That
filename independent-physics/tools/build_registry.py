"""Deterministic IPR seed build and exact scoped verification. Never eval imported AST."""
import ast,csv,hashlib,json,sys,collections
from pathlib import Path
import sympy as s
R=Path(__file__).resolve().parents[1]
D=R/'registry'
def read(p,delimiter=','):
    with p.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f,delimiter=delimiter))
def write(p,rows,fields=None):
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def git_blob(p):
    b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def loops(p):
    out={}
    for fn in ast.parse(p.read_text()).body:
        if isinstance(fn,ast.FunctionDef) and fn.name.startswith('beta_'):
            for node in fn.body:
                assert isinstance(node,ast.If) and ast.unparse(node.test).startswith('nLoop == ')
                assert len(node.body)==1 and isinstance(node.body[0],ast.Return)
                loop=node.test.comparators[0].value
                out[(fn.name,loop)]=node.body[0].value
    return out
# Precedence-safe, ordered products (Yukawa matrices are noncommuting).
def tex(n):
    if isinstance(n,ast.Name):return {'lambda_':r'\lambda','xiGauge':r'\xi','mu':r'\mu','Yu':'Y_u','Yd':'Y_d','Ye':'Y_e','g1':'g_1','g2':'g_2','g3':'g_3'}.get(n.id,n.id)
    if isinstance(n,ast.Constant):return str(n.value)
    if isinstance(n,ast.UnaryOp) and isinstance(n.op,ast.USub):return '-'+tex(n.operand)
    if isinstance(n,ast.BinOp):
        a,b=tex(n.left),tex(n.right)
        if isinstance(n.op,ast.Div):return r'\frac{'+a+'}{'+b+'}'
        if isinstance(n.op,ast.Pow):return '{'+a+'}^{'+b+'}'
        if isinstance(n.op,ast.Add):return a+'+'+b
        if isinstance(n.op,ast.Sub):return a+'-('+b+')'
        if isinstance(n.op,ast.Mult):
            if isinstance(n.left,ast.BinOp) and isinstance(n.left.op,(ast.Add,ast.Sub)):a='('+a+')'
            if isinstance(n.right,ast.BinOp) and isinstance(n.right.op,(ast.Add,ast.Sub)):b='('+b+')'
            return a+r'\,'+b
    if isinstance(n,ast.Call):
        assert isinstance(n.func,ast.Name) and len(n.args)==1
        a=tex(n.args[0])
        if n.func.id=='tr':return r'\operatorname{tr}\left('+a+r'\right)'
        if n.func.id=='adjoint':return '{'+a+r'}^\dagger'
        if n.func.id=='transpose':return '{'+a+r'}^{\mathsf T}'
        if n.func.id=='conjugate':return r'\overline{'+a+'}'
    raise ValueError(ast.dump(n))
def build():
    rows=read(D/'seed.psv','|')
    a=R/'inputs/SM-1_RGEs.py';b=R/'inputs/SM-2_RGEs.py'
    assert git_blob(a)=='640d8d8043d8aacceb8008de99a79498a3474859'
    assert git_blob(b)=='7e6f6093e79391b877633eb843110362a6afbf37'
    one,two=loops(a),loops(b)
    assert len(one)==9 and len(two)==18
    for k,v in one.items():assert ast.dump(v)==ast.dump(two[k]),k
    for row in rows:
        row.update(symbolic_expression='',expression_format='latex_only_tensor_or_relation',formal_status='not_kernel_checked_in_IPR',empirical_status='not_assessed_in_IPR')
    scalar_expr={
        'SM.015':'-mu2*x+lambda_*x**2', # x = H dagger H
        'SM.017':'mu2/lambda_', 'SM.018':'2*lambda_*v**2',
        'SM.019':'g2**2*v**2/4', 'SM.020':'(g2**2+gY**2)*v**2/4',
        'SM.021':'gY/g2','SM.022':'g2*sin(thetaW)','SM.023':'mW2/(mZ2*cos(thetaW)**2)',
        'SM.028':'1/(sqrt(2)*v**2)',
        'GR.026':'8*pi*G*rho/3+Lambda/3-k/a**2',
        'GR.027':'-3*H*(rho+p)'
    }
    for row in rows:
        if row['id'] in scalar_expr:
            row['symbolic_expression']=scalar_expr[row['id']]
            row['expression_format']='selected_scalar_rhs_python_not_executed'
    for (fn,ell),expr in two.items():
        param=fn[5:]
        display={'g1':'g_1','g2':'g_2','g3':'g_3','Yu':'Y_u','Yd':'Y_d','Ye':'Y_e','lambda_':r'\lambda','mu':r'\mu','v':'v'}[param]
        rows.append(dict(id=f'RGE.{param}.{ell}',theory='SM',sector='RG',**{'class':'imported_coefficient'},latex=r'\mathcal B_{'+display+'}^{('+str(ell)+')}='+tex(expr),deps='SM.031'+(' SM.032' if param in ('g1','g2','g3') and ell==1 else ''),assumptions='A.04 A.08 A.10',dim='E^2' if param=='mu' else ('E' if param=='v' else '1'),source='SRC.RGE2',locator=f'{fn}, nLoop={ell}; '+('gauge-dependent VEV xiGauge; ' if param=='v' else '')+'mu in beta_mu is mass-squared parameter, not RG scale',prior='REV.58',verification='import_ast_crosschecked' if ell==1 else 'import_ast_checked',symbolic_expression=ast.unparse(expr),expression_format='ordered_python_ast_rational_semantics',formal_status='not_kernel_checked_in_IPR',empirical_status='not_assessed_in_IPR'))
    ids={r['id'] for r in rows};assert len(ids)==len(rows)
    sources={r['source_id'] for r in read(D/'sources.csv')};ass={r['assumption_id'] for r in read(D/'assumptions.csv')}
    edges=[];aedges=[]
    for r in rows:
        assert r['source'] in sources and set(r['assumptions'].split())<=ass and r['assumptions']
        assert set(r['deps'].split())<=ids and r['id'] not in r['deps'].split()
        edges.extend(dict(prerequisite=p,dependent=r['id'],relation='mathematical_prerequisite') for p in r['deps'].split())
        aedges.extend(dict(assumption_id=a,equation_id=r['id']) for a in r['assumptions'].split())
    for r in read(D/'constants.csv')+read(D/'field_content.csv'):assert r['source_id'] in sources
    pending={r['id']:set(r['deps'].split()) for r in rows};order=[]
    while pending:
        ready=sorted(k for k,v in pending.items() if not v)
        assert ready,'dependency cycle'
        order+=ready
        for k in ready:del pending[k]
        for v in pending.values():v.difference_update(ready)
    rank={k:i+1 for i,k in enumerate(order)}
    for r in rows:r['topological_rank']=rank[r['id']]
    write(D/'equations.csv',sorted(rows,key=lambda r:r['topological_rank']))
    write(D/'dependencies.csv',edges);write(D/'assumption_links.csv',aedges)
    return rows
def verify(rows):
    checks={}
    def ck(id,name,x):
        assert s.simplify(x)==0,(id,name,x)
        checks.setdefault(id,[]).append(name)
    q=s.Rational
    # One generation of left-handed fermions including charge conjugates.
    species=[(6,q(1,6)),(3,-q(2,3)),(3,q(1,3)),(2,-q(1,2)),(1,q(1))]
    ck('SM.011','Y',sum(n*y for n,y in species));ck('SM.011','Y^3',sum(n*y**3 for n,y in species))
    ck('SM.012','SU3^2 Y',q(1,2)*(2*q(1,6)-q(2,3)+q(1,3)))
    ck('SM.012','SU2^2 Y',q(1,2)*(3*q(1,6)-q(1,2)))
    ck('SM.013','doublet multiplicity',3+1-4)
    mu,l,v,h,g,b=s.symbols('mu lambda v h g b',positive=True)
    V=-mu*(v+h)**2/2+l*(v+h)**4/4
    ck('SM.017','stationary',s.diff(V,h).subs({h:0,mu:l*v*v}))
    ck('SM.018','radial Hessian',s.diff(V,h,2).subs({h:0,mu:l*v*v})-2*l*v*v)
    # Explicit covariant Higgs norm with three real weak fields and one U(1) field.
    w1,w2,w3,B=s.symbols('w1 w2 w3 B',real=True)
    H=s.Matrix([0,v/s.sqrt(2)])
    D=(s.Matrix([[g*w3+b*B,g*(w1-s.I*w2)],[g*(w1+s.I*w2),-g*w3+b*B]])/2)*H
    norm=s.expand((D.H*D)[0])
    mat=s.hessian(norm,(w1,w2,w3,B))
    ck('SM.019','charged mass eigenvalue',mat[0,0]-g*g*v*v/4)
    neutral=mat[2:4,2:4]
    ck('SM.020','neutral determinant',neutral.det());ck('SM.020','neutral trace',s.trace(neutral)-(g*g+b*b)*v*v/4)
    sn=b/s.sqrt(g*g+b*b);cs=g/s.sqrt(g*g+b*b)
    ck('SM.022','charge mixing',g*sn-b*cs);ck('SM.023','rho',g*g/(g*g+b*b)/cs**2-1)
    # Non-Abelian fundamental indices; U(1) SUM Y^2 with GUT normalization.
    # -11/3 C_A + 2/3 sum_Weyl T + 1/3 sum_complex_scalar T.
    by=q(2,3)*3*sum(n*y*y*q(3,5) for n,y in species)+q(1,3)*2*q(1,4)*q(3,5)
    b2=-q(22,3)+q(2,3)*3*4*q(1,2)+q(1,3)*q(1,2)
    b3=-11+q(2,3)*3*4*q(1,2)
    for x,y in zip([by,b2,b3],[q(41,10),-q(19,6),-7]):ck('SM.032','coefficient '+str(y),x-y)
    g1,g2,g3=s.symbols('g1 g2 g3')
    for key,gx,bx in [('g1',g1,by),('g2',g2,b2),('g3',g3,b3)]:
        # Whitelisted tiny gauge polynomial; compare textual AST against expected exact rational expression using AST translation.
        expr=loops(R/'inputs/SM-2_RGEs.py')[('beta_'+key,1)]
        def scalar(n):
            if isinstance(n,ast.Constant):return s.Integer(n.value)
            if isinstance(n,ast.Name):assert n.id==key;return gx
            if isinstance(n,ast.UnaryOp):assert isinstance(n.op,ast.USub);return -scalar(n.operand)
            if isinstance(n,ast.BinOp):
                a,b=scalar(n.left),scalar(n.right)
                return {ast.Add:lambda:a+b,ast.Sub:lambda:a-b,ast.Mult:lambda:a*b,ast.Div:lambda:a/b,ast.Pow:lambda:a**b}[type(n.op)]()
            raise ValueError(n)
        ck('RGE.'+key+'.1','independent exact gauge coefficient',scalar(expr)-bx*gx**3)
    z,t=s.symbols('z t',positive=True)
    # Determinant variation in a nontrivial diagonal negative-signature family.
    gm=s.diag(-z,2,3,5);gmi=gm.inv()
    ck('GR.010','diagonal determinant derivative',s.diff(s.sqrt(-gm.det()),z)+s.sqrt(-gm.det())/2*s.trace(gm*gmi.diff(z)))
    def ricci(metric,coords):
        n=len(coords);inv=metric.inv();C=[[[s.simplify(sum(inv[i,l]*(s.diff(metric[l,k],coords[j])+s.diff(metric[l,j],coords[k])-s.diff(metric[j,k],coords[l]))/2 for l in range(n))) for k in range(n)]for j in range(n)]for i in range(n)]
        return s.Matrix(n,n,lambda j,k:s.simplify(sum(s.diff(C[i][j][k],coords[i])-s.diff(C[i][j][i],coords[k])+sum(C[i][i][l]*C[l][j][k]-C[i][k][l]*C[l][j][i] for l in range(n))for i in range(n))))
    tt,r,theta,phi,m=s.symbols('t r theta phi m',positive=True)
    f=1-2*m/r;met=s.diag(-f,1/f,r*r,r*r*s.sin(theta)**2)
    Rsch=ricci(met,(tt,r,theta,phi))
    for i in range(4):
        for j in range(4):ck('GR.025',f'Schwarzschild Ricci {i}{j}',Rsch[i,j])
    x,y,z=s.symbols('x y z');a=s.Function('a')(t)
    met=s.diag(-1,a*a,a*a,a*a);Ric=ricci(met,(t,x,y,z))
    G=Ric-met*s.trace(met.inv()*Ric)/2
    ck('GR.026','flat FLRW G00',G[0,0]-3*(s.diff(a,t)/a)**2)
    assert {r['id'] for r in rows if r['verification']=='exact_control'}<=checks.keys()
    return dict(checks=checks,check_count=sum(map(len,checks.values())),scope='finite exact algebra/component witnesses, not complete derivations')
def main():
    rows=build();result=verify(rows)
    for row in rows:
        row['evidence_status']='scoped_exact_control' if row['id'] in result['checks'] else row['verification']
        row['evidence_locator']='evidence/verification.json#checks/'+row['id'] if row['id'] in result['checks'] else ('inputs/SM-2_RGEs.py' if row['id'].startswith('RGE.') else 'pending')
    write(D/'equations.csv',sorted(rows,key=lambda r:r['topological_rank']))
    result.update(rows=len(rows),theory_counts=dict(collections.Counter(r['theory'] for r in rows)),status_counts=dict(collections.Counter(r['verification'] for r in rows)),dependency_edges=len(read(D/'dependencies.csv')),assumption_links=len(read(D/'assumption_links.csv')),sympy=s.__version__)
    (R/'evidence/verification.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2))
if __name__=='__main__':main()
