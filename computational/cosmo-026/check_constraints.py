"""Exact COSMO-026 constrained-source and piecewise-flat geometry diagnostics.
Symbolic Fourier ranks and Hessian coefficients from COSMO-025; independent
edge-length triangulation and linearized Regge deficit benchmark.
No continuum or autonomous metric dynamics claimed."""
from itertools import product, permutations, combinations
from collections import Counter, defaultdict
from functools import lru_cache
import json
import sympy as s

R=s.Rational
I=s.I
metric_pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
dirs=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)]
W=s.diag(1,1,1,2,2,2)
L=s.eye(6)
for i in range(3):
    for j in range(3):L[i,j]-=R(1,2)
contact=L.T*W*L
assert contact.det()==2 and contact.is_positive_definite
C1=2*contact
def form(z):
    S=s.zeros(3,6)
    Q0=s.zeros(6);Q1=s.zeros(6);Qv=s.zeros(6)
    for l,(i,j) in enumerate(metric_pairs[3:]):
        k=3-i-j
        f=(1+z[i])*(1+z[j])/4
        d=(1-z[i])*(1-z[j])
        for a in range(3):S[l,a]=R(3,2)*f*(int(a==k)-R(1,3))
        S[l,3+l]=d/8
        edge=s.expand((1+z[k])*s.conjugate(1+z[k]))
        Q0[3+l,3+l]=R(9,1024)*edge
        Q1[3+l,3+l]=R(3,1024)*edge
        Qv[3+l,3+l]=R(3,128)
    weights=[S.conjugate().T*S,Q0,Q1,Qv]
    E=[s.Integer(3),R(9,2),R(13,2),s.Integer(6)]
    chi=sum((2*w/e for w,e in zip(weights,E)),s.zeros(6)).applyfunc(s.simplify)
    iner=sum((2*w/e**3 for w,e in zip(weights,E)),s.zeros(6)).applyfunc(s.simplify)
    C2=-contact/3-chi
    return iner,C2
def faces(z):
    # constant per-cube metric; match tangential face metric across each axis.
    rows=[]
    for a in range(3):
        for k,(i,j) in enumerate(metric_pairs):
            if a not in (i,j):
                row=[0]*6;row[k]=z[a]-1;rows.append(row)
    return s.Matrix(rows)
def displacement(z):
    return s.Matrix([[2*(s.prod(z[i] for i in range(3) if d[i])-1)*v for v in d] for d in dirs])
rank_hist=Counter(); face_hist=Counter(); disp_hist=Counter()
for z in product([s.Integer(1),I,s.Integer(-1),-I],repeat=3):
    iner,_=form(z)
    m=sum(v==-1 for v in z); k=sum(v!=1 for v in z)
    expected={0:5,1:4,2:3,3:3}[m]
    assert iner.rank()==expected,(z,iner.rank(),expected)
    assert 6-faces(z).rank()=={0:6,1:3,2:1,3:0}[k]
    assert displacement(z).rank()==(0 if k==0 else 3)
    rank_hist[(m,expected)]+=1
    face_hist[(k,6-faces(z).rank())]+=1
    disp_hist[(k,displacement(z).rank())]+=1
# Axial TT and pure-gauge shear. Use unnormalized directions to avoid radicals;
# divide quadratic value by Frobenius norm squared.
plus=s.Matrix([1,-1,0,0,0,0]);cross=s.Matrix([0,0,0,1,0,0])
gauge=s.Matrix([0,0,0,0,1,0])
trace=s.Matrix([1,1,1,0,0,0])
def qform(a,M):return s.simplify((a.T*M*a)[0])
def normalized(a,M):return s.simplify(qform(a,M)/qform(a,W))
axes={}
for z in [s.Integer(1),I,s.Integer(-1)]:
    iner,C2=form((s.Integer(1),s.Integer(1),z))
    assert iner*trace==s.zeros(6,1)
    assert normalized(trace,C1)==R(1,2) and normalized(trace,C2)==-R(1,12)
    assert qform(gauge,iner)==R(97853,91113984)
    assert qform(gauge,C1)==4 and qform(gauge,C2)==-R(3463,4992)
    assert faces((1,1,z))*plus != s.zeros(9,1) if z!=1 else True
    assert faces((1,1,z))*cross != s.zeros(9,1) if z!=1 else True
    axes[str(z)]={name:{'C1':str(normalized(a,C1)),'C2':str(normalized(a,C2)),
        'I2':str(normalized(a,iner))} for name,a in [('plus',plus),('cross',cross),('pure_gauge_xz',gauge),('trace',trace)]}
assert axes['1']['plus']['I2']=='1/6'
assert axes['1']['cross']['I2']=='97853/182227968'
# Linearized ADM benchmark in symmetric coordinates. q arbitrary real integers.
for q in [(0,0,1),(1,2,3),(1,-1,0)]:
    q=s.Matrix(q);norm=(q.T*q)[0]
    A=q*q.T-norm*s.eye(3)
    assert A*q==s.zeros(3,1)
    # D_i coefficient of sym(q xi); A contraction uses Frobenius metric.
    D=s.Matrix([[q[i]*int(j==k)+q[j]*int(i==k) for k in range(3)] for i,j in metric_pairs])
    scalar=s.Matrix([[A[i,j] for i,j in metric_pairs]])*W
    assert scalar*D==s.zeros(1,3) and D.rank()==3 and scalar.rank()==1

# Periodic Freudenthal triangulation. Each tetrahedron is defined by a
# permutation of the three axes, hence six tetrahedra per cube. Length
# perturbations are assigned once per global edge. Dihedral derivatives
# are obtained from inverse Gram derivatives (no finite differences).
pairs=list(combinations(range(4),2))
U=s.Matrix([[-1,-1,-1],[1,0,0],[0,1,0],[0,0,1]])
def local(p):
    vs=[s.zeros(3,1)]
    for a in p:
        v=vs[-1].copy();v[a]+=1;vs.append(v)
    return vs
@lru_cache(None)
def dihedral_derivative(p):
    vs=local(p)
    G=s.Matrix.hstack(*vs[1:]).T*s.Matrix.hstack(*vs[1:])
    Gi=G.inv();A=U*Gi*U.T
    l=s.symbols('l0:6')
    lookup={pair:l[k] for k,pair in enumerate(pairs)}
    dG=s.Matrix(3,3,lambda i,j:(lookup[(0,i+1)]+lookup[(0,j+1)]-(0 if i==j else lookup[tuple(sorted((i+1,j+1))) ]))/2)
    dA=-U*Gi*dG*Gi*U.T
    dtheta=[]
    for edge in pairs:
        a,b=[v for v in range(4) if v not in edge]
        val=(dA[a,b]-A[a,b]*(dA[a,a]/A[a,a]+dA[b,b]/A[b,b])/2)/s.sqrt(A[a,a]*A[b,b]-A[a,b]**2)
        dtheta.append(s.expand(val))
    return vs,s.Matrix(dtheta).jacobian(l)
def tetra_test(n):
    assert n%4==0
    N=n**3;anchors=list(product(range(n),repeat=3))
    # qz=pi/2 cosine profile; average metric at edge endpoints.
    phase=(1,0,-1,0)
    def pval(v):return phase[int(v[2])%4]
    def ek(x,y):
        d=tuple(int(y[k]-x[k]) for k in range(3))
        assert d in dirs
        return tuple(int(x[k])%n for k in range(3)),d
    def delta(x,y,kind):
        d=y-x
        if kind=='vertex_displacement':
            # u=(cos(qz),0,0), exact first variation of embedded lengths.
            return 2*d[0]*(pval(y)-pval(x))
        if kind=='plus':v=d[0]**2-d[1]**2
        else:v=2*d[0]*d[1]
        return (pval(x)+pval(y))*v/2
    data={kind:defaultdict(lambda:s.Integer(0)) for kind in ['plus','cross','vertex_displacement']}
    lengths={kind:{} for kind in data}
    triangles=Counter();edges=set()
    for anchor in anchors:
        x=s.Matrix(anchor)
        for p in permutations(range(3)):
            vs,M=dihedral_derivative(p);vs=[v+x for v in vs]
            keys=[ek(vs[i],vs[j]) for i,j in pairs]
            edges.update(keys)
            for face in combinations(range(4),3):
                triangles[frozenset(tuple(int(v)%n for v in vs[i]) for i in face)]+=1
            for kind in data:
                dl=s.Matrix([delta(vs[i],vs[j],kind) for i,j in pairs])
                ddtheta=M*dl
                for key,dlv,angle in zip(keys,dl,ddtheta):
                    if key in lengths[kind]:assert lengths[kind][key]==dlv
                    lengths[kind][key]=dlv
                    data[kind][key]-=angle
    assert len(edges)==7*N and len(triangles)==12*N and set(triangles.values())=={2}
    results={}
    for kind,values in data.items():
        nonzero={k:s.simplify(v) for k,v in values.items() if s.simplify(v)!=0}
        # Regge S_R=sum l epsilon; Schlaefli implies second derivative
        # at flat is sum delta(l)*delta(epsilon). Test benchmark only.
        H=s.simplify(sum(lengths[kind][k]*v/(2*s.sqrt(sum(x*x for x in k[1]))) for k,v in nonzero.items()))
        if kind=='vertex_displacement':assert not nonzero and H==0
        else:assert nonzero and H<0
        examples=[{'edge_anchor':list(k[0]),'direction':list(k[1]),'deficit_derivative':str(v)} for k,v in sorted(nonzero.items())[:6]]
        results[kind]={'nonzero_hinges':len(nonzero),'examples':examples,'regge_second_derivative':str(H),'per_vertex':str(H/N)}
    return {'n':n,'vertices':N,'edges':len(edges),'triangles':len(triangles),'tetrahedra':6*N,
            'curvature':results}
# Exact symbolic cube-local Regge Hessian for arbitrary axial profiles;
# no assumption about the wavelength or a fitted stencil.
a,b,c,d=s.symbols('a b c d', real=True)
local_hessian=s.Integer(0)
for p in permutations(range(3)):
    vs,M=dihedral_derivative(p)
    dl=[]
    for i,j in pairs:
        v,w=vs[i],vs[j];edge=w-v
        fp=(a if v[2]==0 else b)+(a if w[2]==0 else b)
        fc=(c if v[2]==0 else d)+(c if w[2]==0 else d)
        dl.append(fp*(edge[0]**2-edge[1]**2)/2+fc*edge[0]*edge[1])
    dl=s.Matrix(dl);angles=M*dl
    for (i,j),l,theta in zip(pairs,dl,angles):
        edge=vs[j]-vs[i]
        local_hessian-=l*theta/(2*s.sqrt(edge.dot(edge)))
local_hessian=s.factor(local_hessian)
target=-((a-b)**2+(c-d)**2)/2
assert s.expand(local_hessian-target)==0,(local_hessian,target)
tetra=tetra_test(4)
out={'rank_grid':{str(k):v for k,v in rank_hist.items()},
     'face_rank_grid':{str(k):v for k,v in face_hist.items()},
     'displacement_rank_grid':{str(k):v for k,v in disp_hist.items()},
     'axial_normalized':axes,'contact_det':str(contact.det()),'tetrahedral_benchmark':tetra,'exact_axial_cube_Regge_Hessian':str(s.expand(local_hessian))}
print(json.dumps(out,indent=2))
