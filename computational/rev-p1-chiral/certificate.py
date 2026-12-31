"""Exact Clifford, geometric spin lift and Grassmann canonical controls."""
import argparse,json,itertools
from pathlib import Path
import sympy as s
I=s.I; eye=s.eye(2); z2=s.zeros(2); e4=s.eye(4); z4=s.zeros(4)
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
block=lambda a,b,c,d:a.row_join(b).col_join(c.row_join(d))
gamma=[block(z2,eye,eye,z2)]+[block(z2,p,-p,z2) for p in pauli]
eta=s.diag(-1,1,1,1); chir=I*gamma[0]*gamma[1]*gamma[2]*gamma[3]
PL=(e4-chir)/2; PR=(e4+chir)/2
checks={}
def same(n,a,b):
 v=s.simplify(s.expand(a-b))
 if v!=0:raise AssertionError(f'{n}: {v}')
 checks[n]='0'
def mat(n,a,b):
 v=(a-b).applyfunc(s.simplify)
 if v!=s.zeros(*v.shape):raise AssertionError(f'{n}: {v}')
 checks[n]='zero_matrix'
def nz(n,v):
 v=s.simplify(v);assert v!=0,n;checks[n]=str(v)
comm=lambda a,b:a*b-b*a
for a,b in itertools.product(range(4),repeat=2):
 mat(f'clifford_{a}{b}',gamma[a]*gamma[b]+gamma[b]*gamma[a],-2*eta[a,b]*e4)
mat('chirality_square',chir*chir,e4)
mat('left_projector',PL*PL,PL);mat('right_projector',PR*PR,PR)
mat('orthogonality',PL*PR,z4);mat('completeness',PL+PR,e4)
same('left_rank',PL.rank(),2);same('right_rank',PR.rank(),2)
for a in range(4):
 mat(f'gamma_flip_{a}',gamma[a]*PL,PR*gamma[a])
for a,b in itertools.combinations(range(4),2):
 S=-comm(gamma[a],gamma[b])/4
 mat(f'Lorentz_preserves_chirality_{a}{b}',comm(S,chir),z4)
 for c in range(4):
  mat(f'spin_lift_{a}{b}{c}',comm(S,gamma[c]),eta[b,c]*gamma[a]-eta[a,c]*gamma[b])
# Independent representation bracket: Lorentz bivectors as vector matrices
# and as spin matrices, including boosts.
pairs=list(itertools.combinations(range(4),2))
L=lambda a,b:s.Matrix(4,4,lambda i,j: (int(i==a)*eta[b,j]-int(i==b)*eta[a,j]))
S=lambda a,b:-comm(gamma[a],gamma[b])/4
for a,b in pairs:
 for c,d0 in pairs:
  coeff=comm(L(a,b),L(c,d0))
  # coefficient along L(i,j) read from off-diagonal vector matrix
  target=sum((coeff[i,j]/eta[j,j]*S(i,j) for i,j in pairs),z4)
  mat(f'Lorentz_rep_bracket_{a}{b}_{c}{d0}',comm(S(a,b),S(c,d0)),target)
# Totally antisymmetric spin current vertex.
J=lambda a,b,c:gamma[a]*comm(gamma[b],gamma[c])+comm(gamma[b],gamma[c])*gamma[a]
for a,b,c in itertools.product(range(4),repeat=3):
 mat(f'spin_current_antisym_{a}{b}{c}',J(a,b,c),-J(b,a,c))
nz('nonvanishing_spin_current',J(0,1,2)[0,2])
# Independent curved tetrad chart: e^a_mu = diag(1+x,1,1+x^2,1).
t,x,y,z=s.symbols('t x y z',real=True); coords=(t,x,y,z); d=range(4)
e=s.diag(1+x,1,1+x*x,1); ei=e.inv(); g=e.T*eta*e; gi=g.inv()
G=[[[s.simplify(sum(gi[r,k]*(g[k,j].diff(coords[i])+g[k,i].diff(coords[j])-g[i,j].diff(coords[k]))/2 for k in d)) for j in d] for i in d] for r in d]
W=[]
for mu in d:
 # omega^a_b = e^a_nu (partial_mu e_b^nu + Gamma^nu_mu,rho e_b^rho)
 M=s.Matrix(4,4,lambda a,b:s.simplify(sum(e[a,r]*(ei[r,b].diff(coords[mu])+sum(G[r][mu][k]*ei[k,b] for k in d)) for r in d)))
 mat(f'lorentz_connection_{mu}',eta*M+M.T*eta,z4)
 W.append(M)
Omega=[sum((-(eta*W[mu])[a,b]*gamma[a]*gamma[b]/4 for a in d for b in d),z4).applyfunc(s.simplify) for mu in d]
Gamma=[sum((ei[nu,a]*gamma[a] for a in d),z4) for nu in d]
for mu,nu in itertools.product(d,repeat=2):
 mat(f'curved_clifford_compatibility_{mu}{nu}',Gamma[nu].diff(coords[mu])+sum((G[nu][mu][k]*Gamma[k] for k in d),z4)+comm(Omega[mu],Gamma[nu]),z4)
for mu,nu in itertools.combinations(d,2):
 R=(W[nu].diff(coords[mu])-W[mu].diff(coords[nu])+comm(W[mu],W[nu])).applyfunc(s.simplify)
 mat(f'spin_curvature_{mu}{nu}',Omega[nu].diff(coords[mu])-Omega[mu].diff(coords[nu])+comm(Omega[mu],Omega[nu]),sum((-(eta*R)[a,b]*gamma[a]*gamma[b]/4 for a in d for b in d),z4))
nz('nonzero_chart_curvature',(W[2].diff(x)+comm(W[1],W[2]))[1,2])
# Tetrad local Lorentz variation and metric stress sign witness.
hp=e.subs(x,s.Rational(1,2)); theta=L(0,1)+2*L(2,3)
v=theta*hp
mat('metric_frame_rotation_kernel',v.T*eta*hp+hp.T*eta*v,z4)
k=s.Matrix([[2,1,0,0],[1,3,1,0],[0,1,2,1],[0,0,1,4]])
dv=(hp.T*eta).inv()*k/2
mat('symmetric_metric_lift',dv.T*eta*hp+hp.T*eta*dv,k)
same('tetrad_volume_derivative',s.diff((hp+t*dv).det(),t).subs(t,0),hp.det()*s.trace(hp.inv()*dv))
# Positive-frequency flat rest mode u with gamma^0 u=u.
u=s.Matrix([1,0,1,0]); m=s.Symbol('m',positive=True); bar=u.conjugate().T*gamma[0]
mat('rest_Dirac_equation',m*(gamma[0]-e4)*u,s.zeros(4,1))
same('rest_mode_positive_T00',(-I/2*(bar*gamma[0]*(I*m*u)-(-I*m*bar)*gamma[0]*u))[0],m*(u.conjugate().T*u)[0])
# Weyl principal symbol; left/right cones coincide, chirality not identified.
p0,p1,p2,p3=s.symbols('p0 p1 p2 p3',real=True)
for sign in [-1,1]:
 P=p0*eye+sign*sum((p*sig for p,sig in zip((p1,p2,p3),pauli)),z2)
 same(f'Weyl_principal_{sign}',P.det(),p0*p0-p1*p1-p2*p2-p3*p3)
# Independent Grassmann algebra: sparse exterior polynomials and left derivatives.
def clean(a):return {k:s.simplify(v) for k,v in a.items() if s.simplify(v)!=0}
def add(*xs):
 out={}
 for a in xs:
  for k,v in a.items():out[k]=out.get(k,0)+v
 return clean(out)
def scale(c,a):return clean({k:c*v for k,v in a.items()})
def mul(a,b):
 out={}
 for u,c in a.items():
  for v,d in b.items():
   if set(u)&set(v):continue
   k=tuple(sorted(u+v));sg=(-1)**sum(i>j for i in u for j in v)
   out[k]=out.get(k,0)+sg*c*d
 return clean(out)
def der(a,i):return clean({tuple(j for j in k if j!=i):(-1)**k.index(i)*v for k,v in a.items() if i in k})
def var(i):return {(i,):s.S.One}
def eq(n,a,b):
 assert clean(add(a,scale(-1,b)))=={},(n,a,b)
 checks[n]='zero_exterior'
# Odd coordinates chi_0,chi_1,bar_0,bar_1 and their velocities 4..7.
q=[var(i) for i in range(8)]
for i in range(8):
 eq(f'odd_square_{i}',mul(q[i],q[i]),{})
 for j in range(i+1,8):eq(f'odd_anticomm_{i}{j}',add(mul(q[i],q[j]),mul(q[j],q[i])),{})
L=scale(I/2,add(*(add(mul(q[i+2],q[i+4]),scale(-1,mul(q[i+6],q[i]))) for i in range(2))))
# Coefficient-left, velocity-right extraction: for even quadratic L, right derivative=-left derivative.
for i in range(2):
 eq(f'fermionic_primary_chi_{i}',scale(-1,der(L,i+4)),scale(I/2,q[i+2]))
 eq(f'fermionic_primary_bar_{i}',scale(-1,der(L,i+6)),scale(I/2,q[i]))
C=block(z2,-I*eye,-I*eye,z2); Cinv=block(z2,I*eye,I*eye,z2)
mat('second_class_inverse',C*Cinv,e4);mat('second_class_reverse_inverse',Cinv*C,e4)
same('second_class_determinant',C.det(),1)
# Reduced odd bracket is symmetric -i between chi and bar; derive by Dirac matrix subtraction.
mat('reduced_graded_bracket',-Cinv,block(z2,-I*eye,-I*eye,z2))
def qcharge(T):
 return scale(I,add(*(scale(T[i,j],mul(q[i+2],q[j])) for i in range(2) for j in range(2))))
def flow(H,i):return scale(-I,der(H,(i+2)%4))
def even_pb(F,H):return add(*(mul(flow(H,i),der(F,i)) for i in range(4)))
Ts=[-I*p/2 for p in pauli]
for a,T in enumerate(Ts):
 Q=qcharge(T)
 for i in range(2):
  eq(f'gauge_chi_{a}{i}',flow(Q,i),add(*(scale(T[i,j],q[j]) for j in range(2))))
  eq(f'gauge_bar_{a}{i}',flow(Q,i+2),add(*(scale(-T[j,i],q[j+2]) for j in range(2))))
for a,b in itertools.product(range(3),repeat=2):
 eq(f'fermion_charge_bracket_{a}{b}',even_pb(qcharge(Ts[a]),qcharge(Ts[b])),qcharge(comm(Ts[a],Ts[b])))
nz('nonzero_charge_bracket_coefficient',even_pb(qcharge(Ts[0]),qcharge(Ts[1]))[(0,2)])
# Half-density rescaling cancellation with explicit odd velocity ordering.
r,rd=s.symbols('r rd',real=True)
left=add(*(add(mul(scale(r,q[i+2]),add(scale(rd,q[i]),scale(r,q[i+4]))),
    scale(-1,mul(add(scale(rd,q[i+2]),scale(r,q[i+6])),scale(r,q[i])))) for i in range(2)))
right=scale(r*r,add(*(add(mul(q[i+2],q[i+4]),scale(-1,mul(q[i+6],q[i]))) for i in range(2))))
eq('half_density_symplectic_cancellation',left,right)
# Separate spin and internal factors for a four-component chiral multiplet.
def charge4(T):return scale(I,add(*(scale(T[i,j],mul(var(i+4),var(j))) for i in range(4) for j in range(4))))
def flow4(H,i):return scale(-I,der(H,(i+4)%8))
def pb4(F,H):return add(*(mul(flow4(H,i),der(F,i)) for i in range(8)))
rots=[s.kronecker_product(T,eye) for T in Ts]; gauges=[s.kronecker_product(eye,T) for T in Ts]
for a,b in itertools.product(range(3),repeat=2):
 eq(f'independent_spin_gauge_bracket_{a}{b}',pb4(charge4(rots[a]),charge4(gauges[b])),{})
 eq(f'spin_rotation_charge_bracket_{a}{b}',pb4(charge4(rots[a]),charge4(rots[b])),charge4(comm(rots[a],rots[b])))
# Direct triad cotangent rotation witness, independent of odd variables.
triad=s.Matrix([[1,1,0],[0,2,1],[0,0,1]]); momentum=s.Matrix([[2,0,1],[1,1,0],[3,2,1]])
theta=s.Matrix([[0,-1,0],[1,0,0],[0,0,0]]); zeta=s.Matrix([[0,0,1],[0,0,0],[-1,0,0]])
pair=lambda M,N:sum(M[i,j]*N[i,j] for i in range(3) for j in range(3))
lhs=pair(theta.T*momentum,zeta*triad)-pair(theta*triad,zeta.T*momentum)
rhs=pair(momentum,comm(theta,zeta)*triad)
same('triad_cotangent_moment_map',lhs,rhs);nz('triad_rotation_bracket_witness',rhs)
result={'schema' :'tft-rev-p1-chiral-v1','sympy':s.__version__,'scope':'exact matrix/curved-chart/exterior-polynomial witnesses; full functional graded reduction analytical and open','passed':len(checks),'checks':checks}
p=argparse.ArgumentParser();p.add_argument('--check',type=Path);a=p.parse_args()
if a.check:assert json.loads(a.check.read_text())==result
print(json.dumps(result,indent=2,sort_keys=True))
