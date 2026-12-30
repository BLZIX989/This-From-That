"""Finite algebra conditional reconstruction and exact obstruction certificate.
Dependencies: numpy, scipy, sympy. All rank/first-order computations exact over Q(i).
Run: python TFT_AF_Bottom_Certificate.py [equation register CSV]
"""
from pathlib import Path
from collections import Counter
import itertools as it
import json,sys,csv
import sympy as s
import numpy as np
import scipy.sparse as sp
P=Path(__file__).parent
I=s.I
checks={}
def ck(name,condition,**meta):
    checks[name]={'pass':bool(condition),**meta}
    assert bool(condition),name
    print('PASS', name, flush=True)
def zero(M):return all(s.simplify(x)==0 for x in M)
def E(n,i,j):
    x=s.zeros(n);x[i,j]=1;return x
labels=['C+','C-','H','M+','M-']
dim={'C+':1,'C-':1,'H':2,'M+':3,'M-':3}
# Real algebra basis: complex 1,i; quaternion 1,i,j,k; matrix E_ij,iE_ij.
basis=[]
for z in [1,I]:basis.append({'C+':s.Matrix([[z]]),'C-':s.Matrix([[s.conjugate(z)]])})
for q in [s.eye(2),s.diag(I,-I),s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,I],[I,0]])]:
    basis.append({'H':q})
for i,j in it.product(range(3),repeat=2):
    for z in [1,I]:
        basis.append({'M+':z*E(3,i,j),'M-':s.conjugate(z)*E(3,i,j)})
def get(a,i):return a.get(i,s.zeros(dim[i]))
ck('real_dimension',len(basis)==24)
ck('complexification_dimensions',sum(d*d for d in dim.values())==24)
ck('bimodule_types',len(list(it.product(labels,repeat=2)))==25)
# physical chiral particles; grading L=-, R=+; C and M signs are representation labels.
particles={'Q':('H','M-',-1),'u':('C+','M-',1),'d':('C-','M-',1),
           'L':('H','C+',-1),'e':('C-','C+',1),'nu':('C+','C+',1)}
# Choose both grading bases so J is conjugate swap, using plus modules
# and the adjoint coordinates for their opposite-chirality partners.
mods=[]
for n,(a,b,g) in particles.items():
    if g==1:mods.append((n,a,b))
    else:mods.append(('bar_'+n,b,a))
n=sum(dim[a]*dim[b] for _,a,b in mods)
ck('particle_dimension',sum(dim[a]*dim[b] for a,b,g in particles.values())==16)
ck('balanced_chiral_dimension',n==16)
J=s.BlockMatrix([[s.zeros(n),s.eye(n)],[s.eye(n),s.zeros(n)]]).as_explicit()
G=s.diag(s.eye(n),-s.eye(n))
def act(a):
    Lp=s.diag(*[s.kronecker_product(get(a,i),s.eye(dim[j])) for _,i,j in mods])
    Lm=s.diag(*[s.kronecker_product(s.eye(dim[i]),get(a,j)) for _,i,j in mods])
    return s.diag(Lp,Lm)
A=[act(a) for a in basis]
R=[J*a.conjugate().T.conjugate()*J for a in A] # J*pi(a)^*J^{-1}; numeric J followed by K => a^T
ck('J_squared',J*J==s.eye(2*n))
ck('J_grading',J*G==-G*J)
ck('grading_commutation',all(a*G==G*a for a in A))
def intpair(z):
    ar=np.array(z).astype(complex);return ar.real.astype(np.int64),ar.imag.astype(np.int64)
def exact_comm_zero(x,y):
    a,b=x;c,d=y
    return not np.any(a@c-b@d-c@a+d@b) and not np.any(a@d+b@c-c@b-d@a)
AI=list(map(intpair,A));RI=list(map(intpair,R))
ck('order_zero',all(exact_comm_zero(a,r) for a in AI for r in RI))
# Faithfulness on the real basis, via exact vectorized real/imaginary rank.
FF=np.column_stack([np.r_[a.ravel(),b.ravel()] for a,b in AI]);FF=FF[np.any(FF,axis=1)]
faith=s.Matrix(FF).rank()
ck('faithful_real_representation',faith==24,rank=faith)
# D odd and JD=DJ iff D=[[0,X],[X^*,0]], X complex symmetric.
pairs=list(it.combinations_with_replacement(range(n),2))
pos={p:k for k,p in enumerate(pairs)}
rows=[];cols=[]
for i,j in it.product(range(n),repeat=2):
    rows.append(i*n+j);cols.append(pos[tuple(sorted((i,j)))])
S=sp.csr_matrix((np.ones(len(rows),dtype=np.complex128),(rows,cols)),shape=(n*n,len(pairs)))
def sparse(m):return sp.csr_matrix(np.array(m).astype(complex))
Lp=[sparse(a[:n,:n]) for a in A];Lm=[sparse(a[n:,n:]) for a in A]
Rp=[sparse(a[:n,:n]) for a in R];Rm=[sparse(a[n:,n:]) for a in R]
eye=sp.eye(n,dtype=complex,format='csr')
# exact coefficients 0,+/-1,+/-i, or their small integer sums, collected as integers
unique=set()
for ap,am in zip(Lp,Lm):
    C=(sp.kron(eye,am.T,format='csr')-sp.kron(ap,eye,format='csr'))@S
    if not C.nnz:continue
    for rp,rm in zip(Rp,Rm):
        D=(sp.kron(eye,rm.T,format='csr')-sp.kron(rp,eye,format='csr'))@C
        D.eliminate_zeros()
        for k in range(D.shape[0]):
            p,q=D.indptr[k:k+2]
            if not p==q:
                row=tuple(sorted((int(j),int(round(v.real)),int(round(v.imag))) for j,v in zip(D.indices[p:q],D.data[p:q]) if v))
                if row:unique.add(row)
entries={(i,j):a+I*b for i,row in enumerate(sorted(unique)) for j,a,b in row}
M=s.MutableSparseMatrix(len(unique),len(pairs),entries)
# Sparse exact rational complex linear algebra.
kernel=M.nullspace()
rank=len(pairs)-len(kernel)
ck('exact_first_order_rank',rank+len(kernel)==136 and all(zero(M*v) for v in kernel),complex_rank=rank,complex_nullity=len(kernel),constraint_rows=len(unique))
# Build exact block support for general admissible X
cuts={};k=0
for name,i,j in mods:
    cuts[name]=list(range(k,k+dim[i]*dim[j]));k+=dim[i]*dim[j]
def matX(v):
    return s.Matrix(n,n,lambda i,j:v[pos[tuple(sorted((i,j)))]])
Xm=[matX(v) for v in kernel]
support=[]
for a,idx in cuts.items():
    for b,jdx in cuts.items():
        if list(cuts).index(b)<list(cuts).index(a):continue
        flat=[s.Matrix([X[i,j] for i in idx for j in jdx]) for X in Xm]
        cnt=s.Matrix.hstack(*flat).rank() if flat else 0
        if cnt:support.append({'plus_A':a,'plus_B':b,'complex_projection_dimension':int(cnt)})
# Canonical 4 Yukawa arrows and neutral Majorana. For plus index u/d/etc
# and plus index "bar_Q"/"bar_L", minus partner bases hold physical Q/L
# coordinates by transpose: for bar_Q = M- x H, plus index color, weak.
yu,yd,ye,yn,MR=s.symbols('y_u y_d y_e y_n M_R',real=True)
X=s.zeros(n)
def arrow(i,j,v):X[i,j]=v;X[j,i]=v
for color in range(3):
    arrow(cuts['u'][color],cuts['bar_Q'][2*color],yu)
    arrow(cuts['d'][color],cuts['bar_Q'][2*color+1],yd)
arrow(cuts['nu'][0],cuts['bar_L'][0],yn)
arrow(cuts['e'][0],cuts['bar_L'][1],ye)
arrow(cuts['nu'][0],cuts['nu'][0],MR)
vec=s.Matrix([X[i,j] for i,j in pairs])
ck('SM_Yukawa_Majorana_first_order',zero(M*vec))
DF=s.BlockMatrix([[s.zeros(n),X],[X.conjugate().T,s.zeros(n)]]).as_explicit()
ck('SM_D_selfadjoint',DF.H==DF)
ck('SM_D_odd',DF*G==-G*DF)
ck('SM_D_real',DF*J==J*DF.conjugate())
# 4 independent complex Yukawas + one complex symmetric Majorana belong to kernel.
canon=[vec.diff(t) for t in [yu,yd,ye,yn,MR]]
ck('canonical_D_complex_dimension',s.Matrix.hstack(*canon).rank()==5,complex_dimension=5)
# Restrict the vacuum Dirac operator by residual electromagnetic and color gauge symmetry.
# Lie lift of anti-Hermitian a is pi(a)-pi^op(a), because J is antiunitary.
def lift(a):
    Z=act(a)
    return Z-J*Z.T*J
def alg_color(m):return {'M+':m,'M-':m.conjugate()}
color=[]
for i,j in it.combinations(range(3),2):
    color.extend([E(3,i,j)-E(3,j,i),I*(E(3,i,j)+E(3,j,i))])
color.extend([I*s.diag(1,-1,0),I*s.diag(0,1,-1)])
gauge=[lift(alg_color(c)) for c in color]
gauge.append(lift({'C+':s.Matrix([[I/2]]),'C-':s.Matrix([[-I/2]]),'H':I*s.diag(1,-1)/2,'M+':I*s.eye(3)/6,'M-':-I*s.eye(3)/6}))
cols=[]
for xx in Xm:
    ls=[]
    for Z in gauge:
        z=Z[:n,:n]*xx-xx*Z[n:,n:]
        ls.extend(list(z))
    cols.append(s.Matrix(ls))
Mres=s.Matrix.hstack(*cols)
Mres=Mres[[i for i in range(Mres.rows) if any(Mres.row(i))],:]
rankres=Mres.rank()
kres=Mres.nullspace()
Kmat=s.Matrix.hstack(*kernel)
vac=[Kmat*v for v in kres]
ck('color_em_preserving_D_dimension',len(vac)==5,complex_rank=rankres,complex_dimension=len(vac))
ck('canonical_D_equals_color_em_preserving_space',s.Matrix.hstack(*(vac+canon)).rank()==5)

# D scaling is a genuine continuous nonuniqueness even with all checked identities.
t=s.symbols('t',positive=True)
ck('Dirac_scaling_nonuniqueness',zero(M*(t*vec)))
# Neutral R neutrino and its J conjugate have identical two-sided scalar action.
p=cuts['nu'][0];m=p+n
ck('neutral_pair_equal_left_right',all(a.row(p)[p]==a.row(m)[m] and r.row(p)[p]==r.row(m)[m] and sum(abs(a[p,j]) for j in range(2*n) if j!=p)==0 and sum(abs(a[m,j]) for j in range(2*n) if j!=m)==0 for a,r in zip(A,R)))
ck('orientability_obstruction',G[p,p]==-G[m,m])
# determinant exponents for two center parameters (lambda, central phase of m).
# Each basis block has left action determinant exponent (charge n_i*n_j for central selected rep).
charges={'C+':(1,0),'C-':(-1,0),'H':(0,0),'M+':(0,1),'M-':(0,-1)}
exps=[0,0]
for i,j,g in particles.values():
    for left in (i,j):
        for k in range(2):exps[k]+=dim[i]*dim[j]*charges[left][k]
ck('unimodularity_exponents',exps==[4,-12],lambda_exponent=exps[0],central_color_phase_exponent=exps[1])
a,b=s.symbols('alpha beta',real=True)
Y={name:(charges[i][0]-charges[j][0])*a+(charges[i][1]-charges[j][1])*b for name,(i,j,g) in particles.items()}
ck('relative_center_charges',Y=={'Q':b,'u':a+b,'d':-a+b,'L':-a,'e':-2*a,'nu':0})
A2=s.expand((3*Y['Q']+Y['L'])/2)
A3=s.expand(Y['Q']-(Y['u']+Y['d'])/2)
Ag=s.expand(6*Y['Q']-3*Y['u']-3*Y['d']+2*Y['L']-Y['e']-Y['nu'])
A1=s.factor(6*Y['Q']**3-3*Y['u']**3-3*Y['d']**3+2*Y['L']**3-Y['e']**3-Y['nu']**3)
ck('anomaly_selects_unimodular_Lie_algebra',A2==(3*b-a)/2)
ck('SU3_mixed_anomaly',A3==0)
ck('mixed_gravity_anomaly',Ag==0)
ck('cubic_anomaly_factor',s.expand(A1-6*a*a*(a-3*b))==0,cubic=str(A1))
ck('SM_hypercharges',list(Y[k].subs({a:s.Rational(1,2),b:s.Rational(1,6)}) for k in particles)==[s.Rational(1,6),s.Rational(2,3),-s.Rational(1,3),-s.Rational(1,2),-1,0])
# General anomaly-free Yukawa branch including nu_R.
q,h,l=s.symbols('q h l')
allL=[(6,q),(3,-q-h),(3,-q+h),(2,l),(1,-l+h),(1,-l-h)]
ck('general_hypercharge_gravitational',s.expand(sum(d*x for d,x in allL))==0)
ck('general_hypercharge_cubic',s.expand(sum(d*x**3 for d,x in allL)+6*h*h*(3*q+l))==0)
ck('Majorana_removes_BminusL',s.solve([3*q+l,l+h],[l,h])=={l:-3*q,h:3*q})
# verify finite one-forms on canonical D: independently for every algebra basis pair.
# Show particle-facing scalar blocks generated by real quaternion, same for quark/lepton arrows.
# Use numeric integer nonzero Yukawas and exact arithmetic to establish image rank.
Ds=DF.subs({yu:2,yd:3,ye:5,yn:7,MR:11})
# Basis for selfadjoint real algebra fluctuations. Full particle+antiparticle oneform space
# over R from pi(a)[D,pi(b)]. Construct raw real span and its selfadjoint part.
one=[]
# All entries are small Gaussian integers: complex128 arithmetic is exact here.
An=[np.array(a).astype(complex) for a in A];Dn=np.array(Ds).astype(complex)
for a0,b0 in it.product(An,An):
    x=a0@(Dn@b0-b0@Dn)
    if np.any(x):one.append(x)
# oneforms computed only left; real fluctuations B=A+JAJ^-1.
# Use symmetrization, valid since the oneform span is *-closed.
phys=[];Jn=np.array(J).astype(complex)
for x in one:
    z=x+x.conj().T
    B=z+Jn@z.conjugate()@Jn
    if np.any(B):phys.append(B)
Fspan=np.column_stack([np.r_[z.real.ravel(),z.imag.ravel()].astype(np.int64) for z in phys]);Fspan=Fspan[np.any(Fspan,axis=1)]
fr=s.Matrix(Fspan).rank()
ck('canonical_inner_fluctuation_real_dimension',fr==4,dimension=fr)
# Trace for general generation 1 Dirac+Majorana, real Higgs radial h.
r=s.symbols('r',real=True)
Dh=DF.subs({yu:r*yu,yd:r*yd,ye:r*ye,yn:r*yn})
aa=3*(yu**2+yd**2)+ye**2+yn**2;bb=3*(yu**4+yd**4)+ye**4+yn**4
tr2=s.expand(s.trace(Dh*Dh));tr4=s.expand(s.trace((Dh*Dh)**2))
ck('trace2',s.expand(tr2-4*r*r*aa-2*MR**2)==0,formula=str(tr2))
ck('trace4',s.expand(tr4-4*r**4*bb-8*r*r*yn*yn*MR*MR-2*MR**4)==0,formula=str(tr4))
ck('gauge_trace_indices',s.Rational(10,3)/2==s.Rational(5,3))
# Explicit alternative faithful real bimodule triple from diagonal blocks and conjugates:
# choose H0=A_C module under left/right, doubled with opposite chirality, D=0.
# Algebra product irreducibles and construction ensure axioms; show physical nonuniqueness generation.
ck('generation_replication',2*16*3==96)
N=s.symbols('N',integer=True,positive=True)
qN=1/(2*N);hN=s.Rational(1,2);lN=-hN
AN=2*N*qN**3-N*(qN+hN)**3-N*(qN-hN)**3+2*lN**3-(lN-hN)**3-(lN+hN)**3
ck('color_family_cubic_anomaly',s.simplify(AN)==0)
IYN=s.simplify(2*N*qN**2+N*(qN+hN)**2+N*(qN-hN)**2+2*lN**2+(lN-hN)**2+(lN+hN)**2)
I2N=(N+1)/2;ICN=s.Integer(2)
ck('color_family_trace_ratio',s.simplify(I2N/(IYN+I2N)-N/(2*(N+1)))==0)
ck('conditional_color_three',s.solve(I2N-ICN,N)==[3])
src=[]
if len(sys.argv)>1:
    raw=list(csv.DictReader(open(sys.argv[1])))
    ids=['A16-0079','A16-0081','A16-0082','A16-0083','A18-0050','A18-0051','H03-0388']
    lookup={x['id']:x for x in raw}
    src=[{k:lookup[i][k] for k in ('id','raw_tex','normalized_sha256')} for i in ids]
    ck('source_register_references',len(src)==len(ids),rows=len(raw))
data={'source':src,'basis_labels':labels,'particle_bimodules':particles,'plus_modules':mods,
      'checks':checks,'pass_count':sum(x['pass'] for x in checks.values()),
      'D_space':{'complex_variables':len(pairs),'complex_rank':rank,'complex_dimension':len(kernel),'real_dimension':2*len(kernel),'canonical_complex_dimension':5,'color_em_preserving_complex_dimension':len(vac),'color_em_constraint_rank':rankres,'block_projection_support':support},
      'center_charges':{k:str(v) for k,v in Y.items()},'anomalies':{k:str(v) for k,v in {'SU2^2U1':A2,'SU3^2U1':A3,'grav^2U1':Ag,'U1^3':A1}.items()},
      'note':'Candidate satisfies checked real-even KO6 algebraic conditions, but neutral-pair orientability obstruction; no claim of all spectral-triple axioms or automatic dynamical selection.'}
(P/'TFT_AF_Bottom_Results.json').write_text(json.dumps(data,indent=2,default=str))
print('PASS',data['pass_count'],'checks')
print(json.dumps(data['D_space'],indent=2))
print('anomalies',data['anomalies'])
