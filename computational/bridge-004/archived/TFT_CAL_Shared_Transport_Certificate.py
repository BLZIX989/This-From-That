"""Independent exact and numerical checks for the CAL shared-response theorem.
Run from this directory with python TFT_CAL_Shared_Transport_Certificate.py.
The archived finite-algebra certificate is rerun, then its exact data are reused.
The numerical checks are diagnostics, not a proof of continuum field theory.
"""
from pathlib import Path
import runpy, json, itertools
import sympy as s
import numpy as np
from scipy.special import logsumexp
from fractions import Fraction as F

P=Path(__file__).resolve().parent
R=s.Rational
# Archive computes exact complex first-order nullspace and canonical gauge constraints.
a=runpy.run_path(str(P/'TFT_AF_Bottom_Certificate.py'),run_name='__main__')
mods, cuts, Xm, n = a['mods'],a['cuts'],a['Xm'],a['n']
checks={}
def ck(name,test,**meta):
    assert bool(test),name
    checks[name]={'pass':True,**meta}
    print('NEW PASS',name,meta,flush=True)
def Z(A): return all(s.simplify(x)==0 for x in A)
ck('16_complex_dimensions',len(Xm)==16)
W=cuts['bar_Q']+cuts['bar_L']
Ridx=cuts['u']+cuts['d']+cuts['e']+cuts['nu']
ck('8_plus_8_partition',len(W)==len(Ridx)==8)
ck('zero_WW_block',all(Z(X.extract(W,W)) for X in Xm))
Bflat=[s.Matrix(list(X.extract(W,Ridx))) for X in Xm]
Cflat=[s.Matrix(list(X.extract(Ridx,Ridx))) for X in Xm]
ck('B_C_projection_dimensions',s.Matrix.hstack(*Bflat).rank()==8 and s.Matrix.hstack(*Cflat).rank()==8)
# Right lifted hypercharge generator: in archived convention, take H=0.
I=s.I
Y=a['lift']({'C+':s.Matrix([[I/2]]),'C-':s.Matrix([[-I/2]]),
             'H':s.zeros(2),'M+':I*s.eye(3)/6,'M-':-I*s.eye(3)/6})[:n,:n]/I
YR=Y.extract(Ridx,Ridx)
ck('right_hypercharges',YR==s.diag(*([R(2,3)]*3+[R(-1,3)]*3+[-1,0])))
Cmat=s.Matrix.hstack(*[s.Matrix(list(YR*C+C*YR.T)) for C in (X.extract(Ridx,Ridx) for X in Xm)])
ck('charged_C_rank_seven',Cmat.rank()==7)
# Recover the nonzero C block charge channels exactly.
channels={}
for u,v in itertools.combinations_with_replacement(['u','d','e','nu'],2):
    block=[s.Matrix(list(X.extract(cuts[u],cuts[v]))) for X in Xm]
    k=s.Matrix.hstack(*block).rank()
    if k:
        q=Y[cuts[u][0],cuts[u][0]]+Y[cuts[v][0],cuts[v][0]]
        channels[u+'-'+v]=[int(k),str(q)]
ck('C_channels',channels=={'u-e':[3,'-1/3'],'u-nu':[3,'2/3'],'e-nu':[1,'-1'],'nu-nu':[1,'0']},channels=channels)
# Exact Gaussian completion for each real component; extends by orthonormal decomposition.
kq,kl,m,p,q=s.symbols('kq kl m p q', real=True)
t=kq+kl
ck('Gaussian_completion',s.cancel(kq*(m-p)**2/2+kl*(m-q)**2/2 -
   t*(m-(kq*p+kl*q)/t)**2/2-kq*kl*(p-q)**2/(2*t))==0)
# Complex two-column Lagrange identity and projector discrepancy.
ar,ai,br,bi,cr,ci,dr,di=s.symbols('ar ai br bi cr ci dr di', real=True)
u=s.Matrix([ar+I*ai,br+I*bi]);v=s.Matrix([cr+I*ci,dr+I*di])
ru,rv=s.symbols('ru rv',positive=True)
pu=u*u.H/ru;pv=v*v.H/rv
A=(u.H*u)[0];B=(v.H*v)[0]
eps=s.Matrix([[0,1],[-1,0]]);Iuv=s.expand((u.T*eps*v)[0]*s.conjugate((u.T*eps*v)[0]))
ck('Lagrange_complex',s.expand(A*B-(u.H*v)[0]*(v.H*u)[0]-Iuv)==0)
ck('projector_discrepancy',s.simplify(s.trace((pu-pv)**2)-(A/ru-B/rv)**2-2*Iuv/(ru*rv))==0)
j=s.trace(kq*pu+kl*pv);J=kq*pu+kl*pv
ck('anisotropy_square',s.simplify(j*j-4*J.det()-((kq*A/ru+kl*B/rv)**2-4*kq*kl*Iuv/(ru*rv)))==0)
# Verify full first-order subspace reduction if homogeneous pair is aligned and gauge fixed.
# In chosen weak frame, individual Yukawa arrow supports and neutral m have dimension five.
qg=a['gauge']; canon=a['canon']; Kmat=a['Kmat']
ck('aligned_canonical_subspace',len(canon)==5 and s.Matrix.hstack(*canon).rank()==5 and
   all(Z(a['Mres']*v) for v in a['kres']))
# Rational 3-site ring, adjoint action of SU(2) rotations (real coefficients).
# Orthonormal Pauli coordinates. N=sigma3/2; use doubled norm conventions:
# <N,K^-1 N>=1/2 e_z^T K^-1 e_z for constant site vector e_z.
Q=s.Matrix([[0,-1,0],[1,0,0],[0,0,1]])
T=s.Matrix([[1,0,0],[0,0,-1],[0,1,0]])
edges=[(0,1),(1,2),(2,0)]
Kq=R(2,7);Kl=R(3,11);tau=Kq+Kl;w=R(1,13)
d=3;Vs=R(3);z=s.Matrix([0,0,1]*3);Lambda=4*w # max weighted degree=2w; bound 2*degree
exact=[]
for rotations in itertools.product([s.eye(3),Q,T],repeat=3):
    L=s.zeros(9)
    for (x,y),O in zip(edges,rotations):
        E=s.zeros(3,9);E[:,3*x:3*x+3]=s.eye(3);E[:,3*y:3*y+3]=-O
        L+=w*E.T*E
    K=tau*s.eye(9)+L
    r=(z.T*K.inv()*z)[0]/2
    assert Vs/(2*(tau+Lambda))<=r<=Vs/(2*tau)
    exact.append(r)
ck('27_exact_noncommuting_transport_inverse_bounds',len(exact)==27,minimum=str(min(exact)),maximum=str(max(exact)),
   lower=str(Vs/(2*(tau+Lambda))),upper=str(Vs/(2*tau)))
# Floating-point diagnostic using noncommuting rotations sampled from SU(2),
# one interacting triangle plaquette term and the *same* transport Gaussian.
rng=np.random.default_rng(20261229)
def quatmult(a,b):
    w,x,y,z=a;t,i,j,k=b
    return np.array([w*t-x*i-y*j-z*k,w*i+x*t+y*k-z*j,w*j-x*k+y*t+z*i,w*k+x*j-y*i+z*t])
def rot(q):
    w,x,y,z=q
    return np.array([[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],
                     [2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],
                     [2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]])
nn=2048;beta=1.7
kq0=float(Kq);kl0=float(Kl);ta=float(tau);w0=float(w)
epsvec=np.array([0.,0.,1.]*3)
vals=[];logs=[]
for i in range(nn):
    qs=rng.normal(size=(3,4));qs/=np.linalg.norm(qs,axis=1)[:,None]
    L=np.zeros((9,9))
    for (x,y),qv in zip(edges,qs):
        E=np.zeros((3,9));E[:,3*x:3*x+3]=np.eye(3);E[:,3*y:3*y+3]=-rot(qv)
        L+=w0*E.T@E
    H=ta*np.eye(9)+L
    r=.5*epsvec@np.linalg.solve(H,epsvec)
    W=quatmult(quatmult(qs[0],qs[1]),qs[2])
    vals.append(r);logs.append(beta*W[0]-.5*np.linalg.slogdet(H)[1])
vals=np.array(vals);logs=np.array(logs)
ck('samplewise_inverse_bounds',np.all(vals>=float(Vs/(2*(tau+Lambda)))-1e-13) and
   np.all(vals<=float(Vs/(2*tau))+1e-13),samples=nn)
I0=.37
def logZ(x): return logsumexp(logs+.5*(ta*ta-4*kq0*kl0*x)*vals)
Lw=logs+.5*(ta*ta-4*kq0*kl0*I0)*vals
p=np.exp(Lw-logsumexp(Lw))
slope=2*kq0*kl0*np.dot(p,vals)
var=np.dot(p,(vals-np.dot(p,vals))**2)
h=1e-5;fd=-(logZ(I0+h)-logZ(I0-h))/(2*h)
ck('sampled_connected_response',abs(fd-slope)<3e-10,analytic=slope,centered_difference=fd,abs_error=abs(fd-slope),
    concavity_second=-4*(kq0*kl0)**2*var)
# Explicit illustrative coefficient, assuming same I normalization as earlier doublet benchmark.
G=R(13,20)**2*R(9,25)**2; r1=R(3,8);r2=R(1,8);k=R(1,50000);Lmax=2*k
cmin=k*k/(G*r1*r2*(2*k+Lmax));cmax=k*k/(G*r1*r2*2*k)
ck('illustrative_matching_bound',cmin>R(1258,1000000),lower=str(cmin),upper=str(cmax),
   lower_decimal=float(cmin),upper_decimal=float(cmax))
print('ALL NEW CHECKS PASSED:',len(checks))
(P/'TFT_CAL_Shared_Transport_Results.json').write_text(json.dumps({'scope':'Exact algebra plus finite diagnostic; no continuum physics claim','archive_checks':a['checks'].__len__(),'new_checks':checks},indent=2)+'\n')
