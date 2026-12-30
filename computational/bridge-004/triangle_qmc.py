"""Independent numerical integration on original nine-dimensional SU(2)^3 ring.
Scrambled Sobol samples in 12 normal coordinates projected onto 3 unit quaternions.
Center and simultaneous axis-flip antithetic pairing is analytic (cosh/tanh weights).
Only the h=0 equal-weight specialization has rigorous interval certification.
"""
from pathlib import Path
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
import json
def quatprod(a,b):
    w=a[:,0];t=b[:,0];x=a[:,1:];y=b[:,1:]
    return np.column_stack((w*t-np.sum(x*y,axis=1),w[:,None]*y+t[:,None]*x+np.cross(x,y)))
def rot(q):
    w,x,y,z=q.T
    return np.stack((1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),
                     2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),
                     2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)),axis=-1).reshape(-1,3,3)
kq=2/7;kl=3/11;tau=kq+kl;w=1/13;beta=1.7
G=(.65*.36)**2;r1=3/8;r2=1/8;scale=G*r1*r2
g=kq*kl
def draw(seed,power):
    Q=qmc.Sobol(12,scramble=True,seed=seed).random_base2(power)
    q=ndtri(Q).reshape(-1,3,4)
    q/=np.linalg.norm(q,axis=-1,keepdims=True)
    vec=np.tile([0.,0.,1.],3)
    rr=[];bb=[];uu=[];zz=[]
    for qs in np.array_split(q,max(1,len(q)//4096)):
        H=np.broadcast_to((tau+2*w)*np.eye(9),(len(qs),9,9)).copy()
        for i,(a,b) in enumerate(((0,1),(1,2),(2,0))):
            R=rot(qs[:,i]);H[:,3*a:3*a+3,3*b:3*b+3]=-w*R
            H[:,3*b:3*b+3,3*a:3*a+3]=-w*R.transpose(0,2,1)
        r=.5*np.linalg.solve(H,np.broadcast_to(vec,(len(qs),9))[...,None])[...,0]@vec
        assert np.all(r>=3/(2*(tau+4*w))-1e-12) and np.all(r<=3/(2*tau)+1e-12)
        hol=quatprod(quatprod(qs[:,0],qs[:,1]),qs[:,2])
        rr.extend(r);bb.extend(-.5*np.linalg.slogdet(H)[1]);uu.extend(hol[:,0]);zz.extend(hol[:,3])
    return np.array(rr),np.array(bb),np.array(uu),np.array(zz)
def evaluate(data,s,offset=0.0,equal=False):
    R,logdet,u,z=data;kprod=(tau/2)**2 if equal else g
    h2=tau*tau-4*kprod*s
    base=logdet+.5*h2*R
    def avg(theta):
        m=base+np.log(np.cosh(beta*np.cos(theta/2)*u))+np.log(np.cosh(beta*np.sin(theta/2)*z))
        p=np.exp(m-m.max());p/=p.sum()
        return np.dot(p,R)
    raw=base+np.log(np.cosh(beta*u));p=np.exp(raw-raw.max());p/=p.sum()
    mR=p@R;var=p@((R-mR)**2)
    mU=u*np.tanh(beta*u)
    U=p@mU;Z2=p@(z*z)
    covU=p@((R-mR)*(mU-U));covZ=p@((R-mR)*(z*z-Z2))
    ret=dict(slope_s=2*kprod*mR,concavity_s=-4*kprod*kprod*var,twist_curvature=beta/4*U-beta**2/4*Z2,
             mixed_s_theta2=kprod/2*(-beta*covU+beta**2*covZ),
             mixed_delta_theta2=kprod/(2*scale)*(-beta*covU+beta**2*covZ))
    # Independent three-point finite difference of the alignment derivative in theta.
    eps=.003
    fd=2*kprod*(avg(eps)+avg(-eps)-2*avg(0))/eps**2
    ret['mixed_fd']=fd;ret['fd_error']=abs(fd-ret['mixed_s_theta2'])
    assert ret['fd_error']<1e-8
    return ret
if __name__=='__main__':
    power=16;replicates=[]
    for seed in range(8):
        data=draw(20261229+seed,power)
        row={'seed':seed,'archive_s0':evaluate(data,0.),'archive_s037':evaluate(data,.37),
             'archive_s1':evaluate(data,1.),'equal_endpoint':evaluate(data,1.,equal=True)}
        replicates.append(row);print(seed,row['archive_s037']['mixed_s_theta2'],row['equal_endpoint']['mixed_s_theta2'],flush=True)
    summary={}
    for label in ('archive_s0','archive_s037','archive_s1','equal_endpoint'):
        summary[label]={}
        for key in replicates[0][label]:
            vs=np.array([r[label][key] for r in replicates])
            summary[label][key]={'mean':float(vs.mean()),'replicate_sd':float(vs.std(ddof=1)),
                                 'min':float(vs.min()),'max':float(vs.max())}
    print(json.dumps(summary,indent=2))
    Path(__file__).with_name('triangle_qmc_results.json').write_text(json.dumps({'power':power,'replicates':replicates,'summary':summary},indent=2)+'\n')
