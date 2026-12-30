"""Exact strong-coupling source-channel and induced-response diagnostics.
No finite spin truncation of H, and no claim of nonperturbative spectral poles."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict, Counter
import json

# 24-cell unit quaternions, stored with coordinates multiplied by two.
# This design has the exact Haar moments through degree four needed below.
Q=[]
for i in range(4):
    for sign in (-1,1):
        q=[0]*4;q[i]=2*sign;Q.append(tuple(q))
Q += list(product((-1,1),repeat=4))
assert len(set(Q))==24
for powers in product(range(5),repeat=4):
    if sum(powers)>4: continue
    moment=sum((F(1)*__import__('math').prod(F(q[j],2)**powers[j] for j in range(4)) for q in Q),F(0))/24
    if any(p%2 for p in powers): expected=F(0)
    elif sum(powers)==0: expected=F(1)
    elif sum(powers)==2: expected=F(1,4)
    elif 4 in powers: expected=F(1,8)
    else: expected=F(1,24)
    assert moment==expected,(powers,moment,expected)
def mul(q,r):
    a,b,c,d=q;e,f,g,h=r
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def vecdot(u,v):return sum(u[i]*v[i] for i in range(1,4))
total=F(0); j0=F(0)
for X,Y in product(Q,repeat=2):
    vals=[vecdot(mul(U,X),mul(U,Y)) for U in Q]  # actual scalar /16
    avg=F(sum(vals),24*16)
    j0+=avg**2
    total+=F(sum(v*v for v in vals),24*16**2)
total/=24**2;j0/=24**2;j1=total-j0
assert (total,j0,j1)==(F(3,16),F(9,64),F(3,64))
vertex_norm=sum((F(vecdot(X,Y),4)**2 for X,Y in product(Q,repeat=2)),F(0))/24**2
assert vertex_norm==F(3,16)

# Exact proof-support enumeration: each channel's edge-spin support must be
# distinct from every other channel, including the shared-edge spin-zero projection.
def geometry(n,periodic,fourier_check=False):
    vertices=list(product(range(n if periodic else n+1),repeat=3))
    def step(x,i):
        a=list(x);a[i]+=1
        if periodic:a[i]%=n
        return tuple(a)
    faces=[]; anchors=[]; incidence=defaultdict(list)
    for x in vertices:
        for k in range(3):
            i,j=[a for a in range(3) if a!=k]
            if not periodic and (x[i]>=n or x[j]>=n):continue
            xi,xj=step(x,i),step(x,j);xij=step(xi,j)
            vs={x,xi,xj,xij}
            es=frozenset(((x,i),(x,j),(xi,j),(xj,i)))
            p=len(faces);faces.append((k,vs,es));anchors.append(x)
            for v in vs:incidence[v].append(p)
    pairs=defaultdict(set)
    for v,ps in incidence.items():
        for p,q in combinations(ps,2):
            if faces[p][0]!=faces[q][0]:pairs[(min(p,q),max(p,q))].add(v)
    supports={}
    def check(s,label):
        s=frozenset(s)
        assert s not in supports,(label,supports.get(s))
        supports[s]=label
    for p,(_,vs,es) in enumerate(faces):check(((e,1) for e in es),('p',p))
    counts=Counter()
    for (p,q),xs in pairs.items():
        i,_,ep=faces[p];j,_,eq=faces[q]
        common=ep&eq;normals=tuple(sorted((i,j)))
        if len(common)==0:
            assert len(xs)==1
            counts[(normals,'vertex')]+=1
            check(((e,1) for e in ep|eq),('v',p,q))
        else:
            assert len(common)==1 and len(xs)==2
            counts[(normals,'edge')]+=1
            check(((e,1) for e in ep^eq),('0',p,q))
            check(((e,2 if e in common else 1) for e in ep|eq),('1',p,q))
    if periodic:
        assert len(faces)==3*n**3
        for pair in combinations(range(3),2):
            assert counts[(pair,'vertex')]==8*n**3
            assert counts[(pair,'edge')]==4*n**3
    record={'n':n,'periodic':periodic,'plaquettes':len(faces),'supports':len(supports),
            'counts':{str(k):v for k,v in counts.items()}}
    if fourier_check:
        assert periodic and n%4==0
        diagonal=(3,0,0); shear={(0,1):2,(0,2):-1,(1,2):1}
        traceless=tuple(F(t)-F(sum(diagonal),3) for t in diagonal)
        phases=(1,0,-1,0)
        def profile(x):return phases[(x[0]+x[1])%4]
        direct={F(3):F(0),F(9,2):F(0),F(13,2):F(0),F(6):F(0)}
        for index,(k,vs,es) in enumerate(faces):
            i,j=[a for a in range(3) if a!=k];x=anchors[index]
            A=F(sum(profile(v) for v in vs),4)*traceless[k]
            D=sum((-1)**(((v[i]-x[i])%n)+((v[j]-x[j])%n))*profile(v) for v in vs)*shear[(i,j)]
            sp=-F(3,2)*A-F(1,8)*D
            direct[F(3)]+=sp**2
        for (p,q),xs in pairs.items():
            norms=tuple(sorted((faces[p][0],faces[q][0])))
            b=F(sum(profile(v) for v in xs)*shear[norms],8)
            if len(xs)==1:direct[F(6)]+=F(3,16)*b**2
            else:
                direct[F(9,2)]+=F(9,64)*b**2
                direct[F(13,2)]+=F(3,64)*b**2
        z=(1j,1j,1)
        predicted={e:F(0) for e in direct}
        def norm2(v):return F(v.real)**2+F(v.imag)**2
        for i,j in combinations(range(3),2):
            k=3-i-j
            f=(1+z[i])*(1+z[j])/4
            d=(1-z[i])*(1-z[j])
            sp_re=F(3,2)*F(f.real)*traceless[k]+F(1,8)*F(d.real)*shear[(i,j)]
            sp_im=F(3,2)*F(f.imag)*traceless[k]+F(1,8)*F(d.imag)*shear[(i,j)]
            predicted[F(3)]+=sp_re**2+sp_im**2
            predicted[F(9,2)]+=F(9,1024)*norm2(1+z[k])*shear[(i,j)]**2
            predicted[F(13,2)]+=F(3,1024)*norm2(1+z[k])*shear[(i,j)]**2
            predicted[F(6)]+=F(3,128)*shear[(i,j)]**2
        predicted={e:w*F(n**3,2) for e,w in predicted.items()}
        assert direct==predicted,(direct,predicted)
        record['inhomogeneous_test']={'q_over_pi':['1/2','1/2','0'],'weights':{str(e):str(w) for e,w in direct.items()}}
    return record
geometries=[geometry(n,False) for n in (1,2,3,4)]+[geometry(n,True) for n in (5,6)]+[geometry(8,True,True)]
weights={F(9,2):4*F(1,4)**2*j0,F(13,2):4*F(1,4)**2*j1,F(6):8*F(1,8)**2*vertex_norm}
assert weights=={F(9,2):F(9,256),F(13,2):F(3,256),F(6):F(3,128)}
def inverse_moment(power):return 2*sum(w/e**power for e,w in weights.items())
chi_s=inverse_moment(1);I_s=inverse_moment(3)
assert (chi_s,I_s)==(F(45,1664),F(97853,91113984))
# Norm squared one for diagonal D; shear E_ij+E_ji has norm squared two.
chi_d=2*F(9,4)/3;I_d=2*F(9,4)/3**3
assert (chi_d,I_d)==(F(3,2),F(1,6))
# Leading exact static and inertia coefficients per vertex for homogeneous log metric.
out={'Haar':{'pair_norm':str(total),'shared_j0':str(j0),'shared_j1':str(j1),'vertex':str(vertex_norm),'design_size':24},
     'geometry':geometries,'uniform_shear_weights':{str(e):str(w) for e,w in weights.items()},
     'uniform':{'tracefree_diagonal_norm1':{'chi_gamma2':str(chi_d),'I_gamma2':str(I_d),'K_gamma1':'2','K_gamma2':str(-F(1,3)-chi_d)},
     'offdiagonal_hij1':{'chi_gamma2':str(chi_s),'I_gamma2':str(I_s),'K_gamma1':'4','K_gamma2':str(-F(2,3)-chi_s)},
     'constant_conformal':{'I':'0'}},
     'normalized_shear_inertia_ratio_to_diagonal':str(I_s/(2*I_d))}
print(json.dumps(out,indent=2))
