"""Independent comparative reference operators. No TFT physical fit or imported target dynamics."""
from fractions import Fraction as Q
from itertools import combinations, permutations
import sympy as s
import mpmath as mp

# All matter fields left-handed; multiplicities include color and weak dimensions.
SM_Y = tuple(map(Q, ("1/6", "-2/3", "1/3", "-1/2", "1")))
BL = tuple(map(Q, ("1/3", "-1/3", "-1/3", "-1", "1", "1")))
REP = ((3,2,1,Q(1,2),Q(1,2)),(3,1,-1,Q(1,2),0),
       (3,1,-1,Q(1,2),0),(1,2,0,0,Q(1,2)),(1,1,0,0,0))

def anomalies(y, generations=1):
    """SU3^3, SU3^2Y, SU2^2Y, Y^3, grav^2Y, SU2 doublet parity."""
    if len(y) not in (5,6) or not isinstance(generations,int) or generations < 0:
        raise ValueError("expected one minimal family, optionally one singlet")
    reps = REP + (((1,1,0,0,0),) if len(y)==6 else ())
    vals = [sum(w*a for c,w,a,t3,t2 in reps),
            sum(w*t3*z for (c,w,a,t3,t2),z in zip(reps,y)),
            sum(c*t2*z for (c,w,a,t3,t2),z in zip(reps,y)),
            sum(c*w*z**3 for (c,w,a,t3,t2),z in zip(reps,y)),
            sum(c*w*z for (c,w,a,t3,t2),z in zip(reps,y))]
    return tuple(generations*x for x in vals) + (generations*sum(c for c,w,*_ in reps if w==2)%2,)

def beta_coefficients(generations=3):
    """Above all SM thresholds, one Higgs doublet, SU(5)-normalized g1."""
    fermion_y2 = generations*sum(c*w*y*y for (c,w,*_),y in zip(REP,SM_Y))
    fermion_t2 = generations*sum(c*t2 for c,w,a,t3,t2 in REP)
    fermion_t3 = generations*sum(w*t3 for c,w,a,t3,t2 in REP)
    return (Q(3,5)*(Q(2,3)*fermion_y2+Q(1,3)*Q(1,2)),
            -Q(22,3)+Q(2,3)*fermion_t2+Q(1,6),
            -11+Q(2,3)*fermion_t3)

def project_mean(v):
    return tuple(x-sum(v)/len(v) for x in v)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def rg_minimum(alpha_inv, sin2, alpha_s, mz):
    """Treat input decimals as rational; minimize in t/(2*pi) exactly."""
    alpha_inv,sin2,alpha_s,mz=map(Q,(alpha_inv,sin2,alpha_s,mz))
    a=(Q(3,5)*(1-sin2)*alpha_inv,sin2*alpha_inv,1/alpha_s)
    b=beta_coefficients()
    x,z=project_mean(a),project_mean(b)
    u=dot(x,z)/dot(z,z)
    r=tuple(v-u*w for v,w in zip(x,z))
    sigma2=dot(r,r)/3
    with mp.workdps(45):
        conv=lambda v: mp.mpf(v.numerator)/v.denominator
        t=2*mp.pi*conv(u)
        numeric={"t":mp.nstr(t,40),"energy_GeV":mp.nstr(conv(mz)*mp.exp(t),40),
                 "rms":mp.nstr(mp.sqrt(conv(sigma2)),40),
                 "g": [mp.nstr(mp.sqrt(4*mp.pi/conv(v)),40) for v in a]}
    return {"initial_inverse":list(map(str,a)),"beta":list(map(str,b)),
            "t_over_2pi":str(u),"residual":list(map(str,r)),"sigma2_exact":str(sigma2),**numeric}

def neutral_mass(g,gp,v):
    t=s.Matrix([g,-gp])
    return v**2*t*t.T/4

def projection_diagnostics(P,Qp,T):
    """Exact finite matrices, with separate one-way leakage and full intertwining."""
    P,Qp,T=map(s.Matrix,(P,Qp,T))
    if P.rows!=P.cols or Qp.rows!=Qp.cols or T.shape!=(Qp.rows,P.rows):
        raise ValueError("incompatible space dimensions")
    if P*P!=P or P.H!=P or Qp*Qp!=Qp or Qp.H!=Qp:
        raise ValueError("orthogonal projectors required")
    leak=(s.eye(Qp.rows)-Qp)*T*P
    projected=Qp*T*P
    unitary=T.H*T==s.eye(P.rows) and T*T.H==s.eye(Qp.rows)
    return {"physical_ranks":(P.rank(),Qp.rank()),"unitary":unitary,
            "intertwiner":Qp*T-T*P,"leak":leak,
            "norm_defect":P-projected.H*projected,
            "leak_gram":leak.H*leak}

def poisson(f,g,qs,ps):
    return s.expand(sum(s.diff(f,q)*s.diff(g,p)-s.diff(f,p)*s.diff(g,q) for q,p in zip(qs,ps)))

def dirac_bracket(f,g,qs,ps,constraints):
    C=s.Matrix([[poisson(x,y,qs,ps) for y in constraints] for x in constraints])
    left=s.Matrix([[poisson(f,x,qs,ps) for x in constraints]])
    right=s.Matrix([poisson(x,g,qs,ps) for x in constraints])
    return s.simplify(poisson(f,g,qs,ps)-(left*C.inv()*right)[0])

def incidence(n,edges):
    B=s.zeros(n,len(edges))
    for k,(a,b) in enumerate(edges):
        B[a,k]=-1;B[b,k]=1
    return B

def adm_kinetic(p):
    p=s.Matrix(p)
    if p.shape!=(3,3) or p!=p.T: raise ValueError("symmetric 3x3 momentum required")
    return s.expand(s.trace(p*p)-s.trace(p)**2/2)

def holonomy(links):
    r=s.eye(links[0].rows)
    for link in links:r=r*link
    return r

def seesaw(mD,MR):
    mD,MR=map(s.Matrix,(mD,MR))
    return -mD*MR.inv()*mD.T

def switch_sector():
    """Re-enumerate the archived seven-label four-regular degree sector.

    For each unoriented central edge count a switch once per choice of outer
    endpoints; this fixes the multiplicity convention explicitly. This is a
    graph-configuration calculation, NOT a local electronic gauge projector.
    """
    edges=list(combinations(range(7),2))
    idx={e:i for i,e in enumerate(edges)}
    bit=lambda x,y:1<<idx[tuple(sorted((x,y)))]
    states=[]
    for absent in combinations(range(21),7):
        deg=[0]*7
        for i in absent:
            a,b=edges[i];deg[a]+=1;deg[b]+=1
        if deg==[2]*7:
            states.append(((1<<21)-1)^sum(1<<i for i in absent))
    states=set(states)
    arcs={}
    for G in sorted(states):
        for b,c in edges:
            if not G&bit(b,c):continue
            for a in range(7):
                if a in (b,c) or not G&bit(a,b) or G&bit(a,c):continue
                for d in range(7):
                    if d in (a,b,c) or not G&bit(c,d) or G&bit(b,d):continue
                    H=G^bit(a,b)^bit(c,d)^bit(a,c)^bit(b,d)
                    if H not in states:raise AssertionError("switch left graph sector")
                    arcs[G,H]=arcs.get((G,H),0)+1
    adj={G:set() for G in states}
    for G,H in arcs:adj[G].add(H)
    visited=set();todo=[next(iter(states))]
    while todo:
        G=todo.pop()
        if G not in visited:visited.add(G);todo.extend(adj[G]-visited)
    return {"configurations":len(states),"directed_distinct_arcs":len(arcs),
            "directed_multiplicity":sum(arcs.values()),
            "reversible":all(arcs.get((H,G))==n for (G,H),n in arcs.items()),
            "connected":len(visited)==len(states),"degree_sector_preserved":True,
            "gauge_projector_status":"NOT EVALUATED: source does not specify P_G and physical T_G'G"}
