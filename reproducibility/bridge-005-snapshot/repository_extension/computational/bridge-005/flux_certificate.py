"""Exact leading high-temperature mixed flux coefficient for the five FM geometries.
Uses the unchanged Bridge 003 geometry projectivity implementation from the repo.
All counts, holonomy ranks and normalized binomial ratios use integers/Fraction.
"""
from fractions import Fraction as F
from collections import Counter
from math import prod, factorial, comb
from pathlib import Path
import argparse,sys,json
HERE=Path(__file__).resolve().parent
def falls(n,k):return prod(n-j for j in range(k))
def num(r):
    """Numerator of (z d/dz)^r log(1+z), denominator (1+z)^r."""
    a=[0,1]
    for n in range(1,r):
        b=[0]*(len(a)+1)
        for i,v in enumerate(a):
            b[i]+=i*v;b[i+1]+=(i-n)*v
        a=b
    return a
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def E(Fcount,a,d):
    return sum(F(v*falls(Fcount,i)*falls(Fcount,d-i),falls(2*Fcount,d)) for i,v in enumerate(a) if v)
def coeff(Fcount,r):
    l=E(Fcount,num(r),r);l2=E(Fcount,num(2),2)
    c=E(Fcount,conv(num(2),num(r)),r+2)-l2*l
    return 2*l,Fcount*c+E(Fcount,num(r+2),r+2)/2
def brute_E(Fcount,a,d):
    return F(sum(v*comb(2*Fcount-d,Fcount-i) for i,v in enumerate(a) if v),comb(2*Fcount,Fcount))
def base_edges(c):
    verts=[i//6 for i in c]
    return list(zip(verts,verts[1:]+verts[:1]))
def flow(c,e):
    return sum((1 if (x,y)==e else -1 if (y,x)==e else 0) for x,y in base_edges(c))
def canonical(c):
    k=c.index(min(c)); c=tuple(c[k:]+c[:k]); rev=(c[0],)+c[:0:-1]
    return min(c,rev)
def containing_cycles(adj,e,r):
    x,y=e; cycles=set()
    for u in range(6*x,6*x+6):
        for v in adj[u]:
            if v//6!=y:continue
            def dfs(path):
                w=path[-1]
                if len(path)==r:
                    if u in adj[w]:cycles.add(canonical(path))
                    return
                for k in adj[w]:
                    if k not in path:dfs(path+[k])
            dfs([u,v])
    return sorted(cycles)
def direct_ring_test():
    """Independent signed-Fock trace, no determinant/holonomy formulas in the matrix builder."""
    import numpy as np
    import scipy.sparse as sp
    from electronic_certificate import states,hop,charge
    results=[]
    for r in (4,6):
        basis=states(2*r,r);idx={b:i for i,b in enumerate(basis)}
        moments=[]
        for flux_sign in (1,-1):
            rr,cc,vv=[],[],[]
            for i,b in enumerate(basis):
                for x in range(r):
                    y=(x+1)%r;sg=flux_sign if x==r-1 else 1
                    for spin in (0,1):
                        for src,dst in ((2*x+spin,2*y+spin),(2*y+spin,2*x+spin)):
                            t=hop(b,src,dst)
                            if t:rr.append(idx[t[0]]);cc.append(i);vv.append(sg*t[1])
            T=sp.coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(basis),len(basis))).tocsr()
            # Row sum bound < 2r; (2r)^r and trace are below 2^63 for r<=6.
            assert len(basis)*(2*r)**r<2**63
            Tr=T
            for _ in range(1,r):Tr=Tr@T
            d=Tr.diagonal()
            moments.append((sum(int(v) for v in d),sum(F(charge(b)**2,4)*int(v) for b,v in zip(basis,d))))
        # For spinless simple ring, trace K(0)^r - trace K(pi)^r = 4r.
        D,D2=(moments[0][i]-moments[1][i] for i in (0,1))
        q=F(D,len(basis)*4*r)
        var=sum(F(charge(b)**2,4) for b in basis)/len(basis)
        qpp=(D2-D*var)/(len(basis)*4*r)
        assert (q,qpp)==coeff(r,r)
        results.append(dict(r=r,half_filled_dimension=len(basis),Q=str(q),Qpp=str(qpp)))
    return results

def compute(geometry_dir,out):
    sys.path.insert(0,str(geometry_dir))
    from geometry_base import regular,chain,graph
    from exchange_certificate import lift_graph,orbit_labels
    from twisted_certificate import V4,I,comp,inv,projectivity,action
    from cover_girth import girth_at_most_10
    orb,reps=orbit_labels()
    # Independent small binomial checks and polynomial derivative recurrence.
    for d in (2,4,6,8,10,12):
        a=num(d)
        for Fcount in (d,2*d):
            assert E(Fcount,a,d)==brute_E(Fcount,a,d)
    ring=direct_ring_test();print("Independent exact Fock ring trace:",ring,flush=True)
    rows=[];base=regular()
    for k in (1,2,4,8,16):
        tets=chain(base,k);N=len(tets);adj,meta=lift_graph(tets)
        r,witness=girth_at_most_10(adj)
        assert len(witness)==r and r==(10 if k==1 else 8)
        # Independent full rank certificate: only zero parallel gauge section.
        g,_inc,_v=graph(tets);parent=[-1]*N;parent[0]=0;order=[0]
        autom={(x,y):action(projectivity(tets[x],tets[y])) for x,nb in enumerate(g) for y in nb}
        for x in order:
            for y in sorted(g[x]):
                if parent[y]<0:parent[y]=x;order.append(y)
        assert len(order)==N
        null=[]
        for root in range(4):
            s=[0]*N;s[0]=root
            for y in order[1:]:s[y]=autom[parent[y],y][s[parent[y]]]
            if all(s[y]==autom[x,y][s[x]] for x,nb in enumerate(g) for y in nb if x<y):null.append(root)
        assert null==[0]
        # Choose first edge of the archived shortest-cycle witness, orientation increasing.
        e=tuple(sorted((witness[0]//6,witness[1]//6)))
        assert flow(witness,e)!=0
        cycles=containing_cycles(adj,e,r)
        assert canonical(witness) in cycles
        total=F(0);hist=Counter();nonzero=0
        # For each closed lifted orbit path, compute affine V4 flag holonomy.
        for c in cycles:
            f=flow(c,e)
            if not f:continue
            path=base_edges(c);edges=sorted({tuple(sorted(xy)) for xy in path})
            if f:nonzero+=1
            def hol(assign):
                h=I
                for x,y in path:
                    lo,hi=sorted((x,y))
                    p=projectivity(tets[lo],tets[hi])
                    z=comp(assign.get((lo,hi),I),p)
                    h=comp(z if x<y else inv(z),h)
                assert h in V4
                return h
            h0=hol({});image={I}
            for edge in edges:
                for v in V4[1:3]:
                    q=comp(hol({edge:v}),inv(h0))
                    image|={comp(q,z) for z in list(image)}
            fixed=F(4,len(image)) if inv(h0) in image else F(0)
            if len(edges)==r:assert len(image)==4 and fixed==1
            hist[(f*f,len(image),int(fixed))]+=1
            total+=2*r*fixed*f*f
        assert total>0 and nonzero>0
        q,qpp=coeff(24*N,r)
        assert (qpp<0 if k==1 else qpp>0)
        leading=-2*total*qpp/factorial(r) # Gamma_s,theta,theta / (kq kl a^r beta^(r+2))
        row=dict(blocks=k,N=N,flags=24*N,girth=r,base_phase_edge=list(e),
                 shortest_cycles_containing_lift_of_edge=len(cycles),nonzero_base_flow_cycles=nonzero,
                 holonomy_histogram={str(key):value for key,value in sorted(hist.items())},
                 W=str(total),Q=str(q),Qpp=str(qpp),Qpp_decimal=float(qpp),
                 leading_coefficient=str(leading),leading_decimal=float(leading),
                 sign='positive' if leading>0 else 'negative',twisted_nullity=0,
                 witness=witness)
        rows.append(row);print(json.dumps(row,sort_keys=True),flush=True)
    out.write_text(json.dumps(dict(rows=rows,direct_ring_tests=ring,normalization='Gamma_s,theta,theta/(kq*kl*a^r*beta^(r+2)) at beta->0; fixed finite N, a != 0, Sxy=I, spin source common to all flags; chosen edge phase',scope='exact integer/rational high-temperature leading coefficients, no finite-temperature sign radius or SM identification'),indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--geometry-dir',type=Path,default=HERE.parent/'bridge-003');p.add_argument('--output',type=Path,default=HERE/'flux_results.json');a=p.parse_args();compute(a.geometry_dir.resolve(),a.output)
