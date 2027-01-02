#!/usr/bin/env python3
"""Exact spacetime slab and dyadic transition replay on unchanged REC-E 16-cell.
All vertices use a common integer denominator; no float geometry.
"""
from collections import Counter, defaultdict
from itertools import combinations, product, permutations
from math import comb, lcm
from fractions import Fraction as F
from pathlib import Path
import importlib.util,json,sys

root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("rec_e",root/"rec-002e/replay.py")
rec=importlib.util.module_from_spec(spec);spec.loader.exec_module(rec)
def avg(v):
    z=tuple(sum(c) for c in zip(*v));n=len(v)
    assert all(x%n==0 for x in z)
    return tuple(x//n for x in z)
def simp(v):return tuple(sorted(v))
def faces(ts,k):return {f for t in ts for f in combinations(simp(t),k+1)}
def fv(ts,d):return [len(faces(ts,k)) for k in range(d+1)]
def parity(p):return (-1)**sum(a>b for a,b in combinations(p,2))
def decorate(t):
    b=avg(t)
    return [simp(t[:i]+t[i+1:]+(b,)) for i in range(4)]
def interpolate(t,lam,den):
    v=tuple(sum(a*x for a,x in zip(lam,c)) for c in zip(*t))
    assert all(x%den==0 for x in v)
    return tuple(x//den for x in v)
def intermediate(m,D):
    assert D%m==0
    for sig in product((-1,1),repeat=4):
        t=tuple(tuple(D*sig[i] if i==j else 0 for i in range(4)) for j in range(4))
        for u in rec.chamber(m,3):
            yield tuple(interpolate(t,rec.bary(x,m),m) for x in u)
def nested(t):
    return [tuple(interpolate(t,rec.bary(x,2),2) for x in u) for u in rec.chamber(2,3)]
def mesh(m,D):
    P=list(intermediate(m,D));T=[u for t in P for u in decorate(t)]
    assert len(P)==16*m**3 and len(T)==64*m**3
    assert len(set(map(simp,P)))==len(P) and len(set(T))==len(T)
    return P,T
def vf(m):
    v=sum(n*comb(m-1,d) for d,n in enumerate((8,24,32,16)) if m-1>=d)
    p=16*m**3
    return [v,v+p,2*p,p],[v+p,v+5*p,8*p,4*p]
def at(v,t):return v+(t,)
def layer(T,t):return {simp(tuple(at(x,t) for x in u)) for u in T}
def fixed(T,a,b):
    for t in T:
        t=simp(t)
        for j in range(4):
            yield simp(tuple(at(v,a) for v in t[:j+1])+tuple(at(v,b) for v in t[j:]))
def cone(bound,apex):
    return [simp(f+(apex,)) for f in bound]
def edge_side(e,a,b):
    v,w=simp(e);c=avg((v,w))
    cycle=[at(v,a),at(w,a),at(w,b),at(c,b),at(v,b)]
    apex=avg((at(v,a),at(w,b)))
    return cone([simp((cycle[j],cycle[(j+1)%5])) for j in range(5)],apex)
def tri_side(f,a,b):
    f=simp(f);v,w,x=f;vw,vx,wx=avg((v,w)),avg((v,x)),avg((w,x))
    top=[(v,vw,vx),(vw,w,wx),(vx,wx,x),(vw,vx,wx)]
    B=list(layer([f],a))+list(layer(top,b))
    for e in combinations(f,2):B+=edge_side(e,a,b)
    assert len(B)==20 and len(set(B))==20
    apex=avg((at(avg(f),a),at(avg(f),b)))
    return cone(B,apex)
def transition(P,T2,a,b):
    # Verify local dyadic chamber coverage equals the independently generated REC-E fine slice.
    sub=[u for t in P for u in nested(t)]
    target={simp(u) for u in T2}
    assert {u for t in sub for u in decorate(t)}==target
    assert len(sub)==8*len(P)
    for t in P:
        bot=list(layer(decorate(t),a));top=list(layer([u for v in nested(t) for u in decorate(v)],b))
        B=bot+top
        # Check actual top face triangulation of each side prism, not merely vertex set.
        for f in combinations(t,3):
            side=tri_side(f,a,b)
            # Top faces with all vertices in the hyperplane of the spatial coarse face.
            top_side={q for q in faces(side,2) if all(v[-1]==b for v in q)}
            sub_faces=Counter(q for u in top for q in combinations(u,3))
            assert top_side<=set(q for q,n in sub_faces.items() if n==1)
            assert len(top_side)==4
            B+=side
        assert len(B)==116 and len(set(B))==116
        apex=avg((at(avg(t),a),at(avg(t),b)))
        yield from cone(B,apex)
# determinant using fraction-free Bareiss; small integer exact matrices.
def det(rows):
    A=[list(x) for x in rows];n=len(A);sign=1;prev=1
    for i in range(n-1):
        if A[i][i]==0:
            j=next((j for j in range(i+1,n) if A[j][i]),None)
            if j is None:return 0
            A[i],A[j]=A[j],A[i];sign=-sign
        p=A[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                v=A[j][k]*p-A[j][i]*A[i][k]
                assert v%prev==0
                A[j][k]=v//prev
        prev=p
    return sign*A[-1][-1]
def determinant(t,dim):
    # Every top simplex lies in one original coarse hyperplane s.x=D.
    signs=[]
    for i in range(4):
        s={1 if v[i]>0 else -1 for v in t if v[i]}
        assert len(s)==1, t
        signs.append(s.pop())
    assert len({sum(s*v[i] for i,s in enumerate(signs)) for v in t})==1
    axes=(0,1,2) if dim==3 else (0,1,2,4)
    d=det([[v[i]-t[0][i] for v in t[1:]] for i in axes])
    assert d
    # Spatial orientation is outward, spacetime orientation time first.
    return (-1 if dim==3 else 1)*signs[3]*d
def sign(x):return 1 if x>0 else -1
def check_slab(cells,bottom,top,D,a,b):
    # Assign key IDs to reduce memory footprint. Boundary uses geometric tuple order.
    ids={};verts=[];C=[];counts=Counter();chain=Counter();dets=Counter()
    for t in cells:
        d=determinant(t,4);dets[abs(d)]+=1
        q=tuple(ids.setdefault(v,len(ids)) for v in t)
        C.append(q)
        for i in range(5):
            f=q[:i]+q[i+1:]
            k=simp(f);counts[k]+=1
            chain[k]+=sign(d)*(-1)**i*parity(f)
    assert len(C)==len(set(map(simp,C)))
    expected={}
    for T,t,sgn in ((bottom,a,-1),(top,b,1)):
        for f in layer(T,t):
            q=tuple(ids[v] for v in f)
            expected[simp(q)]=sgn*sign(determinant(f,3))*parity(q)
    assert set(counts.values())<={1,2}
    assert {k:v for k,v in chain.items() if v}==expected
    assert {k for k,v in counts.items() if v==1}==set(expected)
    # Check boundary-of-boundary on the entire oriented exterior chain exactly.
    bd2=Counter()
    for f,c in expected.items():
        for i in range(4):bd2[f[:i]+f[i+1:]]+=c*(-1)**i
    assert not any(bd2.values())
    # All simplices are nondegenerate; affine coordinate 4-volume = |det|/24.
    # Sum |det| on 16 equal original octants: 16*(D^3/6)*(b-a)*24.
    assert sum(k*v for k,v in dets.items())==64*D**3*(b-a)
    f=[len(ids)]+[len(faces(C,k)) for k in range(1,3)]+[len(counts),len(C)]
    assert sum((-1)**k*v for k,v in enumerate(f))==0
    return dict(f_vector=f,exterior_tets=len(expected),interior_tets=len(counts)-len(expected),
                boundary_squared_zero=True,oriented_interface=True,integer_determinant_histogram=dict(sorted(dets.items())),
                total_absolute_determinant=sum(k*v for k,v in dets.items()))
def fixed_counts(f,L):
    return [(1+L*(k+1))*(f[k] if k<4 else 0)+(L*k*f[k-1] if k else 0) for k in range(5)]
def transition_counts(m):
    p,f=vf(m); _,g=vf(2*m)
    # Internal new faces contributed by each coarse spatial face's prism.
    interiors=((0,1,0,0,0),(1,5,5,0,0),(1,12,30,20,0),(1,33,149,232,116))
    return [(f[k]+g[k] if k<4 else 0)+sum(p[d]*interiors[d][k] for d in range(4)) for k in range(5)]
def one_fixed(m,L=1):
    D=24*m;P,T=mesh(m,D)
    assert fv(P,3)==vf(m)[0] and fv(T,3)==vf(m)[1]
    out=check_slab((q for j in range(L) for q in fixed(T,2*j,2*j+2)),T,T,D,0,2*L)
    assert out['f_vector']==fixed_counts(vf(m)[1],L)
    return out
def one_transition(m,glue=False):
    D=24*m;P,T=mesh(m,D);_,T2=mesh(2*m,D)
    if glue:
        cells=(q for it in (fixed(T,0,2),transition(P,T2,2,4),fixed(T2,4,6)) for q in it)
        out=check_slab(cells,T,T2,D,0,6)
        f=transition_counts(m);_,x=vf(m);_,y=vf(2*m)
        assert out['f_vector']==[f[k]+fixed_counts(x,1)[k]+fixed_counts(y,1)[k]-(x[k]+y[k] if k<4 else 0) for k in range(5)]
    else:
        out=check_slab(transition(P,T2,0,2),T,T2,D,0,2)
        assert out['f_vector']==transition_counts(m)
    return out
def main():
    out={'scope':'REC-E 16-cell spatial slices; exact oriented affine product and dyadic transition slabs; radial chart maps; no physical dynamics assumed','fixed':{},'dyadic':{},'glued':{}}
    for m in (1,2,3,4):
        out['fixed'][str(m)]=one_fixed(m)
        print('fixed',m,file=sys.stderr,flush=True)
    for m in (1,2,3):
        out['dyadic'][str(m)]=one_transition(m)
        print('dyadic',m,file=sys.stderr,flush=True)
    for m in (1,2):
        out['glued'][str(m)]=one_transition(m,True)
        print('glued',m,file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
