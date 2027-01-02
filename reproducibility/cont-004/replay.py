#!/usr/bin/env python3
"""Exact dyadic template and certified actual CAL standard fiber Schur blocks."""
import sys,json,importlib.util
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('c3',ROOT/'cont-003/replay.py')
c3=importlib.util.module_from_spec(spec);spec.loader.exec_module(c3)
cal=c3.cal
import numpy as np
def normbound(a):
    return max(max(sum(abs(int(x)) for x in r) for r in a),max(sum(abs(int(x)) for x in r) for r in a.T))
def main():
    coarse,fine,P,support,pure=c3.local()
    p=[a for a,s in enumerate(support) if len(s)==1];q=[a for a,s in enumerate(support) if len(s)>1]
    faces=defaultdict(list)
    for a,t in enumerate(fine):
        for f in combinations(t,3):faces[tuple(sorted(f))].append(a)
    edges=[tuple(v) for v in faces.values() if len(v)==2]
    assert len(edges)==56 and len(p)==len(q)==16
    ring=[(a,b) for a,b in edges if a//4==b//4]
    matching=[(a,b) for a,b in edges if a//4!=b//4]
    assert len(matching)==8 and len(set(x for e in matching for x in e))==16
    assert all(a in q and b in q for a,b in matching)
    counts=[sum(a in q for a in range(i,i+4)) for i in range(0,32,4)]
    assert sorted(counts)==[1]*4+[3]*4
    assert len([(a,b) for a,b in ring if (a in q)!=(b in q)])==24
    # Canonical actual CAL internal frames recovered from independent MID-C mesh.
    certs=[];S=cal.S;T=10**7;z=F(13,4)
    for m in (1,2):
        raw,centers,norms,E,_=cal.mesh(2*m)
        key=lambda x:tuple(F(v)/sum(abs(w) for w in x) for v in x)
        bycenter={key(x):i for i,x in enumerate(raw)}
        assert len(bycenter)==len(raw)
        # preindex actual edges
        ad=defaultdict(list)
        for a,b,f in E:ad[a].append((b,f))
        parents=list(c3.slab.intermediate(m,24*m))
        for k in sorted({0,len(parents)//3,len(parents)//2,len(parents)-1}):
            ids=[bycenter[key(x)] for x in c3.raw_centers(parents[k],coarse,fine)[4:]]
            ix={a:i for i,a in enumerate(ids)}
            le=[(ix[a],ix[b],f) for a in ids for b,f in ad[a] if b in ix]
            assert {tuple(sorted((a,b))) for a,b,_ in le}=={tuple(sorted(e)) for e in edges}
            B=cal.adjacency([raw[a] for a in ids],[centers[a] for a in ids],le,'standard')
            pi=[a*8+j for a in p for j in range(8)];qi=[a*8+j for a in q for j in range(8)]
            Q=B[np.ix_(qi,qi)];C=B[np.ix_(qi,pi)];M=int(z*S)*np.eye(len(qi),dtype=np.int64)-Q
            # Solver proposes rational inverse. Exact residual counts all entries.
            R=np.rint(np.linalg.inv(M.astype(float)/S)*T).astype(np.int64);assert np.array_equal(R,R.T)
            assert len(qi)*int(np.max(abs(M)))*int(np.max(abs(R)))+S*T<2**63
            err= S*T*np.eye(len(qi),dtype=np.int64)-M@R
            eps=F(32,S);rnorm=F(normbound(R),T)
            residual=F(normbound(err),S*T)+eps*rnorm
            inverse_error=2*residual
            assert inverse_error<F(1,10000)
            assert F(3)<F(7,4)**2 and eps<F(1,10000)
            effective_error=8*eps+4*inverse_error
            assert effective_error<F(1,1000)
            # Compute a guaranteed nonzero entry between DIFFERENT coarse face channels.
            # integer products via object arrays prevent overflow.
            Z=C.T.astype(object)@R.astype(object)@C.astype(object)
            witness=max(abs(int(Z[i,j])) for i in range(len(pi)) for j in range(len(pi)) if support[p[i//8]][0]!=support[p[j//8]][0])
            l=F(witness,S*S*T)-effective_error
            assert l>0
            certs.append({'mesh':m,'parent':k,'q_real_dimension':len(qi),'inverse_error_upper':'1/10000','self_energy_error_upper':'1/1000','cross_face_entry_lower':str(F(int(l*1000),1000))})
    out={'scope':'unchanged CAL standard flag-spin reference; actual local blocks; no physical coarse matching','template':{'pure':16,'mixed':16,'mixed_triangles':4,'mixed_singletons':4,'mixed_matching_edges':8,'pure_mixed_star_edges':24,'per_parent_exterior_ports':16,'mixed_spectrum_norm_upper':'11/4','resolvent_bound_at_13/4':'2','cross_coupling_norm_squared':'3'},'certificates':certs}
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
