#!/usr/bin/env python3
"""Exact graph, source-rank algebra and periodic corrector replay; no many-body solver."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
from pathlib import Path
import importlib.util,json
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('rec_r',ROOT/'reproducibility/rec-002r/replay.py')
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
g=prior.g

def quotient():
    ref=g.fmodule.periodic_reference()
    saved=json.loads((ROOT/'reproducibility/rec-002f/results.json').read_text())['periodic_reference']
    assert ref==saved
    edges=ref['oriented_edge_list'];M=ref['cell_vertices'];assert M==24 and len(edges)==48
    adj=[set() for _ in range(M)];degree=Counter();displacements=Counter()
    for u,v,d in edges:
        assert sum(x*x for x in d) in (0,1)
        degree[u]+=1;degree[v]+=1;adj[u].add(v);adj[v].add(u)
        displacements[tuple(d)]+=1
    assert all(degree[i]==4 for i in range(M))
    diam=0;total_pairs=0
    for i in range(M):
        q=[i];D={i:0}
        for x in q:
            for y in sorted(adj[x]):
                if y not in D:D[y]=D[x]+1;q.append(y)
        assert len(D)==M
        diam=max(diam,max(D.values()))
        total_pairs+=sum(j>i for j in D)
    assert diam==4 and total_pairs==276
    gap=F(2,(M-1)*diam);r0=gap/32;cp=16/gap;c4=gap/r0**4
    assert gap==F(1,46) and r0==F(1,1472)
    tensor=[[F(v) for v in row] for row in ref['bloch_quadratic_tensor']]
    assert tensor==[[F(1+(i==j),72) for j in range(3)] for i in range(3)]
    assert ref['determinant']=='1/93312'
    for v in product(range(-2,3),repeat=3):
        q=sum(tensor[i][j]*v[i]*v[j] for i in range(3) for j in range(3))
        sq=sum(x*x for x in v)
        assert q==F(sq+sum(v)**2,72)
        assert F(sq,72)<=q<=F(sq,18)
    return {'vertices':M,'edge_orbits':len(edges),'unordered_pairs_checked':total_pairs,'diameter':diam,
            'nonzero_displacement_norm_squared':1,'gap_floor':str(gap),'r0':str(r0),
            'projection_Lipschitz_constant':str(cp),'quartic_remainder_constant':str(c4),
            'D_star':ref['bloch_quadratic_tensor'],'determinant':ref['determinant'],'quadratic_form_cases':125,
            'edge_displacements':[[list(d),n] for d,n in sorted(displacements.items())]}

def geometry_cases():
    bases={'5-cell':list(combinations(range(5),4)),
           '16-cell':[tuple(2*i+s[i] for i in range(4)) for s in product(range(2),repeat=4)],
           '600-cell':g.regular()}
    out={}
    for name,b in bases.items():
        for m in ((1,2,3,4,8) if name=='5-cell' else ((1,2,4) if name=='16-cell' else (1,2))):
            d=prior.geometry(b,m);N=d['tetrahedra']
            assert d['mixed_paths']==3*N and d['endpoint_incidences']==6*N
            d['anchors_with_three_sources']=N
            out[f'{name}/m={m}']=d
    return out

def rank_cases():
    # exact algebra on illustrative diagonal PSD matrices; not actual spectral Gram spectra
    L=322*97;B8=2*3**8-1;d=F(1,2304);r=2304*L**2
    beta=F(1,8*r);cap=F(432*B8*L)/d
    assert beta>0 and cap>beta
    rows=[];checks=0
    for N in (2,4,8,16,32):
        P=3*N
        # toy spectrum with positive trace floor, chosen for readable exact examples
        b=F(1,8);c=F(3)
        ev=[c if i%4==0 else b/4 for i in range(P)]
        assert sum(ev)>=P*b and max(ev)<=c
        n=sum(x>=b/2 for x in ev)
        assert n>=P*b/(2*c)
        for k in range(P+1):
            kept=sum(sorted(ev)[:P-k]) # worst possible discarded rank for this diagonal example
            assert kept>=sum(ev)-k*c
            checks+=1
        rows.append({'N':N,'source_dimension':P,'trace':str(sum(ev)),'threshold_count':n})
    # rational scaling examples: (z^2 A^4/hbar^2) fixed, soft tails vanish like A^2.
    cases=[]
    for m in (1,2,4,8,16,32):
        A=F(1,m);z2=A**(-4);delta=F(1)
        assert z2*A**4==1 and z2*A**6/delta**2==A**2
        cases.append({'m':m,'normalized_moment_factor':'1','soft_bound_factor':str(A**2)})
    return {'B8':B8,'L_star':L,'band_d':str(d),'band_r':r,'beta':str(beta),'Gram_cap':str(cap),
            'energy_weighted_Gram_cap':432*B8*L,'necessary_discarded_fraction':str(F(1,8*432*B8*L)),'illustrative_rank_tests':checks,
            'illustrative_spectra':rows,'soft_scale_examples':cases}

if __name__=='__main__':
    print(json.dumps({'scope':'Exact canonical mesh and periodic corrector replay, exact rational Gram rank inequalities on illustrative spectra. No actual interacting Gram diagonalization or numerical evolution.',
                      'geometry':geometry_cases(),'periodic':quotient(),'rank':rank_cases()},indent=2,sort_keys=True))
