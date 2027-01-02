#!/usr/bin/env python3
"""CONT-003: exact affine overlap topology and actual CAL.524 interval loop replay.
No physical temporal law or full interacting state embedding is assumed.
"""
import sys,json
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
import importlib.util

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'cont-002'))
import replay as slab
import overlap
spec=importlib.util.spec_from_file_location('mid_c',ROOT/'mid-001c/replay.py')
cal=importlib.util.module_from_spec(spec);spec.loader.exec_module(cal)

def local():
    coarse=[];fine=[]
    V=[tuple(F(i==j) for j in range(4)) for i in range(4)]
    c=tuple(sum(x)/4 for x in zip(*V))
    for i in range(4):coarse.append(V[:i]+V[i+1:]+[c])
    for u in slab.rec.chamber(2,3):
        t=[tuple(F(x,2) for x in slab.rec.bary(v,2)) for v in u]
        c=tuple(sum(x)/4 for x in zip(*t))
        for j in range(4):fine.append(t[:j]+t[j+1:]+[c])
    P=[[overlap.fraction(t,i) for i in range(4)] for t in fine]
    archived=json.loads((ROOT.parent/'research/CONT/002/overlap-results.json').read_text())
    assert P==[[F(x) for x in row] for row in archived['overlap_fraction_rows']]
    support=[[i for i,x in enumerate(r) if x>0] for r in P]
    assert Counter(map(len,support))=={1:16,2:8,3:8}
    pure=[[a for a,r in enumerate(P) if r[i]==1] for i in range(4)]
    for i in range(4):
        boundary=[a for a,t in enumerate(fine) if sum(v[i]==0 for v in t)==3]
        assert pure[i]==boundary and len(boundary)==4
    assert all(sum(r[i]**2 for r in P)/8==F(43,60) for i in range(4))
    assert all(sum(r[i]**2 for a,r in enumerate(P) if len(support[a])>1)/8==F(13,60) for i in range(4))
    # all coarse/fine center barycentric coordinates distinct
    centers=lambda cells:[tuple(sum(x)/4 for x in zip(*t)) for t in cells]
    assert len(set(centers(coarse)+centers(fine)))==36
    return coarse,fine,P,support,pure

def affine(t,cell):
    return tuple(tuple(sum(w*x for w,x in zip(lam,axis)) for axis in zip(*t)) for lam in cell)
def raw_centers(parent,coarse,fine):
    return [tuple(sum(x)/4 for x in zip(*affine(parent,cell))) for cell in coarse+fine]

def mesh_checks(m,local_data):
    coarse,fine,P,support,pure=local_data
    # Exact integer coordinate framework (D=24m gives integral vertices).
    # Each coarse and fine affine cell is keyed by sorted vertices in common units.
    D=24*m;parents,T=slab.mesh(m,D);_,T2=slab.mesh(2*m,D)
    face_map=defaultdict(list);fine_map=defaultdict(list);tc=set();tf=set()
    distinct=0
    for a,t in enumerate(parents):
        C=[tuple(sorted(affine(t,c))) for c in coarse]
        Fcells=[tuple(sorted(affine(t,f))) for f in fine]
        assert all(all(x.denominator==1 for x in v) for cell in C+Fcells for v in cell)
        tc.update(C);tf.update(Fcells)
        # The affine facet lies on a fixed signed L1 sphere; equal radial
        # directions iff equal affine positions. Count pairwise distinct centers.
        centers=raw_centers(t,coarse,fine);assert len(set(centers))==36
        distinct+=36
        for i,c in enumerate(C):
            key=tuple(sorted(t[:i]+t[i+1:]))
            assert key in [tuple(sorted(w)) for w in combinations(c,3)]
            face_map[key].append((a,i))
        for alpha,f in enumerate(Fcells):
            for face in combinations(f,3):
                fine_map[face].append((a,alpha))
    assert tc==set(T) and tf==set(T2)
    assert all(len(v)==2 for v in face_map.values()) and all(len(v)==2 for v in fine_map.values())
    # For each coarse exterior face, exactly four fine edges across it.
    cross=Counter()
    for face,((a,alpha),(b,beta)) in fine_map.items():
        if a==b:continue
        # The fine cell is pure only at one coarse parent boundary.
        assert len(support[alpha])==len(support[beta])==1
        i,j=support[alpha][0],support[beta][0]
        edge=tuple(sorted(((a,i),(b,j))))
        cross[edge]+=1
    assert set(cross)=={tuple(sorted(v)) for v in face_map.values()}
    assert set(cross.values())=={4}
    n=len(parents)
    return {'parents':n,'coarse_cells':len(tc),'fine_cells':len(tf),
            'local_distinct_center_checks':distinct,'overlap_links':56*n,
            'triple_overlap_fans':8*n,'mixed_triangles':32*n,
            'coarse_exterior_faces':len(face_map),'fine_exterior_edges':sum(cross.values()),
            'pure_interface_checks':16*n}

def qlink(p,i,j):
    d=cal.dot(cal.sub(p[i],p[j]),cal.sub(p[i],p[j])).sqrt()
    return cal.scale(cal.sub(cal.qm(cal.qc(p[j]),p[i]),(1,0,0,0)),1/d)
def interval_loops(local_data):
    coarse,fine,P,support,pure=local_data
    # Four deterministic actual parent representatives per m, rather than an
    # unproved assertion about the radial geometry matching a stereographic toy.
    count=0; max_width=F(0); norm_checks=0
    for m in (1,2,3,4):
        parents=list(slab.intermediate(m,24*m))
        for idx in sorted({0,len(parents)//3,len(parents)//2,len(parents)-1}):
            raw=raw_centers(parents[idx],coarse,fine)
            p=[tuple(cal.I(x)/cal.I(cal.dot(v,v)).sqrt() for x in v) for v in raw]
            links={}
            def q(i,j):
                if (i,j) not in links:
                    links[i,j]=qlink(p,i,j)
                    n=cal.dot(links[i,j],links[i,j])
                    assert n.l<=1<=n.u
                return links[i,j]
            loops=[(i,j,k) for i,j,k in combinations(range(4),3)]
            loops.extend((i,j,4+a) for a,s in enumerate(support) for i,j in combinations(s,2))
            assert len(loops)==36
            for i,j,k in loops:
                H=cal.qm(q(k,i),cal.qm(q(j,k),q(i,j)))
                assert H[0].l<=0<=H[0].u
                n=cal.dot(H,H);assert n.l<=1<=n.u
                sq=cal.qm(H,H)
                assert sq[0].l<=-1<=sq[0].u and all(x.l<=0<=x.u for x in sq[1:])
                # Direct interval check of the unit quaternion chord defect
                # ||H-1||^2 = 2. All intervals must be narrow.
                ds=cal.dot(cal.sub(H,(1,0,0,0)),cal.sub(H,(1,0,0,0)))
                assert ds.l<=2<=ds.u and ds.u-ds.l<F(1,10**12)
                max_width=max(max_width,ds.u-ds.l)
                count+=1
            norm_checks+=len(links)
    return {'representative_actual_parent_blocks':16,'triangle_interval_checks':count,
            'link_unit_interval_checks':norm_checks,'defect_squared_enclosure_width_less_than':'1/1000000000000'}

def main():
    data=local()
    out={'scope':'Affine overlap topology and CAL.524 direct mixed-link diagnostic; arbitrary temporal choices obey analytical fan obstruction. No physical Hamiltonian identification.',
         'local':{'support_histogram':{'1':16,'2':8,'3':8},'links':56,'mixed_triangles':32,
                  'pure_rows_per_coarse_face':data[4],'gram_diagonal':'43/60','gram_lower_from_pure_rows':'1/2',
                  'mixed_mass_floor':'13/60','arbitrary_temporal_fan_norm_floor_squared':'2-sqrt(3)',
                  'direct_CAL_mixed_norm_defect_squared':'2'},
         'meshes':{str(m):mesh_checks(m,data) for m in (1,2,3,4)},
         'interval_checks':interval_loops(data)}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=='__main__':main()
