#!/usr/bin/env python3
"""Exact integer replay of the antipodal standard-sector geometry prerequisites."""
import json
from itertools import permutations,combinations
from replay import mesh,p
def main():
    for f in permutations(range(4)):
        image=[p.partitions.index(tuple(sorted(tuple(sorted((f[i],f[j]))) for i,j in x))) for x in p.partitions]
        assert (-1)**sum(image[i]>image[j] for i,j in combinations(range(3),2))==p.parity(f)
    out={'flag_determinant_checks':24,'meshes':{}}
    for m in (1,2,3,4,5):
        raw,edges=mesh(m);ids={x:i for i,x in enumerate(raw)}
        a=[ids[p.scale(x,-1)] for x in raw];r=[ids[p.qc(x)] for x in raw]
        ed={}
        for x,y,f in edges:
            ed[x,y]=f;ed[y,x]=tuple(f.index(i) for i in range(4))
        for (x,y),f in ed.items():
            assert ed[a[x],a[y]]==f
            assert p.qm(p.qc(raw[a[y]]),raw[a[x]])==p.qm(p.qc(raw[y]),raw[x])
            assert p.dot(raw[a[y]],raw[a[x]])==p.dot(raw[y],raw[x])
        for x in range(len(raw)):
            assert a[a[x]]==x and a[r[x]]==r[a[x]]
            # Colors preserved, so cluster indexing and frame order are preserved.
            assert a[x]%4==x%4 and r[x]%4==x%4
        for x in range(0,len(raw),4):
            d=p.det(raw[x:x+4]);assert d
            assert p.det([raw[a[x+j]] for j in range(4)])==d
            assert p.det([raw[r[x+j]] for j in range(4)])==-d
        out['meshes'][str(m)]={'directed_antipodal_link_checks':len(ed),'cell_involution_checks':len(raw),'cluster_orientation_checks':len(raw)//4}
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
