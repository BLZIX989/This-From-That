#!/usr/bin/env python3
"""REC-002E: exact ordered edgewise mesh and terminal radial 1-4 flag replay.

Integer barycentric keys certify topology and affine geometry before radial
projection. Analytic bounds and continuum obstruction are not numerical tests.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "computational/bridge-003"))
from geometry_base import regular
from twisted_certificate import projectivity, comp, inv, action, I


def chamber(m, d):
    """Grid Freudenthal simplices contained in 0 <= x1 <= ... <= xd <= m."""
    for a in product(range(m), repeat=d):
        for p in permutations(range(d)):
            x = list(a)
            chain = [tuple(x)]
            for i in p:
                x[i] += 1
                chain.append(tuple(x))
            if all(tuple(sorted(x)) == x for x in chain):
                yield tuple(chain)


def bary(x, m):
    return tuple(b - a for a, b in zip((0,) + x, x + (m,)))


def key(t, lam):
    return tuple((i, a) for i, a in zip(t, lam) if a)


def faces(t):
    return combinations(t, len(t) - 1)


def incidence(tets):
    out = defaultdict(list)
    for i, t in enumerate(tets):
        for f in faces(t):
            out[f].append(i)
    return out


def determinant(a):
    d = len(a)
    return sum(
        (-1) ** sum(p[i] > p[j] for i, j in combinations(range(d), 2))
        * prod(a[i][p[i]] for i in range(d))
        for p in permutations(range(d))
    )


def prod(a):
    p = 1
    for x in a:
        p *= x
    return p


def trans(i, j):
    p = list(I)
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def delta2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b))


def reference(m):
    ts = tuple(chamber(m, 3))
    assert len(ts) == m ** 3
    assert len(set(ts)) == len(ts)
    fs = incidence([tuple(sorted(t)) for t in ts])
    assert set(map(len, fs.values())) <= {1, 2}
    bd = [f for f, inc in fs.items() if len(inc) == 1]
    # Exactly the ordered 2D Freudenthal trace on each coarse face.
    bds = [set() for _ in range(4)]
    for f in bd:
        lambdas = [bary(x, m) for x in f]
        zeros = [i for i in range(4) if all(l[i] == 0 for l in lambdas)]
        assert len(zeros) == 1
        i = zeros[0]
        bds[i].add(tuple(sorted(l[:i] + l[i + 1:] for l in lambdas)))
    target = {tuple(sorted(bary(x, m) for x in t)) for t in chamber(m, 2)}
    assert len(target) == m ** 2
    assert all(x == target for x in bds)
    # Integer determinant, diameter and rainbow color.
    for t in ts:
        a = [[t[j][i] - t[0][i] for j in range(1, 4)] for i in range(3)]
        assert abs(determinant(a)) == 1
        assert max(delta2(x, y) for x, y in combinations(t, 2)) == 3
        assert {sum(x) % 4 for x in t} == set(range(4))
        # Affine centroid decoration: determinant numerators after
        # multiplying all vertex coordinates by 4.  Each child has
        # parent determinant divided by 4: |det| = 4^3 / 4 = 16.
        centroid = tuple(sum(x[i] for x in t) for i in range(3))
        scaled = [tuple(4 * v for v in x) for x in t]
        for i in range(4):
            u = scaled[:]
            u[i] = centroid
            mat = [[u[j][k] - u[0][k] for j in range(1, 4)] for k in range(3)]
            assert abs(determinant(mat)) == 16
    # Exact rational Dirichlet trial: color-parallel vector times the
    # minimum barycentric coordinate of the simplex center. Boundary
    # neighbors have zero field. Common factor (4m)^(-2) cancels.
    amp = [min(sum(bary(x,m)[i] for x in t) for i in range(4)) for t in ts]
    norm = sum(a*a for a in amp)
    assert norm > 0
    energy = sum((amp[inc[0]]-amp[inc[1]])**2 if len(inc)==2 else amp[inc[0]]**2
                 for inc in fs.values())
    from fractions import Fraction
    trial = str(Fraction(energy, norm))
    return ts, len(bd), len(fs)-len(bd), trial


def run_case(coarse, m, ts):
    # Keys shared globally precisely when barycentric coordinates on
    # common coarse faces agree.  Ordered parent vertex ids are essential.
    coarse = [tuple(sorted(t)) for t in coarse]
    coarse_faces = incidence(coarse)
    assert all(len(a) == 2 for a in coarse_faces.values())
    keys = {}
    mid = []
    owner = []
    colors = []
    for j, t in enumerate(coarse):
        for u in ts:
            v = [(key(t, bary(x, m)), sum(x) % 4) for x in u]
            ids = [(keys.setdefault(k, len(keys)), col) for k, col in v]
            ids.sort()
            mid.append(tuple(i for i, c in ids))
            colors.append(tuple(c for i, c in ids))
            owner.append(j)
    assert len(mid) == len(set(mid)) == len(coarse) * m ** 3
    mid_faces = incidence(mid)
    assert len(mid_faces) == 2 * len(mid) and all(len(x) == 2 for x in mid_faces.values())
    cross = defaultdict(int)
    internal = 0
    for f, (u, v) in mid_faces.items():
        if owner[u] != owner[v]:
            parentface = tuple(sorted(set(coarse[owner[u]]) & set(coarse[owner[v]])))
            assert len(parentface) == 3
            cross[parentface] += 1
        else:
            p = projectivity(mid[u], mid[v])
            assert all(colors[v][p[i]] == colors[u][i] for i in range(4))
            internal += 1
    assert set(cross) == set(coarse_faces)
    assert all(c == m ** 2 for c in cross.values())
    # Final radial/affine positive interior split of each small cell.
    # The centroid key is unique to that cell; this is the exact REC-D
    # flag convention in sorted child frames.
    fine, frames = [], []
    nv = len(keys)
    for a, t in enumerate(mid):
        b = nv + a
        for i in range(4):
            c = tuple(sorted(set(t)-{t[i]}|{b}))
            fine.append(c)
            frames.append(tuple(c.index(b if j == i else t[j]) for j in range(4)))
    F = incidence(fine)
    assert len(fine) == len(set(fine)) == 4 * len(mid)
    assert len(F) == 2 * len(fine) and all(len(x) == 2 for x in F.values())
    assert set(mid_faces) <= set(F)
    ni = ne = 0
    flags = {}
    for f, (u, v) in F.items():
        p = comp(inv(frames[v]), comp(projectivity(fine[u], fine[v]), frames[u]))
        if u//4 == v//4:
            assert p == trans(u%4, v%4)
            ni += 1
            flags[u,v] = p
            flags[v,u] = inv(p)
        else:
            assert p == projectivity(mid[u//4], mid[v//4])
            ne += 1
    assert ni == 6 * len(mid) and ne == len(mid_faces)
    triangles = roots = 0
    for a in range(len(mid)):
        for i in range(4):
            hol = []
            for j,k in combinations([j for j in range(4) if i != j], 2):
                u,v,w = (4*a+s for s in (i,j,k))
                p = comp(flags[w,u], comp(flags[v,w], flags[u,v]))
                assert p == trans(j,k)
                hol.append(action(p))
                triangles += 1
            assert [g for g in range(4) if all(p[g] == g for p in hol)] == [0]
            roots += 1
    return {
        "coarse_cells": len(coarse),
        "coarse_faces": len(coarse_faces),
        "subdivided_faces_per_coarse_face": m ** 2,
        "intermediate_vertices": nv,
        "intermediate_cells": len(mid),
        "intermediate_internal_flat_color_edges": internal,
        "intermediate_cross_coarse_faces": sum(cross.values()),
        "fine_cells": len(fine),
        "fine_dual_edges": len(F),
        "exterior_projectivities_preserved_from_intermediate": ne,
        "internal_edges": ni,
        "based_transposition_holonomies": triangles,
        "roots_with_only_zero_parallel_V4_label": roots,
        "derived_F2_delta_rank": 2 * len(fine),
        "dimensionless_charge_floor_inherited": 1,
    }


def main():
    base = {
        "5-cell": list(combinations(range(5), 4)),
        "16-cell": [tuple(2*i+s[i] for i in range(4)) for s in product(range(2), repeat=4)],
        "600-cell": regular(),
    }
    out = {
        "scope": "Exact integer affine ordered mesh, common face traces, final positive interior split, induced flag and V4 holonomies. Rank and floor are analytical corollaries; no physical Hamiltonian or continuum numerical fit.",
        "reference": {},
        "complexes": {},
    }
    for m in (1, 2, 3, 4, 8):
        ts, bd, it, trial = reference(m)
        out["reference"][str(m)] = {
            "tetrahedra": len(ts), "boundary_triangles": bd, "interior_triangles": it,
            "absolute_integer_parent_determinant": 1,
            "absolute_scaled_centroid_child_determinant": 16,
            "maximum_squared_chamber_diameter_times_m_squared": 3,
            "single_parent_color_parallel_dirichlet_trial_quotient": trial,
        }
        for name, tets in base.items():
            if m <= 2 or (m <= 4 and name != "600-cell"):
                out["complexes"][f"{name}/m={m}"] = run_case(tets, m, ts)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
