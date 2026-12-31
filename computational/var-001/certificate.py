#!/usr/bin/env python3
"""Exact VAR-001 certificates; Python 3.10+, standard library only.

Run from any directory: python3 certificate.py --check results.json
Without --check, print deterministic JSON. This is not a Lean proof or a
simulation of the full FM.18 many-body Hamiltonian.
"""
import argparse
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from pathlib import Path


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def rank(a, mod2=False):
    """Exact row elimination over Q, or over F2."""
    a = [[int(x) % 2 if mod2 else Q(x) for x in row] for row in a]
    if not a:
        return 0
    h = 0
    for j in range(len(a[0])):
        p = next((i for i in range(h, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[h], a[p] = a[p], a[h]
        if not mod2:
            z = a[h][j]
            a[h] = [x / z for x in a[h]]
        for i in range(h + 1, len(a)):
            z = a[i][j]
            if z:
                a[i] = [(x - z * y) % 2 if mod2 else x - z * y
                        for x, y in zip(a[i], a[h])]
        h += 1
        if h == len(a):
            break
    return h


def tr(a):
    return [list(row) for row in zip(*a)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in tr(b)]
            for row in a]


def zeros(a):
    return all(x == 0 for row in a for x in row)


def boundary(low, high):
    out = [[0] * len(high) for _ in low]
    idx = {s: i for i, s in enumerate(low)}
    for j, s in enumerate(high):
        for p in range(len(s)):
            out[idx[s[:p] + s[p + 1:]]][j] = (-1) ** p
    return out


def simplex_case(facets, k):
    maxdim = max(len(s) for s in facets) - 1
    levels = [sorted({tuple(t) for s in facets
                      for t in combinations(sorted(s), d + 1)})
              for d in range(maxdim + 1)]
    while len(levels) <= k + 1:
        levels.append([])
    n = len(levels[k])
    b_prev = boundary(levels[k - 1], levels[k])
    D = tr(boundary(levels[k], levels[k + 1]))
    B = tr(b_prev)
    # Positive diagonal metric: exact, deliberately nonuniform.
    weights = [i + 1 for i in range(len(D))]
    K = [[sum(w * row[i] * row[j] for w, row in zip(weights, D))
          for j in range(n)] for i in range(n)]
    require(zeros(mm(D, B)), "ordinary nilpotency")
    require(zeros(mm(K, B)), "gauge Hessian null directions")
    rD, rB, rK = rank(D), rank(B), rank(K)
    require(rD == rK, "positive metric kernel")
    return {"cell_counts": [len(s) for s in levels],
            "degree": k, "rank_B": rB, "rank_D": rD,
            "rank_K_weighted": rK, "nullity_K": n-rK,
            "betti_k": n-rD-rB}


def torus_facets():
    vid = lambda x, y: 3*(x % 3) + y % 3
    faces = []
    for x, y in product(range(3), repeat=2):
        a, b, c, d = (vid(x,y), vid(x+1,y), vid(x,y+1), vid(x+1,y+1))
        faces.extend([(a,b,d), (a,c,d)])
    return faces


def ordinary_cases():
    tetra = [(0,1,2,3)]
    sphere = list(combinations(range(4), 3))
    circle = [(0,1), (1,2), (0,2)]
    cases = {
        "filled_triangle": simplex_case([(0,1,2)], 1),
        "unfilled_triangle": simplex_case(circle, 1),
        "tetrahedron_boundary_degree_1": simplex_case(sphere, 1),
        "tetrahedron_boundary_degree_2": simplex_case(sphere, 2),
        "filled_tetrahedron_degree_1": simplex_case(tetra, 1),
        "filled_tetrahedron_degree_2": simplex_case(tetra, 2),
        "periodic_3x3_torus_degree_1": simplex_case(torus_facets(), 1),
        "periodic_3x3_torus_degree_2": simplex_case(torus_facets(), 2),
    }
    expected = [0, 1, 0, 1, 0, 0, 2, 1]
    require([c["betti_k"] for c in cases.values()] == expected,
            "cohomology reference values")
    # Cyclic orientation from VAR.017 (distinct from sorted orientation above).
    p1 = [[-1,0,1], [1,-1,0], [0,1,-1]]
    p2 = [[1],[1],[1]]
    B, D = tr(p1), tr(p2)
    K = mm(tr(D), D)
    require(zeros(mm(p1, p2)) and zeros(mm(K, B)), "cyclic triangle")
    require(K == [[1]*3 for _ in range(3)], "triangle Hessian")
    vectors = [[1,-1,0], [0,1,-1], [1,1,1]]
    eigenvalues = [0,0,3]
    for v, eigen in zip(vectors, eigenvalues):
        require(mm(K, [[x] for x in v]) == [[eigen*x] for x in v],
                "exact triangle eigenvector")
    require(rank(vectors) == 3, "complete eigenbasis")
    # Source J=(1,1,1) is conserved and is in range(K) for filled triangle.
    J = [[1],[1],[1]]
    require(zeros(mm(tr(B), J)), "conserved source")
    require(mm(K, [[Q(1,3)]]*3) == J, "stationary source solution")
    # In the unfilled triangle K=0, same conserved nonzero J has no solution.
    unfilled_K = [[0]*3 for _ in range(3)]
    require(rank(unfilled_K) == cases["unfilled_triangle"]["rank_K_weighted"] == 0
            and not zeros(J), "unfilled harmonic source is obstructed")
    return {"complexes": cases, "cyclic_triangle": {
        "Hessian": K, "spectrum_with_multiplicity": eigenvalues,
        "source": [1,1,1], "stationary_solution": ["1/3"]*3,
        "unfilled_same_source_conserved_but_unsolvable": True}}


# F2^2 vectors encoded as integers 0,1,2,3, addition by XOR.
V4 = [(0,1,2,3), (1,0,3,2), (2,3,0,1), (3,2,1,0)]


def inv(p):
    return tuple(p.index(i) for i in range(len(p)))


def compose(p, q):
    return tuple(p[q[i]] for i in range(len(q)))


def act(p, x):
    return V4.index(compose(compose(p, V4[x]), inv(p)))


def bits(x):
    return [x & 1, (x >> 1) & 1]


def delta_matrix(p, n=5):
    # n-cycle: identity transports except final n-1 -> 0, where transport is p.
    eye = tuple(range(4))
    cols = []
    for x in range(n):
        for b in (1,2):
            g = [0]*n
            g[x] = b
            cols.append([bit for i in range(n) for bit in bits(
                g[(i+1) % n] ^ act(p if i == n-1 else eye, g[i]))])
    return tr(cols)


def twisted_certificate():
    classes = {}
    n = 5
    for p in permutations(range(4)):
        H = [act(p, i) for i in range(4)]
        fixdim = 2-rank(tr([bits(i ^ H[i]) for i in (1,2)]), mod2=True)
        B = delta_matrix(p, n)
        r = rank(B, mod2=True)
        require(r == 2*n-fixdim, "twisted coboundary rank")
        # Exact telescoping D_loop delta = (I+H) at base, in target frame.
        for g in product(range(4), repeat=n):
            edges = [g[i+1]^g[i] for i in range(n-1)] + [g[0]^H[g[-1]]]
            loop = edges[-1]
            for e in edges[:-1]:
                loop ^= H[e]
            require(loop == (g[0]^H[g[0]]), "twisted loop defect")
        # Dual neutral characters: exact kernel dimension, and every nonzero
        # solution on an isolated simple cycle has full support.
        count = 0
        for lam in product(range(4), repeat=n):
            v = [b for x in lam for b in bits(x)]
            if all(sum(a*b for a,b in zip(row,v)) % 2 == 0 for row in tr(B)):
                count += 1
                require(not any(lam) or all(lam), "full cycle support")
        require(count == 2**fixdim, "dual neutral count")
        row = classes.setdefault(str(fixdim), {
            "fixed_dimension": fixdim, "rank_delta": r,
            "neutral_characters": count, "nonzero_neutral_characters": count-1,
            "permutation_count": 0})
        require(row["rank_delta"] == r and row["neutral_characters"] == count,
                "holonomy class invariants")
        row["permutation_count"] += 1
    require([classes[str(i)]["permutation_count"] for i in range(3)] ==
            [8,12,4], "S4 conjugation classes on V4")
    return {"cycle_length": n, "all_S4_permutations": 24,
            "gauge_configurations_checked": 24*4**n,
            "electric_character_configurations_checked": 24*4**n,
            "classes_by_fixed_dimension": classes}


def further_checks():
    # Semidefinite/indefinite metric counterexamples to KB=0 => DB=0.
    require(mm(mm([[1,1]], [[1,0],[0,-1]]), [[1],[1]]) == [[0]],
            "indefinite counterexample")
    require(mm([[1]], [[1]]) == [[1]], "nonzero DB in singular example")
    require(mm(mm([[1]], [[0]]), [[1]]) == [[0]], "singular counterexample")
    # Fixed D factorization: K = D^T (5) D. Rescaling M changes spectrum
    # while preserving nilpotency/gauge invariance.
    D = [[1,1,1]]
    scaled = mm(mm(tr(D), [[5]]), D)
    require(scaled == [[5]*3 for _ in range(3)], "same gauge different scale")
    # Gauge invariance alone need not give factorization through a prescribed D.
    B_fixed, D_fixed = [[1],[0],[0]], [[0,1,0]]
    K_fixed = [[0,0,0],[0,1,0],[0,0,1]]
    w = [[0],[0],[1]]
    require(zeros(mm(D_fixed, B_fixed)) and zeros(mm(K_fixed, B_fixed)),
            "fixed-D gauge compatibility")
    require(zeros(mm(D_fixed,w)) and not zeros(mm(K_fixed,w)),
            "fixed-D factorization obstruction")
    # Ground-state static Rayleigh quotient H=diag(2,5,7), v=(0,1,2).
    K_energy = [0,3,5]
    v = [0,1,2]
    moment = sum(k*x*x for k,x in zip(K_energy,v))
    norm = sum(x*x for x in v)
    t = Q(1,3)
    excess = t*t*moment/(1+t*t*norm)
    direct = (Q(2) + t*t*(5+7*4))/(1+t*t*norm)-2
    require(excess == direct == Q(23,14), "Rayleigh quotient identity")
    require(2*moment == 46, "static directional energy Hessian")
    return {"singular_response_converse_fails": True,
            "indefinite_response_converse_fails": True,
            "scaled_triangle_spectrum": [0,0,15],
            "fixed_D_gauge_compatible_but_no_factorization": True,
            "rayleigh_example": {"H_diagonal": [2,5,7],
                "ground_energy": 2, "v": v, "t": "1/3",
                "energy_excess": str(excess), "directional_hessian": 2*moment}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", type=Path, help="compare against saved JSON")
    args = parser.parse_args()
    result = {"checkpoint": "TFT-VAR-001", "arithmetic": "integer, Q, F2",
              "ordinary": ordinary_cases(), "twisted": twisted_certificate(),
              "additional": further_checks()}
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.check:
        require(args.check.read_text() == output, "saved exact certificate differs")
        print("PASS: TFT-VAR-001 exact certificate matches " + str(args.check))
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
