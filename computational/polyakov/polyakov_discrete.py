"""Exact rational discrete Euclidean Polyakov/Dirichlet benchmark.

Fixed positive conductances are prescribed; no dynamical worldsheet metric,
Weyl invariance or microscopic TFT derivation is established by this script.
"""
from fractions import Fraction


def energy(vertices, edges, tension=Fraction(1)):
    total = Fraction(0)
    for i, j, w in edges:
        assert i != j and w > 0
        diff = [a - b for a, b in zip(vertices[i], vertices[j])]
        total += Fraction(w) * sum(x * x for x in diff)
    return Fraction(tension, 2) * total


def laplacian(n, edges):
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i, j, w in edges:
        w = Fraction(w)
        L[i][i] += w
        L[j][j] += w
        L[i][j] -= w
        L[j][i] -= w
    return L


def gradient(vertices, edges, tension=Fraction(1)):
    L = laplacian(len(vertices), edges)
    return [
        [
            Fraction(tension) * sum(
                L[i][j] * vertices[j][k] for j in range(len(vertices))
            )
            for k in range(len(vertices[0]))
        ]
        for i in range(len(vertices))
    ]


def tests():
    F = Fraction
    edges = [(0, 1, F(1)), (1, 2, F(1)), (2, 0, F(1))]
    X = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    assert energy(X, edges) == F(2)
    assert gradient(X, edges) == [
        [F(-1), F(-1)], [F(2), F(-1)], [F(-1), F(2)]
    ]
    L = laplacian(3, edges)
    assert all(sum(row) == 0 for row in L)
    assert all(
        sum(g[k] for g in gradient(X, edges)) == 0 for k in range(2)
    )
    translation = (F(3, 7), F(-11, 13))
    Xt = [tuple(a+b for a,b in zip(x, translation)) for x in X]
    assert energy(Xt, edges) == energy(X, edges)
    Xr = [(-x[1], x[0]) for x in X]
    assert energy(Xr, edges) == energy(X, edges)
    D = [(F(1, 3), F(0)), (F(0), F(-2, 5)), (F(-1, 7), F(4, 9))]
    for t in [F(-2), F(0), F(1, 2), F(3)]:
        Xnew = [
            tuple(x[k] + t*d[k] for k in range(2))
            for x, d in zip(X, D)
        ]
        g = gradient(X, edges)
        linear = sum(
            g[i][k] * D[i][k] for i in range(3) for k in range(2)
        )
        assert energy(Xnew, edges) == (
            energy(X, edges) + t*linear + t*t*energy(D, edges)
        )
    print("PASS: exact energy, variation, null mode, "
          "translations, rotations, quadratic identity")


if __name__ == "__main__":
    tests()
