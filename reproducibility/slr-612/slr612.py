"""TFT-SLR-612. Local operator bounds and independent small-ring checks."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
LOW = Q(4, 3) * (Q(81, 17) + Q(33, 17)**2) / 2


def local_exchange():
    """One six-spin path, middle edge 2. Real skew current [X,V] without sqrt N."""
    h = np.zeros((64, 64), dtype=np.int64)
    currents = []
    for i in range(5):
        k = np.zeros_like(h)
        for b in range(64):
            d = ((b >> i) & 1) - ((b >> (i+1)) & 1)
            if d:
                a = b ^ (3 << i)
                k[a, b] = -4 * (-1)**i * d
                if i == 2:
                    h[a, b], h[b, b] = 2, -2
        currents.append(k)
    return h, currents


def comm(a, b):
    return a @ b - b @ a


def local_matrix():
    h, k = local_exchange()
    twice = -comm(sum(k), comm(h, sum(k[1:4])))
    if np.any(twice % 2) or not np.array_equal(twice, twice.T):
        raise ArithmeticError("invalid local double commutator")
    return twice // 2


def minors(shift=217):
    """Fraction-free symmetric elimination. Pivots are the leading minors."""
    a = (shift*np.eye(64, dtype=np.int64)-local_matrix()).astype(object)
    prev = 1
    for i in range(64):
        pivot = a[i, i]
        if pivot <= 0:
            raise ArithmeticError(f"nonpositive minor at {i+1}")
        yield dict(order=i+1, determinant=pivot)
        b = a[i+1:, i+1:]
        numer = pivot*b - np.outer(a[i+1:, i], a[i, i+1:])
        if np.any(numer % prev):
            raise ArithmeticError("non-exact division")
        b[:] = numer // prev
        prev = pivot


def constants(rho):
    if rho <= 0:
        raise ValueError("positive rho required")
    bound = 217
    list(minors(bound))
    m3 = 4*bound + 384*rho
    A = Q(m3)/LOW
    R = 1
    while R*R < 2*A:
        R += 1
    return dict(rho=rho, path_bound=bound, M1_lower=LOW, M1_upper=Q(32, 3),
                M3_upper=m3, weighted_second_upper=A, half_mass_radius=R,
                p_lower=1-A/R**2, F_lower=1/(A+Q(25, 36)),
                raw_p_lower_at_10_over_3=1-A*Q(9, 100))


def solve(n, rho):
    from tft_solver import build
    from scipy.sparse import diags
    from scipy.sparse.linalg import eigsh
    H, states = build(n, rho, 2*n)
    X, ref = build(n, 0, 2*n)
    if states != ref:
        raise ValueError("basis mismatch")
    U = (H-X)/rho
    v = np.array([sum((-1)**x*(2-((b >> (4*x)) & 15).bit_count())
                      for x in range(n)) for b, _ in states])/np.sqrt(n)
    V = diags(v)
    if np.linalg.norm(comm(U, V).data) > 1e-10:
        raise ArithmeticError("electric commutation failed")
    energy, vec = eigsh(H, k=1, which="SA", tol=1e-13,
                        v0=np.random.default_rng(612).normal(size=len(v)))
    e, o = energy[0], vec[:, 0]
    f = v*o
    z = H@f-e*f
    w = H@z-e*z
    m1, m3 = f@z, z@w
    predicted = -4/3*(o@(X@o)/n+4)
    k = comm(X, V)
    def part(a):
        ko = k@o
        return ko@(a@ko) + (k@ko)@(a@o)
    x3, u3 = part(X), part(U)
    if max(abs(m1-predicted), abs(m3-x3-rho*u3), np.linalg.norm(H@o-e*o)) > 1e-8:
        raise ArithmeticError("sum rule failed")
    return dict(N=n, rho=rho, dimension=len(v), E0=e, M1=m1, M1_sum_rule=predicted,
                M3=m3, M3_exchange=x3, M3_electric_unscaled=u3, weighted_second=m3/m1)


def save(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: format(v, ".9f") if isinstance(v, float) else v
                          for k, v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("replay"))
    parser.add_argument("--solve", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    save(args.out/"minors.csv", list(minors()))
    save(args.out/"bounds.csv", [constants(r) for r in (9, 64)])
    if args.solve:
        save(args.out/"rings.csv", [solve(n, r) for n in (2, 4) for r in (9, 64)])
