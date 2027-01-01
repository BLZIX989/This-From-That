"""Conditional inverse-moment bound, using exact rational arithmetic on CSV decimals."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as src:
        yield from csv.DictReader(src)


def margins(v, u, B):
    a = Q(1, 17)
    scalar = Q(425, 36)*u
    direct = (Q(25, 36)*v-a)/(1-a)-scalar
    tangent = (Q(25, 36)*v-a-Q(2, 15)*B)/(Q(12, 25)-a)-scalar
    return direct, tangent


def calculate():
    root = HERE.parent / "slr-610/results"
    moments = {}
    for n, path, field in [(4, "fixed_N4/fixed_responses.csv", "inverse1_upper"),
                           (6, "archive/archive_obstruction.csv", "B_norm2_over_M1")]:
        for r in rows(root / path):
            if int(r["N"]) != n or r["channel"] != "vector_staggered":
                continue
            key = n, Q(r["rho"])
            if key in moments or Q(r[field]) <= 0:
                raise ValueError(key)
            moments[key] = Q(r[field])
    expected = {(n, rho) for n in (4, 6) for rho in (9, 64)}
    for r in rows(HERE / "results/comparison.csv"):
        key = int(r["N"]), Q(r["rho"])
        expected.remove(key)
        B = moments[key]
        direct, tangent = margins(Q(r["vector_F_lower"]), Q(r["scalar_F_upper"]), B)
        if abs(direct-Q(r["single_transform_lower"])) > Q(1, 10**12):
            raise ValueError("611 normalization mismatch")
        yield (*key, B, direct, tangent, max(direct, tangent))
    if expected:
        raise ValueError(expected)


if __name__ == "__main__":
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(["N", "rho", "B_input", "direct", "tangent", "conditional_best_of_two"])
    for n, rho, *values in calculate():
        output.writerow([n, rho, *(format(float(x), ".12f") for x in values)])
