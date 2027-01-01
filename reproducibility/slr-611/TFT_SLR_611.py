"""Fixed-scale SLR comparison. Run with Python 3.10+ from any directory."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOUR = HERE.parent / "slr-610/results/fixed_N4"
L, C = 5/6, 10/3
CHANNELS = ("scalar", "vector_staggered", "vector_long")


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def kernel(x):
    return 1/(L*L+x*x)


def bounds(lo, hi, floor=0.0):
    """Conditional on support in [floor, infinity) with floor below C."""
    require(0 <= floor < C and 0 <= lo <= hi and lo <= kernel(floor),
            "inconsistent support or response")
    return (max(0., (lo-kernel(C))/(kernel(floor)-kernel(C))),
            min(1., hi/kernel(C)))


def margin(v, s, floor=0.):
    """Vector response lower v, scalar upper s. No clipping."""
    return (v-kernel(C))/(kernel(floor)-kernel(C))-s/kernel(C)


def calculate():
    responses, comparisons = [], []
    for n, data, sectors in (
        (4, FOUR/"fixed_responses.csv", FOUR/"sector_energies.csv"),
        (6, HERE.parent/"TFT_SLR_608_N6.csv", HERE/"sector_N6.csv")
    ):
        rows, energies = read(data), read(sectors)
        require(len(rows)==6, "expected two complete three-channel groups")
        for rho in (9,64):
            group = {r["channel"]: r for r in rows if float(r["rho"])==rho}
            require(set(group)==set(CHANNELS), "missing channel")
            E = {int(r["sector"]):float(r["E_min"]) for r in energies
                 if float(r["rho"])==rho}
            gap = E[n//2]-E[0]
            require(0 < gap < C, "unexpected sector gap")
            by_channel = {}
            for name in CHANNELS:
                r = group[name]
                require(int(r["N"])==n and int(r["ground_m"])==0 and
                        float(r["E0"])==E[0] and float(r["M1"])>0 and
                        int(r["q"])==(1 if name=="vector_long" else n//2),
                        "inconsistent ground or probe")
                if n == 6:
                    # 608 defaults alpha=1 and C_scaled=20, absent from CSV.
                    require(float(r["Lambda"])/6==L and 20/6==C, "scale")
                    F, err = 36*float(r["T"]), 36*float(r["conditional_error"])
                else:
                    require(float(r["lambda_phys"])==L and float(r["cutoff_phys"])==C,
                            "scale")
                    F, err = float(r["F"]), float(r["conditional_error"])
                require(isfinite(F) and isfinite(err) and err>=0, "response")
                lo, hi = max(0., F-err), min(kernel(0), F+err)
                lower, upper = bounds(lo,hi)
                for value, key in [(lower,"p_lower"), (upper,"p_upper")]:
                    require(isclose(value,float(r[key]),abs_tol=1e-12,rel_tol=0),
                            "disagreement with upstream "+key)
                by_channel[name] = (lo,hi)
                responses.append(dict(N=n,rho=rho,channel=name,q=int(r["q"]),
                    lambda_phys=L,cutoff_phys=C,F=F,conditional_error=err,
                    p_lower=lower,p_upper=upper,source="608 x36" if n==6 else "610 direct"))
            v = by_channel["vector_staggered"][0]
            s = by_channel["scalar"][1]
            comparisons.append(dict(N=n,rho=rho,vector_F_lower=v,scalar_F_upper=s,
                single_transform_lower=margin(v,s),estimated_sector_gap=gap,
                if_gap_is_support_floor=margin(v,s,gap)))
    envelopes = []
    for rho in (9,64,"both"):
        group = [r for r in comparisons if rho=="both" or r["rho"]==rho]
        v = min(r["vector_F_lower"] for r in group)
        s = max(r["scalar_F_upper"] for r in group)
        g = min(r["estimated_sector_gap"] for r in group)
        envelopes.append(dict(rho=rho,sizes="4 and 6 only",min_vector_lower=v,
            max_scalar_upper=s,common_lower=margin(v,s),min_estimated_gap=g,
            critical_floor=(max(0.,1/(kernel(C)+(v-kernel(C))*kernel(C)/s)-L**2))**0.5,
            if_common_gap_is_support_floor=margin(v,s,g)))
    return responses, comparisons, envelopes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE/"replay")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for name,rows in zip(("responses","comparison","envelopes"),calculate()):
        write(args.out/(name+".csv"),rows)
    print("Conditional finite-size comparison only. Gap columns require additional support assumptions.")


if __name__=="__main__":
    main()
