"""Verify the completed four-site tables independently of the archive run."""
import csv
from math import isclose
from pathlib import Path

root = Path(__file__).parent / "results" / "fixed_N4"
def rows(name):
    with (root / (name + ".csv")).open() as file:
        return list(csv.DictReader(file))

def check(x,y):
    if not isclose(float(x), float(y), rel_tol=1e-11, abs_tol=1e-13):
        raise ValueError((x,y))

data = rows("fixed_responses")
energies = rows("sector_energies")
bounds = rows("fixed_separation")
assert (len(data), len(energies), len(bounds)) == (6,8,2)
for rho in (9,64):
    group = {r["channel"]:r for r in data if float(r["rho"])==rho}
    eig = {int(r["sector"]):float(r["E_min"]) for r in energies if float(r["rho"])==rho}
    assert set(eig)==set(range(4)) and eig[0]==min(eig.values())
    check(eig[1],eig[3])
    assert set(group)=={"scalar","vector_staggered","vector_long"}
    for name,r in group.items():
        check(r["N"],4)
        check(r["q"],1 if name=="vector_long" else 2)
        check(r["E0"],eig[0])
        check(r["lambda_phys"],5/6)
        check(r["cutoff_phys"],10/3)
        F,e = float(r["F"]),float(r["conditional_error"])
        check(r["p_lower"],max(0,((425/36)*(F-e)-1)/16))
        check(r["p_upper"],min(1,(425/36)*(F+e)))
        check(r["inverse1_upper"],float(r["probe_norm"])**2/float(r["M1"]))
    v,s = group["vector_staggered"],group["scalar"]
    b, = [r for r in bounds if float(r["rho"])==rho]
    D = float(v["p_lower"])-float(s["p_upper"])
    check(b["resolvent_separation_lower"],D)
    B = float(s["inverse1_upper"])
    for order in (1,2):
        A = float(v[f"moment{order}_energy_weighted"])
        check(b[f"moment{order}_separation_lower"],max(0,1-A/(10/3)**order)-min(1,10*B/3))
    print(rho, "direct lower bound", D, "A2 B^2", A*B**2)
