"""TFT-CAL-001 independent certificate. Standard library only.
All pass/fail inequalities are exact integers or fractions.
Decimal values are for presentation, never for proof decisions.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import comb
from decimal import Decimal, localcontext
from pathlib import Path
import json, hashlib

out = Path(__file__).resolve().parent
checks = {}
def verify(name, assertion):
    if not assertion:
        raise AssertionError(name)
    checks[name] = True

# Independently enumerate the continuum-normalized N=4 lattice kernel.
q = [0,2,4,2]
counts = Counter(sum(x) for x in product(q, repeat=4))
verify("grid_size", sum(counts.values()) == 256)
verify("one_zero_mode", counts[0] == 1)
verify("all_nonzero_multiplicities", all(counts[2*j] == comb(8,j) for j in range(1,9)))
g2, gy, vq2, vl2 = F(13,20), F(9,25), F(3,4), F(1,4)
A, B = g2**2/4, gy**2/4
d = g2**2*gy**2*vq2*vl2/4
verify("coupling_sum", A+B == F(5521,40000))
verify("maximal_misalignment", d == F(41067,16000000))
E = {p: p*(p+A+B) for p in counts if p}
verify("positive_kernel", all(v > 0 for v in E.values()))

# Exact squared ratio: exp(2*DeltaGamma) = product(1+delta/E)^(3*m).
num = den = 1
factors = []
for p,e in sorted(E.items()):
    a0 = e*16000000
    a1 = (e+d)*16000000
    verify(f"integer_lift_{p}", a0.denominator == a1.denominator == 1)
    k = 3*counts[p]
    a0,a1 = int(a0),int(a1)
    num *= a1**k
    den *= a0**k
    factors.append({"p_squared":p, "multiplicity":counts[p], "E":str(e),
                    "numerator":a1,"denominator":a0,"exponent":k})

r = F(num, den)
scale, lo, hi = 10**9, 1054944140, 1054944141
verify("ratio_above_one", num > den)
verify("lower_bracket", F(lo,scale) <= r)
verify("upper_bracket", r <= F(hi,scale))
m,n, u,v = 1,999,99,1
target=(u*n)**2
verify("upper_bracket_misses_430", hi**430 < target*scale**430)
verify("lower_bracket_passes_431", target*scale**431 <= lo**431)
# Independent directly computed full powered comparison, not just brackets.
verify("exact_failure_430", pow(num,430) < target*pow(den,430))
verify("exact_success_431", target*pow(den,431) <= pow(num,431))

# Exact probability/measure nonidentifiability examples.
for nn in (9,999,999999):
    for uu,vv in ((1,99),(1,1),(99,1)):
        ga,ba=uu*nn,vv
        verify(f"odds_arbitrary_{nn}_{uu}_{vv}", F(ga,ga+nn*ba)==F(uu,uu+vv))

# Independent positivity-governance checks: delta*chi(delta) lower
# and delta*chi(0) upper per block; logs bounded by x/(1+x) and x.
chi0=F(3,2)*sum((counts[p]/e for p,e in E.items()),F(0))
chid=F(3,2)*sum((counts[p]/(e+d) for p,e in E.items()),F(0))
verify("positive_stieltjes_bounds", 0<d*chid<d*chi0)
# For target .99, a simple conservative exact bracket using ratio.
with localcontext() as ctx:
    ctx.prec=60
    rr=Decimal(r.numerator)/Decimal(r.denominator)
    action=rr.ln()/2
    rows=[]
    for k in (0,1,100,259,341,430,431,500):
        odds=(action*Decimal(k)).exp()
        prob=odds/(odds+999)
        rows.append({"blocks":k, "aligned_probability":str(prob)})
    decimal_bound={"ratio_squared":str(rr),"action_advantage":str(action),
                   "SPG_lower":str(Decimal((d*chid).numerator)/Decimal((d*chid).denominator)),
                   "SPG_upper":str(Decimal((d*chi0).numerator)/Decimal((d*chi0).denominator)),
                   "required_action":str(Decimal(98901).ln())}
    # Decimal values not used in any proof decisions.

data={"theorem":"TFT-CAL-001","inputs":{"A":str(A),"B":str(B),"delta":str(d),
      "m":m,"n":n,"target_probability":"99/100","grid":"4^4 periodic; omit zero mode"},
      "factors":factors,"exact_ratio":{"numerator_hex":hex(r.numerator),
      "denominator_hex":hex(r.denominator),"numerator_bits":r.numerator.bit_length(),
      "denominator_bits":r.denominator.bit_length(),"lower":f"{lo}/{scale}",
      "upper":f"{hi}/{scale}"},"decimal_display":decimal_bound,
      "probability_curve":rows,"minimum_blocks":431,"checks":checks,
      "pass_count":len(checks)}
(out/"TFT_Calibration_Results.json").write_text(json.dumps(data,indent=2)+"\n")
print(f"{len(checks)} exact checks passed. Minimum 431 independent blocks; 430 fails.")
print(json.dumps(decimal_bound,indent=2))
print(json.dumps(rows,indent=2))
