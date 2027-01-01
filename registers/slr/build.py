"""Rebuild the SLR crosswalk from immutable source rows and later transcriptions."""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LINKS = {
    "613":"paired persistence", "613A":"square penalty finiteBracket",
    "613B":"paired", "613C":"weightedPenalty constantTrial",
    "612":"uniform radii fixedCutoffCounterexample", "612A":"firstMoment distinctSpin",
    "612B":"trialEnergy firstMoment", "612C":"groundCommutator",
    "612D":"localJacobi thirdMoment tail halfMass",
    "A01":"phaseSquare", "150":"normalizedWeight", "162":"witness", "177":"ward", "231":"phaseSquare", "232":"phaseSquare", "233":"phaseSquare", "568":"relativeOrder", "610":"normalizedWeight",
    "042":"invariantRange", "068":"finiteVariance", "069":"finiteVariance quarticSign",
    "071":"inverseDerivative", "121":"twoPole", "122":"twoPole", "123":"taylorRemainder",
    "158":"splitKernel scalarKernel integrateAffine", "263":"filterThird filterLoss",
    "265":"finiteVariance", "266":"survival", "405":"finiteVariance",
    "431":"projectionVariance", "470":"schurEliminate", "479":"mixingExpansion",
    "480":"mixingExpansion", "481":"mixingSpectrum", "564":"inverseDifference",
    "571":"schurEliminate schurResponse", "578":"schurEliminate schurResponse",
    "600":"normRecovery", "602":"splitKernel supportMargin", "603":"scalarKernel",
    "604":"reciprocalMean", "608":"scaling scaledResponse", "609":"probeDifference",
    "610A":"twoSite vectorAlias", "610B":"amgmKernel obstruction",
    "610C":"splitKernel scalarKernel integrateAffine supportMargin",
    "610D":"markovMargin momentThreshold",
    "611":"supportMargin gapless persistence uniformGapless tangentBand tangentMean tangentMargin uniformTangent finiteComparison"
}
entries = {}
for path in [ROOT/"registers/grsm-progress/records/TFT_Spectral_Legendre_Equation_Registry_Extended.csv",
             ROOT/"docs/spectral-legendre/register-supplement.csv"]:
    with path.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src)
        header = next(reader)
        for row in reader:
            k = row[0].removeprefix("TFT-SLR-")
            assert len(row) == 7 and k not in entries and row[3]
            entries[k] = row + ["original row"]

for line in (HERE/"recovered.txt").read_text().splitlines():
    k, title, eq = line.split("|", 2)
    assert k not in entries and eq
    source = "Recovered SLR discussion, tag " + k
    status = "Historical statement"
    note = "Original model assumptions required. See proof notes for scope."
    kind = "transcription"
    if k in ("429", "578"):
        kind = "partial" if k == "429" else "reconstructed Schur expression"
    if k == "602" or k >= "608":
        kind = "stage summary" if k != "602" else "reconstructed from solver"
        source = "reproducibility/" + {"602":"TFT_SLR_608.py", "608":"TFT_SLR_608.py",
            "609":"TFT_SLR_609.py", "611":"slr-611/README.md"}.get(k,"slr-610/PROOFS.md")
        status = "Conditional bound or convention"
        note = "Positive M1 for probabilities. Uniform model hypotheses open."
        if k == "610A":
            status, note = "Operator identity", "N=2 scalar probability undefined"
        if k == "610D":
            note = "A bounds vector second moment, B_s>0 bounds scalar inverse moment"
        if k == "611":
            note = "Vector support above or at 0<=g<c. v<=F_v and F_s<=u."
    entries[k] = ["TFT-SLR-"+k, "Microscopic spectral response", title, eq, status, note, source, kind]

for suffix, title, eq in [
    ("", "Uniform vector survival", r"p_v(R)\ge 1-289(868+384\rho)/(1644R^2)"),
    ("A", "Vector sum rule", r"M_1=-\tfrac43(\langle X\rangle/N+4)"),
    ("B", "Dimer and three-spin bounds", r"1644/289\le M_1\le32/3"),
    ("C", "Local exchange ceiling", r"T\preceq217I,\quad M_{3,X}\le868"),
    ("D", "Electric locality and vector tail", r"M_3\le868+384\rho,\quad R^2(1-p_v(R))\le M_3/M_1"),
]:
    k = "612"+suffix
    entries[k] = ["TFT-SLR-"+k, "Staggered vector", title, eq, "Analytical with integer certificate",
                  "Even N>=6, rho>0, R>0, 608 Hamiltonian. Paired separation open.",
                  "reproducibility/slr-612/proofs.tex", "new derivation"]

for suffix, title, eq in [
    ("", "Paired excess", r"D\ge(425/576)(F_v-16F_s-36/425)"),
    ("A", "Trial identity", r"A=K^2+z^2I,\quad r=f-Ax,\quad F-Q(x)=\langle r,KA^{-1}r\rangle/M_1"),
    ("B", "Paired trial certificate", r"D\ge(425/576)(Q_v-16(Q_s+W_s)-36/425)"),
    ("C", "Energy-weighted residual", r"W_s=\langle r_s,K r_s\rangle/(z^2 M_{1,s})"),
    ("D", "Electronic projected solve", r"(K^2+z^2 I)x=f,\quad F=\langle f,Kx\rangle/M_1"),
]:
    k = "613"+suffix
    entries[k] = ["TFT-SLR-"+k, "Projected response", title, eq,
                  "Numerical benchmark" if suffix=="D" else "Conditional identity or bound",
                  "Two-cell electronic benchmark" if suffix=="D" else "Positive M1, z=5/6. Uniform paired excess open.",
                  "reproducibility/slr-613/proofs.tex", "new derivation"]

ids = ["A01"] + [f"{n:03}" for n in range(1,611)] + ["610"+x for x in "ABCD"] + ["611","612"] + ["612"+x for x in "ABCD"] + ["613"] + ["613"+x for x in "ABCD"]
assert set(LINKS) <= entries.keys() <= set(ids)
lean = (ROOT/"formal/lean-4.19/slr/SLR.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr/Microscopic.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr/Paired.lean").read_text()
names = set(re.findall(r"^theorem (\w+)", lean, re.M))
assert all(set(v.split()) <= names for v in LINKS.values())
with (HERE/"registry.csv").open("w", newline="", encoding="utf8") as stream:
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(header+["Recovery","Lean_components_only"])
    for k in ids:
        row = entries.get(k, ["TFT-SLR-"+k,"","","","Unresolved","Source assignment needed","","gap"])
        out.writerow(row+[LINKS.get(k,"")])
print(len(entries), "populated including twelve subentries,", len(ids)-len(entries), "unresolved,", len(LINKS), "with Lean links")
