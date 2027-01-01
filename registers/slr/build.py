"""Rebuild the SLR crosswalk from immutable source rows and later transcriptions."""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LINKS = {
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

ids = ["A01"] + [f"{n:03}" for n in range(1,611)] + ["610"+x for x in "ABCD"] + ["611"]
assert set(LINKS) <= entries.keys() <= set(ids)
lean = (ROOT/"formal/lean-4.19/slr/SLR.lean").read_text()
names = set(re.findall(r"^theorem (\w+)", lean, re.M))
assert all(set(v.split()) <= names for v in LINKS.values())
with (HERE/"registry.csv").open("w", newline="", encoding="utf8") as stream:
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(header+["Recovery","Lean_components_only"])
    for k in ids:
        row = entries.get(k, ["TFT-SLR-"+k,"","","","Unresolved","Source assignment needed","","gap"])
        out.writerow(row+[LINKS.get(k,"")])
print(len(entries), "populated including four subentries,", len(ids)-len(entries), "unresolved,", len(LINKS), "with Lean links")
