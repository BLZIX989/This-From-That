"""Create exact Phase-I certificate log from observed successful CI (not synthetic logs)."""
import csv, hashlib, json, re, sys
from pathlib import Path
from collections import Counter
ROOT=Path.cwd()
D=ROOT/"research/MILL/phase-I/2027-01-01"
INPUT=json.loads((D/"input-manifest.json").read_text())
with (D/"declaration-audit.csv").open(newline="") as f:
    AUDIT=list(csv.DictReader(f))
EXPECTED=[r["declaration"] for r in AUDIT]
ALLOWED=set(INPUT["allowed_axioms"])
REPORT=re.compile(r"^'(TFT\.Millennium\.[^']+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$")
TS=re.compile(r"^\d{4}-\d\d-\d\dT\S+Z ")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(x,msg):
    if not x:raise ValueError(msg)
def extract(lines):
    reports=[]
    for line in lines:
        m=REPORT.fullmatch(TS.sub("",line))
        if m:
            name=m[1]; axioms=[x.strip() for x in (m[2] or "").split(",") if x.strip()]
            require(set(axioms)<=ALLOWED, f"Unapproved axioms: {name}: {axioms}")
            reports.append((name,axioms,TS.sub("",line)))
    require([r[0] for r in reports]==EXPECTED, "Missing, duplicate or reordered declarations")
    return reports
def main():
    log=Path(sys.argv[1]); meta=json.loads(Path(sys.argv[2]).read_text())
    require(meta["conclusion"]=="success","CI job did not succeed")
    require(meta["head_sha"]==sys.argv[3],"Wrong CI source commit")
    lines=log.read_text().splitlines()
    reports=extract(lines)
    require(not any(re.search(r"millennium/.*error:|TFT\.Millennium.*sorryAx",x) for x in lines),"Millennium source errors")
    version=[TS.sub("",x) for x in lines if re.search(r"Lean \(version 4\.19\.0",x)]
    require(version,"Missing pinned Lean version")
    completion=[TS.sub("",x) for x in lines if re.search(r"Verified \d+ independent source versions and their explicit axiom reports\.",x)]
    require(len(completion)==1,"Missing aggregate verification success")
    checked=[TS.sub("",x) for x in lines if re.search(r"Checking millennium/\w+\.lean$",x)]
    require(len(checked)==8 and len(set(checked))==8,"Expected eight distinct source replays")
    for f,h in INPUT["inputs_sha256"].items():
        require(sha(ROOT/f)==h, f"Input changed: {f}")
    excerpt=[x for x in lines if re.search(r"millennium/|TFT\.Millennium|Lean \(version 4\.19\.0|Verified \d+ independent source versions",x)]
    (D/"fresh-ci-excerpt.log").write_text("\n".join(excerpt)+"\n")
    (D/"lean-millennium-axioms.log").write_text("\n".join(r[2] for r in reports)+"\n")
    result=dict(schema=1,source_commit=meta["head_sha"],run_id=meta["run_id"],job_id=meta["id"],job_url=meta["html_url"],job_conclusion=meta["conclusion"],lean_version=version,mathlib_commit=INPUT["mathlib"],completion=completion[0],checked_files=checked,verified_declarations=[{"name":r[0],"axioms":r[1],"source_sha256":a["sha256"]} for r,a in zip(reports,AUDIT)],full_decoded_job_log_sha256=sha(log),input_manifest_sha256=sha(D/"input-manifest.json"),exact_replay_sha256={p:sha(ROOT/p) for p in ["reproducibility/MILL/replay.py","reproducibility/MILL/results.json"]},archived_log_sha256={p:sha(D/p) for p in ["fresh-ci-excerpt.log","lean-millennium-axioms.log"]},scope="All nineteen scoped Lean statements only; no unresolved Millennium theorem, no microscopic refinement or continuum construction.")
    (D/"verification-result.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Verified",len(reports),"declarations from job",meta["id"])
if __name__=="__main__":main()
