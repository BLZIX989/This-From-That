#!/usr/bin/env python3
"""Route original registry records into bridge obligations; never certify string equivalence."""
import argparse,csv,hashlib,io,json,re,zipfile
from collections import Counter
from pathlib import Path
PARSER=argparse.ArgumentParser()
PARSER.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
PARSER.add_argument("--out",type=Path,default=None)
args=PARSER.parse_args();root=args.root.resolve();out=args.out or root/"docs/gr-sm"
out.mkdir(parents=True,exist_ok=True)
def csv_bytes(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
digests={}
def local(path):
    b=(root/path).read_bytes();digests[str(path)]=hashlib.sha256(b).hexdigest();return csv_bytes(b)
def zipped(arc,member):
    with zipfile.ZipFile(root/arc) as z:b=z.read(member)
    digests[f"{arc}::{member}"]=hashlib.sha256(b).hexdigest();return csv_bytes(b)
A="reproducibility/formal-foundations/TFT_Proof_Series_Reproducibility.zip"
C=zipped(A,"source_registers/URS_MASTER_003_Canonical_Equation_Registry.csv")
P=zipped(A,"source_registers/URS_MASTER_003_Publication_Equation_Index.csv")
D=zipped(A,"source_registers/URS_MASTER_003_Dependency_Matrix.csv")
X=zipped(A,"source_registers/URS_MASTER_003_Equation_Concordance.csv")
K=zipped(A,"source_registers/URS_MASTER_003_Correction_Ledger.csv")
assert len(C)==2290 and len(P)==324 and len(D)==18 and len(X)==2720 and len(K)==18
assert len({x["canonical_id"] for x in C})==len(C)
assert len({x["publication_id"] for x in P})==len(P)
register=local("docs/gr-sm/bridge-register.csv")
ids={r["bridge_id"] for r in register}
graph={r["bridge_id"]:set(filter(None,r["requires"].split(";"))) for r in register}
assert len(ids)==26 and all(d<=ids for d in graph.values())
# Verify DAG: prerequisites precede candidate in an independent topological sort.
todo=dict(graph);order=[]
while todo:
    ready=sorted(x for x,ds in todo.items() if not ds-set(order))
    if not ready:raise AssertionError("cyclic bridge dependencies")
    order.extend(ready)
    for x in ready:del todo[x]
def bs(*nums):return {f"GRSM.B{n:02d}" for n in nums}
phase={
 1:bs(1),2:bs(2,4,5),3:bs(1,3),4:bs(3,6,7),5:bs(1,2,4),
 6:bs(3,6,7,8),7:bs(3,5,7,11,12),8:bs(2,4,5),9:bs(11,14,16),
 10:bs(12,13,14,15,17,18,20,26),11:bs(1,2,3,11,15,16),12:bs(4,7,15,22),
 13:bs(6,7,8,9,10,21,23),14:bs(13,16,17,18,19,20,23,26),15:bs(25),
 16:bs(24),17:bs(24),18:bs(24)
}
roman=["I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI","XVII","XVIII"]
rn={r:i+1 for i,r in enumerate(roman)}
def phase_route(s):
    nums=set()
    for piece in s.split(";"):
        parts=re.split("[-–—]",piece.strip())
        if len(parts)==2 and all(x in rn for x in parts):
            nums.update(range(rn[parts[0]],rn[parts[1]]+1))
        elif piece.strip() in rn:nums.add(rn[piece.strip()])
        else:raise ValueError(f"unknown source routing {s}")
    return set.union(*(phase[n] for n in nums))
def nrange(i,*intervals):return any(a<=i<=b for a,b in intervals)
def pubroute(i):
    # Explicit routing of published blocks, including precise R-number blocks.
    if i==1:return bs(1,4)
    if i<=3:return bs(1)
    if i<=7:return bs(2,4,5)
    if i<=13:return bs(1,3,6)
    if i<=29:return bs(1,2,4)
    if i<=121:return bs(6,7)
    if i<=169:return bs(6,7)
    if i<=188:return bs(3,6,8)
    if i<=191:return bs(4,7,8)
    if i<=195:return bs(3,5,11,12,23)
    if i<=198:return bs(5)
    if i<=200:return bs(11,16)
    if i==201:return bs(12,13,14,20)
    if i==202:return bs(13,15,17,18,26)
    if i<=207:return bs(1,2,3,9,11,15,16)
    if i<=210:return bs(4,22)
    if i<=214:return bs(6,7,9)
    if i<=241:return bs(9,10)
    if i<=260:return bs(9,10,21)
    if i<=275:return bs(16,21)
    if i<=298:return bs(8,9,10)
    if i<=310:return bs(8,21)
    if i==311:return bs(9,23)
    if i==312:return bs(8,9)
    if i==313:return bs(9,16,17,18,21,23,26)
    if i==314:return bs(17)
    if i==315:return bs(26)
    if i<=317:return bs(19,20,23)
    if i<=321:return bs(25)
    return bs(24)
pub={r["publication_id"]:pubroute(int(r["publication_id"][1:])) for r in P}
rows=[]
def add(kind,identifier,source,orig,status,route,matches="",hashval=""):
    assert route and route<=ids
    rows.append({"registry":kind,"id":identifier,"source_anchor":source,
                 "original_phase_or_sector":orig,"original_status":status,
                 "publication_matches":matches,"raw_sha256":hashval,
                 "candidate_bridge_ids":";".join(sorted(route)),
                 "routing_scope":"candidate routing; no new verification"})
for r in P:
    k=r["publication_id"]
    add("URS-publication",k,r["publication_label"] or r["historical_tag"] or f"source line {r['source_line']}",
        r["phase"],"published equation block; no independent proof check",pub[k],
        "",hashlib.sha256(r["raw_tex"].encode()).hexdigest())
for r in C:
    found=re.findall(r"P\d{4}",r["publication_matches"])
    assert set(found)<=pub.keys()
    route=phase_route(r["phase_routing"])
    for m in found:route|=pub[m]
    add("URS-canonical-raw",r["canonical_id"],r["historical_keys"],r["phase_routing"],r["verification_status"],
        route,r["publication_matches"],r["sha256"])
for r in D:
    add("URS-phase",r["phase"],r["result"],r["phase"],r["status"],phase[rn[r["phase"]]])
for r in K:
    add("URS-correction",r["id"],r["topic"],r["phase"],r["status"],phase_route(r["phase"].replace(",",";")) if r["phase"] not in ("all","VI–XVI") else (ids if r["phase"]=="all" else phase_route(r["phase"])))
# Concordance: preserve each occurrence ID and raw canonical linkage. No historical key is a proof of equivalence.
bycanonical={r["id"]:set(r["candidate_bridge_ids"].split(";")) for r in rows if r["registry"]=="URS-canonical-raw"}
for r in X:
    route=bycanonical[r["canonical_id"]]
    add("URS-concordance",r["source_id"],r["canonical_id"]+" | "+r["historical_key"],r["phase_route"],r["review_status"],route,r["publication_matches"],r["historical_source_hash"])
# Existing finite model FM and Bridge B registries; FM.37–39 are working entries, not canonical promotions.
for r in local("docs/registers/04_Bridge_001/FM_reconciliation.csv"):
    i=int(r["id"].split(".")[1])
    route=bs(1,3,6) if i<=4 else bs(1,2,11,12) if i<=13 else bs(1,2,11,15,16) if i<=22 else bs(4,5,6) if i<=26 else bs(2,4,5) if i<=30 else bs(2,4,15,16,22)
    add("FM",r["id"],r["claim"],r["section"],r["disposition"],route)
for r in local("docs/registers/04_Bridge_001/bridge_register.csv"):
    i=int(r["relation"].split(".")[1])
    route=bs(1,2,3,11) if i<=8 else bs(1,4,15) if i<=11 else bs(4,5,6) if i<=16 else bs(2,4,5,16,22) if i<=22 else bs(4,5) if i<=37 else bs(24)
    add("Bridge-001-relation",r["relation"],r["claim"],r["phase"],r["verification_status"],route)
for r in local("computational/c36/TFT_C36_Equation_Register.csv"):
    i=int(r["canonical_id"].split(".")[1])
    route=bs(1,3,6) if i<=4 else bs(1,2,11) if i<=13 else bs(1,2,11,16) if i<=22 else bs(4,5) if i<=33 else bs(4,10,24)
    add("C36",r["canonical_id"],r["role"],r["sector"],r["status"],route)
cardroutes=[bs(4,5),bs(9,21,23),bs(7,9,10),bs(4,7),bs(4,5),bs(1,3),bs(19),bs(5,23),bs(17),bs(3,4),bs(19),bs(4,5,19,20),bs(4,19,20),bs(7,8,9),bs(4,19,20),bs(4,19,20),bs(1,4,24),bs(1,4,24),bs(25),bs(5,25),bs(12,13,20),bs(5,23),bs(5,23)]
for r in local("docs/registers/01_Proof_Series/TFT_claim_cards.csv"):
    add("claim-card",r["card_id"],r["claim"],r["volume"],r["disposition"],cardroutes[int(r["card_id"][1:])])
for i in range(1,30):
    status="Bridge 004 finite auxiliary derivation or stated certificate scope"
    route=bs(15,22) if i<=9 else bs(15,16,22) if i<=28 else bs(2,15,22)
    if i==29:status="finite Kubo–Mori identity under stated fixed-projection hypotheses; source map open"
    add("Bridge-004-SA",f"SA.{i:02d}","TFT_BRIDGE_004_Scalar_Alignment", "finite source response",status,route)
fn=out/"equation-bridge-crosswalk.csv"
with fn.open("w",newline="",encoding="utf-8") as f:
    wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
count=Counter(r["registry"] for r in rows)
stats={"rows":len(rows),"by_registry":dict(sorted(count.items())),
       "raw_groups_with_original_publication_match":sum(bool(r["publication_matches"]) for r in C),
       "bridge_nodes":len(ids),"topological_order":order,"inputs_sha256":digests,
       "scope":"Complete routing of supplied registers; no equation-specific proof or equivalence follows from this index."}
(out/"registry-coverage.json").write_text(json.dumps(stats,indent=2)+"\n")
print(json.dumps({k:v for k,v in stats.items() if k not in ("inputs_sha256","topological_order")},indent=2))
