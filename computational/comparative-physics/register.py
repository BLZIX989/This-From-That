"""Rebuild and validate the scoped comparative indexes, preserving canonical registers."""
import argparse,csv,hashlib,re
from pathlib import Path

SOURCE_NAMES={
 "TFT-SYNC-005":"Pasted text (2)(1).txt",
 "TFT-COMP-001":"Pasted text(20261231-025307).txt",
 "TFT-PHY-001":"Pasted text (2)(3).txt",
 "TFT-COMP-002":"Pasted text(20261231-025515).txt",
 "TFT-SYNC-006-proposal-A":"Pasted text(20261231-025936).txt",
 "TFT-SYNC-006-proposal-B":"Pasted text (2)(4).txt",
}
SOURCE_COUNTS={"TFT-SYNC-005":19,"TFT-COMP-001":111,"TFT-PHY-001":31,"TFT-COMP-002":68}
def scope(identifier):
    family, number=identifier.rsplit('.',1); n=int(number)
    if family=="DYN-C":
        if n<=14:return ("Hamiltonian and constrained dynamics",[1,2,8],"reference; regularity and constraint assumptions")
        if n<=18:return ("Discrete Gauss and cycle space",[2,3,11],"finite graph or Maxwell reference; no propagating identification")
        if n<=24:return ("ADM constraints",[6,8,9,21],"canonical GR reference; continuum constraint closure open")
        if n<=26:return ("ADM signature and positivity obstruction",[6,8,9],"unreduced kinetic form; no direct positive congruence")
        return ("Physical projector transport",[1,2,3],"finite orthogonal projectors; original electronic map open")
    if family=="SM":
        if n<=6:return ("Specified gauge representations",[11,12,13],"representation content supplied")
        if n<=21:return ("Anomaly and hypercharge selection",[12,13,14,20,26],"one family and explicit branches; no generation selection")
        if n<=33:return ("Electroweak Gram and kernel",[15,16,17],"specified Higgs doublet and vacuum; tree level")
        if n<=41:return ("Flavor mass and mixing",[17,18],"specified Yukawa matrices; eigenvalue ordering conventions")
        if n<=46:return ("Neutrino effective operators",[18,26],"chosen extension and matching assumptions")
        if n<=51:return ("Electroweak reference inputs",[17,24],"reported measured inputs or tree-level derived quantities")
        if n<=64:return ("Renormalization and residual",[19,24],"frozen one-loop flow; no thresholds or physical prediction")
        return ("Microscopic nonselection and holonomy",[1,2,11,16,20],"consistency is not physical selection")
    if family=="PHY":
        maps={1:[24],2:[1],3:[1,5],4:[1,5],5:[1,2],6:[2,3],7:[11,16],8:[8,9],9:[21],10:[4,5,22],11:[4,5,22],12:[6,11],13:[3,6],14:[6,8],15:[6,10],16:[4,19],17:[4,5],18:[4,10],19:[4,6]}
        return ("Canonical physics specification",maps[n],"external definition, theorem or candidate framework; source assumptions retained")
    sec=int(family[1:])
    maps={1:[1],2:[1,5],3:[5,7,12],4:[11,16],5:[11,16,20],6:[11,12,13,15,17,18],7:[8,9,10,21],8:[25],9:[11,16,19,20],10:[5,19,20],11:[19],12:[4,6,8],13:[4,5,10],14:[6,8],15:[25],16:[4,19],17:[3,6,8],18:[4,5],19:[4,5,22],20:[4,22],21:[24],22:[24],23:[10,24],24:[25],25:[1,2,3,4],26:[7],27:[2,8,10,22],28:[24]}
    return ("Comparative physical foundations",maps[sec],"external benchmark; see source assumptions and candidate status")

def write_csv(out,name,fields,records):
    with (out/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fields,lineterminator="\n");w.writeheader();w.writerows(records)

def generate(root,out):
    out.mkdir(parents=True,exist_ok=True)
    archive=root/"sources/supplied/comparative-physics"
    bridge_file=root/"docs/gr-sm/bridge-register.csv"
    with bridge_file.open(newline="") as f: bridges={r["bridge_id"]:r for r in csv.DictReader(f)}
    source, equations, crosswalk=[],[],[]
    for doc,filename in SOURCE_NAMES.items():
        p=archive/filename; raw=p.read_bytes()
        digest=hashlib.sha256(raw).hexdigest()
        source.append(dict(document=doc,filename=filename,sha256=digest,bytes=len(raw),archive=str(p.relative_to(root))))
        if doc not in SOURCE_COUNTS:continue
        heading=""; count=0
        for lineno,line in enumerate(raw.decode("utf-8").splitlines(),1):
            if line.startswith("#"):heading=line.strip("# *")
            tags=re.findall(r"\\tag\{([^}]+)\}",line)
            for ident in tags:
                if len(tags)!=1:raise ValueError("multiple equations on one source line")
                theme,nodes,assumptions=scope(ident)
                eq=dict(identifier=ident,document=doc,filename=filename,source_line=lineno,
                        heading=heading,raw_tex=line,source_sha256=digest,
                        classification="comparative reference; source-stated, individual proof status varies",
                        assumptions_scope=assumptions,verification="see verification-register.csv; not blanket verified")
                equations.append(eq)
                for node in nodes:
                    bid=f"GRSM.B{node:02d}"
                    crosswalk.append(dict(identifier=ident,bridge_id=bid,relationship="reference/acceptance target, not equivalence",
                                          scope=theme,existing_anchors=bridges[bid]["registry_anchors"]))
                count+=1
        if count!=SOURCE_COUNTS[doc]:raise ValueError(f"{doc}: expected {SOURCE_COUNTS[doc]}, found {count}")
    ids=[e["identifier"] for e in equations]
    assert len(set(ids))==len(ids)==229
    assert set(ids)=={r["identifier"] for r in crosswalk}
    write_csv(out,"source-manifest.csv",list(source[0]),source)
    write_csv(out,"equation-register.csv",list(equations[0]),equations)
    write_csv(out,"bridge-crosswalk.csv",list(crosswalk[0]),crosswalk)
    print(f"PASS: {len(source)} sources, {len(ids)} unique equation IDs, {len(crosswalk)} bridge routes; all route IDs resolve.")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    generate(args.root,args.out or args.root/"docs/comparative-physics")
