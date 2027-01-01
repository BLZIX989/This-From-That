#!/usr/bin/env python3
"""Lossless ID-preserving archival register plus local display aliases.
Formula strings are compact LaTeX transcriptions, not equivalence certificates.
"""
from pathlib import Path
import csv, hashlib, io, argparse, re
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
LEGACY=ROOT/"registers/grsm-progress/records/TFT_Spectral_Legendre_Equation_Registry_Extended.csv"
SUPP=ROOT/"docs/spectral-legendre/register-supplement.csv"
def source(path):
    return list(csv.DictReader(path.open(encoding="utf-8-sig",newline="")))
def ids(s):
    return set(int(x) for x in s.split())
# The local numbering is explicitly NOT an assignment of SLR-001--290.
targets=ids("20 53 54 73 79 183 186 187 188 189 196 197 199 200 213 221 230 233 235 239 245 289")
hypotheses=ids("3 19 32 44 55 56 57 67 70 72 80 88 105 108 109 171 178 180 201 202 229 243 244 248")
conditional=ids("8 45 46 58 60 61 62 63 64 65 66 74 87 89 90 91 92 93 94 101 102 103 104 106 190 191 192 193 198 214 215 216 217 218 231 232 234 236 237 240 241 242 246 247 251 258 259 260 261 268 269 270 271 272 273 275 276 277 278 279 280")
notes={
9:"Historical expression subtracts one ground vector; for degenerate ground use entire ground projector as in SLR-611.005. Inverse moments on positive spectrum.",
12:"Only on appropriate spectral domain, no zero-energy component for negative powers.",
19:"Hypothesis, not established for full original electronic H.",
20:"Unfiltered third moment remains open; filtered bound does not imply it.",
32:"Gauge action commutes with H and Q.",
42:"Filter multiplier maximum at E=Lambda.",
53:"Open microscopic survival target.",
54:"Stronger uniform hypothesis; asymptotic bound suffices eventually.",
55:"Exclude entire ground eigenspace if degenerate.",
67:"Projected witness uses same source/H or requires independent transfer proof.",
70:"Original electronic bound is not inherited from reduced sector.",
72:"Upper O(h) alone insufficient; lower bound 73 required.",
86:"For 0<=E<=R.",
100:"E>0 or continuous extension.",
105:"Fixed-cutoff continuum convergence hypothesis.",
106:"Requires fixed-cutoff limits and uniform first-moment upper bound.",
107:"Independent Gaussian reference, not electronic equivalence.",
119:"Fixed winding branch, near zero twist.",
121:"Sources removed and reference metric static.",
145:"Retained earlier target, FALSE for conserved gapless density; see 149. Not generally valid for all massive probes either.",
149:"Exact reference counterexample to source-independent causal moment identity.",
165:"Inverse quadratic form on range of chi^(1/2); infinite off form domain. Zero modes separate.",
166:"Only on appropriate invertible response domain.",
167:"Invertible response subspace.",
176:"Gaussian bounded multiplier embedding and convex conjugacy.",
180:"Imposed reference causal equality, not microscopic derivation.",
183:"Microscopic common-cone target, not proved by imposed D.",
190:"Dependency schematic: moment bounds must be independently demonstrated, not implied by H alone.",
192:"Fixed-L limits required; see 106. No unfiltered M3 or locality claim.",
193:"Reference matching alone in one sector insufficient for cross-sector universality.",
208:"For sufficiently large N, argument k_phys/(2N) in [0,pi/2].",
209:"Fixed nonzero s, alpha,k_phys; sufficiently large N.",
213:"Uniform finite-momentum microscopic compressibility input, not thermodynamic convexity alone.",
221:"Required form bound on positive excitation space.",
227:"Minimum excitation in the measured sector; inequality gives upper NOT lower bound on M0.",
228:"Requires positive gap.",
229:"a=2/3 scoped to SLR-245 reduced matter-electric model, not full electronic H.",
235:"Alternative sufficient microscopic input.",
237:"a=2/3 only under reduced model hypotheses.",
239:"Mean source energy, NOT just lowest excitation.",
245:"Independent source-visible residue floor.",
248:"All three bounds are hypotheses on same source.",
266:"No atom at E=0, positive finite inverse moment.",
274:"Necessary consistency via spectral Cauchy–Schwarz.",
277:"a=2/3 is reduced-model-specific.",
280:"Conditional on all three moment bounds and fixed-cutoff convergence for reconstruction.",
286:"Nonzero positive-energy finite measure.",
289:"Open electronic limit; do not promote finite benchmarks.",
290:"Projected solve on positive subspace, not unresolved zero modes."
}
def form(n):
    return "SLR-A01" if 107<=n<=185 or 281<=n<=287 else ("SLR-264" if 201<=n<=221 else "SLR-265" if 222<=n<=247 else "SLR-266" if 248<=n<=280 or 288<=n<=290 else "SLR-263")
def status(n):
    if n==145:return "Refuted for conserved density probe"
    if n in targets:return "Open target / required microscopic input"
    if n in hypotheses:return "Definition or hypothesis"
    if n in conditional:return "Conditional implication"
    if form(n)=="SLR-A01":return "Constructive reference identity or hypothesis"
    return "Analytical identity / scoped derivation"
def read_numbered(path,expected):
    rows=[(int(l.split("|",1)[0]),l.split("|",1)[1]) for l in path.read_text().splitlines() if l.strip()]
    assert [n for n,_ in rows]==list(range(1,expected+1))
    return rows
def build():
    fields=["record_id","canonical_or_topic_id","source_equation_label","equation_latex","status","scope_and_corrections","source"]
    rows=[]
    def add(*a):rows.append(dict(zip(fields,a)))
    for r in source(LEGACY):
        add(r["Registry_ID"],r["Registry_ID"],"",r["Equation_LaTeX"],r["Mathematical_Status"],r["Conditions_and_Notes"],str(LEGACY.relative_to(ROOT))+"; "+r["Provenance"])
    assert len(rows)==262
    for r in source(SUPP):
        add(r["Registry_ID"],r["Registry_ID"],"",r["Equation_LaTeX"],r["Mathematical_Status"],r["Conditions_and_Notes"],str(SUPP.relative_to(ROOT)))
    for n,eq in read_numbered(HERE/"chat_equations.txt",290):
        add(f"TFT-SLR-CHAT.E{n:03}", "TFT-"+form(n),str(n),eq,status(n),notes.get(n,"Source-scoped; see analytical manuscript and reconciliation."),"Dec 31 chat, consolidated equations 1–200 and 201–290; compact transcription")
    for n,eq in read_numbered(HERE/"611_equations.txt",23):
        st="Open microscopic target" if n in {13,19,23} else "Hypothesis (not derived)" if n in {8,10,20,21} else "Conditional theorem" if n in {15,18,22} else "Definition or scoped identity"
        nt="Use whole ground eigenspace projector and physical source; candidate normalization not transferred without proof." if n in {5,10,12,13} else "Finite measure, positive M_-1,M0,M1; see proof." if n in {15,18,22} else "Original H and source hypotheses apply."
        add(f"TFT-SLR-611.E{n:02}","TFT-SLR-611",str(n),eq,st,nt,"Dec 31 chat, proposed TFT-SLR-611 equations 1–23")
    for ln in (HERE/"upstream_equations.txt").read_text().splitlines():
        if ln.strip():
            ident,topic,eq,st,nt=ln.split("|",4)
            add(ident,topic,"",eq,st,nt,"reproducibility/slr-610/PROOFS.md (merged PR #48); compact transcription")
    for ln in (HERE/"611_supplement.txt").read_text().splitlines():
        if ln.strip():
            ident,topic,eq,st,nt=ln.split("|",4)
            add(ident,topic,"",eq,st,nt,"SLR-611 proof manuscript, supplemental derivations in this reconciliation")
    assert len(set(r["record_id"] for r in rows))==len(rows)
    out=io.StringIO(newline=""); w=csv.DictWriter(out,fieldnames=fields,lineterminator="\n");w.writeheader();w.writerows(rows)
    return out.getvalue(),len(rows)
def main():
    a=argparse.ArgumentParser();a.add_argument("--check",action="store_true");args=a.parse_args()
    output,count=build();target=HERE/"TFT_SLR_Canonical_Equation_Registry.csv"
    if args.check:assert output.encode()==target.read_bytes()
    else:target.write_bytes(output.encode())
    print(f"{count} unique record IDs; 262 inherited canonical rows, 5 topic rows, 313 chat display equations; upstream supplemental equations separately labeled")
if __name__=="__main__":main()
