# TFT–EXEC–001 — Research execution expansion

**Purpose:** increase the research program's mathematical reach and reproducibility, not its raw equation count. This layer does not replace the native registers or change model hypotheses. All 51 existing strategic work packages now have distinct executable experiments, attainable deliverables and a falsifier or stop criterion. Their original acceptance conditions and dependencies are preserved.

## Daily research loop

1. Select an explicit package and model scope. Inspect the original native records (including counterexamples).
2. Run the package-local experiment with pinned inputs; preserve rational/interval witnesses and negative results. Use the independent exact verifier for small certificates, sparse certified Krylov/signed factors for large ones.
3. Derive the relevant theorem under quantified hypotheses; record whether it is finite, a priori uniform, eventually uniform, an analytic limit, or a physical matching statement. Record units, parameter origin, and precisely what is not derived.
4. Add formal Lean proofs where justified; distinguish scalar/certificate facts from verified functional analysis, operator or physical theorems.
5. Add scoped evidence metadata and hashes. A passing CI job does not itself discharge all hypotheses. Promote native status only after a separate review demonstrates the original acceptance criteria and actual prerequisites (or documents a genuinely different proof route).
6. Rebuild the execution dashboard and run repository integrity checks.

## Interfaces

    python scripts/research_frontier.py
    python scripts/research_frontier.py --check
    python scripts/research_frontier.py --package MAP.12
    python scripts/research_frontier.py --target MAP.26

The package command also retrieves routed native source rows, retaining original source status, source path and line. The target command returns the topological ancestor set from the proposed research graph; these are sequencing links, not theorem implications.

- [Generated research dashboard](../../docs/execution/README.md)
- [51 calculation contracts](../../docs/execution/contracts.csv)
- [Machine-readable dependency/contract graph](../../docs/execution/frontier.json)
- [Native source crosswalk](../../docs/proof-obligations/obligation-source-index.csv)
- [Evidence ledger](evidence.json), with [generated content hashes](../../docs/execution/evidence-index.json)
- [Exact-certificate manuscript (PDF)](../../manuscripts/execution/TFT_EXEC_001A_Exact_Certificates.pdf) and [LaTeX](../../manuscripts/execution/TFT_EXEC_001A_Exact_Certificates.tex)
- [Exact certificate kernel and derivation](../../computational/exact-certificates/README.md)
- [Lean companion](../../formal/lean-4.19/execution-001a/ExactCertificate.lean)
- [New scoped equation records](../../registers/execution/001a-equation-register.csv)

## Research priorities

| Horizon | Mathematical objective | Acceptance boundary |
|---|---|---|
| Foundation | MAP.00–03 canonical provenance, exact dynamics/action and physical projector | Uniform bounds, not fixed-size agreement |
| Continuum gap | MAP.06, 11–13 and 14–21 | All-mesh normalized bound or dense-source window, actual FM.18 interacting source dictionary, common clock |
| Geometry/gauge | MAP.04–10, 22–24 | Dynamical geometry and gauge selection; regulator limit; obstruction tests retained |
| Independent reverse physics | MAP.28–32 | Mathematical reference targets distinct from microscopic emergence |
| Meeting point | MAP.25–27 | Nontrivial positive continuum state, full source dictionary, nondegenerate common causal cone |
| Physical unification | MAP.33–42 | GR constraints, SM gauge/chirality/flavor, quantum dynamics, identifiable parameters and withheld predictions |
| Independent problem tracks | MAP.43–49 | Official mathematical hypotheses; no finite-certificate-to-Millennium promotion |
| Archival recovery | MAP.50 | Preserve unresolved slots as unresolved until an actual source is recovered |

The graph ranks structural downstream leverage only (not probability of success, expected duration or proof completion). The evidence ledger begins with six explicit, scoped records; it supplements the full native source crosswalk instead of attempting an unreliable automated inference of theorem status from archive filenames.

## Current executable expansion
The exact dense rational certificate kernel provides PSD/rank, negative-form witnesses, Hermitian realification, generalized lower bound, complete kernel/complement verification, and adaptive rational Euclidean Gram decay. Nine new equation IDs describe these reusable mathematics. Its synthetic tests are not microscopic evidence; the MID–001H certified finite data remain distinct.

[GitHub verification](https://github.com/BLZIX989/This-From-That/actions/runs/53233867700) passed both the exact regression job (14 tests plus 343 cases) and Lean 4.19 compilation (six declarations, standard axiom reports). See [verification details](verification-result.json) and [archived Lean reports](lean-axioms.log). The next scientific goal remains MID–001I, an all-mesh reference lower bound or rigorously justified countersequence, while pursuing MAP.02–03 and actual interacting gates in parallel as research tracks. The scope remains “unity without degeneracy”; no new GCI milestone, continuum mass gap, calibrated constant, or physical prediction is asserted by infrastructure additions.
