# P1-CM.01–06 — Chiral spin geometry and coupled matter sources

This is a non-overlapping continuation of merged PRs 38–40 following PR 41. The full [LaTeX proof](../../manuscripts/reverse-reconstruction/TFT_P1_Charged_Matter_Source_Closure.tex) and compiled [PDF](../../manuscripts/reverse-reconstruction/TFT_P1_Charged_Matter_Source_Closure.pdf) derive the associated spin/gauge bundle from specified cocycles, tensor-product transport and curvature, chiral Yukawa source variation, gauge and stress Noether identities, Yang–Mills force cancellation, and the charged Higgs normal bracket. All earlier results and independent physical inputs are preserved.

The two source identities use the same matter action and the inherited mostly-plus signature:
`D_mu J^mu = 0` and `nabla_mu T_m^mu{}_nu = F^a_{nu mu} J_a^mu` on the matter equations with supported variations. Yang–Mills equations give the opposite force, hence total stress conservation as required by REV.54. In the exact witness the gauge current and its off-shell divergence are evaluated directly on a genuinely curved spatial chart. This is not a Lorentzian spinor simulation. Spin structure and principal bundles are independent inputs; full global geometric existence, quantum anomalies and the graded gravity/fermion functional bracket remain open. No fundamental Higgs field is inserted in TFT.

Replay from repository root:

```sh
python computational/rev-p1-matter/certificate.py --check computational/rev-p1-matter/results.json
(cd formal/lean-4.19 && lake env lean rev-p1-matter/ChargedMatter.lean)
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```

32 exact checks passed twice with SymPy 1.14.0. All 11 Lean declarations passed actual Lean 4.19 kernel replay in [run 52980033857, job 164036789341](https://github.com/BLZIX989/This-From-That/actions/runs/52980033857/job/164036789341) at source commit `75688f92fd7bd21ce87dacbbba41e301a380b35e`. The [archived compiler output](../../formal/logs/rev-p1-matter-charged-matter.log) retains one nonfatal linter warning and only the permitted foundational axioms. The exact replay, integrity and fresh PyR@TE regeneration passed the same run. Final-head CI is separate. The full proof is compiled as a five-page standalone supplement rather than rewriting the competing cumulative manuscripts.

## Merge reconciliation

Main at f479503c5e5a55f1f76374094b3ff6f673ddddad had a malformed merged workflow (the geometry and EW job bodies were interleaved) and duplicate conflicting SHA-256 records for shared files. The workflow is reconstructed by retaining the successful PR 39 jobs and appending both complete geometry rebuild jobs from the PR 40 lineage, then adding scoped charged-matter checks. The ledger is deduplicated by path and refreshed for genuinely merged shared files; the prior unique artifact hashes are preserved. No previous proof source is modified. Counts after reconciliation: 58 canonical REV results; the 397/131 subtotal of PR 40 excludes the 279/15 P1-CH and 40/12 RTR-EW supplements. Thus the inherited union has 716 computational checks and 158 Lean declarations, not the sum of the two cumulative totals. The reconciled union plus P1-CM has 748 exact/computational checks and 169 kernel-verified declarations. Phase I remains open and no GCI advancement.
