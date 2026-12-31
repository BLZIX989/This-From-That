# P1-CH verification record

Parent research checkpoint: PR 37, commit c3c24aaac2a6de162a38e19f8695cd3e84d7fe5b (successful run 52958628788). Main is not changed. PR 38 is stacked on PR 37 so its new work can be reviewed separately. The earlier unpushed chart/Bianchi/RGE work is not reproduced or counted.

The [analytical derivation](chiral-tetrad-adm.md) contains six provisional identifiers, P1-CH.01–06, of which .06 is a remaining obligation. The [certificate](../../computational/rev-p1-chiral/certificate.py) was executed twice locally with SymPy 1.14.0, with 279 passing exact tests, archived in [results](../../computational/rev-p1-chiral/results.json) and [replay log](../../computational/rev-p1-chiral/verification.log). The tests cover finite matrix identities, curved-chart identities, exterior-polynomial brackets and nonzero stress and spin-current witnesses; they do not quantify over arbitrary global field configurations.

The [Lean source](../../formal/lean-4.19/rev-p1-chiral/ChiralConstraints.lean) was actually kernel-checked in [run 52960869052](https://github.com/BLZIX989/This-From-That/actions/runs/52960869052/job/163973217564), source commit 9df3848d9fb8800f82f0a4db296222ed34f21454, using Lean 4.19.0 and the repository Mathlib pin. Fifteen declarations passed; the only reported axioms are the permitted propext, Classical.choice and Quot.sound. Three nonfatal linter warnings remain in the [actual compiler log](../../formal/logs/rev-p1-chiral-constraints.log). Local Lean was not available. The source bytes are unchanged in subsequent commits. Run [52961621658](https://github.com/BLZIX989/This-From-That/actions/runs/52961621658) on evidence commit 8acb33223add17005a1ed22531e9fdcfb0a2272b independently passed the integrity, exact replay and scoped chiral Lean jobs; the full Lean job was still running when checked. Any later replay must be verified against its own head commit.

The cumulative [LaTeX source](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_P1_ADM_YM_CH_Working_Proofs.tex) and [46-page working PDF](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_P1_ADM_YM_CH_Working_Proofs.pdf) preserve the preceding equations; the append script checks the predecessor SHA-256. Pandoc and XeLaTeX ran locally; page images were checked for layout and the final compiler output contained no overfull boxes or missing-character warnings. The [SHA-256 ledger](SHA256SUMS) registers the source, exact certificate, log, manuscript and build artifacts.

Replay from repository root with SymPy 1.14.0:

```sh
python computational/rev-p1-chiral/certificate.py --check computational/rev-p1-chiral/results.json
python scripts/check_repository.py
(cd formal/lean-4.19 && lake env lean rev-p1-chiral/ChiralConstraints.lean)
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```

Cumulative evidence: 49 canonical result identifiers and 17 provisional supplemental identifiers, 614 exact/computational checks and 123 Lean declarations. These counts are not a completed 60-checkpoint roadmap or 123 independent physical results. The local polynomial and derivative kernels do not certify an unrestricted functional graded Dirac bracket or full gravity–spin–gauge constraint closure; global spin structure, canonical gravitational reduction, boundary charges and quantum anomalies remain outstanding. Phase I remains open; no new GCI milestone is asserted.
