# P1-ADM supplement — verification and recovery boundary

The baseline is merged PR 35 at `a0f79cabfaba653869f3c3dc55a714cdaf7a5b10`. The branch `research/reverse-reconstruction-geometry-action-closure` pointed at that same commit when inspected. No committed extension or locally recoverable source bundle for the other session was available; its reported results are not counted or rebuilt. Separate draft PR 36 uses provisional P1-ADM.01–05. Main and the other branch were left untouched.

Initial source commit `96d6fcaca0c71b18a2a6202c126599dd745b58c0` passed repository integrity and exact regression, but the scoped Lean run [52953028351](https://github.com/BLZIX989/This-From-That/actions/runs/52953028351) failed on the affine path derivative because a lambda application needed an explicit `change` before rewriting. Corrected content commit `b5b43ac9fb4e7682c65a9d587ee304197cdb17d6` passed archive integrity, full exact regression and the scoped Lean replay in [run 52953805621](https://github.com/BLZIX989/This-From-That/actions/runs/52953805621), jobs 163949648619, 163949771368 and 163949771273 respectively. The inherited REV-003/004 scoped replay also passed. The repository-wide Lean job is separate; do not infer its status from the scoped job.

[Actual compiler log](../../formal/logs/rev-p1-adm-matter-constraints.log) is the stdout segment from job 163949771273 with GitHub timestamp prefixes and wrapper messages removed. All nine explicit reports match the source directives, all using only propext, Classical.choice and Quot.sound; one nonfatal linter note is deliberately preserved. No incomplete proof or custom axiom is in the corrected source. Lean 4.19.0 and the previously pinned Mathlib revision were run on GitHub Actions because Lean was not installed in the local environment. The source SHA-256 is d0c67f189833932186b03a43bf0f8bd665a24157e80a10e2d51c480e3e9cf120.

The independently executable SymPy 1.14.0 [certificate](../../computational/rev-p1-adm/certificate.py) passed 55 checks in two runs, with results JSON and replay log identical. The nonzero supported three-dimensional scalar normal-bracket witness is 529/3175200, and the scalar shift-bracket witness is -47/1512000. The warped spatial slab exhibits bulk variation -3/kappa and opposite compensating surface variation +3/kappa. The exact controls are not proofs of general global functional identities.

Cumulative counts: 49 canonical numbered results and five provisional supplemental results; 232 exact/computational checks (177 inherited + 55), 96 kernel-checked declarations (87 inherited + nine). These counts exclude the other-session reports. Neither Phase I closure nor GCI advancement is asserted. The coupled three-dimensional classical bracket is an analytical derivation under explicit hypotheses; the Lean statements apply to actual weighted interval field variations and their bracket kernels, not the unrestricted ADM manifold phase space.

The user-attached PyR@TE archive SHA-256 is 57a5f2dedec455ed8e217ddc343a2193ea711a02d7a4f8426d0f95ade8f7fbb0, identical to the already registered pyrate-master.zip. The supplied SM3RHN PDF SHA-256 is 4980238feba7a1c12d96a0aa6d0e9cfd59761fb2d94135904598bf543e78abf6. These are attachment fingerprints, not new RG results or new stored copies. Neither the fresh SM/SM3RHN RGE generation nor the other session's comparison to the supplied PDF was duplicated; the inherited archive-backed exact replay did pass. Reconcile the actual previously generated artifacts once available.

Reproduction from repository root:

```sh
python -m pip install sympy==1.14.0
python computational/rev-p1-adm/certificate.py --check computational/rev-p1-adm/results.json
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
python scripts/check_repository.py
(cd formal/lean-4.19 && bash verify.sh)
python manuscripts/reverse-reconstruction/build_adm_matter.py
cd manuscripts/reverse-reconstruction
xelatex -halt-on-error TFT_REV_001_049_P1_ADM_Working_Proofs.tex
xelatex -halt-on-error TFT_REV_001_049_P1_ADM_Working_Proofs.tex
```

The manuscript build appends the new chapter to a hash-verified REV.01–49 source, preserving all earlier mathematical statements and changing only the date/header metadata. The compiled 36-page PDF was visually reviewed; no overfull, missing-character or unresolved-reference warnings in the final build. The uploaded source, exact compiled PDF, actual log and certificates are covered by the evidence ledger. The PDF hash authenticates the archived exact binary, not byte-identical builds on every TeX installation.
