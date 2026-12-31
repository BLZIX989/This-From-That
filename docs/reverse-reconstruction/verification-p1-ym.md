# P1-YM verification and provenance

Baseline main `24eced4538e7c96f3582de2b41c2bbba75da7ec7` includes merged PR 36 and the two user-added notes. Draft PR 37 uses P1-YM.01–06, preserving previous identifiers and the other session's branch. The notes were read and are retained unchanged. SHA-256 of Gauss's Law.pdf: 60cfc78f63981be41f4a06939c61bb7422f8ec298610d4311834c8a15e2064cd; TFT_Gauge_Modular_Gravity.pdf: 7babea9181df747fbfb03913bf33dca8c9c22061759cd84b321d1a1997f364d5. Gauss constraint boundary matching and modular equilibrium are distinct hypotheses. No reproduction of prior RGE generation or geometric closure work.

Initial commit `2d6a488d05676a49b44e1efd6e05403b355246f1` passed 11 Lean declarations in [run 52957576403](https://github.com/BLZIX989/This-From-That/actions/runs/52957576403), job 163962351434. Strengthened source commit `f553c4901f4f01bb04d14707fc362d49a7baeb86` passed 12 declarations, including the actual local infinitesimal curvature Fréchet-derivative theorem, in [run 52958125901](https://github.com/BLZIX989/This-From-That/actions/runs/52958125901), scoped job 163964188645. Archive integrity, exact repository regression, inherited scoped ADM and REV-003/004 jobs also passed; the separate repository-wide Lean job was still running when checked. The log is stdout of the actual scoped run with timestamp prefixes removed. No incomplete proof, unauthorized axiom or linter warning in that scoped compiler output. Lean 4.19.0 and the pinned Mathlib configuration run through GitHub Actions because local Lean is not installed.

Source SHA-256: e87018497bc7eeea4421887e5a9941cbb7993b3d528764b7a7fac0251ff5125b. All reports use only propext, Classical.choice and Quot.sound (some use fewer). The Lean statements are actual local Fréchet calculus, commutator and finite pairing identities, not a kernel proof of the global ADM functional-Poisson algebra.

SymPy 1.14.0 certificate: 103 passing exact checks, independently replayed twice locally and passed repository exact regression. Nonzero witnesses: Gauss–Gauss bracket -1/132300; covariant shift–shift bracket -127/63504000; its Gauss curvature contraction -187/12700800; shift–lapse Gauss correction 37/330750; normal–normal bracket 247/31752000. Electric density 127/48 and magnetic density 417109/165888 at the specified rational point are synthetic exact witnesses, not physical parameter measurements. Explicit nonzero shift spacetime projections and all nine spatial stress response components independently match the canonical metric derivative. The full analytical normal and covariant shift brackets use the inherited vacuum result and stated support assumptions; the exact witnesses are matter-sector polynomial tests, including metric variation, not a proof of full metric functional closure.

Counts: 49 canonical result identifiers plus 11 provisional supplemental results (five P1-ADM, six P1-YM); 335 cumulative computational checks (232 + 103); 108 kernel-checked declarations (96 + 12). These are not the 60 primary roadmap checkpoints. The 41-page source appends this supplement to hash-verified REV.01–49/P1-ADM TeX; no earlier mathematical statements altered. Final PDF visually inspected, no overfull or missing-character diagnostics in the final log. No Phase I closure or GCI advancement.

Replay:

```sh
python -m pip install sympy==1.14.0
python computational/rev-p1-ym/certificate.py --check computational/rev-p1-ym/results.json
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
python scripts/check_repository.py
(cd formal/lean-4.19 && bash verify.sh)
python manuscripts/reverse-reconstruction/build_ym_matter.py
cd manuscripts/reverse-reconstruction
xelatex -halt-on-error TFT_REV_001_049_P1_ADM_YM_Working_Proofs.tex
xelatex -halt-on-error TFT_REV_001_049_P1_ADM_YM_Working_Proofs.tex
```

The PDF hash authenticates the exact archived binary, not byte-identical builds across TeX installations. All surviving global geometry, quantum gauge identities, chiral matter, boundary algebra and microscopic correspondence obligations remain open.
