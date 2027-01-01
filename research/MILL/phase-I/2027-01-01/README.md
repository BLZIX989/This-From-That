# TFT–SYNC–MILL–003 / Phase I — reproducibility freeze candidate

The prior run (53104236882, job 164443787474, source commit 72e348452a090abf82f4807877fa1c67697517bd) reports seven successful Millennium source checks and one parser failure. Its relevant log excerpt is preserved here. The repair replaces the reserved token λ with the identifier gap in LSR.uniform_transfer only. The proposition and proof are unchanged up to the binder name. Both provenance ledgers and their cumulative checksums are refreshed.

The declaration audit identifies all nineteen actual statements and the eighteen old axiom reports. The prior reports are not new verification evidence. In particular, LSR.uniform_transfer presupposes the quadratic lower bound: it cannot discharge the original microscopic refinement hypothesis. The remaining seven tracks are algebraic kernels, not Millennium closure theorems. In particular the Poincaré file is a round-scale benchmark, not a formalization of Perelman's proof.

## Replay / acceptance

- Pinned Lean 4.19.0 and Mathlib commit c44e0c8ee63ca166450922a373c7409c5d26b00b. Do not mix the separate Lean 4.37.1 companion project into this replay.
- From the repository root, run `python scripts/check_repository.py`, `sha256sum -c docs/reverse-reconstruction/SHA256SUMS`, then `bash formal/lean-4.19/verify.sh` (requires the pinned Lean/Mathlib environment).
- The aggregate verifier checks every registered archived/pending source, including all eight corrected Millennium sources, compares explicit #print axioms names and rejects unexpected axioms or incomplete proofs.
- Accept G0 only after an observed successful fresh run covering all nineteen declarations, with a record of exact commit, run/job, toolchain, SHA-256 hashes and raw reports. Source manifests remain pending-check until actual evidence is available; no promotion by editing prose.
- Older source snapshots are retained by Git commit; this input snapshot is content-addressed, not a claim of fresh success.

Phase II starts with the original central-edge switch and quaternion transporters, full gauge projector, and an explicit refinement map or obstruction. No graph coercivity, uniform scalar floor, paired response, causal cone, continuum QFT, or unresolved Millennium theorem is certified by the current eight files.

## Verified result

Fresh source commit: `2d4d36445582223e6361e195896f425d8fcb77af`. GitHub Actions run 53106863636, job 164451951089: success. Verified 64 independent source versions and their explicit axiom reports. All eight Millennium source files and nineteen explicit axiom reports were checked. The actual per-declaration dependencies are in verification-result.json and lean-millennium-axioms.log; the timestamped compiler excerpt is in fresh-ci-excerpt.log. The old failure excerpt and candidate input manifest remain unchanged. The historical input hashes include the pre-promotion ledgers at the verified source commit; the current ledgers are refreshed only to link the archived reports. The source bytes, toolchain and dependency lock files are unchanged by promotion.

From the repository root, run `python research/MILL/phase-I/2027-01-01/verify_evidence.py` to check source signatures, recorded hashes and report names. The actual proof replay still requires the pinned Lean environment. The finite Python replay was also reproduced byte-for-byte. The 47 newer companion sources and one unverified draft are outside this replay; no theorem closure or new physical identification is claimed.
