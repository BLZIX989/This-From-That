# TFT-COSMO-023 — Uniform Physical Spectral Residue

December 30, 2026. This phase uses the full untruncated fixed-regulator physical gap theorem from COSMO-022, on its existential strong-coupling window intersected with the additional explicit restriction |gamma| <= 3/54525952. It derives a uniform local band residue and two-sided response. It does not prove momentum-resolved frame coercivity or continuum identification.

Run python residue_certificate.py to regenerate residue_results.json (Python standard library only). The Lean source was kernel checked with Lean 4.19.0, commit 6caaee842e94, and Mathlib revision c44e0c8ee63ca166450922a373c7409c5d26b00b using lake env lean VoxelResidue.lean from a pinned Mathlib project. All 13 #print axioms reports are archived in lean.log. They formalize exact finite sums and conditional scalar consequences, not the infinite-dimensional rotor operator arguments. The analytic derivation and assumptions are in the LaTeX/PDF manuscript. Compile with tectonic or a complete LaTeX installation. SHA256SUMS records all payload bytes.

The next spectral test is the full physical band-projected source Gram matrix. The independent spin-two BRIDGE-014 finite-size sector certificates remain open. COSMO-024 now supplies zero-magnetic-coupling metric-source tomography; COSMO-024A/B target interacting stress response and dynamical geometry.
