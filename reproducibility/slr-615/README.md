# TFT-SLR-615 — Scalar normalization and local ground-state certificates

[Proof PDF](proofs.pdf) · [LaTeX](proofs.tex) · [Finite scalar intervals](results/finite_scalar_intervals.csv) · [Local obstruction](results/patch_obstruction.json) · [Translation-consistent spin-patch obstruction](results/translation_obstruction.json) · [Lean](../../formal/lean-4.19/slr-615/ScalarFloor.lean)

The same four-flag periodic Hamiltonian in fixed exchange units is used. The electric term commutes with the staggered scalar source, so its first-moment double commutator is independent of rho as an operator. Its exact four-site open-patch reduction has integer scaling 32 and maximum absolute row sum 17536 in the 12870-dimensional zero-magnetization sector. SU(2) symmetry covers all integer-spin sectors. Thus **0 ≤ M1_scalar ≤ 548 uniformly** (improving 6912 from SLR-614).

Using the Marshall-signed strictly positive finite ground state, construct a nonnegative staggered-bond trial g with Dg≥γ_N g componentwise. Fully polarized equal-site dimers alternate for N divisible by four (γ_N=4N). For N=2 mod 4, insert one spin-two singlet dimer, with γ_N=4N−26 positive for N≥10. This proves M1_scalar>0 for every even N≥8 and N=4, but the overlap and excitation gap in the bound are not controlled uniformly. N=6 is not covered by this new analytic argument.

The exact ground-witness replay of SLR-613E–H gives four-site scalar first moments in [48.223386726,48.223388121] at rho=9 and [43.449020902,43.449031325] at rho=64. These are true-ground rational intervals, not extrapolations.

The signed integer patch witness gives energy −8.605890 and C≈−28.619052, despite respecting the previous microscopic energy interval. Combining it with the exact dimer mixture gives C=0, E≈−8.455550. A stronger rational counterexample averages two stored integer witnesses over the four translations and mixes them at exact C=0, with E≈−8.836511, satisfying equal translated spin marginals in this open patch. These are local-relaxation states, not microscopic ground states. The stronger example does not assert SU(2) singlet, ground-state stability or infinite-chain extendibility. Energy/sign/finite spin translation constraints alone cannot furnish a strictly positive scalar floor.

The new cross-witness inequality is |c_s,b|² ≤ M1_s M1_b ≤ A_b M1_s, with A_b a fixed finite upper bound for a chosen local staggered density. Any uniform nonzero cross moment would prove the scalar floor. Conversely all these mixed moments vanish along any sequence with M1_s→0. The complete conditional local-state SDP hierarchy adds local ground-state stability Gram matrices, spin/gauge symmetry and consistent marginals. A positive finite-level minimum would prove the scalar floor; no positive minimum has yet been certified. The full paired criterion requires additional work even after that floor is established.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python slr615.py

The committed integer witnesses are verified by exact integer and rational arithmetic. Optional --generate regenerates the first (non-translation-averaged) patch witness by a floating-point projected iteration, then checks exact inequalities; the translation witnesses are replayed from their archived arrays. The periodic replay uses existing integer ground certificates, with no new eigensolve. Four tests check the exact scalar intervals, finite positivity witnesses, patch algebra and both relaxation obstructions. Ten Lean declarations cover scalar and finite-sum supporting implications, not the microscopic gauge/Marshall construction or SDP compactness proof.
