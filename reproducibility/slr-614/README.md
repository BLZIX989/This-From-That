# TFT-SLR-614 — Size-uniform local Krylov witnesses

[Proof PDF](proofs.pdf) · [LaTeX](proofs.tex) · [Optimized trials](results/optimized_trials.csv) · [Mixed degrees](results/minimum_pairs.csv) · [Exact local algebra](results/local_gauge.json) · [Lean](../../formal/lean-4.19/slr-614/LocalWitness.lean)

The same periodic four-flag Hamiltonian and staggered sources as SLR-612–613 are used, in fixed exchange energy units. No electronically refined Hamiltonian or rescaled J_N is substituted. SLR-613E–H exact N=4 full-response certificates remain intact. This companion establishes uniform absolute odd-moment ceilings and conditional uniform polynomial completeness; it does **not** establish the positive paired margin for all sizes.

For the energy-weighted probability measure ν, y=E² and t=z², optimize the lower trial L(P)=∫(2P−(y+t)P²)dν and upper trial U(P)=∫(1−2yP+y(y+t)P²)dν/t separately. Their deficits are weighted squares. Degrees d_v,d_s require odd moments through 4d_v+3,4d_s+5. The original target is L_v−16U_s>36/425 at z=5/6.

The new exact local ceiling for odd m≥1, in fixed exchange units, is

\[
M_{m,N}\le 16b^2(2\ell+m-1)\frac{(\ell+m)!}{\ell!}(16+\rho)^{m-1}.
\]

The vector (ℓ,b)=(1,2) and scalar (ℓ,b)=(2,6) cases follow from connected nested commutator counts in the unreduced local gauge representation. The first commutator has exchange diameter 16 because the bare probes commute with the electric projectors. The normalized exponential moment is uniformly bounded if M1 has a positive size-uniform floor. The vector floor is already established in SLR-612; the scalar floor remains open. Under both floors, compactness, weighted polynomial density and convex minimax yield common finite-degree witnesses approximating F uniformly, but do not prove the margin is positive.

Separately optimizing the finite four-site trials yields the first positive same-degree numerical margins at degrees 10 and 8 for ρ=9 and 64. Mixed degrees (6,10) and (5,8) give positive numerical excesses 0.0113756255 and 0.0055329676, requiring odd moments through 27/45 and 23/37. The original conjugate-gradient diagnostic first passed at degrees 11 and 13. Optimized witness results are floating-point diagnostics, not new exact rational enclosures. The two-sided finite exact full-response evidence is the earlier SLR-613E–H result.

The uniform absolute ceilings alone cannot distinguish the channels, as shown by the identical abstract point-measure counterexample in the manuscript. The next actual target is to establish uniform scalar M1 positivity and the two ground-state expectations of the specific finite-patch operators in equation (12), or a direct paired bound without that auxiliary floor.

## Replay

From this directory with NumPy and SciPy:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python slr614.py --out /tmp/slr614-replay
    python local_gauge.py

The ring run reuses the merged integer ground witnesses and constructs both trials afresh; its floats need not be bit-identical on every BLAS. The tests check exact local algebra, rational envelope and constant-trial identities and the stored optimization diagnostics. Ten Lean declarations were freshly kernel-checked: scalar deficits, finite brackets, one-dimensional normal equations, constant lower witness and paired arithmetic. The operator locality and compactness proofs are analytical, not kernel-verified. No new custom axioms were introduced.

[SLR-615](../slr-615/) proves strict scalar finite-size positivity and lowers the uniform absolute upper bound to 548. The scalar uniform positive floor remains open; the next target uses local ground-state stability rather than energy and sign constraints alone.
