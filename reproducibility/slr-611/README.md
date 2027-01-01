# TFT-SLR-611 — Fixed-energy comparison and a sufficient support bound

[Responses](results/responses.csv) · [Paired comparisons](results/comparison.csv) · [Common bounds](results/envelopes.csv) · [610 assumptions](../slr-610/PROOFS.md)

The target is the difference in normalized energy-weighted probabilities below a common cutoff, D = p_staggered − p_scalar. The following single-resolvent lower bounds hold conditionally on the solver's ground state, probes and response errors. The last column additionally assumes that the reported target-sector gap is a valid lower bound on vector support.

| N | ρ | Lower bound | Estimated sector gap | With extra support assumption |
|---:|---:|---:|---:|---:|
|4|9|0.032990|1.390909|0.703457|
|6|9|0.089865|0.900944|0.532415|
|4|64|0.163007|1.060331|0.795821|
|6|64|0.237992|0.735781|0.664934|

Both sizes show conditional separation. Neither ordering of bounds establishes an ordering of actual weights. The stronger archived 610C bound 0.149552 at N=4, ρ=9 uses a different resolvent and remains valid under its hypotheses.

## Source and scale

The [four-site responses](../slr-610/results/fixed_N4/fixed_responses.csv) use λ=5/6 and c=10/3 in Hamiltonian energy units. The [six-site 608 run](../TFT_SLR_608_N6.csv) used α=1 and scaled cutoff 20 according to the run command and defaults. These two inputs are absent from that CSV. With J=6 and Λ=5 the solver already evaluated the same physical scale. For excitation energy E and normalized measure dν=E dμ/M1,

    T608 = ∫ dν/(36 E²+25) = F(5/6)/36.

Multiply T and its absolute conditional error by 36. No new diagonalization or interpolation is involved. Higher positive moments absent from 608 cannot be recovered by this conversion. The vector_long momentum changes with N and is reported only for reference.

[Six-site sector energies](sector_N6.csv) transcribe the m=0 and m=3 lines from the original 608 terminal run for each coupling. Four-site minima come from [610](../slr-610/results/fixed_N4/sector_energies.csv). The staggered vector carries momentum π from an m=0 ground state. A rigorously enclosed target-sector minimum minus an upper bound on ground energy would supply a support floor. An approximate eigenvalue and small residual alone do not exclude a lower state. Treat all gap-dependent columns as sensitivity calculations.

## Sufficient condition for all even sizes

Write h(E)=1/(E²+λ²), a=h(c). Suppose vector support lies above or at g with 0≤g<c. Splitting the integral at c and using monotonicity gives

    F_v ≤ h(g) p_v + a(1−p_v),       F_s ≥ a p_s.

For response bounds F_v ≥ v and F_s ≤ s this proves

    D ≥ (v−a)/(h(g)−a) − s/a.

The ordinary bound sets g=0. All reported paired margins use compatible lower and upper errors. The expression is left unclipped so a negative value merely fails to certify separation. If v,s,g work for every sufficiently large even size at fixed coupling and the right side is positive, it bounds liminf D from below. For s>0 and v>a, positivity is equivalent to

    h(g) < a + a(v−a)/s.

The critical floor column reports sqrt(max(0,1/(a+a(v−a)/s)−λ²)). Test the strict inequality directly at equality or zero.

For the two sizes together at ρ=9, the separate extrema v=0.338243 and s=0.020368 give −0.053381 at g=0. A valid common floor above 0.428280 would suffice with those response estimates. At ρ=64, the corresponding margin is already 0.078314 at g=0. Pooling both couplings and sizes requires a floor above approximately 0.47269645 with these separate extrema. These extrema are finite samples. No uniform response estimate or positive support floor has been proved for the Hamiltonian. An alternative if the sector gap closes is to bound the paired contrast F_v−16F_s uniformly above 36/425 by a strict positive margin.

## Replay

From this directory, Python 3.10+ with standard library only

    python3 TFT_SLR_611.py --out replay
    python3 -m unittest -v
    diff -r results replay

Four tests cover all 12 response rows, upstream probability endpoints (absolute tolerance 1e-12), threshold equations, boundary cases and 500 deterministic random probability measures. Floating-point arithmetic does not enclose ground or rounding errors. No inference of a stable particle, an experimental scale or thermodynamic persistence follows here.
