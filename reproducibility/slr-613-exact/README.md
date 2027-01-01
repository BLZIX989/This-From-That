# TFT-SLR-613E–H — Exact rational paired-response companion

[Proof PDF](proofs.pdf) · [LaTeX](proofs.tex) · [Exact finite intervals](results/certified_N4.csv) · [Conditional archive](results/archive.csv) · [Lean](../../formal/lean-4.19/slr-613/PairedResponse.lean)

For the unchanged periodic four-flag SLR-608 Hamiltonian, use the same staggered scalar and vector probes, and the same unscaled Hamiltonian energy units as 610–612. At z=5/6 and c=10/3, put

\[
\delta_N=F_{v,N}(5/6)-16F_{s,N}(5/6)-36/425.
\]

The paired kernel bound proves p_v(c)-p_s(c) ≥ (425/576) δ_N. The original target still requires a positive lower limit of δ_N over all sufficiently large even N. At N=4, the new exact certificates give

| ρ | Rationally enclosed δ_N lower | Rationally enclosed p_v−p_s lower |
|---:|---:|---:|
| 9 | 0.044710760610 | 0.032989710519 |
| 64 | 0.220916686546 | 0.163002763510 |

The six-site archival conditional margins are 0.1217934585846631 and 0.32254868656620583, respectively; those intervals exclude true-ground and rounding errors. Only N=4 has the new rational enclosure. No asymptotic extrapolation is made.

## Exact witness protocol

For a trial y and B=K²+z²I,

\[
Q(y)=2\Re\langle K f,y\rangle-\langle Ky,By\rangle,\qquad
0\le\langle f,KB^{-1}f\rangle-Q(y)\le \|f-By\|^2/(2z).
\]

The identity is exact for K positive semidefinite. To include ground errors, the signed gauge-fixed orbit Hamiltonian is represented by an integer matrix A/4 similar to the original operator, with weighted inner product given by 4/orbit_size. Integer sources implement exactly the same scalar and vector operators. An independent test compares the reconstructed matrix with tft_solver.py at ρ=9.

The committed NPZ files contain positive integer ground trial u, exact trial arrays Y_vector and Y_scalar, and the spanning-tree edges. Replay constructs the signed Hamiltonian and sources afresh and checks exact weighted symmetry, off-diagonal signs, tree connectivity, positive conductances, rational local-energy bounds, a tree Poincaré gap lower bound for an auxiliary operator and the ground residual. It evaluates every response interval with arbitrary-precision integer/fraction arithmetic, including outward rounding. Eigenvalue and linear solves are used only to generate the stored witnesses, not to verify them. The two residual diagnostic float columns and trial M1 values are not interval endpoints. The column tree_gap_lower refers to the auxiliary L=H−diag(local energy), not to H itself; the certified distance to its excited spectrum follows by min–max as described in the proof.

## Reproduction

From this directory with Python 3.10+, NumPy and SciPy:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python slr613.py --replay --out /tmp/slr613-replay
    diff results/certified_N4.csv /tmp/slr613-replay/certified_N4.csv

The replay is the recommended verification. Without --replay, the program generates new floating-point trial vectors, certifies them with exact arithmetic and writes new witnesses; this can give different but valid intervals. The [Lean reports](../../formal/logs/slr613-exact.log) cover the stated scalar and finite-spectral components, not a machine-formalized construction of the gauge Hilbert space, graph tree or original microscopic uniform estimate.

This independent companion preserves the merged [SLR-613 projected-resolvent investigation](../slr-613/) and its seven Lean declarations. The new canonical supplements 613E–H correspond to the integer ground enclosure, tree gap, ground-aware response interval and exact finite margins. The proof PDF uses local section labels 613A–E; they are not reassigned canonical IDs. The quadratic identity overlaps the existing 613A–C.

The next calculation must bridge the finite certificates to a size-uniform estimate for the original pair. SLR-612's uniform vector tail alone is insufficient; the scalar normalized response needs a comparable uniform bound or a direct paired inequality.

The [SLR-614 companion](../slr-614/) derives the uniform absolute local moment envelope and conditional polynomial completeness, and tests reduced-degree trials. The exact finite certificates above are unchanged.
