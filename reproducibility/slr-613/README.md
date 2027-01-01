# TFT-SLR-613 — Paired projected resolvents

[Proof](proofs.pdf) · [LaTeX](proofs.tex) · [Lean components](../../formal/lean-4.19/slr/Paired.lean) · [Solver](slr613.py)

The target is an eventual positive lower bound on the excess $F_v-16F_s-36/425$ for the same ring Hamiltonian at $z=5/6$. The probability cutoff is $10/3$ in unscaled Hamiltonian energy units. The excess times $425/576$ bounds the difference of the normalized energy-weighted probabilities from below.

| N | ρ | Conditional excess | Separation lower bound |
|---:|---:|---:|---:|
|4|9|0.044711|0.032990|
|6|9|0.121793|0.089865|
|4|64|0.220923|0.163007|
|6|64|0.322549|0.237992|

[Paired rows](results/paired.csv) use the error-adjusted 611 inputs. The [new 4-site scan](results/ring.csv) separately reconstructs both probes in the 13,080-dimensional orbit basis. At the sampled couplings the test first passes at 8, after failing at 6. No phase transition or ordering of the actual masses follows from the sign change. No new six-site diagonalization was performed.

For either probe and any trial vector, completion of the square brackets the resolvent with an error quadratic in the residual. The [trial history](results/trials.csv) uses the energy-weighted residual penalty for the scalar. In this run positive margins first occur at iterations 12 and 14 for ρ = 9 and 64 respectively. The exact iteration can depend on roundoff. At fixed degree the proof reduces the criterion to normalized odd moments, expressible through local nested commutators. The uniform microscopic estimates remain open. The larger-radius [612 bound](../slr-612/) alone does not give them.

## Separate electronic benchmark

[Two-cell results](results/electronic.csv) use the archived [611 block construction](../../computational/slr-611/electronic_moments.py) including signed hopping, Hubbard and electric terms. Work in the projected half-filled zero-magnetization sector, checking the ground energy against the earlier sector search. A direct spectral sum validates the projected solve. Frequencies and cutoffs are fixed in U = 1 units. The earlier 20J fractions use a different window. This is a single spin-density probe. Neither a ring comparison nor an electronic refinement theorem follows from it.

## Replay

Use Python 3.10+, NumPy and SciPy. From this directory run

    python3 slr613.py --out replay
    diff results/paired.csv replay/paired.csv
    OPENBLAS_NUM_THREADS=1 python3 slr613.py --solve --out replay
    OPENBLAS_NUM_THREADS=1 python3 -m unittest -v
    pdflatex -no-shell-escape proofs.tex
    (cd ../../formal/lean-4.19 && lake env lean slr/Paired.lean)

The solve uses projected conjugate gradients. The electronic spectral decomposition is a separate validation step. The solver reports the norm-based quadratic penalty in the width columns. These values can be smaller than floating-point rounding. All numerical bounds are conditional on ground identification, probe construction and arithmetic accuracy. The [seven Lean reports](../../formal/logs/slr613.log) cover real finite sums, scalar algebra and the conditional persistence implication. The operator locality argument and numerical inputs are outside Lean.

The independent [SLR-613E–H rational companion](../slr-613-exact/) encloses both four-site paired margins including ground-state and solve errors. It preserves the conditional six-site archive and does not establish uniform separation.

The next companion [SLR-614](../slr-614/) optimizes separate trials and derives size-uniform local moment ceilings; positive limiting contrast remains open.
