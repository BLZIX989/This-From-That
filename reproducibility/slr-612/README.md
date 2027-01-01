# TFT-SLR-612 — Uniform staggered vector survival

[Proof PDF](proofs.pdf) · [LaTeX](proofs.tex) · [Exact bounds](results/bounds.csv) · [Integer certificate](results/minors.csv) · [Small rings](results/rings.csv) · [Lean](../../formal/lean-4.19/slr/Microscopic.lean)

For every fixed positive ρ and even N ≥ 6, in the [608 ring](../TFT_SLR_608.py) with its original normalization, the energy-weighted staggered vector measure obeys

$$
M_1\in[1644/289,32/3],\qquad
M_3\le868+384\rho,\qquad
p_v(R)\ge1-\frac{289(868+384\rho)}{1644 R^2}.
$$

This supplies a size-independent vector second-moment ceiling for [610D](../slr-610/PROOFS.md). At least half the weight survives below or at 39 for ρ = 9 and 95 for ρ = 64. Energies are measured above the exact ground state in unscaled Hamiltonian units. The estimates apply to the family defined by the 608 local rules, even though its command line stops at six sites.

**The original comparison remains open.** At 10/3 the tail bound reduces to zero after clipping. A spin-one excitation and a singlet can have the same energy. The counterexample on page 3 shows that even exact bounds of this strength cannot imply positive energy-window separation. The scalar inverse moment is still uncontrolled uniformly. In particular the positive 611 finite comparisons cannot be extrapolated by this argument.

## Reproduction

Python 3.10+ with NumPy and SciPy, from this directory

    python3 slr612.py --out replay
    diff results/minors.csv replay/minors.csv
    diff results/bounds.csv replay/bounds.csv
    OPENBLAS_NUM_THREADS=1 python3 slr612.py --solve --out replay
    OPENBLAS_NUM_THREADS=1 python3 -m unittest -v
    pdflatex -no-shell-escape proofs.tex
    (cd ../../formal/lean-4.19 && lake env lean slr/Microscopic.lean)

The default run uses only a 64-dimensional path matrix. Fraction-free elimination uses Python integers and checks exact division at each pivot. The local matrix uses small integer entries. A current has at most one magnitude-four entry per row, so the intermediate product row norms stay below 4000. The periodic one-flag test independently checks the sum of the translated matrices against the full nested commutator. The bound 217 works while 216 fails for this local matrix. This does not establish optimality for the full chain.

The optional solve uses [the independent orbit-basis builder](../tft_solver.py). The two- and four-site checks validate the first moment and double commutator, including both signs of the electric contribution. These sizes are outside the six-distinct-site proof. The four-site weighted moments agree with [610](../slr-610/results/fixed_N4/fixed_responses.csv) within 1e-6. Solver output is floating-point and can vary across platforms. The tests use tolerances. No six-site eigensolve is required for this certificate.

The [11 Lean reports](../../formal/logs/slr612.log) cover algebraic identities, bounds given local premises, the finite tail inequality and the uniform implication. The ground-state argument, spin representation, path construction, integer elimination and operator norms are justified separately in the proof and code. They are outside the Lean formalization.

The next target is a paired bound at λ = 5/6 using the shared Hamiltonian. In the notation of [611](../slr-611/), a size-independent positive excess of the vector response over sixteen times the scalar response plus 36/425 would suffice.

The independent [SLR-613E–H rational companion](../slr-613-exact/) encloses both four-site paired margins including ground-state and solve errors. It preserves the conditional six-site archive and does not establish uniform separation.
