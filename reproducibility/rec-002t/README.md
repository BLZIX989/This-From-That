# REC–002T exact rational replay

Run from repository root with Python 3.11+:

```sh
python reproducibility/rec-002t/replay.py | cmp - reproducibility/rec-002t/results.json
sha256sum -c research/REC/002T/SHA256SUMS
```

The deterministic script uses only the standard library and rational arithmetic. It checks nine Lorentzian filters of an illustrative five-level Hamiltonian with a two-dimensional ground space (including pure and mixed diagonal ground states), the finite cross-measure multiplier, Gram positivity, continuity algebra and window/tail comparisons, as well as scalar inequalities and exact inherited constants. The 11,012 counted checks exclude assertions used for input setup. This is not an interacting ground-state diagonalization, numerical wavepacket evolution, Gaussian quadrature, continuum analytic-strip mechanization, or an evaluation of the abstract delayed bump. The analytical proofs are in the manuscript. The scoped Lean workflow verified all 10 algebraic declarations in run 53190590635; the archived axiom reports are in research/REC/002T/lean-axioms.log. Re-run the workflow to reproduce the separate kernel check.
