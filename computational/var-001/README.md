# VAR-001 exact certificate

Companion to [TFT-VAR-001](../../docs/variational/TFT_VAR_001.md). New repository-origin code, not extracted from a historical ZIP.

Requirements: Python 3.10+; standard library only. Run from repository root:

```bash
python3 computational/var-001/certificate.py --check computational/var-001/results.json
```

To print a fresh deterministic result (does not overwrite archived JSON):

```bash
python3 computational/var-001/certificate.py
```

The recorded JSON was regenerated and independently compared in a fresh execution during integration. The checks use exact integer/rational elimination, elementary exact eigenvectors, and F2 arithmetic rather than floating-point estimates. They test ordinary complexes, a source-solvability counterexample, positive metric and prescribed-D obstructions, all 24 conjugation projectivities of the isolated five-edge cycle, and an illustrative finite Rayleigh energy Hessian. The analytic general theorems are in the companion note. This is not a 600-cell many-body simulation, a Lean kernel proof, or an empirical measurement. The repository's separate archive-verification tooling and CI are not replaced by this script.
