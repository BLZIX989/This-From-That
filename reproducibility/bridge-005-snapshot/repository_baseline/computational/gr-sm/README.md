# GR + SM bridge calculations

These certificates are exact conditional algebra for the target representation and a specified noncommuting finite two-state source family. They are not fresh Lean kernel proofs, numerical continuum simulations, or physical parameter predictions.

## Run

From a copy of this folder, using Python 3.11+ and SymPy 1.14.0:

```bash
python3 exact_bridge_certificate.py
```

The script performs 26 exact assertions covering primary-symbol factorization and a rejection example, metric reconstruction, hypercharge linear constraints and anomaly sums, central-kernel enumeration, tree-level neutral gauge and Higgs masses, electric charges, one-loop gauge coefficients, and the noncommuting mixed Gibbs derivative. The [recorded output](exact_bridge_verification.log) and [exact result JSON](exact_bridge_results.json) are from the actual execution. The analytic stress Ward proof is in [the conditional reconstruction](../../docs/gr-sm/conditional-reconstruction.md); it is not claimed as one of the symbolic checks.

From the **repository root**, regenerate the registry routing:

```bash
python3 computational/gr-sm/build_crosswalk.py
python3 scripts/check_repository.py
```

The registry builder uses standard-library Python and reads the original author-supplied registers in the preserved [proof-series ZIP](../../reproducibility/formal-foundations/TFT_Proof_Series_Reproducibility.zip), plus the browsable Bridge 001, claim-card and C36 CSVs. It parses all 18 dependency phases, the 18 correction rows, 324 publication blocks, 2,290 canonical raw groups, 2,720 concordance records and source-specific registers. It tests that every row maps to valid bridge IDs and that the bridge dependencies are acyclic. Original publication matches are retained as source metadata (383 canonical rows have them); routing the remaining records by their source phase does not assert mathematical equivalence. The [coverage JSON](../../docs/gr-sm/registry-coverage.json) records source SHA-256 digests and coverage. The original equation text remains in the source archives; no source registry is silently rewritten. FM.37–39 retain their working crosswalk disposition.

## Bridge 004 evidence

[Original archive](../../reproducibility/bridges/TFT_BRIDGE_004_Reproducibility.zip), [publication](../../manuscripts/bridges/TFT_BRIDGE_004_Scalar_Alignment.pdf), [Lean source](../../formal/lean-4.19/bridge-004/AlignmentCore.lean), [archived axiom reports](../../formal/logs/bridge-004.log), and [computations](../bridge-004/).

All member hashes in the archive's SHA256SUMS were checked. The separate author-supplied publication PDF and the PDF embedded in the archive have different binary hashes; their extracted texts match exactly. The original publication is used for browsing, and the embedded original is preserved unchanged within the ZIP.

The exact rational Haar certificate was rerun from an independent directory; the generated result JSON is byte-for-byte identical to the archived result. Its [new run log](bridge004_haar_rerun.log) is included. The QMC sign at the unequal-weight aligned point remains a numerical diagnostic, not a rigorous bound or a new rerun in this update. The archived Lean 4.19/Mathlib 4.19 log documents 14 checked declarations; a new kernel run is separate via CI.
