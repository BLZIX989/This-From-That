# This From That — GR + SM bridge campaign

Research checkpoint: December 30, 2026. Scope: conditional classical continuum derivation and finite mathematics, not a claim of microscopic physical identification.

This package preserves the original Final Drafts archive entries, historical equation identifiers, source text, original URS concordance and correction ledger. The appended GRSM namespace contains 18 proof statements with exact TeX line/page locators, explicit qualifications and source hashes. The 45-node directed acyclic dependency map distinguishes established mathematics, model-specific archive results, physical obstructions and unresolved obligations. All 2,720 occurrences have their original canonical concordance retained; the routing CSV explicitly distinguishes direct anchors, provisional retrieval routes and unmapped historical context. No equation-specific status is inferred from a family route or historical index metadata. The appended source registry contains 2,738 rows and identifier registry contains 4,430 rows. The old hash convention is unchanged; new GRSM normalized_sha256 fields are the UTF-8 exact raw-TeX hashes, as recorded in the proof register.

## Files and reproduction

The complete map is deliverables/TFT_GRSM_Dependency_Map.csv, with separate edge list and a wide vector PDF graph for zooming. The canonical crosswalk connects the repository FM, B and EX identifier series to this new namespace without asserting equations are algebraically equivalent. The historical routing file includes every historical identifier, source locator and unchanged disposition. The proof register has status, requirements, registry anchors, precise manuscript source lines and PDF pages. The manuscript covers the classical GR field equations and SM gauge, Higgs and chiral matter equations under specified continuum assumptions. The source and PDF are in deliverables/.

From the GRSM_Bridge_Campaign_20261230 directory using Python 3 with SymPy and Poppler installed, run:
    python deliverables/verify_grsm_bridges.py
    python deliverables/build_grsm_registers.py --root .
These scripts use the original snapshots in sources/ and the two URS CSVs in archive/Final Drafts/; do not substitute the newly appended registries for the historical inputs. The first script contains 55 exact finite/symbolic checks. The second checks DAG acyclicity, every direct equation anchor, exact concordance alignment, raw historical prefixes, PDF labels, and append-only row counts. These are arithmetic and provenance checks, not Lean kernel proofs. The source may be compiled with a standard working LaTeX installation (pdflatex twice). The graph source can be rendered with dot -Tpdf. The original manuscript and source ZIPs are not re-executed universally.

## GitHub reconciliation

Public repository: https://github.com/BLZIX989/This-From-That/tree/main
Observed main commit: 5c85bb58d232643558a7e8d5c7fd826eb2dcdd65
Inspected README, docs/canonical-equations.md and docs/proof-lineage.md. The proof lineage identifies TFT-BRIDGE-004 as the next target: source dependence for two doublets within the original shared transport, mixed external phase current and microscopic alignment derivative. The new GRSM-B015 and B016 analytical bridges supply the finite response identity and the conditional shared-link alignment derivative; determining the actual shared microscopic source Hamiltonian and renormalized coefficient is OPEN. The canonical page preserves FM.01-FM.36 and EX labels rather than unconfirmed individual FM.37-FM.39 mappings. This checkpoint preserves repository model separation, and the old B.1-B.43 identifiers are used only for cross-reference. Direct Git transfer failed TLS certificate validation. No repository files were downloaded by Git, no remote updates were made, and no Lean kernel check was run during this campaign.

## Highest priority

1. Build the same source family H(delta,theta) for the gauge-dressed phase response and scalar alignment. Derive both source operators, their direct mixed derivative and connected thermal response. Establish physical normalization and control geometry/fermion/gauge contributions before matching c_R.
2. Establish the exact relationship (or documented non-equivalence) between historical graph switches and fixed projectivity-twisted gauge-Fock model. Select a connected, local geometric phase and derive physical clocks and translations.
3. Test the full constrained Hessian, compare scalar/fermion/gauge propagation tensors and derive the gapless tensor pole with positive residue. Keep the distinct pure Yang-Mills mass-gap task separate.
4. Select chiral matter representations, color dimension, generation multiplicity and coefficients then establish continuum quantum reconstruction, renormalization and independent observational correspondence.

No status is automatically promoted based on numerical success or citation in a manuscript.
