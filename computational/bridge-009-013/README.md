# TFT-BRIDGE-009–013 continuation

This package preserves the original spin-two exchange model and the half-turn twist. It starts from the archived BRIDGE-009 quantum-geometric comparison, reproduces the archived numerical defect, and advances the proposed BRIDGE-013 source-decoupling result. It does not modify the repository or its equation registers.

The code and numerical outputs are independent newly executed calculations. Run from this directory with Python and the NumPy, SciPy and SymPy versions in environment.txt. The main sparse run uses considerable memory at N=10 and takes roughly tens of seconds on the tested host. The inputs are deterministic, but last-digit variations across numerical libraries are expected.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python precision_check.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python soft_modes.py
    python exact_checks.py

precision_check.json records the isolated effect of computing square roots with int8 input (float16 output) versus explicitly casting the radicand to float64. soft_modes.json contains moment and source-response estimates, including all sampled axial cosine modes, both antiperiodic transverse phases, and staggered-source Lanczos quadrature. benchmarks.csv is the summary; the published M=0 gap column comes from Table I of Nakano and Sakai, JPSJ 87, 105002 (2018), https://arxiv.org/pdf/1809.01393. The full ground sector and infinite-volume bounds are not certified. The exact_checks.py certificate proves the finite spin-two polynomial operator identity by exact radical algebra, and checks signed-cycle characteristic polynomials; the general algebraic proof appears in the manuscript. This is not Lean verification.

The repository inventory is based on the main-tree checkpoint 2f61ce572a08e004fd93a4da81d368c712693534. It includes all 360 blob paths, with 17 explicitly retrieved and Git-hash-verified. The evidence directory preserves retrieved files and extracted archive contents. A non-retrieved inventory row does not imply content review. The local lineage and next_phases CSVs label the new proof obligations; they do not overwrite canonical identifiers. The separate COSMO gauge and oscillator manuscripts are not treated as proofs for this exchange model.

The manuscript is standard LaTeX, compilable with a configured pdflatex installation. The original compilation environment lacked format and font map databases, which were rebuilt locally from the installed TeX distribution; the manuscript itself requires no special custom engine. 
