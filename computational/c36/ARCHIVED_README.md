# This From That — C36 finite microscopic model

The 36 canonical equation identifiers follow the eight-sector allocation proposed by the user. They are a mixture of model inputs, definitions, mathematical consequences and conditional identification criteria; they are not 36 independent physical axioms. The model chooses a finite Z/4 gauge group, explicit oriented graph, face cycle shifts, nonnegative electric/magnetic couplings and ordinary finite Hilbert-space quantum dynamics. It does not purport to derive those choices or physical units from nothing.

The explicit periodic graph is size-matched to the supplied 9,570 vertices and 19,140 links, not a claimed reproduction of the original archived incidence list. The benchmark is connected (steps 1 and 87 modulo 9,570). A generic and an instantiated neutral-count theorem, plus cycle neutrality, are kernel-verified. The interacting single-plaquette spectrum is exactly (2,7,7,12) for selected rational couplings (1,3); all values are in model units. For the full size-matched graph, choose a_e=1, J_p=1/19140. An analytical finite min-max and trial-state argument gives a lower gap bound 1/2. The arithmetic and scalar implication are kernel-verified, not the full min-max argument or a continuum limit.

## Reproducibility

The three C36 Lean files use Lean 4.19.0 with Mathlib commit c44e0c8ee63ca166450922a373c7409c5d26b00b. Run `./verify.sh /absolute/path/to/mathlib4` in a terminal with the pinned toolchain and a built Mathlib checkout. The log contains 33 checked theorem/equivalence dependency reports (14 Gauss, 11 plaquette, 8 dynamics). Each file exited with code zero; the only standard dependencies reported are propext, Classical.choice and Quot.sound (some statements use a subset).

Run `python TFT_C36_Certificate.py` with Python 3.11+ and SymPy to reproduce the exact graph, chain tree, square-boundary, nontrivial modular reconstruction, and symbolic spectral certificates. The script generates the exact-results JSON.

The earlier foundation reproducibility ZIP is included unchanged in the combined package, with its recorded prior successful 80-declaration check. That older set was not rerun during this C36 turn. In total the two verified logs cover 113 declarations; this is not a count of independent physical laws. The earlier proofs cover measure-level spectral reconstruction, Euclidean moments and irreducible distinction, which are used in C36. The full operator construction and continuum physical identification are not proved.

The PDF manuscript contains the eight sectors and analytical proofs. The CSV register contains exactly C36.01 through C36.36 and statuses. The per-source Lean dependency logs are authoritative for what was checked. The SHA-256 manifest attests to the included bytes.
