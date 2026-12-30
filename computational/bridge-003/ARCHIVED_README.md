# TFT-BRIDGE-003 — Gauge-Dressed Current Response
December 30, 2026. Continuation of TFT-BRIDGE-001/002 and FM.16–18, FM.31–35, EX.03–06.

## Reproduce
- `python3 current_certificate.py` — exact integer signed-Fock directions and Fourier Grams, exact rational weights, full half-filled particle-hole action.
- `python3 cover_girth.py` — exact reconstruction and short-cycle BFS for five flag-orbit covers, using archived geometry code. Outputs explicit shortest-cycle witnesses.
- `OPENBLAS_NUM_THREADS=1 python3 current_numerics.py` — independent numerical calculation at six hopping values in the gauge-fixed one-orbit two-cell model. Requires NumPy/SciPy. Reports ground and resolvent residuals and the static Ward-identity error. This is numerical, not interval-certified.
- From an existing Mathlib checkout at c44e0c8ee63ca166450922a373c7409c5d26b00b, run `lake env lean /absolute/path/CurrentCore.lean` with Lean 4.19.0. The 12 theorem axiom reports in lean_verification.log were checked; only standard foundations (propext, Classical.choice, Quot.sound) occur.
- Compile the LaTeX manuscript twice with pdflatex and standard TeX Live. Run `sha256sum -c SHA256SUMS` to verify the original packaged files.

## Scope
The current is the derivative against a dimensionless external Abelian link phase; its number flux is current/hbar. It is not automatically an experimentally normalized electromagnetic current. The full electronic response limit holds at fixed finite N, half filling, U,kappa>0, identity spin transport, bipartite orbit cover, and sufficiently small hopping; it uses the earlier unique second-order singlet theorem with a positive but not numerically certified large-graph gap. The leading current coefficient is a controlled asymptotic limit, not an all-hopping exact value. The static order exclusions are lower bounds on the first possible flux-dependent order, not nonzero ring-exchange coefficients. The c_R matching datum is not fixed. No dynamical U(1) field or geometric penalty was added to FM.18 at zero external source.

Historical provenance: current research README, version 2, alignment section lines 973 onward; FM.16–18, 31–35; EX.03–06; BRIDGE-001/002. Previous exchange-results JSON is included. All new Lean declarations are algebraic/scalar components of the larger analytical argument, not a formalization of its entirety.
