# Physical continuum validation — PCV-001/002

Run from this directory with Python 3.11+:

```sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python string_benchmark.py --output /tmp/pcv
python spin_two.py --sizes 4 6 8 10 --output /tmp/pcv
python analyze_scaling.py --output /tmp/pcv
python verify_results.py /tmp/pcv
```

**PCV-001:** Dirichlet string with independently declared *illustrative* SI parameters; numerical tridiagonal eigensolver vs exact lattice sine spectrum and independently derived continuum formula. Seven refinements, three modes, a priori error bound, observed order. No laboratory data claimed.

**PCV-002:** periodic untwisted S=2 nearest-neighbor ring in J=1 units; separate from BRIDGE-009–013 twisted ring. All irreducible spin multiplets have integer spin and therefore an M=0 member, so the exact full distinct energy spectrum is represented in M=0. S=1 raising checks and independently computed M=1 energy match. Eigensolver residuals do not prove global eigenvalue ordering. N=4 has an independent exact sublattice solution. N<=10 is far shorter than the roughly 49-site correlation length reported in Schollwoeck et al. (1996); DMRG reference 0.0891623(9) J (Ueda/Kusakabe 2011) is a published numerical estimate, not measured data. Fit sensitivity is diagnostic only.

**Empirical intake:** Fill a copy of `measurement_template.csv` with provenance and independently measured L, T, mu, f and standard uncertainties. Measure linear density at the relevant tension (or quantify stretching), correct effective endpoint length, check bending stiffness/damping, and document instrument calibration. Do not infer mu or T from the very resonance used as the test. Use `python evaluate_measurements.py measured.csv`. The unfilled template intentionally fails with “no measured records”; no synthetic row is presented as observation. Uncertainty propagation assumes independent inputs; include covariance if shared calibrations correlate inputs. Treat u_model as independently justified model discrepancy, not a fitted residual. The normalized residual is diagnostic, not a blanket statistical proof.

CI reruns the simulations separately and compares physical numbers with tolerances rather than demanding floating-point byte equality. Historical certificates are untouched.
