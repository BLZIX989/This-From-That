# TFT-SLR-608 through 610D

The [completed four-site run](results/fixed_N4/fixed_responses.csv) fills the direct fixed-energy comparison at both couplings. The [proofs](PROOFS.md) specify the normalization and hypotheses. All numbers below are conditional lower bounds on energy-weighted staggered vector mass minus scalar mass. Ground-state identification and rounding remain outside the linear residual estimate.

| N | ρ | 608 cutoff 20/N | Archive at c = 10/3 | Single transform at λ = 5/6, c = 10/3 |
|---:|---:|---:|---:|---:|
| 4 | 9 | 0.01774104 | 0.14955188 | 0.03298985 |
| 4 | 64 | — | — | 0.16300733 |
| 6 | 9 | 0.08986497 | 0.08986497 | 0.08986497 |
| 6 | 64 | 0.23799165 | 0.23799165 | 0.23799165 |

**608–609.** The solver uses J = αN with α = 1 here. It evaluates the kernel at J times the excitation energy. Its original cutoff in Hamiltonian units shrinks as 20/N. The earlier plots and exploratory fits use this convention. The [609 replay](results/SLR609_summary.csv) adds the two-site data. At N = 2 both vector momenta coincide and the staggered scalar vanishes, leaving its normalized measure undefined. [Fits](results/SLR609_fits.csv) involving this degenerate size cannot establish asymptotic behavior.

**610A–C.** See the [identity check](results/identities.json), [shrinking-window diagnostics](results/archive/archive_obstruction.csv) and [retargeted archive](results/archive/archive_separation.csv). The archive bounds can exploit the original λ = 5/N at the new cutoff. The last column uses only λ = 5/6. At N = 6 this matches 608 exactly by construction. The two methods give different bounds at N = 4 and ρ = 9. Neither establishes monotonicity of the actual mass difference. The direct four-site ρ = 64 run is separate from the older archive. A blank denotes unavailable data.

**610D.** The [direct four-site comparison](results/fixed_N4/fixed_separation.csv) gives positive resolvent margins. With A the measured vector second moment and B the scalar inverse-moment upper estimate, AB² is 0.426756 and 2.125946 respectively. Both exceed 4/27. These estimates fail the sufficient test. The implication in 610D still requires independently justified uniform bounds for every sufficiently large even N. Thermodynamic persistence, isolated poles and particle identification remain open.

## Replay from this directory

Use Python 3.12 with NumPy and SciPy. Numba accelerates the two-site checks and is required for larger solves. Install with python -m pip install -r requirements.txt.

```sh
export OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
python -m unittest discover -s tests -v
python verify_completed.py
python TFT_SLR_610.py archive --alpha 1 --out replay/archive
python TFT_SLR_610.py identities --out replay/identities.json
python ../TFT_SLR_609.py ../TFT_SLR_608_N2.csv ../TFT_SLR_608_results.csv ../TFT_SLR_608_N6.csv --no-plot --out replay/SLR609
# Optional fresh calculation
python TFT_SLR_610.py solve --N 4 --rho 9 64 --out replay/fixed_N4
```

On macOS, use shasum -a 256 -c SHA256SUMS. Use fresh output paths to preserve the submitted results. The uniform and obstruction commands evaluate user-supplied hypotheses. The example uniform JSON is hypothetical.

## Provenance

Integrated from TFT_SLR_610_Completed.zip. The [608 solver](../TFT_SLR_608.py) and [four-site](../TFT_SLR_608_results.csv) and [six-site](../TFT_SLR_608_N6.csv) inputs are shared with the repository. [N=2](../TFT_SLR_608_N2.csv) comes from the package transcript. Original archive output source names refer to these inputs split by size and coupling. Replay uses the repository filenames. The duplicate archive example was omitted. The original [validation report](VALIDATION.md) and example log describe the earlier package environment. The completed results include eight sector minima and six response rows from the subsequent four-site calculation. The integration replay checks the tables and archive without repeating large solves.
