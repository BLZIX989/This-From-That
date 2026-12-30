# Computational reproducibility

The scripts and output files in each experiment are unchanged from the public ZIPs. Each experiment has its own directory and retains the original local imports. The [provenance manifest](source-provenance.csv) identifies and hashes every exposed archive member.

| Experiment | Run from its directory | Dependencies and scope |
| --- | --- | --- |
| [Calibration](calibration/) | `python3 TFT_Calibration_Certificate.py` | Python 3.11+; exact rational/integer comparisons, decimal display |
| [C36](c36/) | `python3 TFT_C36_Certificate.py` | Python 3.11+, SymPy; exact finite graph and symbolic spectrum |
| [Finite canonical](finite-canonical/) | `python3 twisted_certificate.py`, `python3 interaction_certificate.py` | Python 3.10+; exact finite graph and rational certificates |
| [Finite canonical — two-cell diagnostic](finite-canonical/) | `OPENBLAS_NUM_THREADS=1 python3 archived_projected_two_cell.py` | NumPy, SciPy; numerical benchmark |
| [FM.34 constructive exchange](fm34-exchange/) | `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 exchange_certificate.py` | NumPy, SciPy; exact discrete certificate |
| [FM.34 one-flip diagnostic](fm34-exchange/) | `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 one_flip_numerics.py` | NumPy, SciPy; floating-point Ritz estimates, not the singlet gap |
| [Renormalized selection](renormalized-selection/) | `python3 TFT_Renormalized_Certificate.py` | NumPy, SciPy, SymPy, mpmath; exact finite comparisons and numerical display results |
| [Integrated proof series](archived-standalone/) | `python3 TFT_exact_certificates.py` | Python 3, SymPy; rational and symbolic assertions with archived log/results |
| [Bridge 003](bridge-003/) | `python3 current_certificate.py`, `python3 cover_girth.py`, `OPENBLAS_NUM_THREADS=1 python3 current_numerics.py` | Exact signed-Fock and cover certificates; NumPy/SciPy numerical two-cell Ward diagnostic |
| [Bridge 004](bridge-004/) | `python3 haar_endpoint_certificate.py`, `OPENBLAS_NUM_THREADS=1 python3 triangle_qmc.py` | Exact continuous Haar interval in the equal-weight specialization; unequal-weight QMC diagnostic |
| [Bridge 009–013](bridge-009-013/) | `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 precision_check.py`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 soft_modes.py`, `python3 exact_checks.py` | Float64 finite Ritz/moment diagnostics; exact symbolic spin-two and signed-cycle checks; see [environment](bridge-009-013/environment.txt) |
| [GR + SM bridge certificate](gr-sm/README.md) | `python3 exact_bridge_certificate.py`, `python3 build_crosswalk.py` | Exact conditional algebra, noncommuting source response, registry routing |
| [COSMO-019–021](../docs/cosmo/README.md) | Extract [reproducibility ZIP](../reproducibility/gravity-cosmology/TFT_COSMO_019_021_Reproducibility.zip), verify SHA256SUMS, install requirements and run `bash run_all.sh` | Exact fourth-order rational tensors, connected-cluster certificates, and floating-point truncated-band diagnostics; archived logs and CSV registers included |

Run experiments in a **copy** of their directory if you want to preserve the archived JSON bytes: some scripts regenerate outputs in place. The original archive remains authoritative for the full manuscript, compile instructions and any files not extracted here. Exact outputs and numerical diagnostics should be compared using their documented assumptions; numerical results can vary with software versions, platform and tolerances. The dependencies above reproduce the requirements stated in the archived readmes; the original Python environment was not fully locked.

Archived computation logs are evidence of the earlier runs, not claims that every experiment was rerun while organizing this repository.

BRIDGE-008–011 numerical artifacts are retained historically, but their float16 square-root rounding is reproduced and corrected in BRIDGE-009–013. See the [correction ledger](../docs/gr-sm/bridge-009-013-numerical-corrections.csv). The new transverse long-wave response is not the old maximum transverse response. Exact-computation certificates and finite Ritz estimates are not Lean kernel reports.
