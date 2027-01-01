# Verification report

- Eight unittest cases passed, including 300 deterministic randomized
  positive spectral measures (both retargeting directions, weight bounds,
  inverse-moment obstruction and near-saturation inequality), archived CSV
  reproduction, source normalization, uniform criterion, invalid inputs,
  residual-derived norm recovery, and N=2 all-column probe checks.
- Original source SHA256:
  6aad78f4664bfa345cb56eb1c5dd82d264e4c810495eee6f46b99da039e0f885
- N=2 full reduced space: 88 states, momentum dimensions 50 and 38.
- N=2 scalar maximum column norm: 4.464076442473839e-16.
- N=2 vector alias maximum column error: 0.0.
- All available 13 archived rows processed; no fabricated N=4 rho=64
  or scalar N=2 entries.
- Direct fixed-energy N=2 solves at rho=9 and 64 passed dense numerical
  resolvent checks. Archived-recovered probe norms agree with those
  direct numerical norms to eight decimal places.
- At N=6, conditional unweighted mass within the factor-two interval
  [5/(2N),10/N] for alpha=1 is at least 0.9079784177 at rho=9 and
  0.9441167299 at rho=64 for the staggered vector probe. This is distinct
  from the energy-weighted spectral separation bounds.
- Test environment: Python 3.12, NumPy 2.3.5, SciPy 1.17.0. Numba was
  unavailable, so the N=2 tests used the pure-Python fallback. The
  N=4/6 Numba path was not exercised; no large solves were rerun.
- No rigorous interval floating-point arithmetic, global ground enclosure,
  true-ground error propagation, uniform-in-N model hypotheses or
  experimental identification are claimed.

See examples/test_log.txt for the actual test output.
