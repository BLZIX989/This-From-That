# COSMO-025 exact induced-response diagnostics
Run `python3 computational/cosmo-025/check_induced.py` and compare its JSON
with induced_exact.json. Checks use exact rational Haar moments via a
24-cell quaternion design, spin-support enumeration for open and periodic
boxes, exact inverse moments and a direct inhomogeneous Fourier-weight test.
These are leading strong-coupling coefficients, not a finite spin
truncation or a nonperturbative metric pole computation.
See the COSMO-025 manuscript and reproducibility archive.
