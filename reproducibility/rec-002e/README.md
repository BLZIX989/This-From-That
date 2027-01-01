# REC–002E replay

Run from the repository root: `python reproducibility/rec-002e/replay.py | cmp - reproducibility/rec-002e/results.json`. No external Python packages are required.

Tests: reference grid resolutions 1, 2, 3, 4 and 8; the 5- and 16-cell at 1, 2, 3 and 4; the 600-cell at 1 and 2. Integer barycentric keys are used before radial projection, so equality, incidence, exact determinants and the flag/charge permutations are exact. The rational Dirichlet quotients on undecorated grids are trial upper bounds, not computed eigenvalues. Rank and floor fields in the JSON are analytical consequences of the checked local holonomy and REC.002D.12, not numerical matrix diagonalizations. All-m geometric, spectral and smooth-holonomy arguments are supplied in the manuscript.
