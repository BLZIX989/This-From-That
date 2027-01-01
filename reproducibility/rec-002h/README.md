# REC–002H exact replay

From repository root run: python reproducibility/rec-002h/replay.py | cmp - reproducibility/rec-002h/results.json

The standard-library replay evaluates all 18,432 local matrix-element occupation commutator signs with the identity-spin example from REC–002G. It constructs ten refined closed graphs totaling 38,512 cells and 77,024 dual links, checks the seven-edge overlap branching, time-ordered chain combinatoric counts and graph-distance support for lengths one through eight from a fixed root, and verifies an exact signed weighted Laplacian form and illustrative rational response thresholds. The arbitrary-spin spectral and Lieb–Robinson statements are analytical. This is not a many-body dynamical simulation, a fitted velocity calculation or a physical continuum test.
