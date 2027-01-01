# DIM-001 diagnostic results

* Standard-library validation: PASS.
* Fourier factorization, discrete eigenvalue O(h²) convergence, and intermediate diffusion plateaus verified.
* 96 CSV data rows from N in {16,32,64,128}, d in {1,2,3}, and eight diffusion times.
* At N=128, tau=20: running spectral dimension d=1: 1.006412693091948; d=2: 2.012825386183896; d=3: 3.019238079275844.
* No many-body ring calculations, transporter-consistent refinement, new Lean verification or proof of emergent 3D were performed.
