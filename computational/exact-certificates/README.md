# TFT exact certificate kernels — EXEC–001A

This small **dense** reference verifier uses Python's arbitrarily precise rational arithmetic, not floating-point eigenvalues. It accepts real symmetric rational matrices and exactly realifies rational Hermitian matrices. It is not intended to replace MID-F/H's sparse integer factors on 13,824-dimensional blocks. It can independently verify small witnesses, matrix inequalities, complete source-space examples, Schur complements, and compressed response blocks. No continuum or physical identification is inferred from a pass.

## Mathematical certificates

For a real symmetric block with a positive pivot p,

    A = [[p, cᵀ], [c, B]],
    S = B − ccᵀ/p,

the quadratic form is

    (x,y)ᵀ A (x,y) = p(x+cᵀy/p)² + yᵀ S y.

Thus A is positive semidefinite if and only if S is PSD, and its rank is one plus the rank of S. A negative witness y for S lifts to x=−cᵀy/p. If a zero diagonal has a nonzero off-diagonal entry a_ij, setting v_j=1 and v_i=−(a_jj+1)/(2a_ij) gives vᵀAv=−1. A negative diagonal gives a coordinate witness; a zero matrix is PSD of rank zero. Recursion decreases the dimension. These identities prove correctness of the PSD procedure; the returned negative witness is also re-evaluated exactly.

For Hermitian H=R+iI (R symmetric, I skew-symmetric), realification sends z=x+iy into (x,y), and z*Hz=(x,y)ᵀ[[R,−I],[I,R]](x,y). It preserves PSD and doubles the real rank. Floats are rejected rather than silently treated as exact input. Exact input intervals for measured or floating quantities are a separate obligation.

For independent column bases U,V, verify HU=0, UᵀV=0, dim U+dim V=n, UᵀU ≻0, VᵀV ≻0, and

    VᵀHV − g VᵀV ⪰0,   g>0.

Then U is the full kernel and the Hermitian real-space gap is at least g. Conversely, failure with an exact witness in V refutes that bound. This test refuses incomplete complement bases.

### The MID–001H Euclidean Gram gate

For x=t*g≥0 and positive integer n>x, the elementary inequalities 1−u≤exp(−u) and 1+u≤exp(u), u=x/n, imply the rational enclosure

    L=(1−x/n)^n ≤ exp(−x) ≤ (1+x/n)^(−n)=U.

Given PSD G0 and Gt, eps≥0, test

    L G0 + eps I − Gt ⪰0     => certified
    U G0 + eps I − Gt not PSD => refuted (exact negative witness)
    otherwise                => inconclusive.

Adaptive refinement doubles n until a certificate/refutation is obtained or a declared cap is reached. The identity (1±u/2)² = 1±u+u²/4 proves nested rational brackets under doubling (for n>x), with the elementary exponential limit giving convergence. The exact scalar Schur, witness, and bracket-doubling identities have a [Lean companion](../../formal/lean-4.19/execution-001a/ExactCertificate.lean); the matrix recursion and exponential enclosure are proved here analytically. A failure of the lower bracket alone is not a refutation. This avoids relying on unverified floating exponent values. The error eps must be justified separately. A fixed finite family is not a dense limiting source dictionary (the hidden-sector regression demonstrates this). A continuum implication additionally requires an independently constructed positive self-adjoint continuum Hamiltonian, convergence at one common physical time, and dense connected sources in the full vacuum complement.

## Replay

    cd computational/exact-certificates
    python -m unittest -v
    python replay.py

The regression suite exhaustively verifies the PSD result on 343 symmetric integer 2×2 matrices (entries −3 through 3) against the exact determinant/diagonal criterion, verifies every negative witness, and covers rank deficiency, Hermitian realification, complete complement checks, and three-way Euclidean Gram decisions. The synthetic examples are tests of the certificate machinery, not TFT physical spectra.
