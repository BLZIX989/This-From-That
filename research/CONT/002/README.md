# TFT–CONT–002 — Conforming spacetime slabs and dyadic gluing

**Status:** constructive affine geometric theorem and exact finite replays; physical count-changing evolution open. This does not change FM.18 or CAL.524 and asserts no new GCI milestone or interacting gap.

On the REC–002E radial-affine 16-cell mesh, use the intermediate ordered edgewise tetrahedra `P_m` and decorate each by a centroid to obtain `T_m`. The spatial tetrahedron count is 64m³. Fixed-resolution products use four staircase pentachora per tetrahedron. The dyadic transition takes one intermediate tetrahedron at the bottom (four decorated children), eight nested intermediate tetrahedra at the top (32 decorated children), and cones the compatible boundary triangulation from an interior midpoint. A side edge prism has five triangles, a side triangle prism twenty tetrahedra, so the tetrahedron prism has 116 pentachora. Each is nondegenerate. Shared face triangulations agree from either incident cell. The oriented boundary is the top slice minus the bottom slice. This gives 256m³ fixed, 1856m³ dyadic, and 4160m³ coarse-fixed/dyadic/fine-fixed pentachora.

## Reproduction

- `python reproducibility/cont-002/replay.py` — fixed m=1–4, dyadic m=1–3, three-slab chains m=1–2. All integer nondegeneracy, incidence, exterior orientation, boundary-square, volume and face-count tests pass; archived in mesh-results.json.
- `python reproducibility/cont-002/overlap.py` — all 128 rational coarse/fine overlap fractions for a single intermediate reference tetrahedron. Sixteen fine decorated cells straddle coarse decorated interfaces. The normalized scalar transfer has exact Gram eigenvalues 1, 151/225 (twice), 118/225; polar correction restores isometry preserving constants, not gauge transport. Archived in overlap-results.json.
- [Manuscript (LaTeX)](../../../manuscripts/refinement/TFT_CONT_002_Spacetime_Slabs.tex) · [PDF](../../../manuscripts/refinement/TFT_CONT_002_Spacetime_Slabs.pdf)
- [Lean companion](../../../formal/lean-4.19/cont-002/SlabKernels.lean): ten scoped scalar/count identities; all kernel-verified in push workflow 53331396636 (both jobs passed); not a full formalization. The actual [axiom reports](lean-axioms.log) are preserved.
- [Equation register](../../../registers/cont/002-equation-register.csv)
- [Proof dependencies](dependency-register.csv)

## Acceptance gates

1. Geometric simplicial refinement and oriented gluing: proved by construction; finite exact tests passed.
2. Affine scalar common-space transfer: exact rational overlap, necessary polar correction, constant preservation.
3. Gauge-compatible physical isometry J: open; must establish original transporter and holonomy compatibility, including temporal links; finite scalar lift is not an electronic Fock lift.
4. Norm/resolvent form convergence and physical clock: open. With self-adjoint normalized generators, the conditional Duhamel bound is t ||K_f J-JK_c||/hbar. Summable defect controls finite slab chains.
5. Dynamical selection of spacetime, Lorentzian metric, causal response and interacting spectral survival: open. MID–001J/K obstruction is retained, including sixteen soft reference modes.

Academic methods: Arnold–Falk–Winther, *Finite element exterior calculus, homological techniques, and applications*, Acta Numerica 15 (2006), DOI 10.1017/S0962492906210018 (commuting cochain projections); Erickson et al., *Spacetime Meshing with Adaptive Refinement and Coarsening*, SoCG 2004, https://jeffe.cs.illinois.edu/pubs/refine.html (adaptive spacetime mesh comparison). These are methods, not claims that TFT's physical transfer has been proved.
