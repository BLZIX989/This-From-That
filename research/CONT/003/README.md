# TFT–CONT–003 — Covariant spacetime gluing and local transfer obstruction

**Scope:** unchanged REC-E / CONT-002 geometry and CAL.524 reference spin transport. Constructive covariant finite-fiber isometries, analytical uniform mixed-holonomy and reference generator-defect obstructions, exact replay. No original count-changing dynamics or physical Gauss-law transfer is asserted.

## Results

- Fixed static reference slabs admit identity temporal maps and inherited spatial links; mixed loops are flat there even though spatial holonomy is nontrivial. The cross-time law is a chosen auxiliary transport, not a derived FM.18 temporal connection.
- Per intermediate parent, the exact 32×4 overlap table has 16 pure, eight double and eight triple rows: 56 links, 32 mixed triangles and eight triple fans. All mixed faces are in the cell-center overlap graph, not necessarily primal triangles of the pentachoral spacetime mesh.
- Every triple fan has at least one mixed loop with norm defect ≥ sqrt(2−sqrt(3)), regardless of the temporal unitaries; sharp for a single spin fan. Direct CAL.524 on distinct points gives √2 spin defect. The full mesh replay verifies 89,600 overlap links and 51,200 mixed triangles at m=1–4 and checks 576 representative actual CAL triangle intervals with 912 unit-link checks.
- For any temporal unitary blocks, J_ai = p_ai V_ai / sqrt(8), G=J*J lies between I/2 and I. The polar map L=JG^(-1/2) is local, isometric and gauge-frame covariant. Four pure rows per coarse face give J*P_pure J=I/2 and L*P_mix L=I−G^(-1)/2 ≥ G−I/2. Every unit vector in one coarse decorated cell has mixed mass at least 13/60. Eight exact rational quaternion regression cases verify covariance and 24 PSD certificates.
- In the unweighted reference adjacency with unitary fiber blocks and any scalar energy shifts, K_m=A_m(β_m I−B_m), the block-parent-local polar transfer satisfies **||K_2m L_m−L_m K_m|| ≥ A_m sqrt(13/60)**, independent of the fine clock and all choices of unitary overlap maps. The proof projects the defect onto mixed cells of a neighboring parent: fine exterior edges land only on pure cells, while coarse transport followed by polar lift has a nonzero mixed component.
- The covariant differential obeys d_U^1 d_U^0 f=(U_ki−U_kj U_ji)f_i. This is curvature, not a violation of the untwisted incidence identity. Exact degree-wise transfer would have to intertwine curvature; general curved or low-energy-core transfer is not ruled out.

## Next

CONT–004: non-parent-local physical dressing and interface Schur reduction. Recover reference and original interacting generators with uniform estimates on a specified common low-energy physical core, gauge projection, and accumulated slab transfer. Keep MID–001K soft modes; no topology or reference dynamics changed. A full-norm obstruction to this particular lift does not imply a finite-time propagator obstruction or a physical mass-gap result.

[Proof PDF](../../../manuscripts/refinement/TFT_CONT_003_Covariant_Gluing.pdf) · [LaTeX](../../../manuscripts/refinement/TFT_CONT_003_Covariant_Gluing.tex) · [Lean companion](../../../formal/lean-4.19/cont-003/CovariantGluing.lean) (12 scoped scalar, group and ring declarations kernel-verified in push workflow 53336349954; [archived axiom reports](lean-axioms.log); full geometric/operator proofs analytical) · [Equations](../../../registers/cont/003-equation-register.csv) · [Dependencies](dependency-register.csv) · [Mesh and interval replay](../../../reproducibility/cont-003/replay.py) · [Results](results.json) · [Gauge regression](../../../reproducibility/cont-003/gauge_replay.py) · [Gauge results](gauge-results.json).

Methods: Daniel Berwick-Evans, Anil N. Hirani, Mark Schubel, *Discrete Vector Bundles with Connection and the Bianchi Identity*, https://arxiv.org/abs/2104.10277. This supports curved discrete differential structures, not a proof of TFT's physical transfer.
