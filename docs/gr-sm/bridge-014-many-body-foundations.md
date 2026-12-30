# BRIDGE-014 — first algebraic many-body foundation

The existing certified-scaling program remains open; this checkpoint starts a
parallel formal operator foundation. The freshly verified [ManyBodyCore](../../formal/lean-4.19/bridge-014/ManyBodyCore.lean)
has eight declarations: disjoint tensor-factor commutation, tensor projection,
physical fixed-space membership, invariance, projection range and simultaneous
constraint preservation. These are algebraic linear-map theorems, not a checked
infinite-dimensional interacting gauge representation or certified spin-chain
eigensolver.

The parallel [COSMO-024 source derivation](../cosmo/README.md)
constructs a distinct SU(2) external metric-source regulator. It derives
local rank six and exact zero-magnetic-coupling plaquette energy tomography,
including an infrared shear cancellation. The conditional backreaction theorem
assumes a positive geometric stiffness and does not derive it. Original FM.18
identification remains a separate obligation.

Next: define model-specific finite state spaces, projected local operators
and source spectral measures in Lean; certify finite-cycle spectral edges
and source residues; control the omitted complement and finite-size errors.
In the voxel track, extend the source response to nonzero magnetic coupling,
derive geometry dynamics and constraints from a specified common action and
test tensor/static infrared responses. The two tracks share abstract
operator foundations but neither model is silently substituted for the other.

COSMO-023 contributes [13 freshly verified finite-positive-sum and conditional residue theorems](../../formal/lean-4.19/cosmo-023/VoxelResidue.lean), including a generic finite spectral moment split and an abstract many-source frame criterion. They complement rather than replace the tensor-factor core; the spin-two sector spectral certificates remain open.
