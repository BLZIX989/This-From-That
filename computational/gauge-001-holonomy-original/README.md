# GAUGE-001 exact certificate

Companion to [TFT-GAUGE-001](../../docs/gauge/TFT_GAUGE_001.md). Repository-origin code; no changes to archived computational files. Python 3.11 and SymPy 1.14.0 (already pinned by existing GR+SM CI). From repository root:

    python computational/gauge-001-holonomy-original/certificate.py --check computational/gauge-001-holonomy-original/results.json

Without --check, prints deterministic JSON. Reuses the original BRIDGE-008 and Bridge 003 exact geometry modules and compares the independently regenerated witness file in memory. Checks all 3601 flag-cover fundamental loops, all 601 base fundamental loops and multiplication consistency, using Z[phi] quaternion operations and exact proportionality; counts based loop classes in one deterministic tree. Verifies the kinematic S4 representation and projective cocycle, exact Hubbard leakage rank, and modular minors for five small collective symmetry tests. The rational rank upper bounds follow from the analytic theorem. No full many-body spectrum, Lean kernel proof, continuum or physical fit is claimed.
