# Lean 4.19 certificate sources
Eight independent files: seven scoped kernels + LSR scalar arithmetic. These files deliberately do NOT state or prove the Millennium closure theorems, the graph coercivity theorem as a fully formal graph theorem, OS reconstruction, or continuum convergence. They are pending-check until the pinned CI produces successful fresh logs. Each theorem has an explicit axiom report. The companion roadmap modules are unverified planning files, not theorem certificates.

Run from repository root:
```sh
cd formal/lean-4.19
lake env lean --version
./verify.sh
```
The existing repository verifier discovers the explicit pending-check manifest entries. Do not promote to L until successful replay and record the toolchain/commit/log. 
