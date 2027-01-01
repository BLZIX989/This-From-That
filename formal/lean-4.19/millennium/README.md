# Lean 4.19 certificate sources

Eight independent files contain nineteen scoped algebraic declarations. All were successfully replayed with Lean v4.19.0 and the pinned Mathlib revision in [run 53106863636](https://github.com/BLZIX989/This-From-That/actions/runs/53106863636) at source commit `2d4d36445582223e6361e195896f425d8fcb77af`. The archived axiom reports, source hashes, exact signatures and verification result are in [Phase I evidence](../../../research/MILL/phase-I/2027-01-01/README.md).

These files deliberately do NOT state or prove the Millennium closure theorems, graph coercivity as a fully formal graph theorem, OS reconstruction, or continuum convergence. The 4.37.1 companion project remains separate and unverified here.

Run from the repository root:

```sh
python scripts/check_repository.py
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
python research/MILL/phase-I/2027-01-01/verify_evidence.py
bash formal/lean-4.19/verify.sh
```
