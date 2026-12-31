# TFT-SYNC-006 — Inherited CI integrity failure

The initial push run 52892057595 failed in the existing integrity job at `Registry routing output changed: registry-coverage.json`. The exact same failure occurred on the parent main commit c5278b8c46d1fcbe0364e92a07dbc71ac9f50ccd in run 52891541773, before comparative integration. The first output comparison, equation-bridge-crosswalk.csv, passed, and the rebuilt data retained 5,540 records and 26 bridge nodes. All archived dependency report checks and 147 active archive migration checks passed before the mismatch.

The inspected generated registry-coverage.json contained the obsolete bridge-register.csv digest e7242e298128f08a03d8d7168d6ff29e2888ea653946118635ea229696f1a7b1. The byte-preserved current bridge-register.csv SHA-256 is 9fbe612bb3f4831d33ab8f85120cb31381791eb03cd9444d586c18104731c45d. The other four stand-alone inputs matched their recorded digests. The synchronization follow-up changes only this stale generated digest, leaving the bridge register, equation crosswalk, original status and verification requirement unchanged. CI must rerun to check the regenerated full coverage and all other dependencies. No result is promoted on the basis of the metadata correction.

Original failure: https://github.com/BLZIX989/This-From-That/actions/runs/52892057595

Parent failure: https://github.com/BLZIX989/This-From-That/actions/runs/52891541773
