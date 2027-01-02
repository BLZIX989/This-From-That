# Consolidation first-cycle verification

Original merged commit: `27802c6861820f8cdd1a27c61ae1b27bd5e6c27c`.

All 21 triggered workflows finished: 20 successful scoped REC/MID certificate workflows and one failed aggregate Reproducibility run. Its integrity job passed archival provenance, registry navigation, canonical SLR register and proof-coverage tests, then failed solely on the stale digest for the updated `docs/research-index.md`. Downstream jobs were skipped, not failed mathematical certificates. The repair refreshes that single stale digest, explicitly registers the new consolidation and MID-001G artifacts, and adds deterministic index/replay checks to the aggregate workflow.

| Workflow | First cycle | Run |
|---|---|---|
| Reproducibility | failure | [53228240132](https://github.com/BLZIX989/This-From-That/actions/runs/53228240132) |
| MID-001A scoped certificate | success | [53228240106](https://github.com/BLZIX989/This-From-That/actions/runs/53228240106) |
| REC-002M scoped certificate | success | [53228240245](https://github.com/BLZIX989/This-From-That/actions/runs/53228240245) |
| REC-002Q scoped certificate | success | [53228240207](https://github.com/BLZIX989/This-From-That/actions/runs/53228240207) |
| REC-002A scoped certificate | success | [53228240298](https://github.com/BLZIX989/This-From-That/actions/runs/53228240298) |
| REC-002K scoped certificate | success | [53228240128](https://github.com/BLZIX989/This-From-That/actions/runs/53228240128) |
| REC-002C scoped certificate | success | [53228240046](https://github.com/BLZIX989/This-From-That/actions/runs/53228240046) |
| REC-002S scoped certificate | success | [53228240075](https://github.com/BLZIX989/This-From-That/actions/runs/53228240075) |
| REC-002B scoped certificate | success | [53228240042](https://github.com/BLZIX989/This-From-That/actions/runs/53228240042) |
| REC-002N scoped certificate | success | [53228240170](https://github.com/BLZIX989/This-From-That/actions/runs/53228240170) |
| MID-001B scoped certificate | success | [53228240116](https://github.com/BLZIX989/This-From-That/actions/runs/53228240116) |
| REC-002R scoped certificate | success | [53228240103](https://github.com/BLZIX989/This-From-That/actions/runs/53228240103) |
| REC-002T scoped certificate | success | [53228240211](https://github.com/BLZIX989/This-From-That/actions/runs/53228240211) |
| REC-002L scoped certificate | success | [53228240104](https://github.com/BLZIX989/This-From-That/actions/runs/53228240104) |
| REC-002O scoped certificate | success | [53228240057](https://github.com/BLZIX989/This-From-That/actions/runs/53228240057) |
| REC-002P scoped certificate | success | [53228240067](https://github.com/BLZIX989/This-From-That/actions/runs/53228240067) |
| REC-002D scoped certificate | success | [53228240297](https://github.com/BLZIX989/This-From-That/actions/runs/53228240297) |
| MID-001C scoped certificate | success | [53228240112](https://github.com/BLZIX989/This-From-That/actions/runs/53228240112) |
| MID-001D scoped certificate | success | [53228240061](https://github.com/BLZIX989/This-From-That/actions/runs/53228240061) |
| MID-001F scoped certificate | success | [53228240225](https://github.com/BLZIX989/This-From-That/actions/runs/53228240225) |
| MID-001E scoped certificate | success | [53228240038](https://github.com/BLZIX989/This-From-That/actions/runs/53228240038) |

The successful MID-001F scoped run includes its finite replay and scoped Lean declarations; it does not establish eventual rank four. MID-001G replay remains a synthetic trial-space illustration, not a full CAL.524 eigensolve or Lean proof. The repaired aggregate workflow must finish before reporting an all-green cumulative replay.
