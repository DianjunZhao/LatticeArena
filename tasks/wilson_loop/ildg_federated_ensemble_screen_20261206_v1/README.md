# ILDG federated ensemble metadata screen

**Checked:** 2026-12-06. This was a read-only metadata query; no configuration metadata, file catalogue entries, gauge fields, or loop bytes were fetched.

## Coverage

The live [DESY MDC index](https://www-zeuthen.desy.de/ape-cgi-bin/mdc-punch.cgi?action=index) reported JLDG, LDG1, and LDG2 as responding, while PUNCH and UKLFT returned catalog errors. I paged through every ensemble entry exposed by the three responding instances and fetched each ensemble XML through the public `action=show` view:

| MDC instance | Listed ensemble entries | Detail responses |
|---|---:|---:|
| JLDG | 61 | 61 |
| LDG1 | 305 | 305 |
| LDG2 | 263 | 263 |
| **Total** | **629** | **629** |

The list endpoint uses 100-entry pages (`skip=0,100,...`). These are regional catalog entries; counts are not deduplicated across regions and do not imply that the catalogs cover every public, private, or request-only archive.

## Screen and result

The required candidate must have spatial extent `16^3`, `N_t=16` or `32`, Wilson plaquette gauge action, explicit `beta=6.0`, and quenched `N_f=0` metadata. The screen found **no exact match** among the 629 returned entries.

- Three `beta=6.0` Wilson-plaquette entries are `qcdML`/`hands-on` examples with geometry `8^3 x 16`; their metadata does not establish the required `N_f=0` production source.
- Five distinct `beta=6.0`, `16^3 x 32` ensemble URIs in the `qcdsf/clover_nf2p1` family (some are listed by both LDG1 and LDG2) declare `N_f=2+1` and an improved gauge action, so they do not match the frozen quenched Wilson target.
- No matching `16^3 x 16` quenched Wilson entry appeared in the returned records.

Text diagnostic:

```text
live MDC index -> 3 responsive ensemble catalogs -> 629 metadata records
  -> beta=6 Wilson-plaq examples: 8^3 x 16 qcdML records, N_f not established
  -> beta=6, 16^3 x 32 records: N_f=2+1 and improved gauge action
  -> no exact 16^3 x (16/32), beta=6, quenched Wilson match
  -> no source receipt; Wilson C/F remain ABSTAIN / NOT_READY
```

This narrows the current public ILDG lead but does not prove that a source is absent from the failed instances, other archives, or a producer-held package. An exact ensemble metadata record would still not supply the ordered configuration lineage, checksums, calibration independence, matched `3x3` matrices, coverage proof, or reviewer receipt required by the task.
