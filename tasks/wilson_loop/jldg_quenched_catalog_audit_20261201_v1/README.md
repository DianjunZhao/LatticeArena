# JLDG faceted-catalog check for quenched Wilson source candidates

**Checked:** 2026-12-01 (local date). The queried source is the official [JLDG ensemble/configuration catalog](https://www.jldg.org/ildg-data/index.html) and its linked [QCDml faceted navigation](https://www.jldg.org/facetnavi/). The catalog page says LFN/configuration listings are searchable by facets; the navigation page's live JavaScript calls `getfacet.php` and `getensemble.php`. Exact request forms and complete JSON responses are preserved in [`responses.json`](responses.json).

## Result

For `rgrid=ldg`, the facet API returned 247 ensembles and only these `numberOfFlavours` values: `2` (85), `2+1` (104), `2+2` (58). The size facet includes `16/16/16/32` (41 ensembles), but does not include `16/16/16/16`.

Restricting to `size=16/16/16/32` and `gluon=plaquetteGluonAction`, the available beta facets are `2.1` (3), `2.10` (1), `5.2` (1), `5.25` (1), `5.29` (3), `7.2` (1). Exact `numberOfFlavours=0` returns 0 ensembles; exact beta filters `6.0` and `6.00` under the target geometry/action also each return 0.

This rules out the current **public ILDG facet catalog** as a source for the requested quenched `N_s=16, N_t=16/32, beta=6.0` Wilson ensemble. It does not rule out an unpublished, request-only, private, or non-ILDG package. No gauge files or measurement arrays were requested or downloaded, and the result supplies no C/F physical measurements.

## Text diagnostic

```text
rgrid=ldg catalog
  -> Nf facets = 2, 2+1, 2+2; no Nf=0
  -> 16^3 x 16 absent; 16^3 x 32 + plaquette action has beta facets above
  -> beta=6.0 and 6.00 each return 0 ensembles
  -> no matching public catalog source; C/F source gate remains abstain
```

Current Wilson C/F status remains `NOT_READY/UNCERTIFIED`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`; `physical_score=null`; sealed inputs closed. A future exact-match package still needs source owner, action/beta/geometry/BC, ordered configuration IDs, byte checksums, reader hash, authorization, and lane-specific estimator/coverage receipts.
