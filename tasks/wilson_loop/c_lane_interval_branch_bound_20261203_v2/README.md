# Independent C-lane interval branch-and-bound check

This diagnostic checks the active-face/KKT extremizer with a separate global
enclosure that does not use KKT equations. For positive means
`mu=(mu0,mu1,mu2,mu3)`, the Creutz log is
`chi=-log(mu0)+log(mu1)+log(mu2)-log(mu3)`. On each rational mean box, the
code first computes the exact projection range. It prunes a cell only when
that range is disjoint from the frozen `g.mu` slab. Exact interval-consistency
updates tighten each coordinate without removing any feasible point. Signed
log monotonicity gives an outward interval for `chi` on every retained box.

The independent solver brackets the global minimum from below with the lowest
cell bound and from above with a feasible rational witness. It brackets the
global maximum in the reverse way. It bisects the cell responsible for the
larger remaining gap. `CONDITIONAL_INTERVAL_BNB_EXTREMA` means both extremum
brackets meet the requested tolerance. A budget stop is
`ABSTAIN_SUBDIVISION_BUDGET`; all current feasible leaves remain in the
compressed `exact_cell_ledger.jsonl.gz`, together with exact parent/child
bounds and statuses.

The pilot box/projection fixture is independently enclosed to width 0.03 per
extremum, and both active-face endpoints lie within their respective brackets.
All active-face candidate objective intervals are also checked against the
independent global outer range. The report adds a single-free-coordinate
fixture and six small random boxes from a fixed NumPy seed. Budget-abstained
random cases remain in the denominator with their feasible leaves preserved.
The balanced degenerate slab deliberately reaches its 256-split budget and
abstains; the singleton projection corner resolves with no splits; an empty
slab abstains before branching. The figure compares the global enclosures and
active-face result, then shows split and retained-leaf counts.

![Independent C-lane global enclosures and budget behavior](independent_extrema_enclosures.png)

These are synthetic arithmetic checks only. The interval method may be loose,
and its budget stop remains visible. It does not validate the MBB event,
`g` construction, statistical coverage, finite-T Creutz estimand, data source,
or any physical C-lane gate. C/F remain `NOT_READY/UNCERTIFIED`,
`physical_score=null`, sealed inputs closed.
