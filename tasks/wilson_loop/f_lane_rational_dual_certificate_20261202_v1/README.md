# F-lane rational dual-certificate regression

Synthetic exact-rational CPU checks for a sufficient exclusion witness. The checker verifies symmetric PSD dual matrices and the exact maximum over a rational moment/node box; it does not construct a witness or read Wilson-loop measurements.

- Incompatible box: exact maximum `-3/10` -> `CERTIFIED_EXCLUSION`.
- Positive ground-node fixture: exact maximum `26/375` -> `UNRESOLVED_REGION_RETAINED`; it is retained.
- Interior stationary-point fixture: exact maximum `1/4`.
- Indefinite dual negative control: `ABSTAIN_DUAL_CERTIFICATE_INPUT`.
- Scenario denominator planned/valid/failed/abstained = `4/3/0/1`.

Text flow: `joint C4..C7 moment box -> rational Z_B,Z_C -> exact PSD validation -> enumerate all eight moment vertices and each x-quadratic maximum -> strict negative upper bound certifies exclusion; any nonnegative maximum leaves the region unresolved; malformed witness abstains`.

This only verifies the algebraic certificate checker. It does not prove the measured moment box, q upper bound, common coverage, omitted-state envelope, Nt16/Nt32 matching, or F-lane force error budget. F remains `GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.
