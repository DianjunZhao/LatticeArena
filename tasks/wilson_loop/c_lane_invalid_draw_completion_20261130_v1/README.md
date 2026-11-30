# C-lane invalid-draw completion screen

This fixed synthetic screen compares the current valid-only linear percentile calculation with a worst-completion inverse-CDF order interval. The intervals share one seeded iid Normal toy vector and use nested invalid masks. It checks how keeping invalid draws in the planned quantile ranks changes the interval; it does **not** simulate a gauge ensemble, moving-block bootstrap dependence, or coverage.

| Invalid | Valid-only interval | Worst-completion interval | Planned denominator |
|---:|---:|---:|---:|
| 0/10000 (0.00%) | [-0.0179033, 0.0183079] | [-0.0179139, 0.0183076] | planned=10000, valid=10000, failed=0, abstained=0 |
| 50/10000 (0.50%) | [-0.0179005, 0.0183228] | [-0.0196047, 0.0200273] | planned=10000, valid=9950, failed=50, abstained=0 |
| 100/10000 (1.00%) | [-0.017906, 0.0183344] | [-0.0222164, 0.02284] | planned=10000, valid=9900, failed=100, abstained=1 |
| 125/10000 (1.25%) | [-0.0179093, 0.0183379] | [-∞, 0.029696] | planned=10000, valid=9875, failed=125, abstained=1 |

![Valid-only and worst-completion intervals](invalid_completion_intervals.png)

Text flow: `B planned slots -> m invalid / v valid -> lower rank ceil(B alpha/2) with m leading -infinities -> upper rank ceil(B(1-alpha/2)) with m trailing +infinities -> invalid-fraction and halfwidth gates -> independent MBB coverage remains required`. At 1% invalid the selected valid ranks move from the tails of the valid-only sample to ranks 25 and 9,875 of 9,900 valid values. At 1.25%, the lower endpoint is unbounded and the existing 1% gate also fails.

The candidate helper remains separate from the frozen primary C protocol until an independent reviewer approves it and a disjoint calibration study evaluates dependence-aware coverage, invalid-draw handling, and the `L={2,5,10}` block-length hull. C remains `NOT_READY/UNCERTIFIED`; no production bytes or sealed split were accessed.
