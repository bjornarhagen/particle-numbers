# The smallest exact experiment can be expensive

Experimental · [Six-site inversion](RING_FINITE_RULES.md) · [Affinity bound](RING_AFFINITY.md) · [Verifier](ring_rule_price.py) · [Control](ring_rule_price_check.py)

Compare two designs with the same observation, a single bit saying whether weight one remains. Use the [twelve deterministic tables up to hidden order](RING_FIVE_RULES.md), known full heading retention, unit rates, fair independent starting signs and exact clocks. Require the chance of choosing the wrong table to be at most 1% for every table.

| Design | What the bound says |
| --- | ---: |
| Six sites, IAI and IAA at 0,1,2 and time 2 | At least 6,299,533 launches |
| 32 sites, three preparations and two deadlines | 44,000 launches suffice |

These bounds concern the stated designs. The second spends extra control over placement and time. Neither number is an optimum over experiments.

## Why the small experiment struggles

Use rules 0000 and 1000, differing only on II. The IAA reading is identical. For IAI the two probabilities B + 2r + v and B + 2r from the six-site calculation both lie between 0.0625199 and 0.062867. The outer endpoints have lower Bernoulli affinity than the true pair, giving a conservative necessary count by the [product affinity argument](RING_AFFINITY.md). One could supply that many IAI observations and simulate any IAA requests independently because their common law is known in this comparison. Even adaptive choice of these two tests within a fixed budget cannot improve the lower bound. This argument covers one bit per launch.

## A different schedule

1. Launch III 10,000 times and AAA another 10,000 times at sites 0,8,16. Observe at time 170. For each, a fraction below 0.7916 indicates the output matches the parents. In symbols this means f = 0 for III or g = 1 for AAA. Otherwise take f = 1 or g = 0, respectively.
2. Launch IAI 24,000 times at sites 0,15,30. At time 21 compare its observed fraction to the cuts in the row for the inferred II output. Above the high cut take q = 0, below the low cut take q = 1, otherwise q = 1/2.

| II output | q = 0 | q = 1/2 | q = 1 | High cut | Low cut |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 0.125980 | 0.103370 | 0.080761 | 0.11468 | 0.09206 |
| A | 0.134729 | 0.112119 | 0.089509 | 0.12342 | 0.10081 |

The first tests have margins exceeding 0.0174. The mixed test has margins exceeding 0.01128 in the correct row. Two one-sided Hoeffding tails for the pure decisions and two for the mixed decision sum to less than 0.009144. This covers the entire rule, including the risk of choosing the wrong row. It costs 132,000 input particles.

The verifier uses a backward recursion over the two relative positions. For IAI the first mixed pair follows I with probability 1−q and A with probability q. The first II pair chooses fairly between donors or draws a fresh sign, according to f. Mirror both the positions and signs to fix the first heading. Each step rounds downward, losing at most two integer units per proposal after scaling, and the [Poisson tail](RING_SERIAL.md) is included in the intervals. The control compares with a separate absolute-coordinate calculation on the six-site ring. The small search over placements motivated the schedule. The probability guarantees come from fresh deterministic bounds.
