# Two tests that tolerate different clocks

Experimental · [Earlier ambiguity](RING_CLOCK_LAWS.md) · [Verifier](ring_independent_clock.py) · [Control](ring_independent_tails.py)

Compare three identical copies of one unknown light, III against AAA. Each independently chooses a fair persistent direction. Every hop and co-located pair reaction has rate one. A matching output retains one matching heading chosen fairly. Record whether only one light remains. The equipment can be early or late by one time unit. The deviations can differ between inputs and between trials.

| Sites | Initial positions | Deadline | Launches | Report A from this many positive readings | Error under I | Error under A |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 32 | 0, 8, 16 | 170 ± 1 | 3,750 | 2,971 | <0.853% | <0.942% |
| 48 | 0, 16, 32 | 296 ± 1 | 1,700 | 1,259 | <0.942% | <0.964% |

The second test uses 5,100 copies. It removes the high contact rate from the [earlier 32-site decision](RING_SMALL_LIGHT.md), changes the placement and allows much more time. These settings were selected after exploring the model. The counts are sufficient. They do not measure the optimal cost.

## The clock error can depend on the path

For each launch imagine marking the first time one light remains. Once that happens the weight stays one. The observed indicator lies between its values at the earliest and latest permitted times on the same path. Therefore the observed **count** lies between the two endpoint counts, whatever chose the clock errors. Even an observer choosing the instant after seeing the entire path cannot escape those bounds.

Require a fixed number of independent underlying launches, all counted. Observation must leave the paths unchanged. The selected indicators themselves need not be independent. The latest endpoint bounds the false-positive count under I and the earliest endpoint bounds the positive count from below under A. Those endpoint counts each have a binomial law.

The [absolute-probability calculation](RING_CLOCK_LAWS.md) gives these outward bounds.

| Sites | I at latest, upper | A at earliest, lower |
| ---: | ---: | ---: |
| 32 | 0.77601 | 0.80738 |
| 48 | 0.71477 | 0.76460 |

The verifier computes the two endpoint tails with integers. The control sums from the other end and checks all 1,296 timing choices and mark categories for four paths. There is still controlled placement. Allowing arbitrary initial configurations would be a different experiment.
