# 76 · When a cloud sets the base

**Two clocks predicted exactly 8,832 crossings in 144 breaths. They put ten of those interval counts in the wrong places.** That mattered when we tried using each count as the base of a digit. A good forecast of the total can still scramble a message.

We followed the direction at the center of a [breathing cloud](../61-golden/). The direction spins quickly while the central magnitude rises and falls slowly. Between two successive magnitude peaks, how often did the direction pass a fixed ray? That integer is the available digit capacity for this test.

## Where does a carry come from?

The main-grid cloud at w = 0.983 is predicted to rotate **61.33257 turns per breath**. If it starts 0.168 of a turn past the ray, the next breath should take it past the ray 61 more times. About half a turn remains toward the next crossing. Keep the fraction, and occasionally a breath gives 62 crossings.

| Interval | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Measured | 61 | 61 | 62 | 61 | 62 | 61 | 61 | 62 | 61 |
| Independent clocks | 61 | 61 | 62 | 61 | 61 | 62 | 61 | 61 | 62 |

At the fifth interval the measured direction was 0.63683 of a turn past the ray. It advanced enough to cross 62 times. The fixed prediction placed that extra crossing one interval later.

Let U be the unwrapped direction in turns. Then bⱼ = floor(Uⱼ₊₁) − floor(Uⱼ). The **sum** of the counts depends only on the endpoints, since the interior terms cancel. Changing the reference ray by a quarter turn changed 88 of the 144 counts in this example and left the total unchanged. Across the ten main records the change affected 44 to 88 counts and shifted the total by at most one.

## What could we forecast?

We tested four records as the [main challenge](PLAN.md). The fixed prediction uses the modeled ratio of carrier frequency to breathing frequency, Ω/σ, and one initial direction. The adaptive prediction uses the direction at the beginning of each interval and the measured mean turn over the preceding four. All results below use the primary detector and the original ray.

| Profile | Grid | Total crossings | Fixed total error | Fixed exact intervals | Adaptive exact intervals | Fixed words recovered |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0.983 | Main | 8,832 | 0 | 134/144 | 143/144 | 4/6 |
| 0.985 | Main | 10,752 | +1 | 129/144 | 143/144 | 3/6 |
| 0.983 | Fine | 8,836 | 0 | 106/144 | 139/144 | 0/6 |
| 0.985 | Fine | 10,756 | 0 | 124/144 | 142/144 | 0/6 |

The fixed clock missed the 90% per-interval target in three records. Its total always came within one crossing. Updating the direction and the recent rate passed the 95% one-step target in all four. The detector variants also passed that adaptive test. But the adaptive rule needs a new observation before each forecast.

We checked whether learning a changing rate added anything. Across the four records, reusing the fixed Ω/σ with a fresh direction at each step gave **569 of 576** exact counts. Adapting both gave 567. Learning the rate from just the four early intervals and running without updates gave 322. Rounding Ω/σ once and repeating the integer gave 384.

In the two extra launches where a second push arrived during the forecast, the fixed total fell short by 11 and 15 crossings. Even the adaptive rule missed the 95% threshold in both, with 132 and 131 exact intervals.

## Can the sequence carry a number?

We supplied a second rule. A place with base bⱼ accepts digits from zero through bⱼ − 1. The next place is worth bⱼ times as much. Thus 61 followed by 62 allows 61 × 62 = 3,782 two-digit values. The physical total over the same intervals is 61 + 62 = 123 crossings.

For each block of 24 intervals we used repeated division by the measured bases to encode 10⁴⁰ − 1, least significant digit first. The measured bases recovered it in every block. With fixed predicted bases, 22 of the 24 main challenge blocks contained legal digits and **only seven decoded correctly**. This failed our target of at least five of six per record. With a fresh direction and the fixed rate, 18 decoded correctly. With the adaptive rate, 17 did.

The field gave a sequence of integers once we chose the peak rule and ray. We supplied the place values and the message. This experiment provides no evidence that the cloud stores a mixed-base numeral.

## Reproduce

Run `python run.py 76` to calculate [per-interval forecasts](forecasts.csv) and [scores](scores.csv) using [61’s measured peaks](../61-golden/peaks.csv) and [independent frequencies](../61-golden/trials.csv). These are retrospective tests. The 108 records reuse 18 trajectories with three peak detectors and two ray choices. All met the resolution checks.

The rules in the tables are `round`, `linear` for fixed clocks, `early` for fixed calibration from four intervals, `reset` for the fixed rate with fresh direction and `adaptive` for both updates. The [checker](check.py) rebuilds all five sequences, tests an abrupt frequency change and verifies each conversion by explicit place products.
