# 82 · A pentagon in five breaths?

**One of 1,400 five-step windows barely passed the pentagon test.** Changing how we detected the peaks moved it outside the tolerance. No five-step star passed. In a separate comparison, the six petal counts in one tantric text ranked 272nd among 720 possible orders for how well they canceled the measured rotations.

## Where the pentagon comes from

The [Internet Encyclopedia of Philosophy](https://iep.utm.edu/wuxing/) describes two cycles of the Chinese five phases, or wuxing.

| Cycle | From wood back to wood |
| --- | --- |
| Mutual production | Wood → fire → earth → metal → water → wood |
| Mutual conquest | Wood → earth → water → fire → metal → wood |

On the first list, the second cycle advances by two places at a time. Put those five phases at **equally spaced** positions around a circle in production order. Moving one place draws a pentagon. Moving two draws a star. The choice of equal angles is ours. The [Stanford Encyclopedia of Philosophy, §1.1](https://plato.stanford.edu/entries/chinese-phil-medicine/) discusses the distinct historical uses of qi and the five phases.

For n evenly spaced points on a unit circle, one step has chord length 2 sin(π/n) and two steps have length 2 sin(2π/n). Their ratio is 2 cos(π/n). For n = 5 it equals the golden ratio φ. To see why, write d = 2 cos(π/5). The five evenly spaced unit vectors sum to zero by rotational symmetry. Their horizontal components give 1 + 2 cos(2π/5) + 2 cos(4π/5) = 0. This reduces to d² − d − 1 = 0, whose positive root is φ.

The orders give the two ways of tracing the figure. Equal spacing supplies the special ratio. We tested whether the motion independently supplied that spacing.

## The one close match

At w = 0.984 on the fine grid of [61](../61-golden/), between times 62,304.68 and 64,449.89, the field's directions at successive breathing maxima advanced by

**68.45°, 72.79°, 74.45°, 72.79°, 68.72°.**

These are the angles left after dropping whole turns. An ideal pentagon takes five steps of 72°. The last direction missed the first by 2.80°. The five diagonal-to-side ratios ranged from 1.586 to 1.677 around the ideal 1.618. The order followed the sides. We could connect the same vertices into a star, but that would change the visiting order.

We used every consecutive window of the last 144 intervals, on five profiles and two grids. We allowed either direction and every fixed step visiting all n positions. For a pentagon this includes ±72° and ±144°. We required the largest angular step error and closure error each to stay within 5% of one adjacent vertex spacing. We sorted the vertices around the circle and required each side length and each diagonal-to-side ratio to stay within 5% of its ideal value. The worst of these four fractional errors gives the score.

| Vertices | Windows | Smallest score | Windows within 5% | Best score from a steady Ω/σ rotation |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 1,410 | 53.52% | 0 | 105.72% |
| 5 | 1,400 | 4.94% | 1 | 40.19% |
| 6 | 1,390 | 6.03% | 0 | 14.44% |
| 7 | 1,380 | 6.10% | 0 | 62.67% |

The [plan](PLAN.md) required at least one fivefold match on each grid of each profile. That failed. Exact synthetic polygons passed in every allowed order. Shifting the second vertex alone by a tenth of one adjacent spacing broke every match, even though the endpoint stayed fixed.

After scoring, we located the same six physical peaks with the other detectors of 61. Sampling every eight time units gave 4.83%. Shortening the smoothing half-window from 80 to 48 gave **5.20%**. The first step then measured 68.26°, just outside the 3.6° tolerance.

## How easy is it to find one good window?

We shuffled the 144 increments, retaining each cloud's step distribution. We used the same permutation across all ten records. In **127 of 2,000** shuffles, at least one fivefold window scored as well as the best measured one. Allowing a choice among all four sizes raised that count to **629 of 2,000**. These are comparisons with a particular shuffle, including the full search over starting points. Overlapping windows and repeated grids mean the rows cannot be treated as independent trials. We had also seen these trajectories before designing the test.

## A separate test of six petal counts

[Therese Udklit, pp. 5–6 and 24](https://ochs.org.uk/wp-content/uploads/2021/01/The-Sufi-Tantric-Body.pdf#page=24) gives the counts **4, 6, 10, 12, 16, 2** from the root upward in the Ṣaṭcakranirūpaṇa. The crown is separate in this comparison. [Gavin Flood, p. 158](https://library.uc.edu.kh/userfiles/pdf/10.The%20Tantric%20Body.pdf#page=171) discusses how the number of centers varies across accounts. This test concerns one list from an Indian tantric tradition, separate from the Chinese cycles above.

We used each count as a weight for one of six consecutive unit directions. We added those vectors and divided by the sum of their weights. A length of zero means complete cancellation. A length of one means perfect alignment. We took the root mean square length over all 140 windows in each of ten records, weighting each record equally.

| Comparison | RMS length | Rank, smallest first |
| --- | ---: | ---: |
| Stated order | 0.2682 | 272 of 720 |
| Best cyclic shift or reversal of that order | 0.2620 | 26 of 60 groups |
| Six equal weights | 0.0816 | Outside the permutation set |

The [plan](PLAN.md) required a rank in the lowest 5% for both the order and its group. Neither qualified. Even the best permutation among all 720 gave 0.1456, a larger residual than equal weighting. This comparison tests a use of the numbers we invented. It makes no claim about their meaning in practice or about human physiology.

Run `python run.py 82` to regenerate the [polygon scores](shapes.csv), [controls](controls.csv) and [weighted sums](petals.csv) with the [driver](patterns.py). A start of zero is the first of the last 145 peaks. The [checker](check.py) uses distances between complex unit vectors, verifies all shuffle counts that enter the comparisons, and explicitly sums every permutation of weights. Run `python verify.py` at the project root.
