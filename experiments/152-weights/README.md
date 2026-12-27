# 152 · When six marks can hide from an entire sequence of histograms

**For exactly six marks, checking two laps is enough.** If two different rings give the same histogram at every width from one through 2n, the rings belong to the family in [140](../140-blind/). The number of slots n must be a multiple of three. Their histograms agree at every later width.

This is a claim about the full list of register values at each width, keeping repeats and discarding site names. We use one fixed retention r strictly between zero and one and exact arithmetic. We are comparing rings up to rotation. The result leaves open whether sums of cubes alone could hide some other arrangement.

## What an observer can recover

Put a 1 at each mark and a 0 elsewhere. A register of width t contains the current bit plus r times the previous bit, r² times the bit before that and so on. The **steady level** at a site is the limiting value after infinitely many laps.

There is a way to learn about pairs of sites without being told which site gave each reading. Take two sites l steps apart with steady levels A at the end and B at the start. At width l the register gives A−r^l B. After another lap it gives A−r^(l+n) B. Exchanging the endpoints gives two more measurements at widths n−l and 2n−l. Each measurement supplies a list of values over all sites.

The [endpoint subtraction](PLAN.md#extract-information-at-both-ends) sorts these lists into those with marks at both ends, at one end or at neither. Think of each pair (A,B) as a point on paper. The four lists now give shadows from four directions.

Why can this work without knowing which shadows belong together? Imagine two different sets of three points giving all the same shadows. Cancel any shared points. One remaining point in the first set needs a partner in the second set for each direction. Four directions require four different partners. There are only three points available.

For lags with four or five marked pairs, the lists with just one end marked are shorter. Those recover the two coordinate lists of the marked pairs, giving two more directions. Six marked pairs at one lag mean the ring repeats at that lag. This covers every possibility and determines [all ordered pairs of marked levels](PLAN.md#four-projections-recover-the-marked-pairs), with their separations.

## Why a multiple of three appears

If a level occurs at only one mark, use it as a reference. The ordered pairs now tell us where all the other marks are. Otherwise each level occurs at least twice.

We can also tell whether a marked pair consists of consecutive marks. Its width-l reading is exactly one if there is no intervening mark. A mark inside adds a positive term. Once two consecutive levels are known, the gap between them is uniquely determined.

Assign a label to each different marked level. The [six-label argument](PLAN.md#reduce-to-six-labels) leaves just one possible rearrangement. Here 0 denotes a lower level and 1 a higher one, and **both labels represent marks**.

| Word of levels | Gaps read in order |
|---|---|
| 001101 | c, a, b, d, a, d |
| 001011 | c, a, d, a, b, d |

The gap from 0 to 0 is c, from 1 to 1 is b, from 0 to 1 is a, and from 1 to 0 is d. The steady levels force a<b<c and a+d=b+c. Adding the six gaps gives **3(b+c)**. This explains the factor three. The [earlier construction](../145-labels/) proves that the two arrangements really do agree at every width when the retention satisfies

    1 − r^(b−a) − r^b + r^d = 0.

## A short Fibonacci coincidence

Fix the retention β≈0.754878 from the fifteen-slot example. Its exact defining equation β²+β³=1 implies β+β⁵=1. The same retention works at precisely three sizes with six marks.

| a | b | c | Slots | Why this c works |
|---:|---:|---:|---:|---|
| 1 | 2 | 3 | 15 | β²=1−β³ |
| 2 | 3 | 5 | 24 | β³=1−β² |
| 3 | 4 | 8 | 36 | β⁵=1−β |

The c column starts 3, 5, 8. Why does it stop? The tie equation requires β^(b−a)+β^b>1. If b−a is at least two, the sum is at most β²+β³=1. Hence b−a=1. For b≥5 even β+β^b is at most one. This leaves just b=2,3,4. In those three cases β^(c−a)=1−β^(5−b), which gives the last column. Continuing to (4,5,13) would require β⁹=0.

## Test results

The [label enumeration](patterns.csv) gave the three predicted cases.
It covered 23 labeled necklaces and five unordered pairs with equal
adjacent counts before identifying equivalent names.

At β the [unrestricted sweep](unrestricted.csv) covered **103,528**
six-mark rotation classes on 6 through 27 and on 36 slots. There were
220 pairs with identical histograms at width n alone. Only three pairs
agreed at *every* width through n, one each at 15, 24 and 36. All
three stayed tied through 2n. On 54 slots we tested only the proposed
continuation (4,5,13). It differed even at width n.

One lap of successive readings sufficed in this finite test. Whether
one lap suffices in general remains open. The proof uses two.

## How to check

Run `python run.py 152` and use `python -B experiments/152-weights/check.py --details` for an independent check. The driver uses the full width-n histogram as a first filter. The checker uses just the levels at marks. To see why these filters agree, use a formal symbol δ(v) for one occurrence of value v. Over a complete lap the steady levels obey

    Σ_i [δ(vᵢ) − δ(r vᵢ)] = Σ_{i marked} [δ(vᵢ) − δ(vᵢ−1)].

Replace vᵢ by its recurrence xᵢ+r vᵢ₋₁ on the left after shifting the second sum. Zeros contribute nothing. Each side uniquely identifies its list of positive levels by removing the largest remaining term first. Scaling all steady levels by 1−r^n gives the width-n readings.
