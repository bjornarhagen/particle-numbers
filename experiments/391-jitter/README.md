# 391 · When do angle errors hide a turn?

**If the error in each rotation ranges
uniformly from −68.5° to +68.5°, no amount
of data can tell +360 turns from −360.**
Increase that full width of 137° by just
0.0000036°. The signs become distinguishable,
but the best single reading now gets them
right with probability only **0.50000001314**
to eleven decimal places.

## Where 360 comes from

Use the centered [comparison in 384](../384-rotate/).
Rotate a copy of the wave, shift its phase
by a known amount and compare it with the
original. Each reading gives +1 or −1.
The average is the cosine of the phase
difference. Keep the center and the reference
phase exact. Add an independent random error
of known distribution to each rotation.

For m turns in the wave, an error of one
degree in rotation changes the phase by
m degrees. At m=360 the range of possible
phases spans 360 × 137° or **137 complete
cycles**. Every positive contribution to
the average cancels with a negative one.
Whatever settings we try, either sign gives
an independent fair coin each time.

For a uniform error with full width w in
turns, the contrast left at count m≠0 is

    a_m = |sin(πmw)/(πmw)|.

Contrast means the largest absolute average
answer we can obtain by choosing the settings.
Zero requires mw to be a nonzero integer.
Since 137 and 360 have no common factor
above one, at w=137/360 the first positive
loss is at 360 and it repeats at every
multiple. We chose 137° as an input. This
effect gives no evidence of a physical
constant.

At the slightly wider setting, the phase
at m=360 covers 137 cycles and an extra
0.0000036 of a cycle. Only that small
remainder can affect the average. When
the only possibilities are +m and −m,
choose the settings so that the two
averages are +a_m and −a_m. The chance of
getting the sign right is (1+a_m)/2.
With repeated readings, majority vote with
a fair tie is optimal. Even using earlier
answers to change the settings cannot do
better for this pair.

## Why count more than one weak signal?

Now allow **every integer from −M to M**,
including zero. We want error at most ε
on each one. Write the positive counts in
order of increasing contrast, from weakest
to strongest. Call the contrast at rank k
a_(k). Take the largest of the following
quantities, with natural logarithms.

    Q = max over k of log(k/ε) / a_(k)²

Q measures difficulty. For 0<ε≤1/4 and
0<a_(1)≤1/2 the least sufficient cap on
readings lies between Q/16 and ⌈32Q⌉.
This works for any independent error law
when its contrasts and phase shifts are
known. The [proof](PLAN.md) gives both
the lower bound with feedback and a method
using random settings chosen in advance.
It counts only readings. The exact cap
remains open in general.

One nearly invisible pair can set Q. If
many counts look nearly like fair coins,
we also have to tell those counts apart.
Here's an example at ε=1%. The table shows
Q rounded up for two **full widths**,
the golden angle G=(3−√5)/2 turns and
A=137/360 turns.

| M | G | A | Weakest count at A | Rank setting Q at A |
| ---: | ---: | ---: | ---: | ---: |
| 41 | 4,490,325 | 4,236,256 | 21 | 1 |
| 42 | 4,490,325 | 4,873,876 | 42 | 2 |
| 112 | 210,784,805 | 45,742,394 | 92 | 1 |
| 113 | 210,784,805 | 1,103,709,372 | 113 | 1 |
| 359 | 9,901,269,362 | 5,273,412,566 | 247 | 1 |
| 360 | 9,901,269,362 | infinite | 360 | 1 |

At 21 turns, 21 × 137° falls just 3°
short of eight cycles. At 42 it falls 6°
short of sixteen. The two contrasts are
almost equal. Now the second rank, count 21,
sets Q and changes which width has larger Q.
At 113, the phase spans 43 cycles plus just
one degree. That count takes the first rank
and changes the comparison again. The two
widths trade places ten times from M=2 to
359. These are changes in Q. They need
not imply reversals of the exact optimal
reading budgets.

## Where the steps fall

At the golden angle the weakest count
sets Q by itself. For M≥8 it is the last
Fibonacci number at or below M. For example
Q stays constant from 233 through 376,
then jumps at 377. Each such multiple of
G brings the phase close to a whole number
of cycles. The [spacing argument](PLAN.md#exact-steps-at-the-golden-angle)
shows that the other counts stay far enough
away. At fixed accuracy the required budget
grows as M⁴ up to constant factors. Adding
two independent errors of that same width
at every reading squares each contrast.
This gives a triangular distribution of
twice the full width and a cost of order M⁸.

Near a rational width several multiples can
be weak together. At A plus 10⁻⁸ turns and
M=4,096, all eleven multiples of 360 matter.
Count 3,960 is weakest and count 360 at rank
eleven sets Q. At width 1/2 + 1/(8M²)
every even count is weak. At M=4,096 the
rank 2,048 term is about 2.65 times the
first. The [two distances in the plan](PLAN.md#two-distances-for-uniform-errors)
explain how the number of weak counts can
add a factor of order log M to the cost.

## Check the results

All forecasts passed in [359 range comparisons](widths.csv)
and [95 rows across five error laws](resonances.csv).
The latter table stores the one-reading
score bounds for the weakest **pair** in
units of 10⁻¹⁵. The budget bounds apply to
the **whole range**. A stored −1 in a cost
column means infinite cost.

From the project root use `python run.py 391`
to reproduce the tables or
`python -B experiments/391-jitter/check.py --details`
to check the saved rows independently.
Both use standard Python. The checks include
small exact sign tests and independent
bounds for the numerical comparisons.
