# 435 · Which harmonics help as the speed varies?

**With two readings, the second
harmonic can carry the main weight,
lose that role, then become useful
again.** A steady wave is easier
to measure at double the angle.
Uneven turning bends the second
reading faster. With enough variation
we need both readings to cancel
the largest error.

## An example with two readings

Use J equally spaced unit arrows
on a ring of n turns, up to J/4.
Take the [two averages of 432](../432-harmonics/).
One averages the steps from arrow
to arrow. The other doubles each
step angle before averaging. Each
complex report can have any error
of magnitude at most yπ/J. We want
the count, or just its prime label,
with certainty on **every** wave.
The speed stays positive and within
δ turns per lap of the mean.

For large J here is how much error
the reports can take, in the units
y above.

| Speed allowance | Limiting y |
| --- | ---: |
| Steady or much smaller than J^(2/3) | 2 |
| Well above J^(2/3) and well below J^(4/5) | 2/3 |
| Much larger than J^(4/5) | Even exact readings can fail |

The thresholds apply in the limit.
Strictly below a threshold we recover the
count on every allowed input for
all sufficiently large J. Strictly
above it even the label can fail
because a prime and the next even
number can give identical reports.
The general proof leaves equality
open.

What happens at the first drop?
Take δ=A J^(2/3) and put x=(2πA)³/(24π).
The limiting error allowance is

    max(2−8x, 1−x, 2/3).

For example, at x=1/10 the second
harmonic supplies the leading weight
and y can approach 1.2. At x=1/5
the first harmonic takes over and
y can approach .8. From x=1/3 on
the weights 4/3 and −1/6 cancel the
cubic error, giving the 2/3 limit.
The instrument still measures both
means. Even with zero leading weight
the first can locate the correct
angular range.

At the next drop use δ=A J^(4/5)
and **change the scale** to
x=(2πA)⁵/(1,920π). The line is now
(2/3)(1−4x). Beyond x=1/4 even
exact readings can miss a prime.

## More reports

A third harmonic gives three drops,
on scales J^(2/3), J^(4/5) and
J^(6/7). The successive heights
between drops are 3, 6/7 and 6/11.
At the first 6/7 either pair 1,3
or 2,3 can lead. Once the fifth
power matters, 1,3 wins the tie.
Eventually 1,2 does better, and
then all three are needed.

[The formula](PLAN.md#a-finite-formula-for-the-boundary)
works for any fixed number d of
harmonics. Each choice of leading
harmonics gives a straight line.
The highest line at a given x wins.
The [opposite construction](PLAN.md#why-every-decoder-fails-above-the-boundary)
moves groups of steps to make all d
reports agree on two counts. It
allows every kind of decoding,
including nonlinear rules.

The cost is dJ complex products
and d precise complex readings.
The result assumes exact sites,
unit lengths and exact processing
after the errors on the means.
For example, y=1/2 at 400 sites
means a disk of radius π/800 on
each reading. Applying an asymptotic
threshold at 400 sites would require
a separate finite check. The [earlier
finite brackets](../432-harmonics/witnesses.csv)
cover two particular error budgets.

## Eight missed forecasts

We calculated the exact lines and
all their ties on [55 curves](stages.csv)
through d=10. Here r numbers the
successive drops. For example,
r=1 concerns the cubic term and
r=2 the fifth power.

The leading choice was unique on
every open sloping piece. On all
45 curves with a positive final
height, dropping the largest index
from some winning horizontal choice
gave the last sloping choice.

We expected each change between
two sloping pieces to move just
one harmonic down by one. This
held on **44 of 45** applicable
curves. At d=7, r=4 two moves
happen at once.

| Leading harmonics | Mask | Where they win near x=1/224,964 |
| --- | ---: | --- |
| 1, 4, 6, 7 | 105 | To the left and at the tie |
| 1, 4, 5, 7 | 89 | Only at the tie |
| 1, 3, 6, 7 | 101 | Only at the tie |
| 1, 3, 5, 7 | 85 | At the tie and to the right |

Here is why the two intermediate
choices get no interval. In the
[formula for each line](PLAN.md#how-to-read-the-curve),
P is the product of the squared
indices. All four choices satisfy
166,320 W = 224,964 − P by substitution.
Thus the lines (1−xP)/W meet at
height 1,540/2,083. The largest P
gives the steepest decline and the
smallest P the shallowest. These
two extreme lines exclude the other
two everywhere except at the tie.

The other forecast missed at **all
seven** tested sizes. We expected
more sloping pieces at r=2 than at
r=1. There were two ties and five
decreases.

| Harmonics d | Pieces at r=1 | Pieces at r=2 |
| ---: | ---: | ---: |
| 4 | 3 | 3 |
| 5 | 3 | 2 |
| 6 | 4 | 3 |
| 7 | 4 | 3 |
| 8 | 5 | 5 |
| 9 | 5 | 4 |
| 10 | 6 | 5 |

These are forecasts about which
lines win. The [boundary proof](PLAN.md#the-proposed-boundary)
uses none of these guesses.

## Read or replay the tables

[stages.csv](stages.csv) gives the
initial and final heights and counts
the sloping pieces. In [frontiers.csv](frontiers.csv)
each row starts a new piece.
The mask adds 1 for harmonic one,
2 for two, 4 for three, then doubles
again for each further harmonic.
The `at` column keeps every tie at
the start. The `inside` column lists
the winners on the open piece.
Mask zero marks the zero line.

The [driver](staircase.py) and
[checker](check.py) agreed on the
exact tables and forecast misses.
The checker recorded 524 hits,
eight misses and no unresolved
comparisons. From the project root
use standard Python.

```sh
python run.py 435
python -B experiments/435-staircase/check.py --details
```
