# 302 · Can a pattern light up at Fibonacci numbers?

**Yes, if we build the addition rule into the camera.** A single
weighted average recognized all 17 distinct positive Fibonacci
numbers up to 4,096. Simply multiplying the same layers together
in one stack gave 209 false lights. The first was four.

## Draw three patterns

Imagine a striped filter on the circle. It gives some positions
more weight than others when we average the arrows. Start with
one ripple. The next layers have 2, 3, 5, 8, 13,… ripples. Each
new count is the sum of the preceding two.

Use three stacks. Multiply the layers within a stack, then average
the three stacks to get a single pattern of sensitivity. Through
64 the stacks look like this.

| Stack | First layer | Second | Third |
| --- | ---: | ---: | ---: |
| A | 1 | 5 | 21 |
| B | 2 | 8 | 34 |
| C | 3 | 13 | 55 |

There is a way to draw them without writing down the list.
At a position x, in turns, start two directions at 0 and x.
Replace them by the second direction and the sum of the two.
Repeat, wrapping around the circle. From the second step on,
use the first direction to set each layer's weight to one
plus a third of its cosine. Cycle through stacks A, B and C.
This is the [two-angle rule](PLAN.md#the-rule).

## Why it works

Measure the length of the weighted average of the input arrows.
They must have unit length and turn evenly. A layer can add its
ripple count, subtract it or contribute zero. Each nonzero choice
contributes a factor of 1/6. In each stack the frequencies grow
fast enough that there is only one way to form any given sum,
if there is one at all.

For 13, stack C contributes 1/6 directly. After averaging the
stacks this gives at least 1/18. For four, stack A can use
5−1. This takes two layers. Every number outside the list
takes at least two layers wherever it appears. Its final
reading is at most 1/36. A lamp set to light above **1/24**
separates the two. A constant change in the starting direction
rotates the average and leaves its length alone.

## What selects the sequence?

Change just the starting angles and where we begin recording.
The same addition rule gives 1, 3, 4, 7, 11,…, the Lucas numbers
from index one. Doubling the second angle before addition gives
the Pell sequence from the specified start. Two alternating
stacks and repeated doubling detect powers of two.

| Mask through 4,096 | First terms | False lights against Fibonacci | Fibonacci numbers missed |
| --- | --- | ---: | ---: |
| Fibonacci | 1, 2, 3, 5 | 0 | 0 |
| Lucas | 1, 3, 4, 7 | 15 | 15 |
| Pell | 1, 2, 5, 12 | 7 | 14 |
| Doubling | 1, 2, 4, 8 | 10 | 14 |
| All Fibonacci layers in one stack | 1, 2, 3, 5 | 209 | 0 |

Every split design recognized its **own** sequence perfectly in
the [five ranges](masks.csv). The [proof](PLAN.md#why-use-three-products)
also works for any sequence that grows by at least a fixed
factor greater than one, with enough stacks and adjusted weights.
This makes the supplied rule particularly important.

Mixing all layers into one product lets different combinations
give the same sum. The first false light and the absence of
misses both matched the [plan](PLAN.md#tests-and-rejection)
in all five ranges. After setting the tests, we found a simple
reason no targets can be missed in that control. Remove one
factor with target frequency d and let I be the remaining
integral. Restoring the factor gives at least I/6 at d since
all coefficients are nonnegative. The new integral is at most
4I/3. After normalization the target gives at least 1/8.

## What does the camera cost?

For 4,096 the Fibonacci design has 17 factors and the finest
part of the weight makes 3,382 cycles per lap. Its peak weight
is about 5.15 times its mean. One can combine both components
of the weighted average into a single length only after
covering the circle. In every tested range the finer blur
preserved the decisions. The coarser blur missed the last
two Fibonacci numbers. [The table](masks.csv) includes both
resolution choices and the largest and smallest relevant
signals. The [comparisons](recurrences.csv) give the first
wrong counts.

The detector for all positive inputs is a mathematical limit
with ever finer detail. For a number already written down one
can simply add the last two numbers in the sequence until
reaching or passing it. The wave shows how the same rule can
shape a detector. We have no evidence here for spontaneous
selection of this sequence by a cloud.

Run `python run.py 302` and
`python -B experiments/302-scales/check.py --details`. The
[driver](scales.py) multiplies Fourier series. The independent
[check](check.py) reconstructs signed sums with exact arithmetic.
