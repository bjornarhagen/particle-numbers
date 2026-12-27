# 353 · One light for squares if we know a short block

**One brightness comparison recognizes every square**
when we know roughly where the count lies. Changing
the camera settings gives the same result for cubes,
fourth powers and every other fixed integer exponent
from two up. Choose the exponent before looking.

Take a hidden count from N through 2N−1, N≥256.
Split the range into ⌊N^(1/4)⌋ equal or nearly equal
blocks. Tell the camera which block contains the
count. This is the same information allowed in the
[prime test](../350-signs/), where even several exact
comparisons lose their advantage in the limit.

Knowing the block is important here. [352](../352-powers/)
showed that when the camera knows only the full range,
no fixed number of these comparisons can recognize all
squares as the range grows.

## Try 288 and 289

Suppose the camera knows only that the count is in the
first block from 256 through 319. Use the rotating wave
with the starting arrow pointing right at the origin.

1. Set the radius to 256. Look at 1/16 of a lap.
2. Wait 1/(8192√2) of a scaled cycle.
3. Add a unit reference arrow set at 8√2−16 turns
   from right. Whole turns make no difference.
4. Say square if the squared length of the sum reaches
   2+2 cos(2π/128). Equivalently, the two directions
   must agree to within 1/128 of a turn.

**289 passes. 288 fails.** The test needs no list of
squares in the block. Setting the camera does require
knowing the square root of the block start, here 16.

## Why the answer shows up

For any block starting at X use radius X, position
1/√X laps and time 1/(2√2 X^(3/2)) cycles. Set the
reference at −√X(1−1/√2) turns. This gives a relative
angle in turns of

    Φ = √X [1+y−√((1+y²)/2)],       y=n/X.

The camera compares the distance to a whole turn
with 1/(8√X). This works because Φ tracks √n. The
first three derivatives agree at the start of the
block. The [exact error](PLAN.md#the-square-case-in-one-identity)
contains the **fourth power** of √y−1. Across the
first block above the error is at most 1/1,024 turn.
That keeps √289=17 inside the threshold. The distance
of √288 from 17 exceeds 1/34, much too far to pass.

For other powers the [settings](PLAN.md#settings)
change the position, time, radius and reference to
follow the corresponding root. The proof bounds the
error throughout each block, including a block that
gets an extra count in the division. The same bound
works for every N from 256 onward.

## How accurate must the settings be?

Let β=1/r for the chosen exponent r. Measure angular
differences in units of g=β X^(β−1) turns. This is
the slope of the root at X. The threshold for a yes
answer is **0.25** in these units.

Across [21 range tests](ranges.csv) the camera got
**237,972 decisions right**, including all 260 power
cases. We tested three exponents on seven ranges,
some overlapping. The smallest distance from a
decision boundary was about 0.220 units.

In a [second test](edges.csv), take a true power at the
start of a block. Make the radius one unit too large.
Keep the nominal position, reference and number of
scaled cycles. Here the root at the block start is
256 in each example.

| Test | Hidden count | Angle lost in units of g | Answer |
| --- | ---: | ---: | --- |
| Square | 65,536 | 0.172 | Yes |
| Cube | 16,777,216 | 0.335 | No |
| Fourth power | 4,294,967,296 | 0.459 | No |

The two misses were predicted. The same split held
at larger block starts with roots 4,096, 65,536 and
1,048,576. Putting those powers close to the far edge
of a block with the correct radius gave a yes every
time.

For squares the allowable position error shrinks
like X^(−3/2), the time error in scaled cycles like
X^(−5/2), and the brightness error like 1/X. The
radius can tolerate a sufficiently small fixed
absolute error. The [joint bound](PLAN.md#combined-tolerances)
gives the trade between those errors and a change
in relative direction. These costs belong to this
choice of camera and threshold.

Run `python run.py 353` or
`python -B experiments/353-root/check.py --details`.
The [driver](root.py) bounds the separate camera
settings and the movie angle. The [checker](check.py)
uses a different expression for the root approximation
and an independent calculation of the radius effect.
Both decide from angular distances without rounding
a cosine. All 159 checks passed.
