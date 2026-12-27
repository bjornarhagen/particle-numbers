# 444 · Three averages for the 400-site ring

**Three are enough, and two can
confuse 97 turns with 98.** The
same minimum applies if all we
want to know is whether the count
is prime. This closes the gap in
[438](../438-bandwidth/).

Use 400 equally spaced unit arrows
on a ring with 1 through 100 turns.
The start can point anywhere. The
wave must turn forward, with speed
at most 100 turns per lap away from
its mean. Each step between arrows
therefore lies between zero and
180°, with zero excluded.

## Try it

1. Find each of the 400 step arrows
   by multiplying the next unit
   arrow by the conjugate of this
   one. Include the step back to
   the start.
2. Average the steps. Also average
   their squares, and then their
   cubes. Take the powers **before**
   averaging.
3. Rotate the three averages back
   through 90°, 180° and 270°
   respectively. Call their vertical
   components v₁,v₂,v₃.
4. Estimate the mean step in radians
   and round to the nearest count.

       angle = π/2 + 1.650 v₁ − .445 v₂ + .084 v₃
       count = round(400 · angle / (2π))

For example, with 97 steady turns,
each step is 87.3°. The three
vertical components are approximately
−.047106, −.094108 and −.140901.
The estimate is about 1.52311
radians. That gives 96.964 turns,
which rounds to 97. Use a list or
ordinary arithmetic to check the
prime label. One is a nonprime.

## Why it still works when the speed varies

The powers give the sines of one,
two and three times each centered
step angle after rotation. The
weighted sum approximates that
angle on the entire half-circle.
We [checked every possible peak
of the error](PLAN.md#a-short-rule-for-400-sites).
Averaging cannot increase its
worst absolute value.

Each complex average can also
move anywhere in a disk of radius
1/1,600. This costs at most the
sum of the absolute weights times
that radius. In radians the total
error is below

    .0049728918 + 2.179/1,600 < .006335.

The rounding boundary is π/400,
about .007854 radians. That leaves
more than .001519 radians to spare.
In count units the error is below
.404 turns. This assumes exact
sites and exact processing. The
error disks apply to the three
reported averages.

## What two readings miss

Use [two waves turning at varying
speeds](PLAN.md#two-reports-can-already-agree-exactly).
One makes 97 turns and the other
98. Give their steps opposite
offsets from a shared center of
87.75°. Use groups of 80, 160 and
160 steps. We can choose the offsets
so their mean on one wave is 0.45°
and both the first and second sine
averages of those offsets vanish.

Reflecting the offsets changes
the mean to −0.45°. It preserves
the cosine averages and leaves
the two sine averages at zero.
So the first two complex averages
agree **exactly**. No processing
of those readings alone can tell
which count was prime.

## Four sizes, eight exact minima

With J sites use counts through
J/4, and speed variation up to J/4.
Read the **first d consecutive**
harmonics as above. These minima
hold for the count and for its
prime label.

| Sites J | Exact readings | Error radius 1/(4J) | Products at the minimum |
| ---: | ---: | ---: | ---: |
| 400 | 3 | 3 | 1,200 |
| 1,600 | 4 | 4 | 6,400 |
| 6,400 | 5 | 5 | 32,000 |
| 25,600 | 5 | 5 | 128,000 |

The cost is dJ complex products
and d complex readings. At 400
sites this saves 400 products
over the four-reading rule in 438.
Reading each step individually
would allow direct summation.
That uses J products and J readings.

For the larger grids we chose
[weights](envelopes.csv) that make
the angle errors alternate between
nearly equal peaks. Divide columns
A1 through A6 by 1,000·2⁹⁶.
Rule 0 is the simple example above.
Rule 1 uses the refined weights.
Our upper and lower bounds on the
best uniform angle error differ by
less than 10⁻¹⁰ radians at each
tested degree from two through six.

To prove necessity we again
[reflected groups of steps](mirrors.csv).
For example, at 1,600 sites, 397
and 398 turns can give the same
three reports using 898 steps
with nonzero offsets. The other
702 stay at the center. We proved
that the [adjusted angles exist](PLAN.md#a-certificate-after-rounding)
after rounding the group sizes.

## Checks

The [driver](sines.py) and
[checker](check.py) agreed on all
42 error comparisons and eight
group proposals. All 94 checks
and forecasts passed. Two proposed
five-reading collisions needed
more sites than available, as
expected. The angle rule proves
those five readings suffice.

```sh
python run.py 444
python -B experiments/444-sines/check.py --details
```
