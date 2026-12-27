# 428 · Can the average step identify the whole count?

**Yes.** For 100 possible counts we
can read the whole count using **400
products** and one precise average.
The calculation also gives a sharp
limit. At a speed error of about
35.754 turns per lap, 97 and 98
can give exactly the same average.

## How to do it

1. Sample 400 equally spaced arrows
   on the ring. Each has length one.
2. At each site, rotate the next arrow
   back by the direction of the current
   one. Include the step from the last
   site back to the first.
3. Average these 400 step arrows. Call
   the resulting arrow R.
4. Each turn around the ring adds
   360°/400 = .9° to a steady step.
   Divide the direction of R by .9°
   and round to the nearest count.
   Use ordinary arithmetic or a lookup
   for the prime label.

The starting angle cancels. For a
steady 19, every step is 17.1°. For
49 it is 44.1°. Even with a smooth
change of speed from half a turn per
lap below the mean to one above,
the answers stay clear. Here are the
[readings](readings.csv) rounded to
six decimals.

| Count | Steady R, horizontal and vertical | Uneven R, horizontal and vertical | Label |
| ---: | --- | --- | --- |
| 19 | .955793, .294040 | .955764, .294031 | Prime |
| 49 | .718126, .695913 | .718104, .695891 | Nonprime |

The proof covers every smooth change
of speed within the given limit that
keeps the motion strictly forward.
Why does this work? A step that is
too large must be balanced elsewhere.
The changes in direction cancel to
first order. The shrinkage of R starts
at second order, but the sideways
drift starts only at third order.

## How far can speed change?

For J sites we test counts up to J/4.
The [exact limits](limits.csv) below
are rounded to three decimals in turns
per lap. At the crossing two answers
can coincide. The guarantee requires
a speed error **below** it.

| Sites | Exact R | Direction error up to 90°/J | R error up to 1/J |
| ---: | ---: | ---: | ---: |
| 64 | 10.015 | 8.169 | 8.651 |
| 196 | 21.940 | 17.633 | 19.142 |
| 256 | 26.361 | 21.142 | 23.032 |
| 400 | 35.754 | 28.597 | 31.298 |

For the exact 400-site case let 97
turns slow down by the full allowed
amount on 137 steps. Make the other
263 steps faster by 137/263 times
that amount. Reverse those changes
at 98. The two averages bend towards
one another and meet halfway between
the steady directions. Their lengths
match too. The [construction](PLAN.md#which-step-lists-are-possible)
makes speed continuous while preserving
each step average. Asking only for
the prime label cannot separate this
pair.

With many sites the exact reading
limit grows like (3/π²)^(1/3) J^(2/3).
A single real projection can also
work, but its best limit grows only
like √(J/π). One good choice is the
horizontal coordinate minus the
vertical one, divided by √2.

The horizontal coordinate alone
has a more severe limit. It can
read the whole count up to speed
error 5/2 and the label up to √7.
These bounds include equality.
Beyond 5/2 the first ambiguity for
large rings can be between two and
three, both prime. Beyond √7 it can
be between three and four. The
[proof](PLAN.md#what-if-we-only-keep-the-plain-real-part)
uses positive speed at the very
small counts.

## The cost of a precise average

At speed error one, use b bits to
mean an absolute error allowance
of 2⁻ᵇ in the **whole report**.

| Sites | Complex R | One projection at −45° | Horizontal only |
| ---: | ---: | ---: | ---: |
| 64 | 5 | 5 | 8 |
| 196 | 6 | 7 | 11 |
| 256 | 7 | 7 | 12 |
| 400 | 7 | 8 | 13 |

At 400 sites the complex budget is
a **disk of radius 1/128**. It needs
two coordinates. Giving each coordinate
error at most 1/256 suffices. For the
−45° choice a single real output with
error at most 1/256 suffices. Only
the middle column uses a sufficient
bound in place of the exact budget.
The [accounting](PLAN.md#what-has-to-be-paid-for)
assumes exact sites and processing
after the measurement. It includes
a sufficient allowance if the sites
are also uncertain.

For the largest example compare 400
neighbor products with 40,000 products
in the [raw frequency bank](../411-filter/)
and 320,000 per later wave in the
[prepared lamp](../425-doubling/).
The bank allows constant error per
channel. The lamp reports one label
from a power with constant tolerance.
The step average demands more precise
measurement as the count range grows.
It can reveal the count, which takes
seven binary digits to store through
100. Reading just the label from this
average still needs increasing precision.

## Why 137 steps?

This observation came **after scoring**.
In the 400-site rows, 137 slow steps
give the limiting pair both for exact R
and for complex error 1/J. Keeping
only the direction with the tested
angular error gives 135. At 256 sites
the exact case gives 88. The number
changes with the grid and the error
allowance. There is no evidence here
of a physical constant.

For a closer look let B=Jβ and E=Jη
use the [cases in the plan](PLAN.md#where-do-the-complex-answers-meet).
Keep B>E fixed. Put

    u=[24(B−E)/J]^(1/3).

The number k of slow steps approaches
one third of the grid in proportion.
The first correction gives the nearest
integer to

    J/3 + J u² [10B/(B−E)−1]/360 + O(J^(−1/3)).

Here is the derivation. At the crossing
put t=2πδ/J. By [the cubic estimate](PLAN.md#why-the-two-thirds-power-appears)
t∼u. Allow the ratio c=k/(J−k) to vary
continuously. Expanding (2) gives

    F=−β+c(1−c)t³/6+cβt²/2+c(c−1)(c²+1)t⁵/120+O(t⁷).

The expansion holds through three
derivatives in c on [0,1], by the
sine series and β=O(t³). The cubic
term has its unique maximum at 1/2.
Even a grid value within O(1/J)
of 1/2 loses only O(t⁵) against
that leading estimate. Therefore
t³=u³+O(t⁵), giving t=u+O(u³).

For small t the continuous maximum is
interior and strictly concave nearby.
Solving the derivative equation gives

    c = 1/2 + 3β/(2t) − t²/160 + O(t⁴).

Use k/J=c/(1+c) to get the correction
above. In the coordinate k/J the second
derivative near the maximum has magnitude
of order t³ and the third is O(t³).
Thus only the two adjacent grid points
can win. Taylor expansion about the
maximum chooses the nearer one except
within O(1/J) of a tie in k units.
That extra uncertainty fits inside
the stated remainder.

Ignoring the remainder gives centers
136.62, 135.40 and 137.20 at 400 sites,
in table order. Rounding matched
11 of the 12 rows. At 64 sites with
complex error 1/J it gave 23 instead
of 24. These are descriptive comparisons
on already known data.

## Checks

The [driver](neighbors.py) and
[checker](check.py) agreed on 12
crossing brackets and 458 readings.
All 3,460 checks and forecasts passed.
The [plan](PLAN.md#how-many-bits-at-speed-error-one)
records two corrections to the bit
predictions before scoring. The later
approximation for k is separate.

From the project root use standard Python.

```sh
python run.py 428
python -B experiments/428-neighbors/check.py --details
```
