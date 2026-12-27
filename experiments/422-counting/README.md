# 422 · Can the list of switches keep growing?

**One finite bound works for every
sufficiently long preparation.** The
list itself persists if every change
in the limiting family is a simple
crossing at a single dip. We do not
yet know whether that condition holds
or how many changes there are.

## Which changes count?

Take the [two dips of 410](../410-boundaries/)
on the 16π ring. One setting a between
zero and one chooses the balance of two
motions. Keep their signs fixed. The
preparation time T controls how small
the launch is. As T grows, compare
the final profiles along this curve
to those on the limiting curve.

Count every setting that settles
to a nonuniform profile, including
one with the same turn count on both
sides. [419](../419-oneturn/) proves
the list is finite for each large T.
We now [bound the whole list](PLAN.md#predictions)
by a sum, with one term per change
on the limiting curve. Outside small
intervals around those changes the
final profiles agree for all large T.

### A single dip

Use the first nonzero order d of the
[local test](PLAN.md#a-scalar-test-valid-on-a-whole-neighborhood).
At most d changes occur nearby.
The number switching between the
two uniform outcomes has the parity
of d. Thus d=1 forces exactly one,
and the profile there is the same
dip as before.

For example, if the test near a
change reads h², where h is the
displacement of the setting, a small
constant error can remove the change
or produce two switches. This is an
[actual example](PLAN.md#a-dip)
on other curves for the same equation.
Whether it happens in 410 is open.

### A standing wave

There are now two tests p and q,
the [corrected amplitudes of 420](../420-exits/).
Write their first nonzero orders as
d_p and d_q, using infinity if a test
vanishes identically. Let r be the
ratio of the faster to the slower
growth rate. Put

    d = min(d_p, d_q),
    D = min(d_p(⌊r⌋+2), 2d_q)−1,
    w = min(r d_p, d_q).

The bound here is **d + 2D³ S**.
S sums the dip orders along the four
curves leaving this standing wave in
420. For example two simple tests
give at most 1+2S changes.

The hard part is to count the
settings where |q| and |p|^r are
comparable, even if many of these
settings approach one another.
At each relevant scale we obtain a
ratio of powers of two polynomials.
Its logarithmic derivative bounds
the number of crossings, including
their multiplicities. A [count on
small complex disks](PLAN.md#from-ratios-to-a-count-of-changes)
then covers even changes that split
apart on a finer scale.

## How close?

Write ε=exp(−(2λ−Λ)T) for the
comparison error scale from
[414](../414-delays/), using the two
growth rates at the original pair
of dips. The displacement bounds are

* O(ε^(1/d)) at a dip,
* O(ε^(1/w)) at a standing wave.

For example take d_p=1 and d_q=∞.
How small must ε=2^(−K) be for the
power ε^(1/w) to fall below 2⁻⁶⁴?

| Standing wave | Least K |
| --- | ---: |
| Real | 454,993,356,631,771 |
| Imaginary | 65 |

These are [power comparisons](scales.csv).
The constants in the bounds, the
actual orders, S and the preparation
time needed are unknown.

## Reproduce

1. Run `python -B experiments/420-exits/check.py`
   to verify the [input ratios](../420-exits/ratios.csv).
2. Run `python run.py 422` to generate
   [contacts.csv](contacts.csv) and
   [scales.csv](scales.csv).
3. Run `python -B experiments/422-counting/check.py --details`
   to verify every entry and see totals.

The [driver](counting.py) and independent
[checker](check.py) passed all 64 local
examples and 70 standing-wave bounds.
The examples gave 184 distinct roots,
304 counting multiplicities and 176
sign changes. These counts test the
local models. The [proof](PLAN.md)
gives the uniform bound for the waves.
