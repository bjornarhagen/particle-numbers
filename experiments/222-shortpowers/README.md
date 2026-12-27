# 222 · The shortest useful prime projection so far

**A single factor of 17 or 19 is enough.** On any binary ring of
length n coprime to three with such a factor there are exactly two
pairs at the sharp margin of [172](../172-precision/), up to rotation.
The first compares the marks

    0, floor(n/3)−1, floor(2n/3)−1

with their mirror. The second exchanges marks and empty slots.
Here we compare rings with different directed triple tables using
the maximum difference between paired readings through width
floor(2n/3). Rings with identical tables can still exist.

## What survives when slots are grouped

Fold a long ring onto p slots by counting all marks at positions
with the same remainder modulo p. Keep the change of every directed
triple count under reflection. As [216](../216-products/) shows,
after relabeling, the closest condition requires the same changes
as three marks at A={0,1,5}. This gives a system of equations for
those p counts.

The first result holds even when the counts are **arbitrary field
elements** and the equations only need to hold modulo p. For each
of the five tested primes every solution, up to a shift, is

    C_i = b + λ 1_{σ A}(i),         σ=±1,    λ³ σ=1.

That includes the smaller primes tested here as exploratory cases.
The [plan](PLAN.md#enumerate-all-weighted-solutions) explains how
a change of variables lets us determine the list by growing two
coefficients at a time. We retained all mixed comparisons even
after one power or the other reached its cutoff.

| p | Profiles after shifts and constant additions | Binary profiles | Direction tests matching 216 |
| ---: | ---: | ---: | ---: |
| 7 | 6 | 2 | 0 / 57 |
| 11 | 2 | 2 | 1 / 133 |
| 13 | 6 | 2 | 1 / 183 |
| 17 | 2 | 2 | 307 / 307 |
| 19 | 6 | 2 | 381 / 381 |

The count changes because the number of cube roots of one changes.
At p=7 the roots are 1,2,4, while at p=11 only 1 works.
Each root allows both orientations by an appropriate choice of
sign. Binary profiles allow only unit differences up to sign.
For example the weighted row (1,6,6,1,6,1,1) is allowed modulo
seven. Its signed triple difference at offsets 1,5 is −125 as
an integer, which reduces to 1 modulo seven. No binary profile
is obtained from it by adding a constant.

## What the shorter ring misses

The last column tests the next step of 216. It compares a signal
at three shifted positions, in every possible direction over the
prime field. For p=7 almost no shifts are available. The six
nonzero differences of the marks cover every nonzero residue.
Only one row is constrained, leaving dimension five instead of
one or two. At 11 and 13 too, the support conditions in the proof
fail. The first projection still works, but this argument cannot
rule out extra marks hidden inside its counts.

At 17 and 19 all four geometry checks in the [plan](PLAN.md)
passed. The polynomial comparisons of degree at most 15 fit
without wrapping. This permits the [full argument of 216](../216-products/PLAN.md#a-second-projection-that-detects-the-extras)
over extension fields for arbitrary cofactors coprime to p.
Higher powers are already covered there. Testing the prime
field alone would leave a gap in this step.

## Recheck

Run `python -B experiments/222-shortpowers/check.py` from the
project root. The driver expands the three factors directly
and propagates coefficient ratios over a graph. The independent
checker uses symmetric polynomials and elimination. The records
cover [855 stages by prime and mass](weighted.csv),
[1,061 direction tests](supports.csv) and [all 22 profiles](controls.csv).
We also compared with all binary rings of each prime length.
None of these tests concerns subsequent wave motion.
