# 659 · Prove the input budgets for the pointer

[655](../655-window/) proves
population bounds conditional on
two observation errors. The project proposed enclosing the
actual [654](../654-pointer/)
wave solution for every admissible
input with interval arithmetic.
The two previous numerical error
maxima motivated these targets.
This is proof work on the same
grid, not an independent holdout.

## Claims to check

Use Ω=√2, T=π/Ω, δ=.01.
Begin C=1 at rest. Take 100Y
from 431 through 1131 in steps
of 100, and d from −3 through 3.
Set X=Y−d. Use two fresh rotating
launches at intensities δX,δY,
starting at 0,T with duration h
each and the equations of 632.
Precisely undo the pointer read
before any free motion. Bound

    D=−C′/(2δh) at T+h
    W=(1−C)/(Ωδh) at T+h+T/2.

For h=j/64 predict

| j | Maximum D error | Maximum W error |
|---:|---:|---:|
| 1 | .001 | .002 |
| 8 | .042 | .040 |

Require proofs over all 56 cases
at each width. With an additive
error up to .01 on both readings,
relate those results to 655's
probability bounds. Exclude
clock drift, unmodeled impulses,
physical preparation errors and
unknown choices of Y outside
the stated set.

## Independent enclosures

Use standard Python integer
arithmetic with directed rounding
for every operation. Propagate
interval Taylor coefficients and
explicit truncation remainders.
Enclose π and √2. Check the
domains used to bound derivatives
at every step. No decisions based
on ordinary numerical solver output.

* Driver uses displacement and
  velocity plus the intensity,
  intensity derivative and squared
  speed of each contact source.
  Bound the Taylor remainder by
  evaluating the coefficient
  recurrence on a larger box
  valid throughout each step.
  Use Machin's arctangent formula.
* Checker uses C, C′, (C²−1)/2
  and a Cartesian source with
  its own intensity. Bound
  remainders by a scalar majorant
  for the quadratic system. Use
  the series for 6 asin(1/2).
  Use different step sizes and
  interval arithmetic.

## Tables

Write tests.csv for j=1, then
controls.csv for j=8. Within
each loop by increasing y=100Y
then d. Write the 56 rows as

    j y d Dlo Dhi Wlo Whi

Store enclosing integer endpoints
in units of 10⁻⁷. Use one unit
either side of the nearest grid
point to the midpoint of the
driver's interval. Require both
methods to certify the same nearest
grid point for every possible
value in their interval and to
be inside the published bounds.
Also require
that each published bound implies
the stated budget. No floating
tolerance. If a proof fails,
report the failed check before
trying a refinement. Results apply
to the mathematical model only.
