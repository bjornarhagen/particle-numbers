# 427 · Which way does a switch move?

**Any simple switch at a dip moves
in a definite direction for long
preparations.** If the two dips share
an outward push, the switch approaches
its limiting setting from below. With
the shared push inward it approaches
from above. The motion is eventually
strictly monotone in each case.

We have yet to establish a particular
simple switch or give the preparation
time needed. The result applies to
either winding of the final dip and
either sign of the alternating push.
Changing that sign exchanges the two
sites by a half-lap shift.

## What is moving?

On the [16π ring of 410](../410-boundaries/)
the setting a gives weight 1−a to
shared growth and a to alternating
growth. Larger preparation times T
start both motions smaller. Compare
the switches for these launches with
those in the limiting family.

At a simple switch the [local test of
422](../422-counting/) has nonzero
slope. Then one nearby switch survives
for every sufficiently large T. If its
position is a_T and its limit is a₀,

    a_T−a₀ = D(T,a₀)+O(exp(−(3λ−Λ)T)),

    D(T,a) = σ a exp(−λT) [H a² exp(−2δT) − L(1−a)²]
                        / [1−a+ρa].

Here σ is +1 for the shared push
outward and −1 for inward. The
two growth rates λ and Λ are both
near .46645. Write δ=Λ−λ and ρ=Λ/λ.
The [coefficient bounds](coefficients.csv)
give

* .427366759834 < L < .427366759836,
* .427370434739 < H < .427370434741,
* .00000017206649 < δ < .00000017206650.

The [proof](PLAN.md#match-at-one-fixed-time)
matches the two growing components
at a fixed early time. The other
components of the mismatch decay.
Half-lap symmetry removes a larger
possible term. We obtain the same
error bound for the derivative in T.
At a double contact any changes
that survive still lie on the
predicted side for large T. Higher
orders and standing waves have no
direction rule here.

## Why almost equal rates matter

At equal weights compare H exp(−2δT)
with L. With δ set to zero in this
factor, H would always win. In the
actual formula H starts only about
8.6 parts per million above L, so
L soon wins. Farther toward the
alternating end this takes much longer.

| T | Weight a where the terms cancel, approximately |
| ---: | ---: |
| 0 | .499998925 |
| 10 | .499999355 |
| 100 | .500003227 |
| 1,000,000 | .542909737 |
| 2,000,000 | .585193079 |
| 16,000,000 | .940085910 |

Above the [listed balance point](balance.csv)
the bracket in D is positive. Below it
the bracket is negative. These comparisons
describe the two terms in the formula.
They do not establish a switch at
equal weights or a reversal for an
actual switch at any finite T.

## Reproduce

1. Run `python -B experiments/402-branch/check.py --details`
   to verify the [input modes](../402-branch/modes.csv).
2. Run `python run.py 427` to generate
   the [shared mode](shared.csv) and
   the two interval tables.
3. Run `python -B experiments/427-drift/check.py --details`
   for the residuals and all comparisons.

The [driver](drift.py) and independent
[checker](check.py) passed both mode
tests, all 14 coefficient intervals
and all 12 comparisons. These checks
certify the constants. The switch
result uses the [analytic proof](PLAN.md).
