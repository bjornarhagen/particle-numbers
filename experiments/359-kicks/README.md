# 359 · Opposite kicks at the same dip

**Start two copies of the same stationary one-turn
wave. Push the shortest arrows outward in one copy
and inward in the other. An arbitrarily small kick
can make the difference between keeping the turn
forever and losing it.**

The starting shape is the dip of [355](../355-dip/)
on the ring of length 8π. Its shortest arrow has
length a about .19963. Its energy E* is about
1.1621. For the damped wave here, knowing the
energy is below E* lets us read the final winding
from the current winding and the shortest arrow.

Just **above** E*, even adding the speed at every
point leaves the answer open. The two kicks agree
in speed, local energy and power in every frequency.
Both internal and spatial momenta vanish. The
signed velocities distinguish them immediately.

## How to give the kick

Put the shortest arrow at x=0. In the interval
from −d to d, with d=2⁻¹⁴, move each arrow tip
along the line through that arrow and zero.
Give it speed ε/√(2d). Leave every other tip
at rest. The total energy is E*+ε²/2.

For every fixed positive damping, both conclusions
hold for all sufficiently small positive ε.
An error of at most 2⁻¹⁶ε in the L² norm of the
starting velocity still preserves the result.
This norm squares the error, integrates along
the ring and takes the square root. Even smoothing
the ends of the kick works within that allowance.

## Knowing the answer before the turn disappears

At damping 1/2 take 0<ε≤2⁻¹⁰²⁴. The [explicit
proof](PLAN.md#the-explicit-time-at-damping-12)
gives the following bounds at time 128.

| Kick | Winding then | Shortest arrow then | Final winding |
| --- | ---: | --- | ---: |
| Outward | +1 | Longer than a+2¹⁴ε | +1 |
| Inward | +1 | Shorter than a−2¹⁴ε | 0 |

Both energies have dropped below E*−2⁴⁰ε².
The rule of 355 now applies. Neither wave has
hit zero. The inward wave must do so later to
lose its turn. The first zero comes after
log(1/(64ε)), which grows without bound as the
kick shrinks. The logarithm is natural.

These estimates use the exact a and E*. The
rounded values above have far too little precision
to tell the outcomes apart at time 128.

## Why the direction matters

There is just one independent way for a small
disturbance at the dip to grow exponentially
in the linear equation. To see why, hold the
shortest length fixed. [The energy bound in
355](../355-dip/PLAN.md#why-a-neck-of-exactly-this-radius-matters)
then prevents a decrease in energy. Releasing
that one constraint allows a decrease. A
[Gaussian trial](PLAN.md#a-trial-field-with-strictly-negative-energy-change)
establishes it.

The growing motion has a definite radial
direction near the shortest arrow. The two
kicks excite it with opposite signs. Its
amplitude soon dominates the other motions.
We bound the nonlinear error while all these
motions are still small. That gives a time
when the growing part already decides which
side of the threshold each wave reaches.

## What the finite checks tested

* Of [47 half widths](margins.csv) d=2⁻ˢ, exactly
  s=13 through 17 gave the required lower bound
  on the part of the kick in the growing motion.
  The largest bound occurred at s=14. A failed
  bound leaves that width open.
* The [general time estimate](times.csv) passed
  at all 13 damping values. The first integer
  time meeting all three inequalities increased
  from 56 at damping 1/64 to 12,323 at damping
  64. At damping 1/2 this test gives time **105**
  for ε≤2⁻⁶⁷⁰, with weaker energy and length
  margins than the calculation at time 128.
  In every case the preceding time still failed
  the length comparison.

Run `python run.py 359` or
`python -B experiments/359-kicks/check.py --details`
from the project root. All predictions passed.
The checker uses bisection for the square roots
and verifies every earlier time by integer
comparisons. These are checks of the proof
estimates. No measured trajectory or numerical
approximation to the dip enters the calculation.
