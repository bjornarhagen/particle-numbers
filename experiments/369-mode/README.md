# 369 · A local reading of the growing motion

**A signed reading near the shortest arrow can
decide whether the wave will lose its turn.**
For example, look three units to each side of
that arrow on the ring of length 8π. If the
reading exceeds .825906 times the launch size
bound, the turn stays. Below −.825906 times
that bound, the turn goes.

This is for the [stationary dip](../355-dip/)
with winding +1, damping 1/2 and very small
changes in shape or velocity. The result allows
unknown changes on the rest of the ring and
error in the reading. It needs a known bound on
the **whole** disturbance.

## Take the reading

Use x=0 at the shortest arrow and make it
point along the positive real axis. Write Q
for the stationary wave, Q+w for the initial
shape and v for the initial velocity.

1. Use a bound ε with

       ∫ (|w|²+|w′|²+|v|²) dx ≤ ε²,       0<ε≤2⁻²⁰⁰.

   Integrate around the whole ring.
2. Choose any radius 1≤R≤12. Use the [explicit
   weight and constant](PLAN.md#an-elementary-model-on-the-line)
   φ₀ and μ₀. With a real dot product between
   two-component arrows, measure

       S ≈ ∫_{−R}^R φ₀ · (v+μ₀ w) dx.

   Allow at most .01 ε absolute error in this
   single number, including any error in the
   weights or the integration.
3. If |S| > (.03 + 6 · .51^R) ε, take the
   sign. Positive means +1 forever without
   any zero. Negative means a zero somewhere
   and eventual winding zero.

For a velocity kick at the dip set w=0.
The camera needs signed velocity components.
Opposite velocities have identical speeds
and can give opposite outcomes, as in
[359](../359-kicks/). For a changed shape
we also need the reference Q. The guarantee
assumes the center, orientation and phase are
known. It gives no decision at the cutoff or
below it in magnitude.

## How local can it be?

For a simple example let the initial shape
equal Q inside the window. Give the two units
|x|≤1 constant real velocity ±jε/(16√2),
and set velocity zero in the rest of the
window. Use any unseen disturbance within the
remaining budget. The [reading estimate](PLAN.md#does-the-rule-ever-speak-at-small-r)
gives magnitude greater than (j/16−.01) ε
even with the adverse error.

| Radius R | First guaranteed j out of 1 through 16 | How many pass |
| ---: | ---: | ---: |
| 2 | None | 0 |
| 3 | 14 | 3 |
| 4 | 8 | 9 |
| 5 | 4 | 13 |
| 9 | 1 | 16 |

At R=5, for example, j=4 uses just one
sixteenth of the squared size budget. The
unseen region can use the rest. These are
[sufficient comparisons](windows.csv). A
different estimate could work at a smaller
radius.

## How long until the first zero?

The calculation also narrows the [delay
estimate of 366](../366-escape/). For inward
launches passing the rule, as ε shrinks,

    τ = log(1/ε)/λ + O(1),
    2.143807712 < 1/λ < 2.143859036.

The logarithm is natural. Over many halvings
of ε the average added wait per halving tends
to log(2)/λ, between **1.48597 and 1.48602**
time units. For the rounding use
.693147<log(2)<.693148 by integrating
2/(1−x²) from zero to 1/3, keeping powers
through x¹² and bounding the tail by a
geometric series. The bounded errors at the
two ends disappear after division by the
number of halvings. We have no numerical
bound on the error in τ or proof that the
extra time for each single halving converges.

## Where the weight comes from

Only one direction grows in the linear wave
equation near Q. On the infinite line a
similar dip gives an [exact formula](PLAN.md#an-elementary-model-on-the-line)
for that direction. It decays exponentially
away from the center. Adding copies spaced
8π apart wraps it around the ring. The
[small error in its equation](PLAN.md#bound-the-residual-of-the-sum)
bounds both the error in direction and the
error in its eigenvalue. Cutting off the
weight costs another error that shrinks
with R. The cutoff for S pays for all these
errors and leaves enough motion to apply 366.

The magnitude σ² of the negative eigenvalue
lies between .450798566 and .450814567.
For all 13 tested damping values the new
[bracket for 1/λ](spectrum.csv) is narrower
by a factor above 20,000 compared with 366.
The table uses billionths. All predictions
passed, including all three first radii for
the example kicks.

Run `python run.py 369` or
`python -B experiments/369-mode/check.py --details`.
The [driver](mode.py) checks polynomial
coefficients and bounds square roots. The
[checker](check.py) evaluates the identities
on a grid, checks rounding by quadratic signs
and rebuilds the window comparisons. Both
check the numerical margins. The wave and
operator arguments are in the [proof](PLAN.md).
