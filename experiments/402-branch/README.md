# 402 · Start the alternating motion in the remote past

**One dip deepens and the other fills while
the wave still has both turns.** We now have
[a point on that motion](handoff.csv) with
a verified error bound. The calculation
starts at the stationary wave in the limit
of very early times. It ends when the leading
alternating amplitude reaches 1/16.

This differs from [395](../395-oneleft/),
where we chose two unequal dips and gave
them opposite velocities. Here the starting
shape and velocity follow from the
[small departures in 392](../392-crossover/).
The later crossing and permanent turn
count remain open in this calculation.

## Read the clock

Put two copies of the [8π stationary
dip](../355-dip/) on a ring of length 16π.
Use damping 1/2. Far in the past each
shortest arrow measures about .20. The
fastest growing motion shortens one
arrow and lengthens the other. Its rate
Λ is about .4664543023.

Call the end of the calculation time zero.
At earlier times t the leading decrease
at the first center is exp(Λt)/16 and the
leading increase at the second is the same.
The nonlinear motion gives these bounds
at time zero, rounded outward.

| Center | Real value | Real velocity |
| --- | ---: | ---: |
| 0 | .13552003 to .13552004 | −.03062576 to −.03062575 |
| 8π | .26042477 to .26042478 | .02754764 to .02754765 |

Both imaginary parts vanish by symmetry.
Every arrow on the ring has length above
.04 at all times through this cut.

The [limit argument](PLAN.md#why-this-solution-is-the-limit)
also tells us when to look in a small
launch. Write b for the initial growing
coefficient of the alternating motion,
with b negative to shorten the first
arrow. Wait

    T=log(1/(16 |b|))/Λ.

When the alternating term dominates as
specified in the plan and the launch
shrinks to zero, the state at T tends to
the state in this table. This applies on
each fixed time window around T as well.
Changing the sign of b swaps the centers.

## How to check an infinite past

1. The [inverse matrix](inverse.csv) and
   [two fields](modes.csv) allow a direct
   check on the stationary shape and the
   growing motion. The stationary correction
   acts only on even frequencies. The bound
   on its linear part is below .04183. The
   growing field uses odd frequencies, so the
   nearly equal growth rate of the repeated
   motion drops out of its error estimate.
2. A [polynomial of degree 22](curve.csv)
   follows the departure. Keep the exact
   stationary field and exact growing motion
   in its first two terms. On substitution
   in the equation these cancel the constant
   and linear errors. The remaining error
   is at most 10⁻¹⁶ exp(2Λt), including the
   uncertainty in the first two fields.
3. The error in the solution can grow at
   a rate bounded by 41/48. Since 2Λ is
   larger, [integrating from the remote
   past](PLAN.md#integrate-from-the-remote-past)
   gives a finite error bound all the way
   to time zero. This also bounds the errors
   in velocity and spatial derivative.

## Start a forward calculation

The [cut table](handoff.csv) uses the
frequency range and integer scale of 395.
Divide the field column by 5·2⁹⁶. Multiply
the step velocity column by eight and divide
by the same scale for physical velocity.
Each row multiplies exp(imx/8). All discarded
frequencies are included in the errors.

The error norm Y of 395 is below
1.526 · 10⁻¹⁴. The two [characteristic
errors](PLAN.md#data-for-the-next-calculation)
are at most 1.026 · 10⁻¹³ each. A forward
check can safely start with 2⁻⁴⁵ and 2⁻⁴²
respectively.

## Reproduce

Run `python run.py 402` and
`python -B experiments/402-branch/check.py --details`.
The [driver](branch.py) proposes the
coefficients by solving finite systems.
The [checker](check.py) tests all four
tables directly, using a different order
of products for the cubic terms. It checks
every coefficient of the residual through
degree 66 from degree two on. All checks
run by default. The option prints extra
bounds and margins in units of 10⁻³⁰.
Both calculations passed every forecast.
