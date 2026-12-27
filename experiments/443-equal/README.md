# 443 · Equal weights leave one turn

**The midpoint goes to one turn.**
At equal weights the ring loses a
turn, with a zero at the second dip
between times 28 and 32. From time
40 onward its winding stays +1.
The complete motion tends to a
uniform one-turn twist with a
positive arrow at position zero.

[430](../430-bracket/) had put a
switch between .45 and .55.
We can now put at least one in
**(.45,.50)**. The argument gives
an odd number there, counting
switches into or out of the uniform
+2 twist positive at zero. It
leaves open the exact settings,
uniqueness and any changes between
.50 and .55. A touch with the same
outcome on both sides does not
count.

## Why the second dip first gets longer

The [two growing motions](../440-midpoint/)
push together at position zero.
At the opposite site x=8π they
push in opposite directions.
Equal weights refer to their
coefficients in the launch family.
Their rates differ by only about
1.72·10⁻⁷. In the clock used here
the second arrow has already gained
about 3.20·10⁻⁸ in length at time
zero.

[The leading displacement](PLAN.md#predictions-and-limits)
there is

    P(t)=exp(λt)[1−exp((Λ−λ)(t−ℓ))]/32,
    ℓ=log(16)/λ.

This puts the turn in direction
near time 3.8 and the return to
the original length near 5.94.
Throughout 0≤t≤7 the actual velocity
at this site differs from P′ by
less than 10⁻¹⁰. The arrow grows
through 3.75 and shrinks from 4
through 7. There is a maximum
inside (3.75,4). This estimate
alone allows extra extrema in
that short interval.

Between times 5.9 and 6 the arrow
returns to its original **positive**
length, exactly once through time
7. It reaches zero much later.
When this real arrow is negative,
a further fall in the signed
reading means its length grows.

## From the return to a permanent count

Here are outward bounds from
[margins.csv](margins.csv) that
cover both the complete motion
and the finite launches below.
Read the second site as the real
part at x=8π. The polygon gives
the winding at that time. The
last column tests whether that
count must last forever.

| Time | Second site | Winding | Energy below | Permanent count certified |
| ---: | ---: | ---: | ---: | :--- |
| 20 | (.1987,.1988) | +2 | 1.922 | Open |
| 24 | (.1925,.1926) | +2 | 1.907 | Open |
| 28 | (.1435,.1436) | +2 | 1.894 | Open |
| 32 | (−.2406,−.2405) | +1 | 1.814 | Open |
| 36 | (−1.0121,−1.0120) | +1 | 1.123 | Open |
| 40 | (−1.0118,−1.0116) | +1 | .775 | +1 |
| 44 | (−1.0056,−1.0035) | +1 | .651 | +1 |

Time 40 is the first **tested**
time to pass. The energy is below
1.04 and the minimum length exceeds
.94 by the polygon estimate. A
second test takes one turn out of
the field by rotation. The real
part of the result exceeds .21
everywhere. Either test with the
energy bound proves permanence by
[410's neck inequality](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring).
Losing the turn would first require
passing a minimum length where the
energy must exceed 1.04. The energy
can only decrease.

## Finite launches and scope

The result at the midpoint also
covers [launches (3)](PLAN.md#late-motion-and-permanent-count)
at preparation times T≥120. We
allow a weight change up to 2⁻⁷²
and a simultaneous state error in
the stated Y norm up to
2⁻⁶⁴ exp(−ΛT). At T=120 the latter
is already below 2⁻¹⁴³. These are
very small mathematical tolerances.

* Even with errors that break
  reflection, the winding change
  forces a zero somewhere between
  28 and 32.
* With reflection, the sign change
  forces a zero at the second site.
  The convergence to the uniform
  +1 profile also holds here.
* To transfer the switch count to
  a launch curve, fix one such T,
  retain reflection and require a
  [real analytic error](PLAN.md#which-half-keeps-the-bracket)
  within the same state bound over
  the original bracket. This
  includes zero error.

The early velocity test uses the
complete motion alone. No exact
number of zeros follows from the
change in winding.

## Check the evidence

The calculation used [440's
handoff](../440-midpoint/handoff.csv)
and 352 polynomial steps of length
1/8. [steps.csv](steps.csv) tracks
errors throughout each step.
In the first 56 steps the largest
bound on the discrepancy between
the velocity polynomials was below
2.087·10⁻¹². The additional cost of
passing to the true motion stayed
below 3.095·10⁻¹⁵. Both largest
bounds occurred on step 56. Adding
10⁻¹² for the linear approximation
still leaves more than 9.69·10⁻¹¹
of the 10⁻¹⁰ allowance.

[endpoint.csv](endpoint.csv) gives
the seven saved states. The
[checker](check.py) verifies their
two winding tests, energy bounds,
error propagation from saved terms
and all forecasts by default.
From the repository root run

    python3 -B experiments/443-equal/check.py --details

for the independent audit of the
step polynomials, including the
joins, full cubic residuals and
velocity comparisons. The full
replay and 440's checks are needed
for the conclusion. Both calculations
met all [forecasts](PLAN.md#forecasts).
