# 430 · A switch between .45 and .55

**At .45 the wave keeps two turns.
At .55 it keeps one.** These are
weights on the same launch curve,
with the same two short arrows at
the start of the complete motion.
By time 20 both outcomes are permanent.

The two settings bracket at least
one actual switch. On one side of
such a switch the wave ends as a
uniform two-turn twist. On the other
side it ends as a uniform one-turn
twist. Exactly at the switch it
settles to a two-turn profile with
a single dip. It can spend an
arbitrarily long time near that dip
when the setting is close.

The generator and the full independent
replay of all 384 steps passed every
test. Both winding checks agreed at
both times for both settings.

## Which weight changes?

In the [wave of 429](../429-weights/),
the two dips are half a ring apart,
at 0 and 8π. The shared push lifts
both. The alternating push lifts
the first and lowers the second.
The setting a is the alternating
weight. The shared weight is 1−a.
Here both signs are positive.

The growing rates differ slightly,
so the weights require a clock.
Our time zero is [429's reading](../429-weights/PLAN.md#fix-the-settings-and-the-clock),
when both waves still have winding
+2. The second arrow is rising at
.45 and falling at .55. At .55 it
must pass through zero at 8π at
least once between time 0 and
time 20.

## How we know the count will last

Here are outward bounds on the
complete motions from [margins.csv](margins.csv).
Every inequality in the table is
strict.

| a | Time | Winding | Energy below | Every arrow longer than | Projection above |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .45 | 20 | +2 | 1.5580 | .9301 | .9319 |
| .45 | 24 | +2 | 1.5348 | .9393 | .9524 |
| .55 | 20 | +1 | .7955 | .9368 | .1038 |
| .55 | 24 | +1 | .6986 | .9433 | .3035 |

We checked winding in two ways.

1. At each point project the arrow
   onto the unit arrow for a uniform
   twist of the predicted count.
   A positive projection everywhere
   permits a continuous deformation
   to that twist without a zero.
2. Join 1,024 samples of a reference
   field as a polygon. Count how many
   times it winds around zero. Bound
   how far the true curve can stray
   from each segment to verify that
   the polygon has the right count.

The length column comes from the
second check. At .55 and time 20
the projection barely clears our
target .10, even though every arrow
is longer than .93. Long arrows
can point far from the uniform twist.

To change winding the minimum length
would have to fall through the neck
of the corresponding one-dip profile.
By [410's energy bound](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring)
that requires energy above 1.85 in
winding two or 1.04 in winding one.
At time 20 the minima are already
above the necks and the energies
below these costs. Dissipation keeps
both waves on the same side forever.

## What can lie inside the bracket?

The [finite list result of 419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
lets us compare the uniform outcomes
on the two sides of every change.
Count a transition only when those
outcomes differ. In (.45,.55) an
**odd number** of transitions enter
or leave the uniform +2 twist with
positive sign at zero.

The first transition has a dip at
one of the two original sites.

* A dip at 8π leads directly to the
  one-turn label seen at .55.
* A dip at zero gives one turn with
  the opposite sign at zero. Then
  there have to be at least **two
  more** transitions. No single
  transition can reverse just that
  sign while keeping winding +1.

The last step uses the [signs of the
standing-wave departures](PLAN.md#determine-the-signs-at-a-standing-wave).
In those departures that lead to one
turn, a zero would repeat half a ring
later. Two such zeros would cost at
least the energy of the standing wave,
already out of reach. We can therefore
read the final sign and winding from
the first small motion away from it.

There is also a way to see a zero
at **any chosen time from 20 onward**.
The values at 8π are real, positive
at .45 and negative at .55. Vary the
setting at the chosen time. Analytic
dependence makes the number of settings
giving a zero finite, with an odd
number where the sign changes. This
can use different settings for different
times.

We have no proof of uniqueness or
simple contact, no decision about .5,
and no identification of which dip
comes first. A zero at one chosen time
does not identify the exact switch
of final profile.

The bracket and sign conclusions
also hold for each fixed sufficiently
large preparation time on the [pure
launch curve](PLAN.md#settings-and-predictions).
Strict endpoint tests transfer by
convergence on fixed time intervals.
This study gives no numerical lower
bound on a sufficient preparation time.

## Recheck the calculation

[bracket.py](bracket.py) starts with
[429's saved fields and velocities](../429-weights/handoff.csv)
and uses [395's step construction](../395-oneleft/).
The initial error radius is 2⁻⁴⁵.
[steps.csv](steps.csv) gives the
residual and two cumulative error
bounds at each of the 384 steps.
[endpoint.csv](endpoint.csv) records
the field and physical velocity at
the two observation times.

From the project root use
`python3 -B experiments/430-bracket/check.py --details`
for the full replay. The [checker](check.py)
reconstructs the polynomials and
verifies rounding, the cubic terms,
joins and both saved cuts. It also
uses a different ray to count
polygon crossings. Without
`--details` it checks the arithmetic
and two winding tests using the
stored residuals and endpoint values.
