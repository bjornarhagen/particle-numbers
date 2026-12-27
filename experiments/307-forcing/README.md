# 307 · What the fast ripples do to the rest of a wave

> [Correction in 313](../313-correction/) · The bound on the full traveling-wave error missed a sideways component. The follow-up explains the discrepancy.

**The fast ripples can change the whole picture. A noisy movie
still cannot spot primes reliably at every count.** We tested
two launches with identical starting arrows. A timed brightness
reading showed parity in one launch and lost it in the other.

## Start the same picture two ways

Point each arrow half a unit to the right and add a unit arrow
that turns n times around the ring. The tips trace a circle
around zero n times. Release this wave from rest, or give the
turning part a velocity that starts it moving around the ring.
Let both evolve under the damped nonlinear equation of
[156](../156-persist/).

At high counts the first launch makes two ripples moving in
opposite directions. At time 2π they have each moved a quarter
lap. For 127 turns they cancel. For 128 they reinforce. In the
second launch one ripple moves alone. It contributes the same
average brightness either way.

| Launch | Turns | Predicted mean brightness at 2π | Simulated |
| --- | ---: | ---: | ---: |
| Standing | 127 | 0.9260 | 0.9263 |
| Standing | 128 | 0.9692 | 0.9691 |
| Traveling | 127 | 0.2214 | 0.2226 |
| Traveling | 128 | 0.2214 | 0.2226 |

Look at the difference **between launches**. The fast ripple
itself can account for only about 0.0432 at that time. Its
earlier motion changed the slowly varying part of the wave.
The cubic interaction makes this change persist as n grows.
The [prediction](PLAN.md#two-launches-before-scoring) gives
the slow part an extra force proportional to the average
power of the ripples. The traveling ripple has twice the
power of the two half-sized ones taken together.

## What worked and what missed

Use a threshold halfway between the two standing predictions
to call even above it. The [six tests](controls.csv) from 31
to 128 all gave the right parity with clearance above 0.015.
The smaller control 15 came out on the wrong side. Using the
corresponding slow prediction for the traveling wave, all six
readings landed on the even side, including the three odds.
The predicted gap needs accurate timing. At larger n the
ripples pass through their cycle faster.

We also scored the full complex wave at π/2, π and 2π.
For both launches and all tested n from 31 up, including the
extra force improved the prediction at 2π. At 128 turns it
reduced the traveling root mean square error from 1.406 to
0.0501. **All six traveling launches missed the target of
4/n** for worst error over the three times. At 128 the target
was 0.03125. Multiplying the observed worst error by n gave
about 6.34 to 6.41 across the six. All six standing launches
met the target.

## Where the conclusion applies

The [proof](PLAN.md) gives a field error bounded by a constant
times 1/n over any fixed time window. The constant depends on
the window and the launch. The estimate allows the misses above.
It averages the fast ripples over space **and** time inside
the region that can affect a point. It does not extrapolate
these measurements to the final state.

For the fixed smooth launch rules there, the movie therefore
falls under the [noisy observation argument](../305-movies/).
Even combining field values from many places and times and
choosing the next reading at random cannot guarantee 51%
accuracy on primality at every count with a uniformly bounded
average number of readings. Changing the launch for each n
as in [292](../292-chords/) is a different preparation.

One extra sensor would change the problem. At the starting
point measure the angular current, the squared arrow length
times the local rate of turn per radian. It is 3n/2 here.
With absolute error below 3/4, multiply by 2/3 and round to
recover n. That sensor measures a derivative and needs
increasing range. The launch energy itself grows like n².
Once the count is available one can use ordinary arithmetic.

Run `python run.py 307` and
`python -B experiments/307-forcing/check.py --details`.
The [driver](forcing.py) alternates free motion and force
kicks. The [checker](check.py) integrates the full equation
directly on a third grid. They agreed within 0.000001 across
the [96 rows](waves.csv), with no unresolved decisions.
Agreement between grids supplies a numerical check. The
continuum result depends on the proof.
