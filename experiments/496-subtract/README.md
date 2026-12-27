# 496 · A second probe restores the missing turn

In [the five-turn failure](../492-break/), one
camera reported four. **Subtracting the complex
spatial mean before squaring restored five.
So did subtracting a second probe and halving
the difference.** Both measurements also gave
the right count in every case on this selected
grid. That last result is numerical. See
[497](../497-repair/) for the separate check
of the five-turn example on the continuous wave.

## One wave, three readings

Start with phase 5θ+0.000003 sin(5θ) at ring
angle θ. Watch at θ=0. For the late rule,
skip launch and count maxima above the mark
exp(−5π/2) ≈ .0003882. Stop at the first
maximum at or below the mark. Halve the number
of earlier high peaks and round up.

| Reading | First low peak | Its height | Peak time | Answer |
| --- | ---: | ---: | ---: | ---: |
| Original | 9 | .00010859 | 15.69561 | 4 |
| Subtract mean | 10 | .00020252 | 17.65731 | 5 |
| Use pair | 10 | .00020255 | 17.65739 | 5 |

The spatial mean grows from magnitude .0000015
at launch to .01460 at time 16. At a real-valued
site like this it can weaken one peak and
reinforce the next. Changing the readout moves
the peak times too. We located the maxima again
for each signal.

## Can an earlier decision do as well?

The [earlier rule](../487-small/#post-plan-deduction-about-the-high-gate)
registers each rise from .004 to .007 and back
to .004. It checks the maximum on return j against
exp(−5π/4−5π/(8j)). When it first falls below
that threshold, the answer is j−1. This rule
relies on calibrated brightness. In the example
its sixth return gives five even on the original
signal. The peak arrives around time 10.33.
Neither rule needs timestamps.

We took counts 5, 6, 7, 8, 10 and 12,
with one pure launch and twelve tiny ripples
apiece. For each of the four observation sites
we applied both rules to all three measurements.

| Reading | Rule | Correct | Wrong | No stop by time 19 | Open |
| --- | --- | ---: | ---: | ---: | ---: |
| Original | Late | 100 | 42 | 164 | 6 |
| Original | Earlier | 310 | 0 | 2 | 0 |
| Subtract mean | Late | 312 | 0 | 0 | 0 |
| Subtract mean | Earlier | 312 | 0 | 0 | 0 |
| Use pair | Late | 312 | 0 | 0 | 0 |
| Use pair | Earlier | 312 | 0 | 0 | 0 |

On original traces where both outcomes resolved,
the earlier rule got **204 more** correct.
Its two cases with no stop were a five-turn
launch with ripple amplitude .0001 radians
and its sign-reversed partner at the shifted
site. Either subtraction corrected those two
and all 206 resolved failures of the late rule.
There were no regressions from a correct answer.
The two subtractions gave identical decisions.
Their largest sampled brightness difference
was about .000100003.

No stop by the cutoff leaves open whether a
later return would complete the decision. Open
means we lacked numerical agreement or margin
under the [specified checks](PLAN.md#decision-checks).
The six open original cases do not enter
repair counts. Flipping the ripple sign and
shifting sites by half a cell repeats the same
test. The counts describe this grid, including
such repeats. They do not estimate success
probabilities on other waves.

## What does it cost?

All three readings come from the same nonlinear
wave. Only the readout changes. Keep the complex
spatial mean **during the full evolution**, even
for the measurements that subtract it. Its growth
can still influence other modes.

* The original camera measures only brightness.
* Mean subtraction requires the complex field at
  that site and its simultaneous spatial mean.
  Squaring the difference can even give more than
  one at launch.
* The pair needs synchronized complex measurements
  at two sites, sharing a phase reference and
  calibrated scale. Subtract the fields, halve the
  difference, then square its magnitude. Two local
  brightness values alone cannot do this.

### Finding the partner

These tests start with angle nθ+δ sin(nθ) at
ring angle θ. The ripple is zero or has exactly
n periods. From the first site, compare the
launch field successively half, a quarter, an
eighth, … of the ring away. Pick the first site
where the field difference has magnitude above
one. This needs multiple probes at launch or
a movable probe with repeatable launches.
For the rest of the measurement keep that pair.

For example, with 12 turns, moving by half a
ring advances six full cells and a quarter ring
advances three. Both give the same launch field.
An eighth gives one and a half cells. It selects
the required partner. This took three comparisons
and revealed that 12 is divisible by four and
not by eight. The [trial number](PLAN.md#locate-the-second-site-without-knowing-n)
always reveals the power of two dividing n.
That clue alone identifies 8 and 12 among our
six test counts. Neither decision rule uses it.

The starting site can be arbitrary for this
selection. We used four sites per launch, at
quarter-cell intervals, to stress the decisions.
Setting up that test grid uses n. One of the
sites is always angle zero.

## Why the pair can help

This is a **post-plan deduction** about this
particular launch family. Write z=nθ and
denote the field a half-cell away by u′. Set

    v=(u−u′)/2,       w=(u+u′)/2.

At launch v=exp(iz)cos(δ sin z). Flipping
δ changes u into −u′, by half-cell rotation
and a constant phase. The same holds at all
times by uniqueness. Thus v stays exactly
the same under a sign flip, while w changes
sign. This measurement keeps every odd
harmonic of a cell and removes every even one,
including the mean. Subtracting the two
equations and dividing by two gives

    v_tt = v_xx − v_t/2 + v
           − |v|²v − 2|w|²v − w² conjugate(v).

Every effect of w on this equation contains
at least two factors of w. The paired field
therefore has no first-order sensitivity to
this ripple on any **fixed finite** time
interval as δ tends to zero.

To see the size bound directly, remove damping
by multiplying the fields by exp(t/4). In
[the characteristic formula](../456-ripple/PLAN.md)
the transformed force is a cubic polynomial
with bounded coefficients. On a fixed interval
the pure solution is bounded. Consider the region
where a perturbed field differs from it by
at most one. The force there has a common
Lipschitz constant L. An initial field and
velocity change of size O(|δ|) gives an error
bounded in spatial maximum by

    D(t) ≤ C|δ| + L ∫₀ᵗ(t−s)D(s) ds.

Iterating gives C|δ|cosh(√L t), excluding a
first exit for small enough |δ|. Hence w is
O(|δ|) throughout. The same estimate on the
v equation starts with O(δ²) changes in field
and velocity and now has O(δ²) extra forcing.
Thus v and its brightness differ from the
pure case by O(δ²). The constants can grow
with the time window. This estimate alone gives
no count guarantee at the tested amplitudes.

## Verification and limits

Both [direct time stepping](tests.csv) and
[independent propagation of Fourier waves
with force updates](controls.csv) used three
meshes. Across both routes the largest change
of sampled brightness after doubling spatial
resolution was below 1.58 × 10⁻⁹. Doubling
time resolution gave changes below 2.54 × 10⁻⁸.
All [forecasts](PLAN.md#predictions-before-the-new-calculations)
passed, including the probe positions, sign
symmetry and growth of the mean.

These comparisons cannot bound all omitted
frequencies or exclude an extremum both routes
missed. The test concerns this family of
launches with precise phase measurements.
Disturbances with a different number of periods
can break the half-cell symmetry.

Run with Python and NumPy in this directory.

    python3 -B subtract.py
    python3 -B check.py --details

The driver generates both tables by invoking
the second solver after the first. The checker
repeats the second calculation, verifies its
table and compares both routes without writing.
Omit `--details` for a short report.
