# 492 · A five-turn wave that looks like four

**A tiny ripple can make the counter stop
early.** At five turns we changed the launch
angle by at most three millionths of a radian.
Both simulations saw eight high peaks followed
by a low one. Halving eight gives **four**.
The evenly wound launch had nine high peaks,
which gives five after rounding up.

This is a numerical result for the nonlinear
wave. [493](../493-witness/) takes this case
from the search for a separate check of every
peak and the omitted Fourier modes.

## What changed?

The camera is at angle zero. The starting angle
at position θ is 5θ+0.000003 sin(5θ). As in
[489](../489-order/#one-fixed-brightness-level),
skip the launch. Count local maxima above the
brightness mark exp(−5π/2) ≈ .0003882 until
the first one at or below it. Halve the tally
and round up.

| Starting shape | Peak 8 | Peak 9 | First low peak |
| --- | ---: | ---: | ---: |
| Evenly wound | Above mark | .00050685 | 10 |
| With ripple | .00149562 | .00010859 | 9 |

Peak nine in the second case arrives at about
time 15.69561. The two numerical methods agree
on the displayed digits. The pure-launch proof
of 489 and the [large-count ripple proof](../490-ripples/)
both leave this case open.

Why might such a small change matter? The
[starting ripple](PLAN.md#where-a-small-perturbation-might-matter)
adds a small spatial average to the field.
The equation allows that average to grow as
the main wave fades. Its magnitude starts
at .0000015 and reaches .000645 at time 12
and .01460 at time 16. The camera measures
the squared length of a sum. A growing part
can reinforce one return and weaken the next.

## How often did the numerical test fail?

We tried 17 launches at each of six counts,
observing 12 sites per launch. We used the
[same comparison rules](PLAN.md#tables-and-numerical-safeguards)
throughout. For a ripple with n periods, the
12 sites span one repeating cell.

| Result | Traces |
| --- | ---: |
| Correct count | 416 |
| Wrong count after a stop | 144 |
| No low peak seen through time 19 | 660 |
| Too close or insufficient agreement | 4 |

All 72 evenly wound traces gave the right
answer. With n periods and amplitude 10⁻⁷,
all 144 gave the right answer. At 10⁻⁴,
140 had no stop and four gave wrong answers.
Across all n-period amplitudes, 44 traces
at the two symmetry sites gave an early answer
below the true count.

Among the 1,220 resolved traces, 136 had a
visibly positive first minimum and 264 had
consecutive high peaks without dipping to the
mark between them. The rule counted local
maxima throughout. It had no need to detect
exact zeros. Cases without a stop might
still stop later.

These counts describe the chosen grid. Changing
the ripple sign reproduces a shift of the sites.
Many observations therefore repeat the same
information. We cannot infer failure rates for
random launches from this table.

## Numerical limits and replay

[Route A](tests.csv) integrated the damped
wave directly. [Route B](controls.csv) removed
the damping factor, alternating exact propagation
of the unforced Fourier waves with force updates.
Both used double precision. Each ran three meshes.

| Largest brightness change | Double the spatial grid | Then double the time resolution |
| --- | ---: | ---: |
| A | 2.182 × 10⁻¹⁰ | 2.528 × 10⁻⁸ |
| B | 3.695 × 10⁻¹¹ | 1.099 × 10⁻⁹ |

Every [forecast](PLAN.md#predictions-before-running)
passed, including the sign and growth checks.
The small differences do not exclude a feature
that every mesh missed.

Use Python and NumPy in this directory.

    python3 -B break.py
    python3 -B check.py --details

The first command writes both tables, calling
the independent second method for the controls.
The second recomputes that method, compares
both tables and prints a breakdown without
rewriting the files.
