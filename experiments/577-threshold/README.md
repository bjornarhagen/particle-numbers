# 577 · Two fixed readings transfer to fresh launches

**Both rules from 570 got 52/52 new
launches right at the intended time
and scale.** Cutting the accumulation
one unit short reduced the score to
26/52. Reading a single point a quarter
of a unit early or late gave 26/52 too.
Both methods are sensitive to calibration.

## What was fixed?

In [570](../570-corridor/) a moving
carrier v met the original input u
and a distant receiver C through two
separate coupling regions. A ratio
designed to cancel the detector strength
performed poorly. The data then suggested
two simpler rules. We [froze them](PLAN.md)
before the new launches and kept the
same three-field equations and masks.

Let I=(1−|C|²)/b² where b is the initial
amplitude of v. Each rule returns matching
input signs under one condition.

* **Total.** Accumulate I² on [−30,−14]
  from time 0 to 36. Return matching
  for a total of at least 5.
* **Point.** Read I at −22 and time
  33. Return matching for at most .6.

Use 36 main launches with new shifts,
strengths and amplitudes and 16 more
with smaller or larger phase pulses.
We fixed the first sign positive.
Reversing both signs would just conjugate
u and repeat the same receiver records.

## Changing the time

The [table](tests.csv) gives five readings
of each launch. These share the same wave.
Each row below changes the end of the
integration window by four times the
change in the single reading time. This
comparison is specific to those choices.

| End of window | Total, main | Total, challenge | Point time | Point, main | Point, challenge |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 35 | 18/36 | 8/16 | 32.75 | 18/36 | 8/16 |
| 35.5 | 28/36 | 12/16 | 32.875 | 28/36 | 10/16 |
| 36 | 36/36 | 16/16 | 33 | 36/36 | 16/16 |
| 36.5 | 36/36 | 16/16 | 33.125 | 24/36 | 12/16 |
| 37 | 36/36 | 16/16 | 33.25 | 18/36 | 8/16 |

At 35 **every** total was below 5.
The total cannot decrease as the window
grows because each contribution is
nonnegative. Once a matching pair passes
the threshold it stays above. An
opposite pair could cross too. No such
crossing occurred through 37 on these
ideal trials.

The point can cross its boundary much
earlier. With b=1/24, shift +.75 and
the weaker amplitudes .61 and .63,
opposite signs gave I=.60007634 at 33.
The margin in the raw intensity was
only .00007634/576, about 1.33·10⁻⁷.

## Gain, offset and window costs

The [controls](controls.csv) use a gain
G on the raw deficit 1−|C|² and a
constant residual offset e. The resulting
input to the rules is GI+c with c=e/b².
We use all combinations of G=.95,1,1.05
and e=−10⁻⁵,0,10⁻⁵. At the intended
times the results were

| Inputs | Total | Point |
| --- | ---: | ---: |
| Main, all nine sensor settings | 278/324 | 273/324 |
| Challenge, all nine sensor settings | 120/144 | 115/144 |

These counts describe a finite grid.
There is no probability model for the
errors. For the total the effect is
especially simple. Let S₂ and S₁ be
the weighted sums of I² and I and V
the sum of weights. The perturbed total
is

    G² S₂ + 2Gc S₁ + c² V.

Even a region with I=0 contributes a
positive squared offset. For b=1/64,
e=10⁻⁵ gives c=.04096. At time 36 the
last term alone adds about .974 to a
quantity being compared with 5. The
point rule uses just one sample but
has the same offset amplification before
squaring. Both rules need a strength
reference. Using the wrong b also changes
the effective gain.

### Does the numerical integration matter?

Keep the same simulated fields and
compare the planned time spacing 1/4
with 1/8 in the trapezoid sum. The
largest change without sensor errors
was .005062 to six decimals. No decision
changed among the 260 ideal readings.

With gain errors a decision can change.
Take b=1/40, shift −.75, amplitudes
.67 and .74, matching signs and the
nominal timing. At G=.95 and e=0,
multiply each total by .95².

| Time spacing | Original total | With gain error | Answer |
| ---: | ---: | ---: | --- |
| 1/4 | 5.53940589 | 4.999314 | Opposite |
| 1/8 | 5.54350114 | 5.003010 | Matching |

The error-grid counts above use the
specified 1/4 spacing. Agreement on
that discrete sensor does not guarantee
the same answer for continuous integration.

## Checks

The [Fourier driver](threshold.py)
integrates the perturbed traces directly.
The [finite-difference checker](check.py)
computes S₁, S₂ and V and uses the
quadratic formula above. Both use
[570's propagators](../570-corridor/)
at two resolutions. Every discrete
decision agreed. The largest change
on refinement was below 3.75·10⁻⁷ on
the [planned scale](PLAN.md#tables).
The largest discrepancy against saved
measurements was below 2.5·10⁻⁸.
On the finer grids the relative energy
drift was below 1.15·10⁻⁹ and edge
error below 1.8·10⁻¹².

    python run.py 577
    python -B experiments/577-threshold/check.py --details
