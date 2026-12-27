# 405 · Does the faster motion leave one turn?

**Yes. One of two turns survives forever.**
At damping 1/2, this settles the example
left open in [392](../392-crossover/).
Both dips can deepen at first. One reverses
and fills in. The other passes through
zero exactly once.

The proof follows the limiting wave from
[402](../402-branch/) and transfers the
result to sufficiently small launches.
It also predicts the wait for the crossing.
A factor of two reduction in the alternating
amplitude eventually adds about **1.486
time units** to that wait.

## One change of exponent, three outcomes

Use two copies of the [8π dip](../355-dip/)
on a ring of length 16π. Add a shared
growing motion of size ε and an alternating
one of size ε^(1+j/2²⁴), with their
velocities. The alternating motion
increases the first shortest arrow and
decreases the second. Take ε positive
and sufficiently small.

| j | Shared push | What happens | Permanent turns |
| ---: | --- | --- | ---: |
| 6 | Inward | Both dips deepen. The first reverses. The second crosses zero. | 1 |
| 6 | Outward | Both dips fill. The second reverses and crosses zero. | 1 |
| 7 | Inward | Both turns are lost. | 0 |
| 7 | Outward | No zero occurs. | 2 |

The first two rows follow from this study
and the reversal result of 392. The last
two are the [earlier result](../392-crossover/README.md#two-launches-just-across-the-threshold).
The exponent separating these regimes is
Λ/λ, the ratio of alternating to shared
growth rates. It lies just above
1.00000036888. We have no numerical
threshold on ε.

## When will the arrow vanish?

Use the [two growing coefficients](../392-crossover/PLAN.md#data-and-predictions)
b for alternating motion and c for shared
motion. Assume the state change in H¹×L²
is at most a fixed multiple of |b|+|c|.
Let |b| shrink to zero with
|c|/|b|^(λ/Λ) tending to zero. Then every
zero occurs at

    log(1/(16 |b|))/Λ + t₀ + o(1),
    2.343500624715 < t₀ < 2.343500624721.

The position tends to 0 for negative b
and to 8π for positive b. The error tends
to zero for the first and last zero times
alike. Halving |b| at each step therefore
adds a delay tending to log(2)/Λ, with
[Λ about .4664543023](../402-branch/).
We leave the timing and outcome open
for motions whose two terms remain
comparable at departure.

**Counting individual zeros needs an
additional test.** For a C¹ field and
continuous velocity it suffices that the
maximum initial slope and velocity stay
bounded as the launch shrinks. The [full
test](PLAN.md#which-small-launches)
allows some growth too. Under it, the
crossing is unique and transverse. For
the pure motions in the table reflection
then pins it to the exact center in both
j=6 rows. Under the energy norm assumption
alone we get the location up to o(1) and
the permanent count, leaving the number
of crossings open.

## Follow the whole wave

In [402](../402-branch/) time zero is when
the leading alternating amplitude reaches
1/16 in the limit. Both turns survive up
to that cut, however far back we look.
From the cut to time 20 we verified all
160 polynomial steps against the equation,
including the error already present at
the cut.

* The [space and time cover](boxes.csv)
  needed 2,258 rectangles on half the
  ring. Reflection covers the rest. Only
  51 rectangles were left where the
  lengths alone could allow a zero.
* Throughout [one box around them](errors.csv)
  the real part decreases with time at a
  rate above .0983. The imaginary part
  increases with position at a rate above
  .6994. The other two derivatives are
  small enough to keep the determinant
  below −.0687, even on averaging over
  any segment. This allows at most one
  zero. Reflection places it at x=0.
  The time enclosure has width below
  5.424 · 10⁻¹² before rounding for display.
* At the [final cut](endpoint.csv)
  multiplying by −exp(−ix/8) leaves real
  part above .2275 everywhere. This gives
  winding +1, forcing the crossing. The
  energy is below .71623. Reaching another
  zero would cost more than .939.

For small launches the [transfer argument](PLAN.md#return-from-the-limit-to-launches)
covers the long wait before the crossing
window, convergence throughout that window
and energy protection afterward. It uses
the peak assumption only to distinguish
individual crossings.

## Reproduce

1. Run `python -B experiments/402-branch/check.py --details`
   to audit the limiting state at the cut.
2. Run `python run.py 405` to generate the
   four tables from those [starting coefficients](../402-branch/handoff.csv).
3. Run `python -B experiments/405-slip/check.py --details`
   to verify the [steps](steps.csv), joins,
   derivatives, residuals of the equation,
   endpoint traces and all rectangles.

The [driver](slip.py) and [checker](check.py)
reuse the arithmetic of 395 and 399 with
the new starting data. Without `--details`
the 405 checker assumes the saved residuals,
traces, derivative data and center estimates.
The full audit takes minutes on one CPU.
All forecasts passed both calculations.
