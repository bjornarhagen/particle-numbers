# 491 · How accurately must the brightness marker be set?

**At one million turns the critical calibration error
is about four parts per million of the marker.** The
exact sign matters. If the detector needs a little
too much physical light to show the mark, the count
can come out one low.

We use the [evenly wound launch](../489-order/)
and exact continuous observation. The detector and
clock may each have an unknown increasing scale.
The displayed marker is fixed at X=exp(−5π/2),
about .0003882. The physical brightness needed to
display it may be off by a fraction c/n of X.

## The tolerance

Count postlaunch peaks strictly above the mark
until the first at or below it. Divide by two
and round up. Put A=5π/4, about 3.927.

* From five turns upward, |c|≤.5 always works.
* For every fixed limit below A on |c|, the rule
  works for all sufficiently large counts.
* At **+A** the rule fails from n=256 upward.
  At **−A** it still works there.

The [proof](PLAN.md#the-sign-at-the-boundary)
explains the asymmetry. Measure both available
margins as multiples of X/n. Their leading value
is A, but the smaller is reduced by about 4.306/n
and the larger gains that much. The proof bounds
the remaining error in each by 376/n².

For n≥256, an absolute calibration error at most
X(A−6/n)/n is sufficient. At one million turns
this is about 1.52×10⁻⁹ in raw brightness.
These are requirements on the instrument. The
reader can apply the rule without knowing n.

## Can another reader beat the boundary?

Under **two-sided** uncertainty up to AX/n,
even seeing the entire trace cannot always help.
For example, at 610 turns move the physical marker
slightly down. At 611 move it up. The [two cases](controls.csv)
can each have exactly 1,220 postlaunch peaks above
the displayed mark. The remaining peaks are all
below it. Matching corresponding peaks, zeros and
the marker then lets the two possible calibrations
give **exactly the same record**.

This uses different possible clocks and responses.
It gives a limit on every reader in that model.
The +A failure by itself concerns the counting rule.

## Where the error enters

A misplaced reference differs from continuous
noise. A bound on already identified peak heights
can share the calibration budget. Continuous raw
noise can hide the zero crossings used to tell
peaks apart. When noise enters **after** the
unknown response, any fixed positive output
tolerance can hide a turn even with an exact mark. The [construction](PLAN.md#which-errors-are-being-compared)
uses one common detector to bring corresponding
readings close together across the entire trace.

## Checks and the failed first pass

The first run missed nine forecasts. Both programs
used n[A+n(W₁−1)] for the column `right`. This
reversed the sign of the [planned quantity](PLAN.md#checks-before-scoring)
n[n(1−W₁)−A]. Independent ways of computing the
peak estimates shared this transcription error.
Their agreement alone would have missed it.
The positive forecast interval caught it.

Both programs were corrected and rerun under the
original plan. Only those nine entries changed.
The floor is taken again after changing sign.

| Count | Original right | Corrected right |
| ---: | ---: | ---: |
| 256 | −4.212633669105 | 4.212633669104 |
| 377 | −4.242582590714 | 4.242582590713 |
| 610 | −4.266844143530 | 4.266844143529 |
| 1,000 | −4.282181292500 | 4.282181292499 |
| 5,000 | −4.301402470040 | 4.301402470039 |
| 100,003 | −4.305972446197 | 4.305972446196 |
| 1,000,000 | −4.306188958373 | 4.306188958372 |
| 1,346,269 | −4.306195146233 | 4.306195146232 |
| 1,000,000,000,000 | −4.306213016323 | 4.306213016322 |

All nine [tolerance cases](tests.csv) and 18
ambiguity checks then matched the forecasts.
The two reader decisions use the other margin
and were unchanged. At c=A−4.32/n the lower bound
on `left` at 610 is 4.320108136581. That is just
enough to predict the incorrect answer 609.
At 1,000 the bound leaves the decision open,
as predicted. The tables use analytic estimates
of the nonlinear wave and include their uncertainty.

    python run.py 491
    python -B experiments/491-tolerance/check.py --details
