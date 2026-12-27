# 495 · Fibonacci from peaks on opposite sides

**Two cameras can recognize a Fibonacci count
even when their clocks disagree and they pick
different returns.** Each camera keeps two peak
heights. The spacing tells us enough to match
the two observations.

This works from ten million turns upward for
the [smooth launch errors of 457](../457-nodes/)
when the ripple reverses sign halfway around
the ring. We can ignore a constant phase.
A mixture of one, three and five cycles qualifies
if it meets the derivative bounds.

## A case where the cameras disagree

Start with **14,930,352 turns** and add .6 sin θ
to the starting angle. This count is Fibonacci.
In one [test](tests.csv) the camera at zero
selects return 5,702,887 as the last peak above
the mark. The camera on the opposite side
selects return 5,702,886. Averaging the readings
without allowing for that difference would
lose the Fibonacci label.

The ripple moves the peak earlier at one site
and later at the other. From each pair of heights
we estimate how far the mark lies between two
returns, in units of one return. The two ripple
shifts together can account for **less than
half a return**. So if the fractions differ by
nearly one, the cameras have selected different
returns. Correct that whole step and average.
The opposite ripple shifts cancel.

## How to read the heights

Place two cameras half a lap apart. As in
[488](../488-marker/), supply the mark

    F = exp(−πRα/2),    R=5/2,    α=(3−√5)/2.

This puts the golden angle into the detector.
Observe brightness continuously at each site.
Wait for .05, then .15 and back to .05. Take
the maximum between .15 and the next .05.
Repeat from the wait for .15. At the first
peak l below F, keep l and the previous peak h.

1. For each height b put w=b/F−1 and v(b)=w−w²/2.
   The quadratic term compensates for exponential
   fading near the mark.
2. At each site get the spacing d=v(h)−v(l)
   and the fraction f=v(h)/d−d/2. Subtracting
   d/2 corrects for a common shift of the peaks.
3. Take the nearest integer p to f₁−f₂.
   Let D be the distance from (f₁+f₂−p)/2 to
   the nearest integer.
4. Answer Fibonacci if the score
   **8D/(d₁+d₂) is below one**.

The example above scored about .563. Doubling
the count gave about 1.929, outside the cutoff.
Both examples use the middle synthetic report
in the [plan](PLAN.md#checks-before-scoring).

## What the rule costs

We watch about .382n returns at **each** camera
for n starting turns. No tally or timestamps are
required. Each camera needs calibrated raw
brightness and continuous error at most .1/n².
At ten million turns the absolute allowance is
10⁻¹⁵. The calculation assumes exact arithmetic.

The [proof](PLAN.md) bounds the error of the
estimated fractions for all permitted profiles.
The programs check those estimates on synthetic
heights within the allowed error of the full
nonlinear wave. They skip the millions of
preceding swings.

| Rule | Errors in 180 tests |
| --- | ---: |
| Both corrections | 0 |
| Skip the common height correction | 90 |
| Skip the whole return adjustment | 48 |

The two sites selected different returns in
144 cases. The whole rule accepted all 60
Fibonacci inputs and rejected every double and
triple in the menu.

## When both cameras shift the same way

An even harmonic can fool this detector. In the
[controls](controls.csv), a ripple .24 sin(2θ)
made every tested count fail the cutoff. Tuning
the same harmonic separately to each count made
every count pass. For example, with 29,860,704
turns the tuned amplitude is about −2.79 × 10⁻⁷
radians. Both cameras then put the same return
at the golden time. Opposite sites alone give
no cancellation of this ripple.

The two independent programs agreed on every
row. All forecasts passed, including 12 wrong
labels in the 24 controls outside the symmetry
assumption. Use standard Python in this directory.

    python3 -B opposite.py
    python3 -B check.py --details

The first command writes the tables. The second
checks them by solving for the centers again
with interval bisection.

## A frequency limit on the starting ripple

The following is a deduction from the proof.
The tables above use only two sites.
Suppose the **angle error ψ** is a sum of
a constant and sine and cosine terms of orders
1 through L. The frequency limit applies to
ψ itself. The original four derivative bounds
on exp(iψ) still apply.

**L+1 equally spaced cameras suffice.** Keep
the same count and accuracy requirements. At
each site i compute dᵢ and fᵢ as before. Take
camera 1 as a reference and set

    pᵢ = nearest integer to f₁−fᵢ,    p₁=0.

Take the mean of fᵢ+pᵢ. Answer Fibonacci when
its distance to the nearest integer is strictly
less than the mean of dᵢ divided by four.
We still keep just two heights per site.

To see why, put k=n/R and T=πRα. At site xᵢ
let Δᵢ=[ψ(xᵢ+T)−ψ(xᵢ−T)]/2 and jᵢ be the
selected high return. [Estimate (4)](PLAN.md#from-heights-to-a-fraction-of-one-return)
at each site gives

    |fᵢ−(nα−jᵢ+Δᵢ/π)| < .35/(πk).

Since |Δ₁−Δᵢ|≤1.5 and 1.5+.7/k<π/2, we have
pᵢ=jᵢ−j₁. The constant term drops out of
each Δᵢ. Every other term averages to zero,
because its order is below the number of sites.
Thus the corrected mean estimates nα−j₁ with
the same error bound. The scaled cutoff remains
between 1.23 and 1.24. This proves the claim.

### Why fewer sites can fool this average

Fix any number M of equally spaced sites from
one through L. Set angular zero at the first
site. Choose n=2Fᵣ, twice a Fibonacci number,
and m=2Fᵣ₋₂. For sufficiently large r, n lies
strictly between Fᵣ₊₁ and Fᵣ₊₂, and nα−m
tends to zero. Take

    ψ(θ) = −π(nα−m) sin(Mθ) / sin(Mπα).

Here θ=x/R. The denominator is nonzero since
α is irrational. For each fixed M the amplitude
tends to zero. The count needed to meet all
derivative bounds can depend on M.

All sites now see the same shift Δᵢ=−π(nα−m).
Each target fraction becomes the integer m−jᵢ.
The corrected average passes the Fibonacci
test by (4), even with exact reports. Thus L+1
is the smallest uniform grid size for **this
averaging rule** over the full class. Other
rules or different site placements remain open.
