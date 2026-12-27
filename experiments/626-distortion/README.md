# 626 · A measurement error that compensates for motion

**The marker does not rotate at
a constant apparent rate.** Its
phase shifts by a predictable
amount at each clock peak. A small
positive error at peak 7 can partly
cancel that shift. The same error
at another peak can make things
worse.

We derived the first correction
from the equations. Applying it
both before calibration and before
reading each later angle gave zero
misses across 15,120 decisions with
eight calibration peaks. Other
choices of calibration peak failed.
This is a finite numerical result.
The reader needs known launch
amplitude, an origin, accurate
peak detection and accurate angles.

## The initial puzzle

In [622](../622-calibration/) an
angle bias of +.0001 radian at
calibration peaks 1 through 7
caused hundreds of errors. During
the independent audit the lead
agent used peak 7 **alone** with
known origin. Then the same bias
helped instead. We repeated this
on [600's stored tests](../600-beats/tests.csv).
Use A=.0001, k=.25+dk7·10⁻⁷,
and read peaks 8 through 511.

| dk7 | Misses with peak 7 | With bias |
|---:|---:|---:|
| −10 | 247 | 0 |
| −1 | 158 | 0 |
| 0 | 140 | 0 |
| 1 | 123 | 0 |
| 10 | 127 | 0 |

This comparison motivated the
[plan](PLAN.md). It was exploratory.

## Predicting the shift

Use the full uniform triangle of
[600](../600-beats/), with two
fields 1+A(X+Y) and one 1+A(X−2Y).
Launch X=Y=1 at rest. Put

    α²=2(1−2k),   β²=2(1+k).

Expanding the force gives

    X″+α²X=A[−3(1−2k)X²−6Y²]+O(A²),
    Y″+β²Y=A[−6XY+3(1+k)Y²]+O(A²).

At A=0 we have X=cos(αt), Y=cos(βt).
For any fixed number of peaks the
polynomial dynamics vary smoothly
with A and all the linear maxima
are simple. Hence the implicit
function theorem gives smooth peak
times nearby. No new extrema can
appear for sufficiently small A
on that fixed interval, by uniform
convergence of both velocity and
acceleration and separation from
zero outside the simple crossings.

Take nominal k=.25, α=1, β=√(5/2).
Write the first variations of X,Y
as x,y, with zero initial data.
For a forcing term F cos(qt) on
an oscillator of frequency r, its
contribution is

    F [cos(qt)−cos(rt)]/(r²−q²).

Here no denominator vanishes.
Substituting the unperturbed
motions gives the following terms.

| Variation | Frequencies q | Amplitudes F in the same order |
|---|---|---|
| x | 0, 2, 2β | −15/4, −3/4, −3 |
| y | 0, 2β, β+1, β−1 | 15/8, 15/8, −3, −3 |

Put t₀=2πn and θ=βt₀. For the
true peak tₙ we have

    tₙ=t₀+A x′(t₀)+O(A²),
    x′(t₀)=−(2β/3) sin(2θ).

The angle of Y−iY′/β changes both
because the marker moves differently
and because we read it at a different
time. Its first derivative in A is

    D(θ)=Im[(y−iy′/β) exp(−iθ)] + β x′

evaluated at t₀. In the first term
the two mixed frequencies contribute
(2/3)sin(2θ). Indeed their combined
coefficient of sin θ cos θ is

    [3/(2β+1)+3/(2β−1)]/β=4/3.

The constant and double-frequency
forces together contribute
−sin θ (1+cos²θ/2). The time shift
contributes −(5/3)sin(2θ). Thus

    D(θ)=−sin(2θ)−(9/8)sin θ−(1/8)sin(3θ),
    arg(Y−iY′/β) at tₙ = θ+A D(θ)+O(A²)

on the branch through θ. Missing
the peak-time term would even give
the wrong sign on the second harmonic.
The remainder here is for **fixed n**.
It may accumulate over many peaks.

At n=7 the predicted coefficient
is −1.3398062. At A=.0001 the
marker is therefore about .000134
radian behind because of this
first-order effect. A fit through
the origin using only this peak
divides its residual by seven.
The resulting bias in a prediction
at label 511 is about −.00978 rad.
Adding .0001 at peak 7 reduces that
part to about −.00248 rad. This
explains the direction and scale
of the effect. Whether a particular
label crosses a boundary also
depends on the positions of all
other labels and higher orders.

In contrast, the anchored fit over
all eight readings gets its leading
bias from

    A Σ i D(2πiβ) / Σ i² ≈ −.0186043 A

where i runs from zero to seven.
At A=.0001 this is about −.00000186
radian per cycle. The common
artificial bias adds .00002 to
this slope, over ten times as
large and in the other direction.
Thus compensation for one choice
of calibration can become a serious
error for another.

## Correcting the reader

Use the map F(u)=u+A D(u). Its
derivative lies between 1−3.5|A|
and 1+3.5|A|. Thus throughout these
tests it is invertible and respects
addition of a full turn. Applying
its inverse recovers θ to O(A²)
at nominal coupling for fixed n.
Use the same map even at detuned
couplings. This last choice is a
test of transfer.

After any correction, use the fit
of 622 on indices zero through
seven. For a single anchor l
instead use the wrapped angle
residual there divided by l.
In every case search all 512 labels,
scoring independent readings at
peaks 8 through 511. No test index
is supplied. The slope is learned
from the initial angles alone.
Applying the correction requires
a known A and a scalar inversion
for each corrected measurement.

The [150 tests](tests.csv) use five
amplitudes and six couplings per
fit. The counts below are errors
among 15,120 readings per row and
column. Bias adds .0001 radian to
each nonzero-index calibration
reading. Train corrects only those
inputs. Both corrects calibration
and later readings. Reverse applies
both corrections with the wrong sign.

| Anchor | Raw | Bias | Train | Both | Reverse |
|---|---:|---:|---:|---:|---:|
| 1 | 8621 | 12839 | 2961 | 2929 | 11413 |
| 2 | 13071 | 12777 | 1581 | 1092 | 14231 |
| 4 | 5862 | 6564 | 1846 | 1863 | 7624 |
| 7 | 9012 | 8528 | 1675 | 1451 | 11056 |
| 0–7 | 3442 | 4163 | 1205 | **0** | 5442 |

The improvement at a6≤300 and
the predicted failures at larger
sizes both occurred across the
single-anchor tests. A correction
can also spoil a reading. At
a6=3000 and dk7=10 with anchor 1,
the raw reader missed 438 while
the fully corrected reader missed
467. For anchor 7 at a6=100 the
artificial bias still missed 50
at dk7=2 and 56 at dk7=4, outside
the five exploratory settings.

The zero in the last row surprised
us. The [plan](PLAN.md) predicted
a corrected failure at high amplitude
somewhere, and the eight-peak reader
escaped every one on this grid.
These 15,120 decisions share just
30 underlying trajectories. They
are deterministic checks with no
added noise in that column. See
[630](../630-return/) for how close
an exact ambiguity can lie.

## Checking the first variation

For [the paired controls](controls.csv)
we reverse A while keeping the same
normalized X,Y launch. Define r±
as the signed angle residual at
each peak for the two signs of A.
Use the normalized marker Y−iY′/β
in both cases. Taylor expansion
at fixed n gives

    (r+−r−)/(2|A|) = D(θ)+O(A²),
    (r++r−)/(2A²) = second coefficient + O(A²).

Across peaks 1 through 32 the
largest first-variation discrepancy
was .000108 at |A|=.0003 and .00120
at |A|=.001. The smaller test met
the predicted .001 tolerance.
The estimated second coefficients
at the two sizes differed by less
than .0134. At peak 7 they were
about 59.57 and at peak 32 about
247.7. The even residual matters,
especially when D is small.

## Verification

Run `python3 distortion.py` then
`python3 check.py --details` with
standard Python and the adjacent
600 and 622 folders. The controls
store the prediction and two
estimates in 10⁻⁸ units. Both
codes enforce relative energy
drift below 10⁻⁷. The [driver](distortion.py)
uses time Taylor steps and iterates
u=φ−A D(u), a contraction here.
The [checker](check.py) integrates
modal coordinates by extrapolation,
evaluates the unsimplified forced
oscillators, inverts by bisection
and scans every candidate label.
All counts agreed. Its maximum
relative drift was below 2 × 10⁻¹²
and the two sets of control values
agreed within 2.7 × 10⁻⁶. The
asymptotic formula is analytic.
The results at finite A are
numerical evidence.
