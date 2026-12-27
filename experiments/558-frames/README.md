# 558 · Can the camera run on discrete frames?

**Yes, for a pure carrier and a calibrated
clock within the [planned band](PLAN.md).**
A local interpolation on at most 23 frames
per peak supplies the [554 camera](../554-precision/)
with its four readings. Its two transmitted
heights suffice as before. All four trials
worked. Every raw sample maximum in those
trials missed the accuracy target.

There is a catch. A clock this precise
also gives the camera a much simpler way
to recover the pure winding. Keeping a
total gate count and just one parity
measurement suffices. We give that
post-test comparison below.

## Conditions and limits

Assume R=5/2, k=n/R, ε=n^(−3/2),
10⁷≤n≤N≤48·10⁶ and n≥.8N. Observe the
pure wave from launch. With M=16N
and Δ=πR/M, the nominal physical frame
times are (l+φ)Δ, l=0,1,… with a fixed
unknown 0≤φ<1. Allow timing errors
≤.01ε/k per frame, keeping their order
and starting at or after launch. Allow
brightness errors ≤.10ε. Round each
frame with 56 fractional bits, ties up.

The band and clock are extra information
compared with [543](../543-causal/). The
smaller sensor allowance pays in part for
interpolation. At n=N=48 million this asks
for an absolute clock error after the
unknown shift of about 1.6·10⁻²¹ model
time units or less, around 1.5·10⁻¹³ of a
frame. Uncontrolled cumulative clock drift
falls outside the guarantee. We assume
a point measurement, no optical blur,
adequate range for signed readings and
correct integer operations and counters.
Physical feasibility remains open.

## How to certify a discrete peak

For A=exp(−t/2), z=kt and
c=−7/4+17t/32+3A/4 put

    W(t)=A[cos²z+(c/k)sin(2z)].

The brightness of the existing wave
differs from W by less than 4/k²<.008ε
through 4.5. Expand [510, equation (5)](../510-quarter/PLAN.md#extend-the-height-estimate-through-time-four)
with [534's extended bound](../534-timing/README.md#peak-heights-through-time-45).
After multiplication by k² the omitted
terms cost at most 1.3125+1+.25+.25
plus 446000/k, using |c|≤1.

Differentiate W using the oscillatory
exponentials with exponents −.5+2ik and
−1+2ik and the linear coefficient
−7/4+17t/32. For orders d=1 through
22, with U=2.000001k, this gives

    |W⁽ᵈ⁾| ≤ .5·.5ᵈ + [.5+(1.75+.75+22/k)/k] Uᵈ.

In particular the first and second
derivatives cost at most 1.01k and 3k²,
and the 22nd at most U²². Each frame is
within .119ε of W at its nominal time.
The costs in units of ε are .008 for
model error, .0101 for jitter, .10
for sensing and below .000003 for
frame rounding.

### Counting the returns

Use the .04 low gate armed at .10.
The nominal phase step γ=kΔ lies between
π/20 and π/16. A frame within one step
of a phase center clears .10. One within
a step of a trough falls below .04. In
fact at these times the lower and upper
bounds respectively are

    .105[1−(π/16)²]−2/k > .10,
    (π/16)²+2/k < .04.

Here every frame differs by less than
2/k from nominal A cos²z. On a descending
half the reference falls monotonically.
On a rising half the damping changes by
a factor below 1.001 while cos²z rises.
So there can be no extra low-to-high
crossing on descent or high-to-low
crossing on ascent. This proves one low
entry per completed period, starting with
a bright launch. The entry precedes the
trough or occurs at it.

Choose the first low entry at or after
frame ceil((500+a)M/1000), −7≤a≤1.
Use the following peak as local peak
zero. Its true index H lies between
.493n and .501n+3. Its center lies
between T−.056 and T+.009 for T=πR/2.
Thus this start is inside the 543 window,
also allowing the peak errors proved
below. Earlier peaks also satisfy the
upper x limit by the same damping bound.

Stop before frame ceil(.572M). This
keeps all measurements before time 4.5.
The two starting heights set the same
timer as 554. The first label j=0 has
m/n≤663300/10⁷. Label j=1 requires
√k>4098.5 and thus n>41,900,000, giving
m/n<1989900/41900000. Larger labels
are impossible here. In both cases
H+m+4<.572n, leaving time to finish
all stencils. The camera makes no use
of H to select a peak.

### Locating the peak

Take the largest frame between successive
low entries, first on a tie. On the full
swing centered at iπ, each reading is
within 3/k of Aᵢ cos²z, where Aᵢ is
center damping. This includes the change
of damping, at most π/(4k). The short
part before the preceding trough has
already crossed the low gate and stays
below .10. A frame within γ/2 of center
is available. A competitor at distance
at least 3γ/4 loses by at least

    Aᵢ sin(5γ/4) sin(γ/4) ≥ .105(1/40)² > 6/k

in the reference comparison. Thus the
best frame is within 3γ/4 of center.
The true maximum and that of W each lie
within γ/4 by the same comparison to
the exact center, with sin²(γ/4). The
two cells adjacent to the best frame
therefore contain both maxima.

Each cell uses 22 frames at offsets −10
through 11 from its left endpoint. The
union needs 23. The next return has at
least 16 steps per period. Thus all
frames are available by the low entry
following that next peak. When the
camera commits using the pilot at .99m
it may have seen two more low entries.
It still has thousands of returns before
either distant endpoint.

### Interpolation and arithmetic

On a cell 0≤u≤1 the central two
Lagrange basis functions equal 1−u
and u times a common factor

    P = ∏_{l=1}^{10} [1+u(1−u)/(l(l+1))] ≤ exp(.25).

In absolute value the basis function at
−l is at most the central one at 0 divided
by l. Divide the product formulas to get
u/(u+l) times a factorial ratio at most
one. Reflect about the midpoint for 1+l.
The total absolute weight is at most
exp(.25)(1+Σ_{l=1}^{10} 1/l)<5.1.

For exact samples of W the interpolation
remainder is at most U²²Δ²²(11!)²/22!,
below .001ε. Here (11!)² bounds the
product of distances to the nodes on
the unit cell. Search both cells on a
mesh of step 2⁻¹⁸. The curvature bound
gives a loss at the nearest mesh point
of at most 3(γ/2¹⁸)²/8<.071ε.
The mesh maximum therefore differs
from the true continuous peak by less
than

    (5.1·.119+.001+.071+.008) ε < .69ε.

Each result is an allowed continuous
peak reading for 554 before final
rounding. Such offsets can be held
constant through each bright part
and joined continuously near the
troughs. These bounds apply independent
of the frame error pattern. The estimator
does not use n or the phase origin.

Use a common denominator 21!·2⁵⁶·2³⁷⁸
for the values on the mesh. The driver
precomputes 22² small integer coefficients
and forms eight polynomials by 22²
integer products and sums each. A negative
upper bound on the second derivative
allows an adjacent-value binary search
in ≤19 steps per cell. Otherwise a full
scan costs 262145 evaluations per cell.
Horner evaluation uses 21 integer products
and sums. For a conservative size bound
a coefficient of a 21-factor product costs
at most 12²¹ before the binomial weight
≤2²¹. Summing 22 terms with codes below
2⁵⁷ in magnitude and inserting the mesh
powers still leaves Horner intermediates
below 2⁵⁵⁰. Round the final rational once
to 554's grid.

Only a local buffer, counters and 554's
integer registers are needed. For example
a 64-frame ring covers the best point
and stencil when read two low gates
after the opening one, since two full
periods cost at most 40 frames and the
separation of those gates is below
2.5 periods. The proof allows buffering
and offline computation. It gives no
real-time throughput guarantee for a
particular circuit.


## A simpler camera with this clock

This comparison was added after the
plan. Keep the total C of low entries
from launch through frame J−1 with
J=ceil(.572M). Let X=n(J−1+φ)/M
be the last nominal phase in periods.
Every full period has given one low.
Near the last frame the damping lies
between .105 and .107. If the fractional
part of X is below .27, the current
period has given no low. If it is above
.31 the current period has given one.
On the descending half use

    .105 sin²(.23π)−2/k > .04,
    .107 sin²(.19π)+2/k < .04.

Beyond the trough use the low entry
already proved. Since 0≤nφ/M≤1/16,

    −.31 < C−n(J−1)/M < .80.

The interval has width 1.11 and counts
two apart change the expression by more
than 1.14. To learn parity take the
sample at frame M/2. Its nominal phase
is nπ/2+φγ and damping is near .14.
A threshold of .07 separates even
(bright) from odd (dark). Thus a camera
with the clock and a tally can already
learn n. If it retains the gate count
at the trigger it knows H as well.
This uses absolute timing and history
with the pure-wave prior. It does not
solve the original two-height reader
problem when the reader lacks that
information.

## Measurements and controls

The [four streams](tests.csv) contain
768,768,000 frames in total. All reached
the predicted labels and recovered the
count and selected index. In every trial
the first of the two starts was selected.
The largest measured error before final
rounding, against center damping, rounded
up to .080878ε. All eight cells per trial
passed the concavity check.

| n | Low entries | H | j | Raw label |
| ---: | ---: | ---: | ---: | ---: |
| 10,000,003 | 5,720,002 | 4,930,003 | 0 | 0 |
| 10,101,024 | 5,777,786 | 5,050,513 | 0 | undefined |
| 11,876,543 | 6,793,383 | 5,950,149 | 0 | undefined |
| 42,631,246 | 24,385,073 | 21,230,362 | 1 | 0 |

In the [controls](controls.csv) all 16
raw maxima missed center damping by more
than 1.01ε. By [536](../536-visibility/README.md#from-peak-bounds-to-visibility)
the difference between true peak and
center damping is at most 26/n²<.01ε.
The raw heights thus miss even the larger
continuous sensor budget. Two starting
gaps had the wrong sign. Sampling once per
return exactly on the centers never
reached the low gate. Sampling at the
troughs never reached the high gate.
These last controls use the bounds on the
wave, without enumerating the samples.

The [driver](frames.py) synthesizes W with
the [planned shifts and noise](PLAN.md#test-stream).
Its error relative to the actual wave
including the added .08ε stays below
the .10ε allowance before rounding.
This uses the analytical wave expansion,
without numerical integration of the PDE.
It scans every nominal frame using chunks
of 2¹⁸, reducing phase by integer
remainders before floating evaluation.
It recomputes near-threshold values
(within 10⁻¹⁰), local samples and stencils
on demand with 105 decimal digits.

The [checker](check.py) derives gate and
trigger indices from the completed periods
and local searches. It uses a 315-bit
fixed grid for the series, complementary
angles, independent Newton differences,
Bernstein coefficients for concavity and
a derivative search. For example 4¹⁶²/162!
is below a grid step. Rounding through
these short series on arguments below
four costs far less than the 10⁻⁵⁰
frame-code guards even after scaling
by 2⁵⁶. The two implementations use 554's
separate decision and replay procedures.
The checker also recovers all four counts
from the simpler tally and parity test.

    python run.py 558
    python -B experiments/558-frames/check.py --details
