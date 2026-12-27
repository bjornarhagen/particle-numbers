# 512 · A range of markers works with one camera

**Choose any known time from 3.895 through
3.948**, including the quarter lap at about
3.927. Mark the brightness at exp(−T/2)
for that time T. A single camera retaining
two consecutive peak heights can still
recover every starting count n≥10⁷. Keep
[510's smooth ripples, launch, clock and
continuous error up to .1/n²](../510-quarter/).
This gives some freedom to choose the marker.
The reader needs the actual value chosen.

At the earlier endpoint the wave travels
about .248 of a lap. The camera watches
roughly .496n returns. It requires continuous
observation and very precise measurements.

## How to read the two heights

Follow [the plan](PLAN.md). For each retained
height b let w=b/F−1 and v(b)=w−w²/2, where
F is the known marker. From the high h and
low l compute

    d=v(h)−v(l),   r=π/(2d),   f=v(h)/d.

For each candidate N set d_N=r−N/R and reduce
πf−NT/R modulo π to p_N in [−π/2,π/2).
Use E(T) from the plan, R=5/2 and S=πR.
With λ=1.2772585 keep N≥10⁷ satisfying

    |d_N|≤.25+E(T),       |p_N|<.983,
    | p_N+λd_N| < .2(T+λ),
    |−p_N+λd_N| < .2(S−T+λ).

Only one integer passes. The signs matter.
Moving the marker away from a quarter lap
makes the two directions around the phase
circle unequal. On one route the phase
difference between neighbors shrinks, on
the other it grows. The spacing difference
remains fixed. We bound both routes.

## How the marker affects measurement error

Write K=4·10⁶≤k=n/R. The argument works
throughout 3≤T≤3.98 up to the final margins.
Use [510's refined estimate](../510-quarter/README.md#a-smaller-error-through-time-four)
for raw brightness peaks. The nearest integer
m to kT/π may be either choice in a tie.
Since |Δ(T)|≤S/8<.982 and |q|≤.25, the
centers for m−1 through m+1 lie within

    (3π/2+.982)/(k−.25) < 5.71/k

of T. The outer two centers lie on opposite
sides of T, each at least .58/k away because
(π/2−.982)/(k+.25)>.58/k. All required
swings end by T+7.4/k<4.

The gate argument of [510](../510-quarter/PLAN.md#selection-with-continuous-error)
uses exp(−t/2)>.135 and still holds. For
j through m+1 the scaled peak error around
κ(tⱼ), including additive sensor error,
is bounded by

    7486/k+.016 exp(T/2+.000001) < b(T) < .119.

Indeed the measured height differs from the
true peak by ≤.1/n², and 5.71/(2k)<.000001.
Adding |κ|≤1.875 costs less than 2 in total.
Thus j≤m−1 are high and m+1 is low. We keep
either m−1,m or m,m+1. Equality with the
marker counts as high.

In [510's conversion to phase and spacing](../510-quarter/PLAN.md#recover-phase-and-slope)
the further cost on the k² scale is <33/k.
This fits b(T). Hence for half the time between
those centers, ρ, we have

    |d−ρ| < 2b(T)/k²,
    k min(d,ρ) > π/(2+.5/K)−2·.119/K > 1.570795.

The mean value theorem and |q′|≤.25 now
give |r−k−q(T)|<E(T). Interpolation as in
510 gives phase error

    ≤ 2.2π/k+20/k² < .000002,

using (3+1.83·.238)/1.570795<2.2. At the
true count there is no wrap in p_N since
|Δ(T)|+.000002<.983.

## A bound that uses the slope

For t=T and t=S−T use the corresponding q
from the plan. In both cases q is the mean
of two translated or reflected launch slopes.
For λ above we prove

    |∫₀ᵗ q + λq(t)| ≤ B(t),
    B(t) = (S−t−2.68+1.5394029+.1366614)/4 + .110005.         (1)

The ripple must undo any accumulated phase
before S. We measure how fast it can do
this while its current slope helps mask
the difference between neighboring counts.

### Three derivative inequalities

Use d for a physical launch slope ψ′ here.
As in [511](../511-margin/README.md#the-additional-constraint),
|d|,|d′|≤.25, |d″|≤17/64 and |d‴|≤.29.
For x=|d| and v=|d′| we also have

    v²≤.5(.25−x),       |d″|²≤.58(.25−v).

For the first inequality reverse sign and
direction to start with d=x, d′=v. If v>0,
until d′ next vanishes we have d≥0 and
d″≥d³−.25≥−.25. Such a zero exists by
periodicity. Integrate after multiplying by
2d′. For the second inequality take a Taylor
step of length |d″|/.29 in the direction
increasing |d′|, with either sign if d′=0.

For each of the following pairs we claim
|d‴−c d′|≤M, hence also |q‴−c q′|≤M.
Reflection negates both odd derivatives.

| c | M |
| ---: | ---: |
| .135 | .27 |
| .5 | .335 |
| 2 | .673 |

The real and imaginary parts of the fourth
derivative of the unit phase, after removing
that phase, are d⁴−4d d″−3(d′)² and d‴−6d²d′.
Their combined length is at most .25. Thus

    r = max(0,3v²−x⁴−4x√[.58(.25−v)]),
    |d‴−c d′| ≤ √(.25²−r²)+|6x²−c|v.

Both programs cover [0,.25]² by rectangles.
They discard impossible cells with the first
velocity inequality. For each other cell use
its lowest v and highest x to lower bound r,
and the largest absolute coefficient times
the highest v for the other term. Split when
inconclusive. One program rounds roots upward.
The other checks the inequalities by squaring
with sign checks.

### Combine the inequalities

Set f(s)=q(t+s), l=−1.28, b=2.68,
w=2.06 and W=1.5394029. Since ∫₀ˢq=0,
the expression in (1) equals

    −∫₀ᵇ f + λf(0) − ∫[b,S−t] f.

The last integral costs at most (S−t−b)/4.
Add Wf(w) inside the first two terms and
allow W/4 to subtract it later. It suffices
to show

    |−∫₀ᵇ f + λf(0) + Wf(w)| < .1366614/4+.110005.            (2)

Use a continuous piecewise polynomial H(s)
on [l,b] with continuous first derivative.
On each piece set G=H″−cH, letting c vary
between pieces. Put χ=1 above s=0 and
zero below. Starting at b with H=H′=G=0,
work to the left, increasing G by W at w,
and by λ at zero. Everywhere else pass the
three endpoint values unchanged to the next
piece. Choose the following c values.

| s interval | c |
| --- | ---: |
| −1.28 to −.6 | .135 |
| −.6 to −.2 | .5 |
| −.2 to .6 | 2 |
| .6 to 1 | .5 |
| 1 to 2.68 | .135 |

Split at zero and w too. On each piece
integrate by parts three times to get

    ∫ H(f‴−cf′) = [Hf″−H′f′+Gf] − ∫ G′ f.

So the jumps give exactly the two desired
point terms. The difference between G′ and
χ costs a small remainder. Including the
boundary terms at l, the bound in (2) is
proved by checking

    (17/64)|H(l)| + (|H′(l)|+|G(l)|)/4
      + Σ pieces [ M∫|H| + ∫|G′−χ|/4 ] < .1366614/4+.110005.

For reproducibility, on a piece with right
endpoint d use H=Σ pⱼ(d−s)ʲ, p₀=H(d),
p₁=−H′(d). To approximate G′=χ take

    j(j−1)pⱼ = c pⱼ₋₂ + G(d)·1[j=2] − χ·1[j=3].

Transfer the actual polynomial values at the
left end, including G. At degree n the last
two powers give a residual integral at most
c(|pₙ|hⁿ+|pₙ₋₁|hⁿ⁻¹) on a piece of length h.
The driver uses degree 16 and bounds ∫|H|
by rewriting in the Bernstein basis. Those
basis functions are nonnegative and each has
integral h/(n+1). Subdivide where the signs
differ. The slack in (2) exceeds .0001044.
The checker uses degree 14 in the opposite
coordinate. It integrates the absolute values
at consecutive endpoints by trapezoids of
width u and adds at most u³ max|H″|/12 per
trapezoid for linear interpolation error.
All calculations of (2) are rational.

I used numerical searches to select weights.
A first search charged the same c on the whole
interval. It missed 3.90. Letting c vary
placed the larger coefficients near the
marker, where rapid slope changes matter
most. Fitting the point weights to make H,H′
small at l and rounding gave this choice.
The proof needs only the resulting choices.

## What held up

Use (1) for each route in [the plan](PLAN.md#two-possible-directions).
E is increasing and convex. The direct
margin increases with T since λE′<.1 here
and the other terms have derivative .45.
The reverse margin decreases. The two margins
and .15−E all exceed .00015 at both 3.895
and 3.948. Thus they stay positive throughout
this interval. These endpoints extend beyond
the planned hundredth grid.

* [Four of 78 intervals](tests.csv) passed
  in full. They cover the predicted 3.90
  through 3.94. Failing the bound elsewhere
  leaves that time unresolved by this test.
* **The stretch target 3.80 failed.**
  [513](../513-mimic/) separately finds
  common reports there for large counts.
* All [four controls](controls.csv) were
  positive. At the quarter lap the possible
  slope and phase shifts separately exceed
  half the neighboring gap by .008 and
  about .04106. Scaling 510's two examples
  continuously reaches the half-gaps.

  At the golden marker [500's unadjusted
  profile](../500-placement/PLAN.md) reaches
  Δ(T)=T/(2R) exactly. Its slope exceeds
  .2−E(T) by about .02061. Hence even an
  ideal bound on |Δ+λD| for that profile
  cannot make this direct margin positive
  at any λ≥0. The adjusted construction in
  500 shows actual ambiguity. At 3.98 the
  original E exceeds .15 by about .00145,
  so the spacing interval alone can span
  three candidate integers.

Times in the table are in hundredths. Margin
columns are rounded down in units of 10⁻⁸.
Both programs guard the final rounding by at
least 10⁻¹⁶, except for the exact rational
first control. They use alternating series for
π and trigonometric values and integer square
roots for √5. For the exponential the omitted
tail at arguments below 2 is bounded by
2·2³⁰/30! < 10⁻²². The two π approximations
err by less than 10⁻²⁶ by their alternating
tails. The angle in the golden control errs
by less than 10⁻²⁴, and the sine and cosine
series have omitted terms below 10⁻²⁵ at
their respective arguments. Since sin β>.9
there, these errors fit within 10⁻¹⁸ in all
displayed margins.

    python run.py 512
    python -B experiments/512-window/check.py --details
