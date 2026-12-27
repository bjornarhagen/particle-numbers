# 507 · Read the local slope and phase together

Can tighter control of the brightness error
bring [500's two cameras](../500-placement/)
closer together? Keep the same launch family
and observation rule. Set R=5/2, k=n/R,
α=(3−√5)/2, β=πα, T=Rβ and F=exp(−T/2).
Take n≥10⁷ and error ≤e/n² for 0≤e≤.1.
Keep only the two peaks around F from each
camera. Use 500's d,f at each site.

## The spacing tells us about the ripple too

Use the two candidate steps of 500, beginning
with (1) there. For a camera at x put

    Δ(t) = [ψ(x+t)−ψ(x−t)]/2,   s=π/(2d).

Keep the phase estimate there and also claim

    |πf − π(nα−j) − Δ(T)| < .35/k,
    |s−k−Δ′(T)| < 104000/k + .921 e = E.                    (1)

To see the second estimate, use
[495's per-height proof](../495-opposite/PLAN.md#from-heights-to-a-fraction-of-one-return).
In its (3) the contribution from the true
peak bound and sensor errors can be taken as
81005/k+e/(R²×.222). The remaining terms
in that proof cost less than 95/k. Thus

    k² |d−ρ| ≤ 2(81100/k + .721e).

There 1.57<k min(d,ρ), so replacing d by ρ
in s costs at most .638 times the last bound.
Now π/(2ρ) equals k+Δ′ at a point within
5.5/k of T. Use |Δ″|≤1/4. This proves (1).

## A combined test for each candidate

Restrict the closer-pair calculation below
to a shorter separation at most 75°. For
larger angles use 500. Place the cameras
at physical distances ±h about the midpoint.
Let s̄ be the mean of s at the two sites.
Compute g from the aligned f in 500. Alignment
works at every separation by |Δ|≤.75. For
a candidate n let r be π(g−nα) reduced into
[−π/2,π/2). Write

    A = mean of Δ(T),     D = mean of Δ′(T).

At the true count |r−A|<.35/k, |s̄−k−D|<E.
Given a uniform bound |A+λD|≤B(h) with λ≥0,
require for each candidate

    |r+λ(s̄−k)| ≤ B(h)+.35/k+λE.                              (2)

Also require |r|≤.751. At two adjacent possible
counts n,n+1 the phase residuals must differ
by β, lower count minus upper. The branch
β−π has magnitude above 1.502. The slope
residuals differ by .4 in the same direction.
Therefore at most one candidate can survive if

    B(h) − λd₀ + .35/k_min < .59998,                         (3)

where k_min is a lower bound and
d₀≤.2−104000/k_min−.921e. Indeed .59998<β/2.
One may choose any passing certificate from
the known separation and error budget alone.
This is a sufficient condition for recovery.
Failure to certify it leaves the case open.

## Search for rigorous bounds on the joint quantity

Put S=πR. Write q(t) for the even part of
ψ′ at physical distance t from the midpoint.
Then ∫₀ˢq=0, q′(0)=q′(S)=0, and

    |q|,|q′|≤1/4,    |q″|≤17/64,    |q‴|≤11/32.

The first two bounds follow from 495. The
imaginary parts of the third and fourth
derivatives of exp(iψ) after removal of that
phase bound ψ‴−(ψ′)³ and ψ⁗−6(ψ′)²ψ″.
Taking the even part preserves the bounds.
For a=T−h, b=T+h we have

    A = (∫₀ᵃ q + ∫₀ᵇ q)/2,      D = (q(a)+q(b))/2.

For computation replace T by 3 and S by
S₀=7.853982. Use |T−3|<.0001 and
|S−S₀|<.000001. The error in A+λD is at
most .000025(1+λ), and both ∫₀ˢ⁰ q and
q′(S₀) have magnitude ≤.00000025.

Take any signed coefficients μ,ν,uᵢ,vᵢ,wᵢ
at points xᵢ. Subtract from A+λD the sum

    μ ∫₀ˢ⁰ q + ν q′(S₀) + Σ [uᵢ q(xᵢ)+vᵢ q′(xᵢ)+wᵢ q″(xᵢ)].

To bound the remainder apply this same difference
functional L to the Taylor formula

    q(x)=q(0)+q″(0)x²/2+∫₀ˣ (x−t)² q‴(t)/2 dt.

Use B equal to the sum of the replacement
error, .00000025(|μ|+|ν|), the weighted
absolute coefficients of the point readings
using the four bounds above, and

    |L(1)|/4 + (17/64)|L(x²/2)| + (11/32)∫ |K(t)| dt,
    K(t) = L((x−t)₊²/2).

The kernel is piecewise cubic. Its values
at isolated discontinuities do not matter.
For a physical half-separation interval with
length H use one certificate at its midpoint.
One may also use endpoint certificates with
different λ and linearly interpolate both
λ and the functional. For the midpoint
increase B by (.25+.25λ)H/2. For interpolation
the necessary additional error is bounded by

    H²(.25+(17/64) max λ)/8 + .25 H |λ₁−λ₂|/4.

Indeed |A″|≤.25, |D″|≤17/64 and |D′|≤.25
as functions of h. Interpolate A and D
separately and bound the covariance term
from λ changing across the interval.

## Checks before calculation

Search after fixing this plan. Try points at
multiples of .25, refining or moving them
if needed. Optimize signed weights and
nonnegative λ numerically, for example by
minimizing a finite sum of absolute values
on a mesh in t. The weights and intervals
are exploratory. Keep rational witnesses in
the driver. The proof uses only their exact
verification, without requiring optimality.

Use the following settings, with e the
raw error coefficient and d₀ rounded down.

| n minimum | e | d₀ | Predict recovery from |
| ---: | ---: | ---: | ---: |
| 10⁷ | .1 | .081 | 65° |
| 10¹⁰ | .1 | .107 | 60° |
| 10¹⁰ | .05 | .153 | 50° |
| 10⁷ | 0 | .173 | 45° |
| 10¹⁰ | 0 | .199 | 35° |

Seek the lowest whole-degree separation
reaching 75° without gaps by (3) for each
setting. Also do the calculation with λ=0
as a control. Predict a gain of at least 5°
from the joint bound at the last setting over
the phase-only certificates found here. Use a
common .35/(4×10⁶) allowance for phase.
Do not treat a threshold from this search
as a necessary separation.

Save tests.csv for the driver and controls.csv
for an independent checker. In each give one
row per final interval for each setting, in
the table order followed by λ=0, in increasing
h order. Include the interval endpoints, λ,
the upper bound in (3) and its slack below
.59998. Include at least eight decimal places
for the upper bound, rounded outward. Provide
the precise column units in the guide.

Use standard Python and rational arithmetic
for verification. Try Bernstein coefficients
for the integral bound in the first program
and linear interpolation with a second
derivative bound in the other. Split at
every knot. Check angle coverage, analytic
error margins and both tables. Keep missed
forecasts and report the actual intervals.
The plots of admissible heights in other
studies are not inputs to this calculation.
Use default checks and `--details` for extra
reporting.
