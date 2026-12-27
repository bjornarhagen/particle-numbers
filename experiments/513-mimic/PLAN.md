# 513 · How far can two counts share the same peaks?

[500](../500-placement/) hid an extra turn at
one golden mark. [510](../510-quarter/) found
a quarter-lap mark where two heights identify
the count. Try to narrow the interval between
them, using a construction that applies to
**every sufficiently large count**.

## The observation

Keep the [510 wave and camera](../510-quarter/PLAN.md#predictions-and-rule).
Take R=5/2 and a fixed angular distance β with
0<β≤1.8. Use physical time T=Rβ only to set
the brightness marker F=exp(−T/2). Keep the
last peak at or above F and the first below
using the .04 and .10 gates. Permit continuous
brightness errors of at most b/N² for count N.
Use b=.1 except where testing a different
noise budget. Only the two heights reach the
reader. We allow different starting ripples
and errors on different launches.

Write β=ℓπ+ητ with 0<τ≤π/2. Use ℓ=0 and
η=1 up to the quarter lap. Later use ℓ=1
and η=−1. Compare N=n+s for s=0,1. Let
k=n/R and K=N/R. Require

    k ≥ 10²³ max(1,1/τ).                                      (1)

This conservative count floor permits using
the long-time estimates of 490. There is
no assumption on the fractional part of nβ/π.

## How to shift both peaks

Place the site at angular zero. For a list of
real coefficients aⱼ starting at j=1 write

    P(v)=Σ aⱼ sin(jv)/j,     U=P(τ),   V=P′(τ)/R,
    L₀=τ/(2U),               D=L₀ V.

Use P directly for the early mark. For the
late mark use −P(π−v). Both are odd periodic
profiles whose values at β equal ηU and whose
physical slopes there equal V. Write P* for
the chosen profile. Require U>0 and a certificate
that up to scale (1+10⁻¹⁸)L₀ all four physical
derivatives of exp(iL P*) meet the 1/4 limit.
As in [505](../505-overlap/), negating the
angle or reflecting the profile preserves
these bounds. In particular |D|≤.25.

Let j be the floor of (nβ+ητ/2)/π, and write
x=nβ+ητ/2−jπ. Clip x to [10/k,π−10/k] to get
X. Let ζ=X−x and set

    C=(π/2−X)(.4−2D)/2,
    Lₛ=[τ/2+η((−1)ˢζ+C/k)]/U,
    ψₛ(v)=(−1)ˢ Lₛ P*(v).

Since |ζ|≤10/k and |C|<1, |Lₛ/L₀−1|≤22/(kτ)
is below 10⁻¹⁸ by (1). At the camera the
incoming phase shift Δₛ(t) equals ψₛ(t/R).
Thus

    Δₛ(T)=ζ+(−1)ˢ(ητ/2+C/k),
    |Δₛ′(T)−(−1)ˢD| < 10⁻¹⁸.

For the two peaks use offsets i=0,1 and
return numbers j+ℓs+i. Put Xᵢ=X−iπ. The
phase K T+Δₛ(T) at the mark minus that
return number times π is Xᵢ+(−1)ˢC/k.
The small common shift ζ avoids a tie on
either launch without disturbing the match.

## Comparing the true heights

Put c(t)=−1+17t/32−3(1−exp(−t/2))/4 and
κ(t)=1+5(1−exp(−t/2))/16−c(t)/2+1/16.
Define

    Bₛᵢ=1+Xᵢ/(2k)+[κ(T)+Xᵢ²/8+
                      ((−1)ˢC−Xᵢ(s/R+(−1)ˢD))/2]/k².

We claim the true brightness maxima Hₛᵢ obey

    k² |Hₛᵢ/F−Bₛᵢ| < 10⁻⁷.                                  (2)

Indeed both centers t* satisfying Kt*+Δₛ(t*)
equal to the target multiple of π have
|y|=|T−t*|≤3.15/k, by |Δₛ′|≤.25. These
returns are positive, within the first N and
end before time 4.51 by (1). Use [490's (6)
and the proof of (7)](../490-ripples/PLAN.md#which-of-the-two-peaks-stops-the-count)
locally with the peak center t* in place of
its full-lap time and phase offset measured
from that return. The proof uses |c|≤7,
the phase speed bounds, and sin and cos at
the nearest multiple of π. The common sign
of sine and cosine in the shifted formulas
cancels in all products. This gives

    |Hₛᵢ exp(t*/2)−1−κ(t*)/K²| ≤ 5.1·10¹⁴/K³.

Write q=s/R+(−1)ˢD. Taylor expansion of Δₛ
using |Δₛ″|≤.25 gives

    |(k+q)y−Xᵢ−(−1)ˢC/k| ≤ y²/8+10⁻¹⁸|y|.

Since |q|≤.65 this bounds
k²|y−Xᵢ/k−((−1)ˢC−Xᵢq)/k²| by 10⁻¹⁶.
Expand exp(y/2) to second order. With
|κ|≤2 and |κ′|≤.43 on [0,4.51], the
combined cost on the k² scale of all
substitutions is below 10⁻¹⁵+30/k. Adding
1.001·5.1·10¹⁴/k proves (2).

Give both launches the same two reports

    Mᵢ=F(B₀ᵢ+B₁ᵢ)/2
       =F[1+Xᵢ/(2k)+(κ(T)+Xᵢ²/8−Xᵢ/10)/k²].

The first is above F, the second below by
the clipping and 2+π²/8+π/10<5. At either
peak and either count the discrepancy between
Bₛᵢ and the mean is exactly π|.2−D|/(4k²).
Thus a sufficient allowance is

    b ≥ W(β) = 6.250001 F [π|.2−D|/4+10⁻⁷].                 (3)

Since time stays below 4.51 the centers
have attenuation above .104. By [490](../490-ripples/PLAN.md#the-extrema-of-the-raw-signal)
each swing has just one true maximum, and
the report is within .00001 of exp(−t/2)
times the squared cosine through these peaks.
The gates therefore record one maximum per
swing as in 510. Earlier true peaks exceed F
by [490's (5)](../490-ripples/PLAN.md#heights-near-the-marker),
since their centers are earlier than T by at
least 3/k. Apply the offsets during the two
peak measurements. Join them continuously
at low brightness and leave earlier peaks
unchanged. This proves indistinguishability
for any decision using just those two reports.

## Checks before scoring

Search for lists after freezing these
predictions. This is exploratory numerical
optimization. Try enforcing the slope and
derivative limits on a grid, then increase
the number of harmonics and the resolution.
Accept an interval only with independent
rational or integer error bounds covering
all positions and all marker angles between
samples. Use [505's scaling argument](../505-overlap/README.md#why-testing-the-largest-scale-suffices)
or direct polynomial bounds. Near zero use
the single harmonic P(v)=sin v and bound
τ/sin τ by monotonicity.

Use degrees for the angle β in the following
forecasts. A quarter lap is 90°. Predict
with b=.1 that every fixed mark from just
above zero through **75°** can be fooled.
Try to reach **80°** and separately try the
later interval from **100° to 103°**. At
90° predict a construction with b≤.125.
Try also for b≤.105. Failure to find a list
leaves that marker open.

Record certified intervals in increasing
order of β in `tests.csv`. Include a
separate row at 90° for the revised budget.
Give any uncovered intervals in the guide.

    profile,start,end,b,U,V,D,cost

Number the distinct lists from one in order
of first use. Give endpoints in thousandths
of a degree and b in millionths. Start zero
indicates the open end of the first interval.
At the right endpoint give U,V,D rounded
down in units of 10⁻⁹ and W(β) rounded up
in the same units. Use the exact formulas
in decisions.

As a fixed control take P(v)=sin v at
β=10°,20°,…,90°. Write nine rows in
`controls.csv`

    degrees,derivative,D,cost,passes

Give the largest magnitude of the first
physical derivative of exp(iL₀P), namely
L₀/R, rounded down in units of 10⁻⁹. Give
D and cost as above. Put 1 if the displayed
derivative test using the unrounded value
meets the .25 limit and W≤.1, and 0 otherwise.
Predict both checks pass through 50°, only
the derivative check at 60°, and neither
at larger tested angles. These two checks
alone do not prove admissibility.

Use standard Python with two separate
implementations. Check every row, the
analytic error allowances and the continuous
certificates on replay. Preserve missed
forecasts, leave inadequate precision open
and support extra output with `--details`.
