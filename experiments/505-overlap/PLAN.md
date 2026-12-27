# 505 · How far apart can two cameras see the same pair?

[500](../500-placement/) found possible common
reports for two counts at one camera. A
[deduction](../500-placement/README.md#a-deduction-after-the-tests)
extended this ambiguity to two cameras up to
20° apart. We will try to extend the interval
using extra harmonics and a correction that
balances the two height errors.

Use exactly [500's wave and reports](../500-placement/PLAN.md).
In particular the error allowance in raw
brightness for a launch of N turns is .1/N².
Keep the last peak at or above F and the
first below, at each camera. We seek four
reported heights shared by two different
launches for the full nonlinear equation.
Only the four heights reach the decoder.
There is no assumption on its decision rule.

## Two adjustable quantities

Use R=5/2, α=(3−√5)/2, β=πα, T=Rβ and
F=exp(−T/2). Let n be a Fibonacci number of
index i≥60. Write m for the term at i−2,
e=nα−m, k=n/R. Thus |e|<.45/n and k>4·10¹¹.
The counts are n+s for s=0,1. Only n is
Fibonacci. Place the two cameras at angles
±θ by rotating the ring.

Use a finite list of real coefficients aⱼ
starting at j=1. Our angle ripple at angular
coordinate v will be

    ψₛ(v)=(−1)ˢ L Σ aⱼ sin(jv)/j.

Its physical derivatives use distance Rv.
At either camera the phase shift Δₛ(t) of
[495](../495-opposite/PLAN.md#how-the-phase-determines-peak-heights)
is (−1)ˢ L Σ aⱼ cos(jθ) sin(jt/R)/j.
Compute

    U=Σ aⱼ cos(jθ) sin(jβ)/j,
    V=Σ aⱼ cos(jθ) cos(jβ)/R,
    L₀=β/(2U),   D=L₀ V,
    C=(π−β)(.4−2D)/4,    L=(β/2+C/k)/U.

Accept a list on an interval of θ only after
proving U>0, .109≤D≤.25 and the first four
physical derivatives of exp(iψₛ) bounded by
1/4 for both signs, all θ in that interval
and all k above the stated floor. Each pair of
launches can depend on the camera separation
and the count. There is no frequency limit
other than the chosen finite list.

## Matching both heights

Then |C|<.09 and |L/L₀−1|<.151/k. At both
sites Δₛ(T)=(−1)ˢ(β/2+C/k), and its derivative
differs from (−1)ˢD by less than .04/k.
For offsets j=0,1 from m write

    X=πe+β/2−jπ,     qₛ=s/R+(−1)ˢD,
    κ=1+5(1−F)/16−(−1+17T/32−3(1−F)/4)/2+1/16,
    Bₛ=1+X/(2k)+[κ+X²/8+((−1)ˢC−Xqₛ)/2]/k².

At either site the true peak Hₛ at this return
satisfies

    k² |Hₛ/F−Bₛ| < .000001.                                  (1)

Indeed the [expansion in 500](../500-placement/PLAN.md#predicting-heights-with-a-uniform-error-bound)
applies with |X|≤2.55, |qₛ|≤.65 and the
modified bounds on C and the derivative.
For y=T−t at the phase center, |y|<2.56/k.
The error in (k+qₛ)y−X−(−1)ˢC/k is at most
(.04·2.56+2.56²/8)/k². Substitution gives
|y−X/k−((−1)ˢC−Xqₛ)/k²|<4/k³. The remaining
costs from 500 are unchanged. In total use
[14+(1+1.61/k)81005]/k on the k² scale.

Give both cameras the common report

    F(B₀+B₁)/2 = F[1+X/(2k)+(κ+X²/8−X/10)/k²].

This is high at j=0 and low at j=1, with
earlier peaks above F by 495. The difference
between Bₛ and the midpoint on the k² scale is

    |C/2 + X(.4−2D)/4|
      = |πe + (1/2−j)π| |.4−2D|/4.

Choosing C puts the two discrepancies almost
exactly opposite, so a small slope mismatch
is tolerable. For both counts the required
error times (n+s)² is below

    .22314 · 6.250001 · [.000001 + (π/2+10⁻¹¹)·.182/4] < .1.

As in 500, apply the offsets through the
peak measurements and join them continuously
at low brightness. All four reports are
therefore feasible. This concerns noisy
measurements, without any claim about exact
ties in the actual heights.

## Discovery and checks

The search for coefficients is exploratory.
Use in-memory numerical optimization after
freezing this plan. Allow several lists on
adjoining intervals. Seek coverage from 0°
in 1° steps and refine at the edge if useful.
Record the chosen lists and their intervals
in the driver and document the search, even
if the targets below are missed. A failure
to find coefficients does not rule out others.

Independently verify the resulting **continuous**
intervals, including between test points. Use
exact rational bounds, integer intervals or
polynomial enclosures. For the derivative
checks write a,b,c,d for the first four physical
derivatives of the real phase error. The squared
lengths to bound by 1/16 are

    a²,
    a⁴+b²,
    9a²b²+(c−a³)²,
    (a⁴−4ac−3b²)²+(d−6a²b)².

These expressions are unchanged on negating
the phase. Use trigonometric expressions in
one route and polynomial identities in the
other. Check the scalar bounds in (1) and
the common-report error budget as well.

Use standard Python. Save one row per interval
in order of separation in `tests.csv`

    profile,start,end,U,V,D,high,low

Give the list number starting at one and the
full separation endpoints in thousandths of
a degree. Give U,V,D at the right endpoint
rounded down in units of 10⁻⁹. Give the two
common reports there for i=60 rounded down
in units of 10⁻⁴². Use unrounded reports in
the proof. The two shared numbers do not
depend on the separation. Predict certified
coverage through 36° and tentatively through
45°. Try for 50° or more.

As a fixed control use the list (.63,0,−.1)
at full separations 0°,10°,20°,30°,35°,36°,
40°,45°,50°,60°,70° in order. Write 11 rows
in `controls.csv`

    degrees,U,V,D,passes

Give U,V,D as before. Put 1 for .109≤D≤.25
and 0 otherwise. Predict this slope check
alone passes through 40° and fails at every
tested separation from 45° onward. This check
alone does not certify a ripple. Compare every
row in the replay. Preserve missed forecasts,
leave undecided comparisons open and support
extra reporting with `--details`.
