# 518 · A continuum of limiting noise coefficients

Keep [517's camera](../517-detune/), launch,
gates, two heights and continuous errors ≤e/n².
Use the same R=5/2, k=n/R, S=πR, T₀=S/2,
C=3π/80. For a fixed known marker time T put

    β=T/R,    F=exp(−T/2),    e*(T)=F R² C.

Predict **e\*(T) is the exact supremum** allowing
recovery of all sufficiently large counts, for
every T with |T−T₀|≤.01875. Try to reach
both ends of the interval supported by [512's
bound](../512-window/). We make no prediction
at e=e*(T) or of optimality over all markers.
The discrete tests in 517 and exploratory
checks at M=448 and 416 informed this target.

## Recovery

Use [517's two-branch reader](../517-detune/PLAN.md#two-directions-for-the-recovery-proof).
The smaller of its two margins from 512 is

    .20483985−T₀/20−.45 |T−T₀|.

Check all inherited estimates over the band.
Find where this particular certificate stops.
Keep the result from n≥10⁷ with the finite
coefficient F R²(C−7700/k) separate from
any larger asymptotic band found by retaining
the actual phase error O(1/k). Predict that
the limiting error coefficient changes to
first order in a time shift, including the
sign and size given by exp(−T/2).

## Matching two counts without a rational marker

Let x=|β−π/2|, 0≤x≤.00755. First take
β₀=π/2−x. Seek a slope of the same form
as [517's](../517-detune/PLAN.md#match-the-limit-from-above).
Use angular distance θ and put

    z=cos θ,    u=sin x,    U=sin x/x,    U(0)=1,
    a=.5+xA,    b=xB,    c=−10x,
    q(Rθ)=.25−(z−u)²(a+bz+cz²).

Require zero mean and phase −x at β₀, with
ψ(θ)=R∫₀^θ q(Rv) dv. Define

    Dⱼ=∫₀^β₀ (cos v−u)² cosʲ v dv.

After subtracting .25−z²/2 and dividing by x
the two linear constraints are

    (.5+u²)A−uB=10(.375+.5u²)−xU²/2,
    D₀ A+D₁ B=1/R+.75U cos x−xU²β₀/2+10D₂.

Verify the determinant, coefficients and
the first four derivative bounds uniformly.
For the maximum of |q| one endpoint is
attained at z=u. For the opposite endpoints
require, with matching signs,

    ±U + xU²/2 + (1±u)²(A∓B−10) ≤ 0.

Bound higher derivatives as in 517. Cover
the late marker by q(S−s). At n+2 use
the opposite ripple. Thus at both markers
the shifts at n and n+2 are β−π/2 and its
negative, with slopes .25 and −.25.

For arbitrarily large n we expect

    |(n+1)β−jπ| ≤ π/(n+1)

for some integer j. Prove this directly and
use it to replace the exact congruence in 517.
Adjust X in both heights by the same small
phase error. Predict the same bound
F R²(C+7700/k) on the coefficient needed
for identical reports along this subsequence.

## Checks before calculation

Use exact rational or integer enclosures on
the entire interval. Verify the profile two
ways. Retain misses or open intervals.
Try subdivision with cosine power moments,
then an independent calculation via Fourier
coefficients. Record bounds on the derivative
terms used. Keep a standard Python replay with
extra output under `--details`.

In tests.csv give one row for each of
151 successive intervals of x of width
.00005 from zero through .00755. Use fields

    left,right,det,A_lo,A_hi,B_lo,B_hi,endpoint

Give x in units of .00001. Other fields
use 10⁻⁶ and give the determinant lower
bound, A and B intervals, and the largest
upper bound on either endpoint expression
above. Round outwards. Independent checks
may give different bounds. Verify every
reported enclosure and independently certify
the needed inequalities.

In controls.csv use shifts T−T₀ in units
of 10⁻⁶, taking signed values of 18875,
18870,18865,18750,10000,1000 plus zero
in increasing order. Use columns

    shift,finite,eventual,formula_lo,formula_hi

Give both reader margins using .000002 and
zero limiting phase costs. Give the proposed
formula e*(T) rounded both ways. All fields
after shift use units of 10⁻¹² rounded down
except the upper bound. Predict that the
outermost two shifts fail both reader checks.
A failed lower bound does not rule out
other proofs or show ambiguity below e*(T).
