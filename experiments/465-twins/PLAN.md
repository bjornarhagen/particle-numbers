# 465 · Two different counts, nearly the same whole picture

[463](../463-masking/) hid a difference from finitely
many cameras. Here even **every point at once** should
be close. A wave can arrive a little early on one part
of the ring and a little late on the rest. Brightness
is almost insensitive to the sign of that difference.
Can we change the average timing error while keeping
its magnitude at every point?

## Prediction

Use [457's nonlinear wave, push and normalized brightness
J](../457-nodes/PLAN.md), R=5/2, angle θ=x/R, γ=πα,
α=(3−√5)/2, T=Rγ. Take F₀=0, F₁=1 and

    d=F₃₀=832,040,     n=Fⱼ, j≥32,      m=n+d.

Since n>2d, m is between Fⱼ and Fⱼ₊₁. Use the small
phase ripples below, chosen **separately for the two
counts and varying with j**. Predict at every position

    5d/n³ < Jₙ−Jₘ < 19d/n³.                                  (1)

Thus the exact pictures are distinct, but even a whole
frame can fail to tell whether the count is Fibonacci
with errors of order 1/n³. Half the upper bound allows
both to report the same midpoint picture. We supply the
clock and fine angular structure at launch. The result
concerns one time, brightness only, and a growing number
of allowed harmonics.

## Separate phase and height

For either count t=n,m write K=t/R. For a ripple ψ(θ) set

    Dψ=[ψ(θ+γ)−ψ(θ−γ)]/2,
    Sψ=[ψ′(θ+γ)+ψ′(θ−γ)]/R,
    z=Qₜ+Dψ,                 r=z−c/K+cSψ/(2K²).

Here primes denote angular derivatives. Take the reduced
phases Qₙ=π(nα−Fⱼ₋₂), Qₘ=Qₙ+π(dα−F₂₈).
Use A=exp(−T/2), c=−1+17T/32−3(1−A)/4 and
B=1+5(1−A)/16 from 457. Then 0<c<1/64,
.222<A<.224 and 1.242<B<1.244.

For profiles meeting 457's conditions, its
[brightness estimate](../457-nodes/PLAN.md#what-the-camera-sees)
implies

    |J−cos²r−G(r)/K²| ≤ 81001/K³,
    G(r)=B cos²r−A sin²r cos²r/4.                            (2)

Indeed the center in 457 is

    cos²z+c sin(2z)/K+[G(z)−c²cos(2z)−(c/2)Sψ sin(2z)]/K².

Put h=r−z. Since |Sψ|≤1/2 and K>800,000,
|h|≤.02/K. Taylor expansion of cos² gives the two sine
terms and −h² cos(2z), with remainder ≤2|h|³/3.
Replacing h² by c²/K² costs <.001/K³. Also |G′|<1.3.
All changes fit within 1/K³ on top of the error in 457.

## Change the mean without changing the magnitude

Let u=Qₙ−cR/n, v=Qₘ−cR/m and U=|u|+|v|.
By [452](../452-native/PLAN.md#why-fibonacci),
|u|<1.5/n and |v|<1.5/n+1.5/d, so U<3/d.
The mean of |sin θ|¹¹ on the circle is M=512/(693π)
by integration by parts. Put

    f=|sin θ|¹¹/M,            g=(sin θ)¹¹/M,
    rₙ*=u f+v g,              rₘ*=v f+u g.

The means are u and v. On one semicircle the two targets
agree. On the other they have opposite signs. Thus both
cos² and G agree everywhere. Also |r*|≤5U<.00002.
This keeps G between 1.24 and 1.244.

### Finite smooth launches

Use coefficients of exp(ilθ) for integer l. The ordinary
binomial expansion gives gₗ, supported on odd |l|≤11.
Only even l occur in f, and f₀=1. Comparing coefficients
in sin θ f′=11 cos θ f gives

    f_{l+2}=(l−11)fₗ/(l+13),                 l≥0 even,
    fₗ=(11!!)² / ∏_{a=1,3,…,11}(l²−a²),     l even.

For |l|≥16 this gives |fₗ|<2³³/|l|¹². These coefficients
give f itself by absolute convergence and uniqueness.
For the latter, a continuous difference with all
coefficients zero integrates to zero against every
translate of (1+cos θ)ᵖ. After normalization these
averages converge to the value at the center, since mass
outside any fixed arc decays relative to a smaller arc.

Let L be the smallest positive integer with L¹¹≥2¹⁴ n³.
Truncate f to |l|≤L to get fᴸ. Then
|f−fᴸ|≤2³⁴/(11L¹¹). For either f or g, with or without
truncation, the following bounds hold.

| s | 1 | 3 | 5 | 7 |
| --- | ---: | ---: | ---: | ---: |
| Sum of coefficient magnitudes weighted by abs(l)ˢ | 32 | 1024 | 32768 | 2²¹ |

Check frequencies 1 through 15 on each side explicitly.
Bound the remaining contribution by
2³⁴/[(11−s)15^(11−s)] using the integral from 15.

## Put each target into the launch

For t=n set V=u(fᴸ−1)+v g. For t=m swap u and v.
Use the inverse I of D on mean-zero polynomials.
At frequency l≠0 its multiplier is 1/[i sin(lγ)]
with magnitude <2|l| by [463](../463-masking/PLAN.md#how-to-honor-every-camera).
The multiplier of S is 2il cos(lγ)/R. Use

    ψ₀=I V,      ψ=ψ₀−c I S ψ₀/(2K²).

The correction compensates for the incoming slopes in
(2). The coefficients pair by conjugation and both
phases are real. The periodic ripple changes no winding.

For the maximum of the uniform norms in physical
distance through derivative four, including order zero,
each harmonic costs at most 1+(|l|/R)⁴ times its
magnitude. Hence

    ‖ψ₀‖ ≤ 2(32+32768/R⁴)U < 1750U,
    ‖I S ψ₀‖ ≤ (8/R)(1024+2²¹/R⁴)U < 180000U.

Thus ‖ψ−ψ₀‖≤1500U/K², ‖ψ‖≤1751U<.007.
The derivatives of exp(iψ) of orders one through four
have magnitude at most h+7h²+6h³+h⁴ for h=.007.
This suffices for 457.

After applying D, the only remaining slope error in r
is c S(ψ−ψ₀)/(2K²). Including truncation,

    |r−r*| ≤ U·2³⁴/(11L¹¹) + 1500 c U/K⁴ < .08/K³

since K≤.6n. Thus (2) holds at the target phases with
error 81002/K³. Write

    W=R²(1/n²−1/m²),       E=81002 R³(1/n³+1/m³).

The difference in brightness lies between 1.24W−E
and 1.244W+E. For x=d/n≤1/2 we have

    n³W/d=R²(2+x)/(1+x)² ∈ [125/18,12.5],
    n³E/d ≤ 162004 R³/d.

These bounds give (1), including a strictly positive
lower bound everywhere.

## Finite checks

Use j=32,…,40 and then 48. In `tests.csv` give ten rows

    j,n,m,L,u,v,h,low,high,shared

Give the target means rounded down in units of 10⁻¹⁸.
Give h=1751U rounded up in units of 10⁻¹². Give
low and high for (1.24W−E)n³/d and (1.244W+E)n³/d,
rounded outward in units of 10⁻⁹. Check (1), h<.007
and L<n/1000 in all cases. Use unrounded bounds.
Give shared=1 if the upper bound on Jₙ−Jₘ fits twice
the 1/(8m²) budget from 461, −1 if even the lower
bound exceeds it, zero if unresolved. Predict −1
through j=38 and 1 afterwards.

As a check on the actual finite polynomials, for each
j above and then a=0,1,2,3 take θ=aπ/2. Save 40 rows
to `controls.csv`.

    j,a,small,large,change,pure

Give K³(r−r*) for each launch, smaller count first,
rounded down in units of 10⁻¹². Predict both magnitudes
below .08. At a=0 and 2 predict negative for the larger
count and for the smaller at even j, positive for the
smaller at odd j since u changes sign.
Give the difference of the two centers from 457 for
the constructed launches and then for pure launches
with ψ=0. Scale both differences by n³/d and round
down in units of 10⁻⁹. Predict change in (5,19) and
pure above 25 on each row. These are center checks.
The field estimates above include the omitted error.

Use two independent standard Python routes. The driver
uses Machin's formula, integer square root, exponential
series, direct phase reduction, f by recurrence, g by
binomial coefficients, Taylor sines and cosines,
individual multipliers of D, S and I, and the square
from 457. The checker uses π from the arctangents of
1/2 and 1/3, root bisection, reciprocal exponential,
alternating Fibonacci error, f by finite product and
g by multiplying trigonometric polynomials. Use angle
addition, the combined real multiplier 2l cot(lγ)/R
of SI and the expanded center before (2). Check the
scalar inequalities with rational bounds. Require
certified floors and signs. Retain all misses. Leave
insufficient precision or disagreement open. Verify
every row by default with extra reporting under
`--details`.
