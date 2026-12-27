# 467 · Can the larger Fibonacci wave hide its whole picture?

Reverse the order in [464](../464-heights/).
The smaller count is now outside
the Fibonacci sequence. It has a
higher brightness ceiling and can
stay below that ceiling everywhere.
Use this freedom to imitate the
larger count, including the parts
where that wave arrives early and
the parts where it arrives late.

## Predictions

Use [457's damped nonlinear wave,
push, time T and normalized
brightness J](../457-nodes/PLAN.md).
With F₀=0, F₁=1 take

    n=2F_{j−2},   m=Fⱼ,    R=5/2,    k=n/R,    K=m/R.

For j≥6 we have F_{j−1}<n<m.
Choose the two added phase profiles
separately, allowing dependence
on j. Keep all launch lengths one
and meet the smoothness limits of
457 for sufficiently large j.
Compare every position θ=x/R at
the same time. Predict

* the leading profiles below give
  max |Jₙ−Jₘ| = O(k⁻⁴),
* for every fixed integer s≥0, s
  more corrections give O(k^(-4−2s)),
* consequently a sequence of pairs
  exists whose gaps tend to zero
  faster than **every** inverse
  power of k. For each fixed spatial
  derivative order, including zero,
  both added phases are O(1/k).

We do not claim exact equality,
convergence of an infinite correction
series, or equality at other times.
The leading construction already
uses arbitrarily high harmonics.
The fixed profiles in 464 and fixed
frequency cutoff in [466](../466-bands/)
are different assumptions.

## Put the two counts on one scale

Write β=(√5−1)/2, α=β², γ=πα,
T=Rγ, and keep the constants

    A=exp(−T/2),   B=1+5(1−A)/16,
    c=−1+17T/32−3(1−A)/4,   f=π/(R√5).

Fix one parity σ=(−1)ʲ. Put

    E=1/k,   w=β^(j−2),   L=2/(R√5),   λ₀=2β².

The identity Fᵣ=(β^(−r)−(−β)ʳ)/√5
follows by checking the first two
values and the recurrence. So does
αFᵣ−F_{r−2}=(−β)ʳ for r≥2. Thus

    k=L(1−σw²)/w,    w=2LE/[1+√(1+4σL²E²)],
    λ=k/K=λ₀(1−σw²)/(1−σβ⁴w²),
    kT=2πF_{j−4}+rₙ,      rₙ=2πσw,
    KT=πF_{j−2}+rₘ,       rₘ=πσβ²w.

In these formulas λ is smooth and
even near E=0. The small angles
rₙ,rₘ are smooth and odd. We use
these continuations only for
expanding the coefficients at
zero. The actual counts are integers.

## Match the first visible difference

For a function V of angle let

    DV=[V(θ+γ)−V(θ−γ)]/2.

Mean always refers to the uniform
average around the circle. Every
real smooth mean-zero function
has a real smooth mean-zero inverse
under D. On a nonzero frequency l
divide by i sin(lγ). Indeed for
l>0 and d=lα−nearest integer,
d(√5 l+d) is a nonzero integer
by α²−3α+1=0. Thus

    |sin(lγ)| ≥ 2|d| ≥ 2/(√5 l+1/2) > 1/(2l).

The Fourier coefficients of a smooth
function decay faster than every
inverse power by repeated integration
by parts. This still holds after
division, giving absolutely convergent
series for every derivative. Equality
of all Fourier coefficients suffices
for equality of continuous functions.
Indeed a difference with zero
coefficients has zero integral
against every translate of
(1+cos θ)ᴺ. After normalization
these averages converge to the
central value, by comparing the
mass outside any arc with that in
a smaller arc.

Use the added phases

    smaller count     E P(θ)
    larger count      E t sin θ / sin γ.

With P smooth and t real set

    a=4σf−c,   b=λ₀(σf−c),   H=B(1−λ₀²),
    p=a+DP,   q=b+t cos θ.

By [457's brightness formula](../457-nodes/PLAN.md#what-the-camera-sees),
the leading terms of k²(Jₙ−1) and
k²(Jₘ−1) are B−p² and λ₀²B−q².
Indeed the shifted angles are
rₙ+E DP and rₘ+E t cos θ modulo π.
After multiplying by k and subtracting
c or λc, their limits are p and q.
The incoming slopes are O(E).
Consequently the first coefficient
of k²(Jₙ−Jₘ) is

    H−p²+q².                                                  (1)

Take p=σ√(H+q²). To give it the
required mean, solve

    M(t)=mean √[H+(b+t cos θ)²] = |a|.                       (2)

Here .51<H<.53, .40<|b|<.45 and
2.22<|a|<2.28. We have M(0)<|a|
and M(5)≥10/π−|b|>|a|. Also M is
even by a half turn and

    M′(t)=mean [q cos θ / √(H+q²)],
    M″(t)=mean [H cos²θ / (H+q²)^(3/2)] > 0.

There is a unique positive root t₀
of (2), with M′(t₀)>0. Take
P₀=D⁻¹(p−a). This kills (1)
everywhere. Here p stays one sign.
Since M(|b|)≤√(H+4b²)<|a| the
function q takes both signs, as
[464 requires](../464-heights/PLAN.md#the-larger-count-is-fibonacci).

## Control the evolving wave to any finite order

We need an expansion in E with a
uniform error in position. We give
the details since 457 alone has a
third-order error. For now let P
and t range over a smooth family
with parameters in a fixed compact
box in finite dimensions. This
includes every finite combination
of corrections used below. We need
smooth dependence of the expansion
coefficients on the parameters.
We will never differentiate the
unknown remainder.

For either wave write κ=k or K,
δ=1/κ, V=P or t sin θ/sin γ
as appropriate, and v=exp(i E V).
Use physical x and time τ. Remove
damping by y=exp(τ/4)u, so

    y_ττ−y_xx=F(τ,y)=17y/16−exp(−τ/2)|y|²y,
    y(0)=exp(iκx)v,       y_τ(0)=−y(0).

For any fixed integer d≥2 build

    W=exp(iκx) Σ_{r=0}^d δʳ Σ_{h odd} exp(ihκτ) W_{r,h}.

Keep v unexpanded for this step.
Let F_{r,h} be the coefficient of
δʳ and harmonic h when F is applied
to the sum, after removing the
common spatial carrier. In a cubic
product the index is h₁−h₂+h₃,
with the second coefficient
conjugated. Thus each order has
finite support in odd h and uses
only orders through r. Negative
orders mean zero. Put

    Lₕ=h∂τ−∂x,       Z=∂ττ−∂xx.

On removing both exponentials
the wave operator gives
(1−h²)/δ²+2iLₕ/δ+Z.
At each r≥0 first set, for |h|≠1,

    (1−h²)W_{r,h} = F_{r−2,h}−2iLₕ W_{r−1,h}−Z W_{r−2,h}.

For h=±1 solve

    2iLₕ W_{r,h} = F_{r−1,h}−Z W_{r−1,h}.

At τ=0 impose two equations

    Σₕ W_{r,h} = v if r=0, else 0,
    Σₕ ih W_{r,h} = −Σₕ ∂τ W_{r−1,h} − v·1_{r=1}.

After the first step the only
unknown initial values are the
two at ±1. Their sum and difference
are specified. The two differential
equations are integrations of
known functions along straight
lines of speed −1/h. For example
W_{0,±1}=v(x±τ)/2. Induction gives
smooth periodic coefficients with
all fixed derivatives bounded
uniformly for 0≤τ≤T, small E and
the stated parameter box. Each
stage uses only finite sums,
products, derivatives, translations
and integrals on a bounded interval.

The residual through order d−2
vanishes, so it costs O(δ^(d−1)).
The initial field matches exactly.
The velocity error is O(δᵈ) since
differentiating a time exponential
lowers the order by one and the
last initial equation handles
order d−1. Because |v|=1, the
leading field has magnitude at
most one, and |W|≤3/2 for sufficiently
large κ. Until the difference from
y reaches 1/2, F is Lipschitz with
constant 14 on the needed disk.
The characteristic formula obtained
by integrating along the two wave
directions gives for e(τ)=max|y−W|

    e(τ) ≤ C δ^(d−1) + 14 ∫₀^τ (τ−s)e(s) ds.

Indeed the velocity is integrated
over a segment of length 2τ and
each source over one of length
2(τ−s), each with factor 1/2.
Iterating the integral gives
C δ^(d−1) Σ 14ʲτ^(2j)/(2j)!,
since the remaining iterated
error is bounded by the same
factor at its last order times
1/2. This excludes the first exit.
Existence to T for sufficiently
large counts follows already
from 457 as the first four
derivatives of exp(i E V) go to
zero. Thus replacing J by |W|²
costs O(E^(d−1)) uniformly.

At T every time exponential has
a common sign times exp(ih rₙ)
or exp(ih rₘ), since h is odd.
Drop the common sign and spatial
carrier before squaring. Now the
truncated expression is smooth in
E through zero, with δ=E or λE.
It is even. For fixed real V the
recursion gives

    W_{r,h}(−E)=(−1)ʳ conjugate(W_{r,h}(E)).

Indeed v is conjugated, all odd
order drops in the equations and
initial conditions have a factor i
or an equivalent sign change,
including the velocity term at
r=1. The cubic preserves the rule.
Since δ and the two residual angles
are odd, the whole reduced field
is conjugated. Its squared modulus
therefore has only even Taylor
powers. No negative wave numbers
are needed as actual launches.

Choose d=2s+5. Taylor expansion
of the finite expression through
degree 2s+3 with uniform remainder
O(E^(2s+4)) gives, on the k² scale,

    k²(Jₙ−Jₘ)=H−p²+q² + Σ_{r=1}^s E^(2r) Cᵣ(P,t)
                        + O(E^(2s+2)).                        (3)

The constant has been identified
by 457. Higher coefficients are
smooth in position and in the
parameters. Increasing d cannot
alter coefficients already used,
since the new field terms start
at higher powers. This proves the
fourth-order prediction at s=0.

## One scalar and one function per correction

Choose successively smooth real
Pᵣ and real tᵣ, using

    P=P₀+Σ_{r=1}^s E^(2r) Pᵣ,      t=t₀+Σ_{r=1}^s E^(2r) tᵣ.

Suppose we have canceled the lower
orders through 2r−2 on the k²
scale. Denote the next coefficient
before adding Pᵣ,tᵣ by U(θ).
Only (1) changes at order 2r when
we add them. This follows by smooth
dependence in the enlarged finite
parameter box, since every other
term in (3) has a positive power
already. Write p,q at P₀,t₀.
The new coefficient vanishes if

    DPᵣ=U/(2p)+(q cos θ/p)tᵣ.

This division is safe because
|p|≥√H. The mean of the multiplier
of tᵣ is σM′(t₀)≠0. Choose tᵣ to
make the right side mean zero and
invert D. This proves the finite
order statement for each parity.
The two error constants can be
replaced by their maximum.

For one sequence choose increasing
index thresholds for s=1,2,… .
Beyond threshold s the order-s
construction works for both parities,
has maximum gap ≤k^(-s), and its
rescaled profiles V differ from
their leading values by at most
one through derivative s+4.
This is possible for every finite s.
Choose thresholds tending to infinity
and use the last one reached.
Every fixed derivative of V stays
bounded and every fixed inverse
power eventually exceeds the gap.
This argument requires no control
of the growth of the series in s.

## Finite checks before scoring

The tests concern the mean constraint,
the scalar used at every correction
and an explicit finite bound from
464. The arbitrary-order argument
above is analytic.

For σ=−1,1 then i=1,…,6, use t=i for
i≤5 and t=t₀ at i=6. Give 12 rows
of `tests.csv`

    sign,i,t,defect,slope,response

Give M−|a|, M′ and the adjustment
to t for a constant forcing U=1,

    −mean[1/√(H+q²)] / (2 M′).

At the root the defect is exactly
zero by construction. Round t and
the three scores down in units of
10⁻⁸. Predict negative defects
through i=3 then positive through
5. Predict both roots between 3
and 3.6, with the odd root larger
by .02 to .05. Predict root slopes
between .5 and .64 and root
responses between −1 and −.2.

### Uniform integral and profile estimates

For |Im θ|≤.1 and 0≤t≤5 we have
|Im q|<.51, |q|<5.5. Hence
Re(H+q²)>.24 and the positive
square root continues smoothly
there. The three integrands for
M,M′ and the reciprocal mean have
magnitude below 13. Fourier
coefficient l has magnitude at
most 13 exp(−.1|l|). Indeed the
mean of the integrand times
exp(−ilθ) stays fixed when moving
the path vertically. Its derivative
in height is i times the integral
of a full-period spatial derivative.
Use the side giving decay.
Thus a uniform grid of 512 angles,
with any common shift, gives mean
errors at most

    26/[exp(51.2)−1] < 10⁻¹⁸,

by summing nonzero multiples of
512, using exp(.1)>1.1.

For the square root alone use 6
in place of 13. Thus for either
leading V, the maximum absolute
value through four derivatives in
x is below 84,000,000. For P₀ use

    24 Σ_{l≥1} exp(−.1l) l [1+(l/R)⁴] < 84,000,000,

using the inverse bound and
Σ lʳ exp(−.1l) ≤ exp(.1)·10^(r+1) r!
by integrating on [l,l+1].
For the sine use sin γ>.9.

### Bounds at finite counts

For j=50,…,57 give eight rows
of `controls.csv`

    j,n,m,da,db,size,gap

Give da=k²[krₙ−c−a] and
db=k²[krₘ−λc−b]. Predict da
in (−.29,−.28) and db in
(−.0565,−.055) for odd j,
(−.055,−.053) for even j.
Give size=84000000/k and

    gap=(R/λ)² [[81001(1+λ³)+144]/k + 1000/k²].

Round da and db down, size and gap
up, all in units of 10⁻¹². Predict
size below .023 and gap below .001
on every row.

Here size bounds both leading
phases and their derivatives.
The derivatives of their complex
exponentials through order four
cost at most h+7h²+6h³+h⁴ for
h=size, below 1/4. And gap
bounds m² max|Jₙ−Jₘ| for the
leading profiles. Indeed the two
corrected angles of [464, (1)](../464-heights/PLAN.md#each-picture-has-a-height-bound)
are (p+da/k²)/k and (q+db/k²)/k.
Both have magnitude below 6/k.
The two sine-dependent errors in
(1) cost at most 144/k on the k²
scale. Replacing squared sines by
squared angles adds at most 864/k²,
by |sin²x−x²|≤x⁴/3. The corrections
from da,db and B(λ²−λ₀²) fit within
another 136/k², checking |da|,|db|
and k²|λ−λ₀|<1. Now use (1) here.
This finite certificate has weaker
order than (3) but explicit constants.

Use two independent standard Python
routes with outward rational bounds.
The driver uses Machin's formula,
integer roots, exponential series,
the unshifted grid by half angles
and direct reduction of the counts.
The checker uses the arctangents
of 1/2 and 1/3, root bisection,
reciprocal exponential, a half-step
shifted grid by Taylor series and
the alternating Fibonacci identities.
Bracket t₀ by bisection, certify
all rounding and verify the scalar
guards. Retain misses and leave
unresolved precision or disagreement
open. Verify every row by default
and give extra detail with `--details`.
