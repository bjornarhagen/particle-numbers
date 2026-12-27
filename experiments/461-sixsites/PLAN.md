# 461 · Can six fixed sites see through a sine ripple?

The [moving search in 458](../458-compass/) looks for the
places where two arriving phases agree. Try a different
question. Can **six fixed brightness readings** tell us if
the count is Fibonacci without finding those places?

## Take one picture

Use [457's launch and wave](../457-nodes/PLAN.md) with
θ=x/R, R=5/2, k=n/R and phase ψ(x)=δ sin(θ+φ).
The count n, height 0≤δ≤1/4 and angle φ are unknown.
We know 10⁶≤n≤N. Use exact camera angles and time
T=Rγ, γ=πα, α=(3−√5)/2. Measure J=exp(T/2)|u(T,x)|²
at θ=iπ/3 for i=0,…,5.

1. Average opposite readings to get three values Ŝᵢ,
   i=0,1,2. Report no if any lies outside [.93,1.07].
2. For each, compute Yᵢ=P(1−Ŝᵢ) using the polynomial
   below. It undoes the leading sine squared in the deficit.
3. Report Fibonacci exactly when μ<0, where

       3μ=Σ Yᵢ−√(2 Σ_{i<j}(Yᵢ−Yⱼ)²).

Only the sign is needed. If the sum is negative, say yes.
Otherwise compare its square to the radicand.
Predict correct labels for **every** allowed input, even
with independent additive errors ≤1/(8N²) per J reading
and no knowledge of a positive lower bound for δ.
Arithmetic after measurement is exact.

## Why the picture should suffice

Write Q=kT, a=δ sin γ and r=a cos(θ+φ). The two sites
of each pair have phase offsets Δ=±r and incoming slope
sums ±ℓr with ℓ=2 cot(γ)/R, |ℓ|<.4. Use [457's
brightness bound](../457-nodes/PLAN.md#what-the-camera-sees)
with A=exp(−T/2), B=1+5(1−A)/16,
c=−1+17T/32−3(1−A)/4. Define

    D₀=B cos²Q−(k sin Q−c cos Q)²+c²sin²Q−A sin²Q cos²Q/4.

We have .222<A<.224, 1.242<B<1.244 and 0<c<1/64.
By [452](../452-native/PLAN.md#why-fibonacci) k|sin Q|
is below .566 at Fibonacci counts and above 2.2 otherwise.
Thus .90<D₀<1.245 at Fibonacci counts and D₀<−3.5
otherwise. For the lower bound on the first group,
use cos²Q≥1−(.566/400000)².

Average the two formulas in 457, including the slope term.
The true mean S satisfies

    k²(S−cos²r) = D₀ cos(2r)+U+E,     |E|≤81000/k≤.2025,
    U=B sin²r−A[1−cos(2r)+cos(4Q)(cos(2r)−cos(4r))]/32
             −cℓr cos(2Q) sin(2r)/2.

Use |cos(2r)−cos(4r)|≤6r² to get |U|≤1.31r²<.082.
Together |U+E|<.285. The additional measurement error
costs at most .02 on the k² scale. At Fibonacci counts
|1−Ŝ|≤1/16+(1.245+.285+.02)/k²<.063, so all pass the gate.

### Remove the main distortion

Use f(d)=Σ_{j≥1} bⱼdʲ with

    b₁=1,      bⱼ₊₁=2j² bⱼ/[(j+1)(2j+1)].

Then 2d(1−d)f″+(1−2d)f′=1. Consequently
f(sin²r) has second derivative 2 and equals r²
on |r|≤1/4. The series also works at negative deficits.
Let P keep terms through the smallest p≥1 with
.07^(p+1)/.93≤1/(8N²). This bounds the discarded tail.
Both f and P have derivative within .053 of one on
|d|≤.07 since bⱼ≤1/3 for j≥2 and (.93⁻²−1)/3<.053.

Under the gate, connect d=sin²r to 1−Ŝ and use the
mean value theorem. Along this segment
|1−f′(d)cos(2r)|<.172 since cos(2r)≥.875.
Hence Yᵢ differs from rᵢ²−D₀/k², on the k² scale,
by at most

    .172|D₀|+1.053(.285+e)+t.

Here e=t=0 for exact readings with the infinite series.
Use e=.02 for measurement and t=.02 for truncation.

### Read the smallest value

The ideal values come from a constant plus terms in
cos(2θ), sin(2θ). This curve has minimum −D₀/k²,
including when δ=0. Three samples determine any such
curve by interpolation with weights

    wᵢ(θ)=[1+2 cos(2θ−2iπ/3)]/3.

They sum to one and at most one is negative, by at most
1/3. The sum of absolute weights is at most 5/3.
Taking the minimum of the fitted curve gives μ above.
This minimum shifts by at most 5/3 times the largest
sample error, because every fitted value does. Thus

    |k²μ+D₀| ≤ (5/3)[.172|D₀|+1.053(.285+e)+t].

With exact readings and series this gives k²μ<−.14 on
the list, k²μ>1.99 off it whenever the gate passes.
With both allowances it gives <−.07 and >1.92.

The required order of brightness precision cannot improve
even with the whole image. Set N=2Fⱼ, Fⱼ≥10⁶ and δ=0.
Both Fⱼ and 2Fⱼ can report constant one with errors ≤37/N².
Indeed |k²(J−1)|<1.448 for the first. For the second
k|sin Q|<4·.566 by doubling, so |k²(J−1)|<5.6.
The second count lies strictly between Fⱼ₊₁ and Fⱼ₊₂.

## Try to break simpler versions

Keep the same three means but drop the polynomial and
use Yᵢ=1−Ŝᵢ. With fixed δ>0, φ=0, n=Fⱼ tending to
infinity, μ now tends to

    [4 sin²(a/2)−sin²a]/3 = 4 sin⁴(a/2)/3 > 0.

The false negative persists even with exact readings.
Also try just testing if the brightest pair mean exceeds one.

### Finite checks

Use j=31,35,36,40, then m=1,2, b=0,2,8,10,
then l=0,1,2. Take n=mFⱼ, N=2Fⱼ, δ=0 when b=0
and δ=2⁻ᵇ otherwise, φ=lπ/12. In this order save
96 rows to `tests.csv`.

    j,m,b,l,n,p,score,raw,peak,call,linear,bright

Check that all pass the gate. Use the centers from 457,
omitting E. Save k²μ, the same for the linear rule, and
k²(max Sᵢ−1) in units of 10⁻⁶ rounded down. Decide
signs before rounding. Give +1 for a certified yes,
−1 for a certified no and zero if unresolved. For peak
allow 81000/k+.02 either way, for raw multiply this
by 5/3, and for score multiply that result by 1.053.
These are tests of P itself, with the derivative bound
for P. Keep all misses. Predict

* all three rules resolved on all examples,
* call correct throughout, all three negative for m=2,
* bright positive for m=1 exactly when b=0 or l=2,
* linear positive for m=1 in those cases and also
  when b=10 and j≤35.

For each j above take n=Fⱼ+2 and N=2Fⱼ. Save
four rows to `controls.csv` in order.

    j,n,low,high,gate

Use lower and upper bounds on every reported pair mean
over the full ripple family. Start from
(1+cos(2Q)cos(2r))/2 using .875≤cos(2r)≤1,
and allow 1/k on either side. This covers the remaining
terms of 457 including noise, since |c|<1/64 and the
terms beyond order 1/k together cost less than 2/k².
Round outwards in units of 10⁻⁶. Predict gate=−1
(certified rejection) in every case. Give +1 if
certified to pass, zero otherwise.

### Independent replays

Use standalone standard Python calculations and verify
the scalar inequalities with rational bounds. The driver
uses Machin's formula, integer square root, direct
exponential and Taylor series, αn modulo one, the
averaged formula with U, a power sum and the symmetric
formula for μ. The checker uses π=4(atan(1/2)+atan(1/3)),
root bisection, reciprocal exponential, Fibonacci phase
errors (−1)ʲ((√5−1)/2)ʲ with doubling or shift,
small angles and doubling, the two individual formulas
from 457, Horner evaluation and the constant and two
trigonometric coefficients of the fitted curve. Use at
least 200 bits with explicit bounds for numerical errors.
Require certified rounding and signs. Leave disagreement
or uncertain rounding open. Check every row by default
with extra reporting under `--details`.
