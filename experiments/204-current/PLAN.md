# 204 · Can three imperfect density images certify a turn directly?

[201](../201-movies/) shows that two well-timed density images can
determine a band-limited pure state exactly in the free ring model.
It also shows there is **no** uniform positive error tolerance,
even if we have an entire movie. Here we seek an explicit robust
test of the winding near the two example states. We will estimate
the current from density alone without reconstructing any complex
wave coefficients.

## Prediction and scope

Use the same dimensionless time τ, angular coordinate θ and pure
state with mean intensity one as in [201](../201-movies/PLAN.md).
Restrict possible modes to **−3,−1,1,3**. Unknown entries can be
zero. The two reference lists in that order are

    A=(6,3,2,1)/√50,     B=(2,1,6,3)/√50.

Use density images at times 0,π/16,3π/16, calling them I, I₊, I₋.
Let f_d denote the complex Fourier coefficient at angular frequency
d using the exp(i d θ) basis. Suppose each coefficient at d=2,4,6
of each exact image is within ε of the respective coefficient
for one reference. The bound applies independently to each complex
difference in absolute value. For **ε=1/400** we predict that
every such wave has the same initial winding as that reference,
−3 for A and +1 for B. Try to break this claim with explicit
sampling errors, detuned timing and exposure intervals below.

This is a sufficient certificate near the selected references. It
does not bound the error for a general atomic state or model
evolution with interactions. It assumes the free dynamics and a
known angular band. The proof is unrelated to the convergence
of the damped nonlinear wave in [170](../170-settle/).

## Separate the average current from the integer

At the first image let I=|ψ|², J=Im(conjugate(ψ) ψ′),
K=|ψ′|² with prime denoting angular derivative and dot denoting τ
derivative. Write angle brackets for the average in θ. Let
μ=⟨J⟩ and κ=⟨K⟩. By Fourier orthogonality these are the mean
mode and mean squared mode with weights equal to squared amplitudes.
For a nonvanishing field its local phase derivative is J/I and

    W=⟨J/I⟩,           μ=⟨I (J/I)⟩.

Winding weights all angles equally. Mean current weights the phase
derivative more strongly where the density is high. In particular
A has W=−3 and μ=−11/5. B has W=1 and μ=1. There is no general
rounding rule from μ to W.

Under i ψ̇=−ψ″, differentiation and the product rule give

    İ=−2J′,       Ï=(4K−I″)″,       I K=J²+I′²/4.

For the first two identities one can compare the contribution of
two frequencies m,n. The temporal frequency of the product is
−(m²−n²), the angular frequency is d=m−n, and the corresponding
weights in J,K are (m+n)/2 and mn. The last identity follows
from the squared modulus of conjugate(ψ) ψ′.

Only temporal frequencies 0,±8 occur in the allowed band. Thus

    İ=4(I₊−I₋),     Ï=32(I₊+I₋−2I).

Write j=J−μ, k=K−κ. Their positive angular coefficients can
therefore be evaluated directly, with a=I₂,b=I₄,c=I₆,

    j₂=i (I₊−I₋)₂,       j₄=i (I₊−I₋)₄/2,      j₆=0,
    k₂=3a−2(I₊+I₋)₂,     k₄=−3b,                k₆=−9c.

The last two k formulas also follow from mn=−3 at d=4 and mn=−9
at d=6. The errors on j₂,j₄,u=k₂ relative to a reference
are at most 2ε,ε,7ε. Define

    S = I k − j² − I′²/4 = 2μ j + μ² − κ I.

Writing * for complex conjugation, the two coefficients needed are

    S₆ = −9c + ab + bu − 2 j₂ j₄ = −κ c,
    S₂ = u − 7a* b + bu* − 24b* c − 2 j₂* j₄ = 2μ j₂ − κ a.

Nonzero c and j₂ suffice to recover κ and μ. The procedure can
also use two other independent rows. We only require these two.

## Rigorous margins around the references

The two references have

    (a,b,c)=(.52,.30,.12),     u=1.08,       j₄=−.18,
    j₂=−.64 for A, +.64 for B,     κ=6.92 for A, 3.08 for B.

For a product of two coefficients with reference magnitudes x,y
and errors v,w, put P(x,v,y,w)=xw+yv+vw. This bounds the absolute
product change, including conjugated factors. From here a,b,c,u
in bounds refer to reference magnitudes. Use

    P₁=P(a,ε,b,ε),     P₂=P(b,ε,u,7ε),
    P₃=P(b,ε,c,ε),     P₄=P(.64,2ε,.18,ε),
    R₆=9ε + P₁ + P₂ + 2P₄,
    R₂=7ε + 7P₁ + P₂ + 24P₃ + 2P₄.

These bound the changes to S₆ and S₂. Solve first for the change
in κ, then in μ, taking μ,κ on the right from the reference.

    B_K = (R₆+κ ε)/(.12−ε),
    B_J = [R₂+4|μ| ε+κ ε+(.52+ε)B_K] / [2(.64−2ε)].

We require both denominators positive. The initial I and J then
differ pointwise from reference values by at most 6ε and B_J+6ε.

### Turn the current bound into a winding bound

At the references with x=cos(2θ), the common initial density is

    I₀ = 4(5+4x)(1+3x²)/50,
    (5+4x)(1+3x²)−4 = (x+1)(12x²+3x+1).

Thus its minimum is exactly .32 as the quadratic is positive.
We require 6ε<.32. For a reference the initial phase slope has
absolute value at most 7. Indeed with z=exp(iθ), A has factors
z⁻³,(2+z²),(3+z⁴). Their contributions have absolute values bounded
by 3,2,2 from the logarithmic derivative and the reverse triangle
inequality. B can be written as z (2+z²)(3+z⁻⁴) up to normalization,
giving the smaller bound 1+2+2. Keep 7 for both tests.

We also use the **average** inverse density. From the geometric
series for two conjugate factors with |q|<1,

    1/|1+q exp(iφ)|² = Σ_{r∈ℤ} (−q)^|r| exp(i r φ)/(1−q²)

for real q. Apply this to the factors with angles 2θ,4θ and
q=1/2,1/3. In the product average only indices (−2r,r) survive.
Absolute convergence justifies the product and integration. Hence

    ⟨1/I₀⟩ = (50/24) Σ_{r∈ℤ} (−1/12)^|r| = 275/156.

Since I≥(1−6ε/.32)I₀, the absolute change in W is at most

    B_W = (B_J + 48ε) (275/156) / (1−6ε/.32).

This uses (J−J₀−(J₀/I₀)(I−I₀))/I for the pointwise change
of phase slope. The winding is an integer, so B_W<1 already
suffices. In fact ψ(θ+π)=−ψ(θ) forces **odd** winding since a
continuous phase changes by the same odd multiple of π on each
half. Therefore even B_W<2 suffices with this strict band assumption.
We will report both comparisons, using the stronger B_W<1 for
our primary prediction. Test also replacing 275/156 by the looser
upper bound 1/.32.

## Acquisition controls

Take 13 equal, contiguous angular bins. An ideal image reports the
mean normalized density in each bin. Form their discrete Fourier
coefficients at the centers and divide by sinc(dπ/13), where
sinc(x)=sin(x)/x. This recovers the original coefficients since
−6 through 6 are distinct modulo 13. For 2≤d≤6,
sinc(dπ/13)≥1−(6π/13)²/6>1/2. Use π<22/7 for bounds.

For each image allow these errors simultaneously.

* Each bin mean has an independent absolute error at most ξ=2⁻¹².
  After division the error per coefficient is bounded by 2ξ.
* The centers of all 13 bins in one image have a common unknown
  angular shift of at most α=2⁻¹⁵ radians.
* The exposure is a uniform time average of half-width w≤1/200.
  Its center time differs from nominal by at most δ+η τ where
  δ=2⁻¹⁶ and η=2⁻¹⁵. This allows both clock offset and a relative
  time scale error. The assumed free model extends over the full
  exposure, even before the nominal time zero.

At each d the sum of absolute weights in the density coefficient
is at most one by Cauchy–Schwarz and normalization. The angular
shift therefore costs at most 6α, timing at most 8(δ+3πη/16).
Averaging a temporal frequency ±8 multiplies it by sinc(8w),
costing at most 32w²/3. These multiplicative factors have modulus
at most one, so the separate bounds add. Put

    E = 2ξ + 6α + 8[δ + 3(22/7)η/16] + 32w²/3.

If the observed deconvolved coefficients are within r of the
reference, use ε=r+E. In particular an image sequence from either
true reference must have r≤E. Any allowed state that could give
those observations then satisfies ε≤2E. We predict 2E<1/400.
This tests **all** errors in these intervals through deterministic
bounds. No distribution of errors is assumed.

## Tests and rejection

1. In `margins.csv` compute the bounds for A,B at ε=0,1/1000,
   1/640,1/512,1/400,1/320,1/300,1/256,1/200,1/128,1/100 and
   2E. Record tests against 1 and 2 for both inverse density
   estimates. Find the largest integer r in 0,…,10000 with
   ε=r/10⁶ passing each inequality, checking the next integer.
   Each bound is increasing here because all positive terms in
   its numerator increase and the denominators decrease. We
   predict the primary B_W<1 at 1/400 for both and failure of
   that test by 1/200. A failed bound leaves the actual winding
   uncertain by this calculation only.
2. In `controls.csv` verify all current and derivative identities
   for both reference lists and each list with the signs of the
   modes reversed. Test independently the density floor identity,
   phase-slope allowances, reciprocal mean and all contributions
   to E. Find the effect on both certificates when each of
   ξ,α,δ,η,w is multiplied by eight separately. Also test doubling
   all five together. Contrast the three chosen times with
   0,π/8,π/4, which cannot separate the two examples even with
   perfect measurements. Verify the frequency separation at 13
   bins and the collision at 12.
3. Include controls with normalization understood, in the stated
   order of modes. For (0,2,1,0) and (0,1,2,0), every image
   agrees for both lists but the windings differ. For (1,4,1,0)
   the carrier exp(−iθ) multiplies 4+2 cos 2θ and J=−I at
   τ=0. The centered rows of j and I are then proportional.
   For (5,3,1,15) expect j₂=0 but j₄≠0 and c≠0. The chosen
   two equations fail there even though the fourth and sixth
   harmonics would determine the current. Check all identities
   also on (1,i,2,−i) to challenge conjugation and signs.
   These controls test the algebra, with no claim of a robust
   certificate beyond the two references.

Use rational arithmetic and two independent calculations.
A discrepancy in the bounds, signal model or current inversion
withdraws the corresponding conclusion. The certificate is about
one initial winding in the ideal free model. Mixed states,
unmodeled angular harmonics, changes in the angular calibration
within an image, and interaction effects remain outside its scope.
