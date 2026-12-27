# 208 · Can a faint unseen mode hide extra turns?

[204](../204-current/) restricts the angular spectrum to
S={−3,−1,1,3}. What if we can only bound the mass outside this
set? We predict two opposing results.

1. At any finite list of rational multiples of π, an arbitrarily
   faint collection of modes outside the band can hide arbitrarily
   many extra turns. This remains true even if we inspect **every
   angle exactly** at those times under free evolution.
2. With the imperfect camera from 204, a bound on the gradient of
   the unseen part can protect the original inference. We include
   a small repulsive interaction. Our sufficient condition will
   distinguish a single leaking mode from many modes with the
   same total mass. The required gradient to upset the inference
   should grow at least inversely with the unseen amplitude.

We use mean square with normalized angular measure dθ/(2π) for
all norms except the maximum norm. Assume a single smooth complex
state of norm one on the unit angular circle, with the time units
of [201](../201-movies/). Write z=exp(iθ). Decompose its initial
values as

    ψ = sqrt(1−δ²) φ + χ,

where φ is the normalized projection on S and χ uses only the
other modes. Define δ=‖χ‖₂<1 and Γ=‖χ′‖₂. Winding means the
initial winding when the wave is nonzero at every angle.

## Hide whole turns from the clocks

Use as φ either A or B of 204. With 0<r<1 and integer |h|>6 put

    ψ(z) = φ(z) b_r(z^h),        b_r(w)=(r−w)/(1−r w).

On the unit circle the numerator and denominator of b_r have
equal length and never vanish. Shrinking r continuously to zero
shows that this factor adds h turns. By expanding the denominator,

    b_r(w) = r − (1−r²) Σ_{j≥1} r^(j−1) w^j.

The coefficients decay geometrically for each r. All translated
copies φ(z) z^(jh) have disjoint mode ranges. Hence δ²=1−r² and
the projection is exactly rφ. δ can be arbitrarily small.

Under free evolution each product with mode m at time τ carries
the phase multiplier

    exp(−i m²τ) exp(−i 2mjh τ) exp(−i j²h²τ).

For τ=Aπ/P in lowest terms suppose P divides both 2h and h².
The middle phase is independent of m in S since differences of
two m are even. The last phase is unchanged on replacing j² by j
since j(j−1) is even. Thus all copies recombine to multiply
the freely evolved φ by b_r(ζ z^h) for some |ζ|=1, with no
intensity change. The same reasoning applies to every integer
multiple of τ. This suffices for any finite set of such clocks
by taking h a sufficiently large multiple of their denominators.

In particular h=8 should fool the whole clock jπ/16 of 204.
Taking h=56 should fool jπ/7, jπ/8 and jπ/16 together. We do
not claim these divisibility conditions characterize all possible
coincidences.

### What the unseen part costs

The mass of copy j≥1 is δ⁴ r^(2j−2). Its normalized mean and
mean squared frequency are respectively μ+jh and
κ+2μjh+j²h² in the notation of 204. Summing the geometric series
and its first two derivatives gives

    Γ² = κ δ² + 2μ h + h² (1+r²)/δ².

Consequently δΓ→√2 |h| for fixed h as r→1.
An arbitrarily small mass can therefore come with a large
derivative. A single extra Fourier mode of norm δ has sup norm
δ and could not by itself do this to the winding of these
references as δ tends to zero.

If we give up exact equality but use the 13 finite angular bins
of 204, the timing restriction disappears for the free equation.
The L² distance between evolved ψ and φ is always

    sqrt(2−2r) ≤ δ+δ²

by unitarity and orthogonality. Their intensities differ in L¹
by at most twice this amount by Cauchy–Schwarz. So every bin mean
differs by at most 26(δ+δ²), uniformly in time, including during
exposures. This tends to zero even with the extra turns. A fixed
nonzero measurement tolerance for arbitrary preparations with
only an RMS tail bound is therefore impossible.

## Protect inference when the gradient is bounded

For any smooth periodic f,

    ‖f‖∞² ≤ ‖f‖₂² + 2π ‖f‖₂ ‖f′‖₂.

Indeed the difference between maximum and minimum of |f|² is
at most half the total variation on a circle. Now apply
Cauchy–Schwarz to the integral of |f f′|. In particular

    ‖χ‖∞² ≤ δ²+2πδΓ.

Suppose the normalized ideal free projection φ meets 204's
coefficient comparison to a reference at tolerance ε and passes
its odd winding test. Its true initial intensity is bounded below
by .32−6ε. If

    δ²+2πδΓ < (1−δ²)(.32−6ε),                           (1)

a straight interpolation adding the tail cannot vanish. This
protects the winding even when the full initial state need not
have odd winding a priori. The parity argument applies to φ before
we restore χ.

For the free evolution at fixed acquisition error, ε can be
bounded independently of Γ. Thus for δ→0 and a small fixed
coefficient error, a wrong winding requires Γ of order at least
1/δ. The examples above attain this order. We make no sharp
constant claim.

### A bound that also controls weak interactions

Use the dimensionless single-field equation

    i ψ_τ = −ψ″ + g |ψ|² ψ,           g≥0 constant.

This is the repulsive cubic equation on the fixed ring with no
obstacle. A spatially constant potential can be removed by a
time-dependent phase. We do not claim a particular gas realizes
a stated g. Work on |τ|≤T=3/5 to include the three 204 exposures
with all its nominal uncertainties. The exact free case uses g=0.

Denote the sum of absolute Fourier coefficients by F(f).
A product's coefficients are convolutions, hence F(ab)≤F(a)F(b).
The free evolution preserves F and the L² norm. Several independent
conditions imply F(χ)≤β:

* If at most q modes lie outside S, take β=√q δ.
* If a gradient estimate is available, take
  β²=2δ²+2πδΓ. Indeed Cauchy–Schwarz gives

      F(χ)² ≤ (δ²+Γ²/a²) Σ_{m∈ℤ} 1/(1+(m/a)²)
            ≤ (δ²+Γ²/a²) (1+π a)

  by comparison with the integral on both half-lines. Choose
  a=Γ/δ when δΓ>0. For Γ=0 the tail is constant and F(χ)=δ.
  For δ=0 it vanishes.

Since F(φ)≤2, the initial F norm is at most B=2+β.
In the integral equation using the free propagator,

    F(ψ(τ)) ≤ B + g ∫₀^|τ| F(ψ(±s))³ ds

with the sign chosen for the given direction. Comparing the
right side to the solution of y′=g y³ gives

    F(ψ(τ)) ≤ B / sqrt(1−2gT B²),        2gT B²<1.

For completeness the cubic integral map on continuous paths
of Fourier coefficients in ℓ¹ is a contraction on a short
interval in the ball of radius 2B. Use Lipschitz constant
3(2B)² for the cubic there and a short enough time. The bound
above continues this solution through T. For smooth initial data
the spatial second derivative stays continuous as well. The
weighted absolute sum Σ m² |c_m| uses the product estimate
(m₁−m₂+m₃)²≤3(m₁²+m₂²+m₃²), so its integral inequality has
linear coefficient at most 9g F(ψ)². One can first solve locally
with this extra norm and then use the bound to continue. Thus
differentiation and integration by parts give constant mass one.

Let φ_free be the free solution starting at φ. Since
‖|ψ|²ψ‖₂≤F(ψ)²‖ψ‖₂, the same integral equation gives

    ‖ψ(τ)−φ_free(τ)‖₂ ≤ e = δ+δ² + g T B²/(1−2gT B²).

The density error is at most 2e in mean absolute value at
each time. To compare any deconvolved harmonic of the 13 bin
means, first take the absolute value of the difference of
their discrete Fourier sums. Its normalization 1/13 cancels
the factor 13 from taking **means** within bins, so it costs
at most 2e. This uses the bins as a complete partition, including
the common angular shift. The same holds under exposure averaging.
Deconvolution costs at most a factor two as in 204. There is no
band assumption on the extra density harmonics in this step.

Thus the observed deconvolved coefficients differ from those
of the ideal three free images of φ by at most E+4e, with E from
204. If the observations differ from the ideal reference by at
most r, use ε=r+E+4e. For all observations of a reference with the
same upper allowances, one may use ε=2(E+4e), including when
the interacting launch also has an allowed tail around the
reference's normalized projection.

The final initial-winding check can use (1) or the sharper of
the available upper bounds on ‖χ‖∞², including β² itself.

## Exact tests and rejection

Use the stated mean-square convention throughout. Carry rational
arithmetic, allowing exact pairs of rationals for a+b√2, and
the bound π<22/7. Record failures including the specific direction
and clock rather than changing the postulated spectrum.

1. In `aliases.csv` use both A,B, h=±8,±16,±56 and
   r=1−2⁻ᵏ for k=1,6,13,25,61. Check the winding, outside
   mass δ² and derivative Γ² including both cross-term signs.
   Confirm δ²Γ²/(2h²) is within 1% of unity for k≥13. Confirm
   each phase coefficient at all jπ/P for P=7,8,16 using the
   divisibility conditions above and independently testing
   the phase increments through a complete residue period in
   the copy index. Expect P=16 and P=8 to pass for each h.
   At P=7 expect only ±56 to pass this phase test.
   Failure of a phase test alone need not imply different
   intensity profiles.
2. In `controls.csv` deliberately move off the cadence. At θ=0,
   τ=π/32,h=8 the last phase is one and the middle phase is
   (−i)ʲ on m=−3,1 and iʲ on m=−1,3. For the two groups of
   modes let V,W be their unnormalized free sums respectively.
   Then V conjugate(W) is 12+10√2 with imaginary part −8√2
   on A, +8√2 on B. The factor for V is
   q=b_r(−i)=[2r+i(1−r²)]/(1+r²), that for W its conjugate.
   The density change is 2 Re[V conjugate(W)(q²−1)]/50.
   Predict it is nonzero for every k above. For B the sign
   should always be negative. For A expect negative at k=1
   and positive from k=6 on. Check the shifted camera as a
   **different** test from the uniform finite-bin bound.
3. Also verify in `controls.csv` the camera E of 204 by
   recomputing its five terms and checking T covers all exposure
   intervals. For any δ≤2⁻¹⁶ show β=1/2 suffices if either
   q≤2³⁰ or δΓ≤1/26. Test that increasing q by one at maximum
   δ would lose this specific Cauchy–Schwarz comparison, even
   though it might still give a valid winding forecast.
4. In `margins.csv` take β=1/2, δ=2⁻ᵖ with p=10,12,14,16,20,
   and g=0 or g=2⁻ⁱ for i=11,…,17. Include δ=0,β=0 with
   the same couplings. Use ε=2(E+4e) and the odd-winding
   bounds in [204](../204-current/PLAN.md#turn-the-current-bound-into-a-winding-bound),
   using its average inverse density estimate for each reference.
   Recompute the formulas for both B_W from scratch. Require
   β² < (1−δ²)(.32−6ε) and B_W<2 within the hypotheses there.
   Also record B_W<1 separately and any failure of a positive
   denominator. Predict success for δ≤2⁻¹⁶ with g≤2⁻¹⁴,
   for either reference. At the corner δ=2⁻¹⁶ and g=2⁻¹³
   expect the odd-winding test to fail for A but still pass
   for B. This prediction used the thresholds already known
   from the scored tables of 204.

Use independently derived integer or rational comparisons. The
argument for monotone extension of the positive corner to smaller
bounds is that B_W increases with ε, all contributions to ε are
nondecreasing in δ,β,g and the lower bound on initial intensity
decreases. Keep a failed sufficient estimate separate from an
actual incorrect winding. An unresolved phase, convergence or
error argument withdraws only the dependent claim. The role of
a frequency restriction here resembles [195](../195-bands/) in
limiting concentration of a small mean-square error. Here we
ask what winding an image can determine for a different equation,
without asserting anything about zeros of a subsequent trajectory.
