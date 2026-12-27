# 229 · How many input harmonics are actually needed?

Take exactly [227's continuum wave and norms](../227-transition/PLAN.md), assuming its proof and prerequisites. Impose one extra condition. The real perturbation b in the imaginary velocity must be a **trigonometric polynomial through index M**, with frequencies j/4, |j|≤M. This is a cutoff on the launch only. The wave continues to obey the full nonlinear equation.

## Predictions

Let C=C₁/₂ as in [225](../225-halforder/). At order 1/2, write M_min(ρ) for the least M permitting any winding below −2 under the constraint ‖b‖₁/₂≤ρ. Then

    ρ⁴ log M_min(ρ) → C².

The same limit holds for the least M permitting any one prescribed finite walk that visits W<−2. Here and below this means a unit-step walk from 0 to −1, every event simple and at its own distinct time. Natural logarithms are used.

Add a peak limit A≤c/ρ. For c≥C√2 the same limit holds. For C<c<C√2 the limiting bandwidth cost increases to

    c⁴/[4(c²−C²)].

At c=C any successful sequence must have ρ⁴ log M→∞. For c<C eventually no M suffices, by 217.

More generally let σ=1/2+δ and take

    ρ→0,     δ≥0,     δ/ρ⁴→ℓ≥0,    ρ⁴ log M→Λ≥0.

For finite ℓ define

    D=4[1−exp(−2ℓΛ)]/ℓ     (ℓ>0),      D=8Λ     (ℓ=0).

Allow Λ=∞ by taking the increasing limit. If ℓ=∞ the exclusion of 227 applies.

* D<8C² rules out W<−2 for sufficiently small ρ, without any extra peak limit.
* D>8C² gives the limiting infimum of ρA as

      C / √[(1+√(1−8C²/D))/2].

  Both the unrestricted excursion and each fixed walk reaching that depth have this cost. The upper construction applies to every fixed walk. For D=∞ use the limit.
* At D=8C² only a necessary lower bound C√2 on the limiting peak cost is claimed.

Thus for 0<ℓ<1/(2C²), without a peak cap, the least bandwidth satisfies

    ρ⁴ log M_min(ρ) → −log(1−2ℓ C²)/(2ℓ).

## Lower bound

For finite Λ the Fourier estimate is

    ρ⁴ K_M(0) → D,     K_M(y)=Σ_{|j|≤M} (1+j²/16)^(−σ) exp(ijy/4).

This is the integral comparison of 227, including bounded M and Λ=0. If Λ=∞,ℓ>0 it tends to 4/ℓ, and if both Λ=∞ and ℓ=0 it diverges by comparison with every fixed exponential scale. In that last case the order-half lower bound in 217 suffices.

For finite D every admissible peak has ρA≤ρ²√K_M(0), hence is bounded in the required scaling. In the lower argument of 227 the dual norm squared for averaging two separated samples, now restricted to these modes, is [K_M(0)+K_M(2τ)]/2. The off-diagonal term stays bounded uniformly. Exactly as there, take x equal to the order-half norm of a weak limit of b/ρ along a successful subsequence. The low modes first fixed, then increased, give

    C ≤ x liminf ρA,       C² ≤ x²(1−x²) D/2.

This requires D≥8C², with equality only at x²=1/2. For D>8C² take the larger allowed x to obtain the stated lower bound. At order 1/2 a peak cap requires x≥C/c. Maximizing x²(1−x²) on this restricted interval gives the two stated lower limits for ρ⁴ log M. At c=C only x=1 could meet the cost, impossible when D is finite.

## Choose space for the finer pulses

Suppose D>8C². Fix a budget c strictly above the stated peak cost. Select finite 0<L<Λ with

    D_L=4[1−exp(−2ℓ L)]/ℓ     or     8L at ℓ=0

still above 8C² and giving cost strictly below c. This leaves a fixed gap in the exponent. Choose x slightly below the larger root of x²(1−x²)=2C²/D_L so that C/x<c and x²+2(C/x)²/D_L<1. Construct the background b₀ of 227 using this particular L and near-optimal p. In that proof we can choose p to be a fixed even trigonometric polynomial. Indeed truncate a smooth choice and correct B using the constant direction, then normalize to x. Convergence in the half-order norm and strict margins permit this. The full b₀ therefore has degree at most N=ceil(exp(L/ρ⁴)) for sufficiently small ρ.

Apply the moving-center equations and uniqueness proof of 227 unchanged. In particular at the exact event (T,X) of the background w, the spatial derivative of its real part vanishes and the exact curvature identity holds. For the subsequent order construction use the same profiles, m=ρ⁻³ and λ=ρ³, but fix ε>0 so small that (1+2ε)L<Λ and use

    h=N^(−1−ε),     J=floor(N^(1+2ε)) ≤ M.

The final perturbation is b₀ plus the Fourier projection through J of the order-setting velocity η in 227. The projection does not increase the σ norm. Two things need proof. Is this gap in scales sufficient for all the event times? How much does the discarded Fourier tail change them?

## Remove the highest frequencies

Use E for any factor N^o(1), which absorbs fixed powers of 1/ρ, all fixed-order derivatives of the unscaled profiles and their unscaled support radii. For fixed integer r>1 the r-th spatial derivative of η therefore has L¹ norm at most h^(1−r) E, by scaling. Integration by parts in each coefficient and summing over the tail gives

    ‖η−η_{≤J}‖∞ ≤ (Jh)^(1−r) E.

Choose fixed r with ε(r−1)>4(1+ε). Then the discarded velocity is o(h⁴) uniformly. This preserves the strict peak margin. In the damped integral representation relative to w, using the truncated velocity changes the free term Z₀ and each of its first spatial and temporal derivatives by o(h⁴) through time 13. Indeed the primitive is a half interval integral over bounded length and its first derivatives are endpoint evaluations. Thus all free estimates and cone remainder bounds of 227 persist, including C₁=O(h²E), C₁,t and C₁,y both O(hE). No estimate of the velocity tail's derivatives is needed. The two untruncated primitives and their disjoint supports still give all leading terms.

## Keep only the powers of N actually needed

On [0,13] we have the following bounds for the background w. There is no dependence on h.

| Derivatives | Upper bound |
| --- | --- |
| First, both components | E |
| Second, both components | N E |
| Second, real component | E |
| Third, real component | N E |

To prove these bounds apply the damped formula of 217 to w relative to the unchanged smooth wave u. The velocity change is O(1/ρ) in peak, and its derivative is O(N/ρ) by summing the kernel coefficients with the frequency factor. The free integrals have the stated first two bounds by their endpoint formulas. They are imaginary. The source G stays bounded by the common wave estimate. Hence first derivatives of w are bounded by E, giving G_x and G_t bounded by E. Integrating G_x along the endpoint rays gives C_xx,C_tx=O(E) for the cone remainder, and C_tt=C_xx+G. This proves both second-derivative estimates, including the improved one for the real component. Now G_xx=O(N E) by the second-derivative and squared first-derivative bounds. Use the same endpoint formulas with G_xx for C_xxx,C_txx. Differentiating the equation for C recovers C_xtt,C_ttt. No third derivative of the imaginary free field enters the real bounds.

As in 227, all final zeros lie on the real graph t=T_h(y) at |y−X|≤hE, using the O(hE) difference of the two imaginary graphs and the lower slope bound on the background graph. On this interval, enlarged to include the scaled plateau, the improved estimates give

    T_h−T=O(h²E),           T_h′=O(hE).

Here the vanishing Re w_x and the real second derivative bound suffice, together with the cone bounds and V=Re w_t(T,X) bounded away from zero. Write z=(y−X)/h. Then (T_h−T)/h and its z derivative are O(hE).

The scaled imaginary graph and its z derivative equal those predicted by 227 up to O(h N E). In detail,

* Taylor expansion of the imaginary background divided by h uses the second-derivative bound N E. Expanding its first spatial derivative uses the same bound. Factors multiplying T_h′ use the first-derivative bound E.
* The two incoming profiles use the shifted arguments z±(T_h−T)/h, giving O(hE) scaled errors in value and derivative. The free tail is o(h⁴) before division by h. The scaled cone errors in both comparisons are O(hE).
* In Re C₁,y/h the shift of the two rays changes w by O(hE) by the first-derivative estimate. All endpoint overlaps, profile shifts, Taylor errors in the source and the free tail give at most O(hE) by the same calculation as 227. No differentiation of the shifted source is needed.
* For the slope of the real graph the term Re w_x/h equals K₁ z up to O(h N E) by the improved real third derivative bound and T_h−T=O(h²E). The real denominator changes by O(hE). Thus on the plateau we again have

      T_h′(X+hz)/h = −d₁ λ L₁′(z)/(4V) + O(h N E).

These errors are O(N^(−ε+o(1))), smaller than every fixed power of ρ. Hence the root counts, signs and timing proof of 227 carry through for the projected perturbation. It respects the hard cutoff and both strict margins. This proves the upper statement. To recover the least M limits, choose any Λ strictly above the claimed threshold and set M=ceil(exp(Λ/ρ⁴)). The peak cost bound there is strictly below the allowed c whenever that cap is imposed. Conversely, any smaller limiting bandwidth along a subsequence violates the lower argument. No monotonicity of the wave response is needed, since the permitted input classes are nested.

## Exact tests and rejection

Use two independent exact implementations. Read order-64 half-order cost bounds from 225. Use rational endpoints and record final enclosures outward to 96 binary fractional places.

* In `thresholds.csv` use g=ℓ/ℓ★ equal to 0,1/4,1/2,3/4,1, and r=c²/C² equal to 5/4,4/3,3/2,2,4. Put k=r²/[4(r−1)] below r=2, k=1 thereafter. The normalized threshold Λ/C² is k at g=0. For g>0 solve D=8k C². The result is −log(1−gk)/g when gk<1. Otherwise no finite Λ reaches the threshold. This also follows from maximizing x²(1−x²) under x²≥1/r. Compare both formulas for k, and verify monotonicity in each parameter including the flat part. Expect at g=3/4 the first finite answer among these r at 3/2. At g=1 all five should lack any finite answer. Predict the unrestricted order-half bandwidth threshold between 2 and 4.
* With z=gk/(2−gk) evaluate the positive logarithm by 2Σ_{j=0}^{127} z^(2j+1)/(2j+1). Bound the omitted series above by 2z²⁵⁷/[257(1−z²)]. Require the enclosures for the normalized finite answers to have width less than 10⁻¹⁶. Compare to keeping only the linear term gk for −log(1−gk), predicting an underestimate for every finite answer at g>0.
* In `scales.csv` take ε=1,1/2,1/8,1/32,1/128 and find the smallest integer r>1 with ε(r−1)>4(1+ε). Verify the scaled error exponent 1+ε−1>0 and the tail exponent for this choice. Test one less derivative and replacing J by floor(N^(1+ε)). Both should fail the strict tail comparison. As a further control, permit only an O(N² E) bound for the third real derivatives and check that h N² fails to decay for all tested ε.
* Record comparisons in `controls.csv`. These tests concern the derived asymptotic constants and sufficient exponent margins. They provide no estimate of the smallness threshold or finite launch widths. Preserve misses. A failure of the derivative or projection estimates withdraws the upper result independently of the numerical controls. A failure of the two-site or curvature arguments withdraws the lower result.
