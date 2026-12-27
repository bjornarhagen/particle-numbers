# 189 · Does the crossing stay simple away from symmetry?

[183](../183-slips/) located a unique transverse zero in the [156](../156-persist/) launch

    u_tt + ½ u_t = u_xx + (1−|u|²)u,     L=8π,
    u(0,x)=1,   u_t(0,x)=i[2 sin(x/4)+sin(x/2)].

Change its velocity by a smooth complex periodic function v, keeping the initial field fixed. Write U for the resulting wave. Can we still show there is exactly one zero for all time? Can we predict where it goes? We require the complete successful 156 and 183 replays.

## Forecasts and selection

Predict exactly one simple zero of negative orientation for **every** sup norm ‖v‖∞≤2⁻³², with no symmetry or derivative restrictions. If the estimates fail, also test smaller perturbations. Test all integer powers p from 28 to 44 with bound δ=2⁻ᵖ. Expect failure of these estimates at p=28. Compare a uniform-in-time error test to a step-by-step test. The archived 156 bound at p=32 and the 183 margins motivated the range. A failed estimate need not imply a failed solution.

For ε of either sign with 0<|ε|≤2⁻⁴⁴ consider v=ε q with

    q = i [a sin(x/4) + b cos(x/4)],      |a|+|b|≤1.

Predict that the ratios of the shifts to ε in time and space are within .01 of −2.212 a and −.345 b respectively. Use position x near zero with a signed coordinate on the ring. In particular increasing the sine amplitude should move the event earlier, while a positive cosine component alone should move it to negative x. Report separate checks for (1,0), (0,1), (1/2,±1/2), including reflected inputs. Repeat the displacement estimates at powers p=32,36,40 as stress tests, using |ε|≤2⁻ᵖ.

A binary64 pilot informed the two numbers. Use 512 then 1024 equidistant sites starting at 0 and the usual centered difference with k=ceil(2T/(L/n)) steps of size d=T/k to T=4.8707084491. Start the old layer at one minus d(1+d/4) times the initial velocity. For each separate direction at amplitudes ±10⁻⁴ difference the final fields at x=0 and divide by 2·10⁻⁴. The sine response there was about −.83454 then −.83444 and the cosine response about .04152i then .04146i. Dividing by minus the respective derivatives −.377314 and .120194 of the unperturbed event suggested these signs and magnitudes. The pilot supplied no certified data.

## Uniform stability without symmetry

For ‖v‖∞≤δ the RMS is at most δ. Repeat the [156 error recursion](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping) starting at δ. Compare each resulting bound Y_j to 1/4096. Stop the corresponding trial on failure. Require all 208 steps and the established 156 terminal protection. Every position error |U−w| on step j, including all intermediate times, is at most E_j=5Y_j. To exclude zeros on all boxes of 183 require E_j below both margins margin80/2⁸⁰ on step j. Those positive margins had already subtracted an allowance for u−w. Test separately whether the maximum E_j is smaller than the smallest margin anywhere.

On the axial strip (step 78 and |x/4|≤2 atan(1/256)) write E=E₇₈. Along the two families of characteristics as in 183, the initial combinations for U−w now equal v. Since Y_j is nondecreasing, on the first 78 steps require the bound

    D = δ + 4·149 E + 28·26·10⁻¹⁵ + E/4

on the errors in either first derivative. The radius bounds of 156, time integral of the damping kernel and full residual estimates of 183 justify this choice.

Use θ=x/4, local time σ=16t−77 and the M and axial bounds in 183. Write V=−strip_time_max>0, S=strip_angle_min/4>0, so −Re w_t≥V at θ=0, Im w_x≥S throughout the strip. Define

    A=V−16 M₁₁/128−D,       B=S−D,
    C=M₀₂/(4·128)+D,          F=16 M₁₁/128+D.

Then −Re U_t≥A, Im U_x≥B, |Re U_x|≤C and |Im U_t|≤F. This follows by extending from θ=0 using |θ|≤1/128 and the exact symmetry of w. Require A,B positive and AB>CF. On the two spatial sides require 4S/129>E using 2 atan(1/256)>1/129. On the two time faces require opposite real signs (+ then −) using the axial polynomial values and the allowance E+M₀₂/(2·128²).

For each t the imaginary part therefore vanishes at exactly one interior x(t). The derivative of the real component there is det(U_t,U_x)/Im U_x<0. It crosses zero exactly once with negative orientation. This and the exclusions establish the global count. If t₀ is the exact event time of 183, the new shifts satisfy

    |Δx| ≤ X = E/S,
    |Δt| ≤ T = (E + 1.3·10⁻¹³ + M₀₂ X²/32)/V.

Indeed the imaginary part of w is zero on the axis and increases with derivative at least S. Compare real values of w at the shifted event, on the axis at that time, and on the axis at t₀. Use Re w_x=0 there and |w_xx|≤M₀₂/16.

## Certify the direction of motion

To avoid subtracting almost equal approximations, study z=(U−u)/ε directly. Let Df denote the real derivative of f(y)=(1−|y|²)y. Then

    z_tt+½ z_t−z_xx = H z,      H=∫₀¹ Df(u+r(U−u)) dr,
    Df(w)ξ = (1−2|w|²)ξ−w² conjugate(ξ).

Use a separate reference ξ for each unit direction, with ξ(0)=0, ξ_t(0)=q. Use 78 steps at rate 16 through the event and the same time degree 16, scale Q=2⁸⁰, and Fourier convention as 156. Use modes |l|≤80 for ξ and all |l|≤128 of w. For sine, the scaled first row in σ is ±Q/32 in modes ±1. For cosine factor out i so both coefficients are Q/32. All coefficients before restoring the prefactor are real. Other modes of that first row vanish.

Construct the residual

    R = ξ_tt+½ ξ_t−ξ_xx−ξ + 2|w|²ξ + w² conjugate(ξ).

Apply the same rounding rule and joins in local time as 156 with the linearized cubic above. In the cosine case reversing the modes for the conjugate of ξ includes a minus sign after taking out the common i. Keep the full residual through time degree 48 and modes ±336. Use the integrated Parseval bound I of 156 for R in units of 1/(16Q³). Also let M be the sum of all absolute coefficients of ξ on the step after dividing by Q.

Use the same Y norm and growth multiplier as in 156 for z−ξ. Both U and u are within E_j of w. Thus every point in H's integral is in the segment-radius bounds of 156. Its derivative bound after adding the same scalar (α²+m²) times the identity also holds after averaging. The difference in the equation for z−ξ is

    H(z−ξ) + (H−Df(w))ξ − R.

On the radius seven disk, ‖Df(y)−Df(w)‖≤42|y−w|. Use the 156 recurrence starting at zero with the integral entry replaced by I+42 E_j M/16 on each step and the same rounding up to multiples of 2⁻¹²⁸. Write Y* for the final bound. This is a linear comparison with a known H, so the 1/4096 cap is needed only on the original comparisons to w.

Let t₋=4.8707084490 and L₁ bound |ξ_t| on step 78 from the absolute time-derivative coefficient sum. At the original zero the error in z relative to ξ(t₋,0) is at most

    e = 5Y* + 2·10⁻¹⁰ L₁.

For general a,b use a ξ_sine+b ξ_cosine. H depends on the direction, but the growth and coefficient estimates are uniform. Decompose z into responses to the two velocity directions using this same H for both, or use the combined residual bound. Thus the corresponding e can be taken as |a|e_sine+|b|e_cosine.

## Invert the local two-dimensional measurement

Let J be the real Jacobian of U averaged along the segment from (t₀,0) to the new zero in (t,x) coordinates. At (t₀,0), u_t is real and u_x imaginary by symmetry. Use J₀=diag(−.377314,.120194). Take r₀ as the maximum deviation of the two axial derivatives in 183's `nodes.csv` from these diagonal entries. A row-sum bound for J−J₀ is

    r = r₀ + 2(D+10⁻¹⁰) + 256 M₂₀ T + 4 M₁₁ (X+T) + M₀₂ X/16.

Here we compare U to w along the segment, w to its value in derivatives at the original event, then w to u there. The strip is convex in these coordinates.

Write p=−J₀⁻¹ ξ(t₋,0), interpreting complex values as real pairs. By the integral mean value identity J (Δt,Δx)ᵀ/ε=−z(t₀,0). Since ‖J₀⁻¹‖∞<9, require 9r<1 and bound the maximum error of the two shift ratios from p by

    9(e+r‖p‖∞)/(1−9r).

Use separate basis bounds and the triangle inequality to test the uniform forecast. Include a sign check by reflection x↦−x and conjugation, taking b to −b. A pure sine perturbation preserves symmetry and pins x exactly at zero. For the cosine component reversing ε must preserve event time and reverse position. These checks do not assert exact linear dependence on amplitude.

## Evidence and rejection

Save the perturbation and exclusion bounds in `stability.csv`, both tangent references with stepwise residuals in `tangent.csv`, the inversion and signed predictions in `shifts.csv` and the directional and stress comparisons in `controls.csv`. Use integers and rational arithmetic throughout the tests. Reconstruct every comparison, including all time and spatial truncation tails, using an independent checker. A fast audit may use the stored residual integrals. Only full replay can certify them. The original 156 and 183 certificates remain prerequisites.

A failed required bound withdraws the corresponding conclusion. The forecasts apply to sup norm perturbations in the first test and to the specified harmonic directions in the second. They do not assert that small RMS alone suffices to preserve the number of zeros.
