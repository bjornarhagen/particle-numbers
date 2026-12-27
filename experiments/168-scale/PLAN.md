# 168 · How fine must the binary blocks be?

[160](../160-binary/) transferred two smooth examples to binary waves for every sufficiently large block count N. Give explicit sufficient N for both. The physical width of the common memory matters as well. The ring length is L, the block count N is divisible by 36, each block contains M slots and n = NM. Every word through width M+1 has the same histogram on the three masks. We will report L/N and (M+1)L/(NM), the lengths covered by M and M+1 complete slots. The spacing between the first and last slot centers of an M+1 word is L/N. These are finite memory bounds, not distances between wave events.

The [153](../153-odd/) target uses gain G=63, L=2π, γ=.061 and T=3/2. The [156](../156-persist/) target uses G=27, L=8π and γ=1/2. It has protected winding −1 from T=13, but its binary version starts with much more kinetic energy. Take T=20 for the second test. We know the smooth outcomes and the 160 construction. These choices and the following tests precede any extension of the polynomial trajectory or scoring of the new bounds.

## Isolate the fast wave

Write u for the binary wave, U for the corresponding smooth solution and g for the real difference of their initial velocity profiles, so u_t−U_t = i g at launch. Put α=γ/2. Let P be a periodic primitive of g and define

    Z(t,x) = i exp(−αt) [P(x+t)−P(x−t)]/2.

This wave starts with exactly the velocity difference. It satisfies Z_tt+γZ_t−Z_xx=−α² Z. If the oscillation of P is at most 2η then |Z| ≤ η exp(−αt). Use a sharper bound than the one in 160,

    η = G L (1+1/(2M)) / (4N).

To see this, work in block units and first spread each active pulse's mass uniformly over its slot. The discrepancy between cumulative bit mass and the integrated occupancy p lies in [−1,0] by the floor rule of 160. It is monotone within a block. For the symmetric mask use p=2/9. Its block-edge discrepancies in a period are 0,7/9,5/9,3/9,1/9,8/9,6/9,4/9,2/9,0, also spanning at most one. The reflection has the same span. Reintroducing the slot shape φ changes a partial slot integral in these units by at most 1/(4M). Indeed the primitive of 2φ−1 vanishes at 0,1/2,1, has derivative bounded by one and lies within 1/4 of one of those endpoints in its argument. Multiply by GL/(2N) to convert the discrepancy span back to velocity primitives, then divide by two for the wave bound. No slot size lower bound is needed.

## A family of error norms

Let w be the smooth polynomial reference and r its signed residual in the continuum equation. Set e=u−w−Z and z=e_t+αe. The initial error and its derivative both vanish. With spatial root mean square norms define

    Y_m² = ‖z‖² + ‖e_x‖² + m²‖e‖²,    m>0.

We require |u−w| ≤ ε on each step. Use ε=1/8 for 153 and 1/1024 for 156. Let l,h be lower and upper bounds for the squared radii at w, w+Z and u under this assumption, requiring also |Z|≤ε. Put

    A_m = 1+α²+m²,    B_m = max(A_m−l, 3h−A_m),
    λ_m = max(0,B_m/(2m)−α).

The same formula for B₀ uses m=0. The error forcing in the equation for z after subtracting e_xx−αz−m²e is

    f(u)−f(w+Z)+(α²+m²)e
    + f(w+Z)−f(w)+α²Z − r.

Apply the [166 secant identity](../166-secant/PLAN.md#secants-of-the-force) to the two differences separately. By the [156 energy calculation](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping),

    Y_m′ ≤ λ_m Y_m + B₀ η exp(−αt) + ‖r‖.

This retains the stabilizing part of the nonlinear force in the error estimate. At any time the two paths between spatial minimum and maximum of |e| give

    ‖e‖∞² ≤ ‖e‖²+L‖e‖‖e_x‖ ≤ C_m² Y_m²,
    C_m² = 1/m² + L/(2m).

Every new norm Y_m at an interval boundary can start from the minimum over previous bounds max(1,m/b) Y_b since the velocity shift is the same for all b. Use masses

    1/2, 3/4, 1, 5/4, 3/2, 7/4, 2, 5/2, 3, 7/2, 4, 5, 6.

There is no sampling of the actual PDE when switching masses.

For H steps per unit time let I bound the time integral of ‖r‖ over one interval and p bound η exp(−αt) at its start. Use the multiplier from 156,

    D_m = ((8H+λ_m)/(8H−λ_m))⁴,
    Y_m,out = D_m (Y_m,in + I + p B₀/H).

Use only masses with positive denominator. Require p + min_m C_m Y_m,out < ε. These estimates hold for every partial interval, so continuity closes the assumed bound. All mass bounds then apply at the end, even if just one proves the strict pointwise inequality. For the next interval replace p by p H/(H+α), using exp(x) ≥ 1+x.

Use π ≤ 22/7. Round C_m, D_m, I, B₀/H, the initial η, each p update, p times the rounded B₀/H, the minimum incoming Y and each outgoing Y upward to multiples of 2⁻¹²⁸. Use exact rational comparisons on the resulting values. The envelopes are nondecreasing in p, hence nonincreasing in N and M. A pass applies to all larger admissible sizes. The symmetric launch uses its own constant reference w=1, zero residual, l=(1−ε)², h=(1+ε)². Reflection needs no further computation.

## Reference evidence

* For 153 use the archived second reference with H=32, S=2⁶⁴. At each step take l=0, h=(ε+Σ|a|/S)² and I equal to the archived residual numerator divided by 1000 S³ H. At the terminal time U is within 1/32 of w. Its minimum radius exceeds .175. Since ε+1/32 < .175, u and U have the same winding. The symmetric comparison is constant.
* For 156 use the archived second reference with H=16, S=2⁸⁰ through T=13. Extend exactly the same polynomial construction through T=20, retaining every new coefficient. Use the archived or extended radius bounds V and U₀ for |w|² and the same integral residual estimate as in 156. Require U₀ ≤ 36 and use l=max(0,V−1/64), h=U₀+1/64, since (12+ε) ε < 1/64. A pass for the binary comparison also covers the smooth solution by setting η=0. Therefore |u−U| ≤ 1/512 throughout. From 13 onward the smooth energy is below .897. A profile reaching radius .02 would cost over .939−.03 by the radial argument in [163](../163-lowgain/PLAN.md). This proves matching winding at 20. We still have to exclude later zeros of the binary wave.

These calculations reuse the smooth studies' full replays through their original endpoints. Verify the extra 112 steps independently, including initial joins at time 13, both radius bounds and all coefficients of the residual.

## A cancellation in the difference of physical energies

Here all integrals and inner products are unnormalized. Write

    D = E(u)−E(U),
    Q = ⟨u−U, u_t+U_t⟩,
    J = D + γQ/2.

From the two wave equations and integration by parts, Q′+γQ is the difference of squared velocity norms minus the difference of squared gradient norms plus ⟨u−U,f(u)+f(U)⟩. Combining with the physical energy identities yields

    J′ + γJ = −(γ/4) ∫ (|u|²−|U|²) |u−U|².

The last integrand is cubic in the field discrepancy up to the bounded factor u+U. This follows by expanding the potential difference and the two force terms. The two polynomial identities are checked separately in [Force.lean](Force.lean).

For 156, J(0) ≤ E(u(0)) < 700, the pulse energy at gain 27. Since |u|+|U| < 13 and |u−U| < 1/512, integration gives J(20) < 700/22000+10⁻⁶, using exp(10) > 22000. By Cauchy–Schwarz at this time

    γ |Q|/2 ≤ γ √(2L) (√E(u)+√E(U)) / 1024
             ≤ .0035 ((E(u)+1)/2 + .948).

Hence E(u) < .939 after moving the E(u) term on the right to the left. The binary winding at T=20 is permanent. This comparison needs neither a spatial derivative estimate on the fine pulse profiles nor convergence of energy at fixed positive time.

## Tests and limits

Find the first multiple N of 36 with a passing bound for both the forward and symmetric profiles. Search by bisection up to 36 × 2⁶⁴. Retain the preceding failed size and step. Failure at the ceiling ends that comparison. Use M = 1,2,8 and the formal limit M → ∞. A pass at a finite M guarantees all larger M. A pass in the formal limit alone yields no such guarantee for finite M. Report the physical widths using the first sufficient N or give them as multiples of L.

Compare the mass selection above with fixed m=3/2, and with the same mass selection using only the coarse primitive bound η=9GL/N of [160](../160-binary/). Also test the largest dynamical size N=576 from 160 as a control at each finite M. Predict the following.

* The full method suffices with N ≤ 2²⁴ for 153 and N ≤ 2⁵⁶ for 156 at M=1. Expect failure at 576 for each finite M despite possible agreement on particular grids.
* For each application and finite M the selected bound should require fewer blocks than fixed mass and at most one tenth as many as the coarse primitive estimate. Report any misses. These comparisons concern upper bounds. No lower bound on the actual number of blocks follows.
* Expanding the measurements in 160 requires N ≥ 2304 for its analytic separation guarantee at both retentions close to one. Report the joint sufficient size as the larger of 2304 and the dynamical sufficient size. For smaller certified dynamical sizes keep the two conclusions separate.

Save `propagation.csv` with the continuation of 156, `bounds.csv` with rational estimates, `coverage.csv` with sufficient sizes, physical fractions and adjacent failures, and `controls.csv` with the other comparisons. Use a second path for the scalar checks, switching rule and endpoint comparisons. Full replay must verify the extension and all thresholds. The 160 grid scores are external numerical evidence. The bounds here use the actual continuum launches.
