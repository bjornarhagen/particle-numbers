# 195 · How many initial harmonics would extra crossings need?

[192](../192-ripples/) constructs extra zeros by concentrating an arbitrarily small RMS change into narrow pulses. A finite trigonometric polynomial cannot concentrate to arbitrary height at fixed degree and RMS. How far does this rule out extra zeros in the certified neighborhood? We seek an explicit continuum result for the original launch of [156](../156-persist/).

Let v be the smooth complex periodic change of initial velocity. The period is 8π and the initial field stays one. Use normalized Fourier coefficients v̂_k of exp(i k x/4). Let δ=2⁻ᵖ bound the root mean square of v. The degree K of a bandlimited change means every mode outside −K,…,K vanishes. It refers to the launch alone.

**Forecasts.** At p=32 predict that every change of degree at most 3·10¹⁸ preserves exactly one simple zero of negative orientation for all time. Expect our bound to fail already by 31·10¹⁷. We chose these tests from the archived 183 margins, the known output of 189 and the sizes in the argument below. They separate the value of using two locations at once from the simpler bound on the maximum of v. A failure leaves actual additional zeros undecided. No evolution of a grid of this size is proposed.

## A small rectangle contains every possible zero

Use the fully verified estimates of 156, [183](../183-slips/) and [189](../189-perturb/). Use every p=29,…,44 for which the tests in 189 passed, and p=28 as a failed-energy control. In this argument the change has only an RMS bound at first. Call the original field u, the perturbed field U and the polynomial reference w as in 189. The Y recurrence, terminal protection, exclusion of zeros outside the strip, and step-78 position bound |U−w|≤E depend only on RMS. They remain applicable. At least one zero must occur since the initial and final windings differ.

At any zero compare both components to w exactly as in [189's strip estimate](../189-perturb/PLAN.md#uniform-stability-without-symmetry). All zeros must satisfy

    |x|≤X,     |t−t₀|≤T,

where X,T are the respective columns of `stability.csv` and (t₀,0) is the event of 183. These bounds use only the derivatives of w. Check the entire rectangle stays inside step 78 and its strip, using 2 atan(1/256)>1/129.

## Two incoming samples control the remaining derivative change

Write J(U) for the real Jacobian in (t,x). At (t₀,0), J₀=J(u) is diagonal with a negative time derivative of magnitude above .377 and positive spatial slope s between .120 and .121. Use the full lower bound on s in [183](../183-slips/nodes.csv). Following [196](../196-cap/PLAN.md), separate the direct incoming velocities v₊=v(x+t), v₋=v(x−t) on the rectangle,

    J(U) = J₀ + exp(−t/4)[ (v₊+v₋)/2 , (v₊−v₋)/2 ] + R.

Indeed for e=U−w, the combinations e_t±e_x+e/4 have respective initial terms v₊,v₋ transported with damping. Each remaining integral is bounded exactly as in 189. There D includes δ for its estimate of the initial terms. After removing those terms, the bound D−δ on either error column holds. Also the two original derivatives at the event differ from the corresponding polynomial derivatives by at most 10⁻¹⁰ each. Moving the polynomial derivatives within the rectangle costs at most

    Λ = 256 M₂₀ T + 4 M₁₁ (X+T) + M₀₂ X/16

in the sum of the two column norms, using M from step 78 of 183. Hence in operator norm

    ‖R‖ ≤ ρ = (99/70)(D−δ+10⁻¹⁰) + Λ,

since √2<99/70. The Frobenius norm of the displayed direct matrix before damping is

    [(|v₊|²+|v₋|²)/2]^(1/2).

Let C be the reciprocal of the degree-20 Taylor lower sum for exp((4.8707084490−T)/4), an upper bound on the damping multiplier. It suffices to have

    (|v₊|²+|v₋|²)/2 < B²,        B=(s_lower−ρ)/C > 0.

Then ‖J(U)−J₀‖<s, the smaller singular value of J₀. All such Jacobians are invertible with negative determinant. The same holds for their average on any segment in the rectangle. Two zeros would give an average annihilating their displacement. Thus the one required zero is unique and transverse.

## Bandwidth estimates

A change supported on any M distinct complex Fourier modes satisfies sup|v|≤δ√M by Cauchy–Schwarz and Parseval. This yields the test δ²M<B². Taking M=2K+1 gives a first sufficient condition. In a full contiguous band one can do better.

The linear map from the coefficients to (v₊,v₋) has rows exp(i j(x±t)/4) for j=−K,…,K. Each has squared length 2K+1. The modulus of their inner product is

    |Σ_{j=−K}^K exp(i j t/2)| ≤ 1/|sin(t/4)| < 10/9

by the geometric series. On the event rectangle check 1.2<t/4<1.22. Use sin y≥y−y³/6 and the lower endpoint of this increasing cubic there. The two eigenvalues of the matrix times its adjoint are 2K+1 plus or minus the modulus above. Thus it suffices to have

    δ² (K + 19/18) < B².

This is only a sufficient inequality. It bounds a finite-dimensional sampling operator, without asserting a trigonometric wave at the limit can create more zeros.

## Checks and rejection

For each p record the largest integers M and K passing the strict tests above, for K including both the simpler and sharper version. Require that increasing any reported integer by one fails its stated test. Keep the p=28 failure distinct. Record C,ρ,B and all frequency cutoffs in `thresholds.csv`. Test as controls in `controls.csv` the following changes.

* For p=32 require the sharper test to cover K=3·10¹⁸ while the simpler test fails there. Predict the sharper test fails at K=31·10¹⁷.
* Drop the damping improvement by using C=1, retaining the two-location test. Predict a loss by a factor greater than ten in K at p=32. Require B>.4 with damping at p=32, and separately test B>.405.
* Treating an arbitrary sparse set of M modes as though the row inner product were bounded by 10/9 can fail. For just the two modes ±5 the modulus is 2|cos(5t/2)|. Require 4.870<t<4.871 throughout the rectangle. Use 3<π<22/7 and cos z≥1−z²/2 on the difference from 4π to show this exceeds 10/9.

Require independent rational recomputation from the stored 189 and 183 bounds and the step polynomial of 156. A failed comparison withdraws the dependent guarantee. This proof concerns a perturbation of one particular launch. It does not classify fields outside its RMS tolerance, and no simulation at the reported degrees is implied.
