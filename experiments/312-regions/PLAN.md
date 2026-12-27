# 312 · Map all late readings except the boundaries

Can we say which late readings of the damped wave allow
any integer, which allow only three, and which allow only
negative integers? [306](../306-pair/) gave a sign test
but its certified intervals had gaps. A small positive
minimum can look like two extra changes of sign. We try
to resolve that possibility and count the roots.

## Predictions using the earlier table

Use U, the original smooth solution in [299](../299-transient/).
For x modulo 8π it satisfies

    U_tt + U_t/2 = U_xx + (1−|U|²)U,
    U(0,x) = 1,      U_t(0,x) = i[2 sin(x/4)+sin(x/2)].

Set α=1/4. The incoming integral at angle θ in radians is

    J(θ) = ∫₀^∞ exp(−αr) Re U(r,4θ−r) dr.

We predict exactly two simple roots a,b in [0,2π), with

    171 < 128a < 178,        316 < 128b < 325,

and J<0 exactly on (a,b). The brackets and controls below
come from inspecting [the 299 intervals](../299-transient/rays.csv).
In particular the small minimum on the opposite semicircle
looked close to .059. No new calculation of J or J′ has been
run. We test a sharper integration and a new way to control
the derivative.

## Consequences if the predictions pass

As in [293](../293-forecast/), [299](../299-transient/) and
[306](../306-pair/), permit adding iP_x to the initial velocity,
with smooth real periodic P. Keep all coefficients through any
fixed finite index d≥2 unchanged. Fix a residue τ modulo 8π.
Take T=8πk+τ for sufficiently large integer k. Then choose
any sufficiently small positive ceiling, at most 2⁻⁴², for
(mean |P|³)^(1/3). It can depend on T. The proposed exact
sets of **defined** windings at T are as follows. Put

    θ = (2π+τ)/4 modulo 2π.

Apply the first matching row.

| Condition | Windings |
| --- | --- |
| θ=π/2 or 3π/2 | −1 by 293 |
| θ is a,b,a+π or b+π | Open in this test |
| a<θ<b | −1, 0, +1 by 306 |
| a+π<θ<b+π | Every integer ≤−1 by 306 |
| All other θ | Every integer by 299 and [309](../309-clock/) |

The special angles 0 and π use 309. At other angles outside
the two restricted arcs both J values are positive. The
arcs do not overlap since 0<a<b<π. At angles away from
the guaranteed ticks a zero is another possibility by 293.

On the grid θ=l/128, l=1,…,402 from 306 the prediction
would imply at least **139** and at most **153** opposite
pairs. The indices 178 through 316 must be inside the
negative arc and every such grid point must lie among
172 through 324. None is a guaranteed tick. The count
137 was how many opposite signs the original bounds
could prove. No physical parameter is inferred from it.

## Bound the tail and the derivative

Let w be the C¹ reference through R=20 from the second
trajectory in [156](../156-persist/) and the continuation
in [168](../168-scale/). Use their bounds

    |U−w| ≤ 1/1024 up to R,        energy < .939 from R on.

In fact |U|<9/5 after R. Potential energy puts some point
at radius ≤5/4. Two radial paths between 5/4 and 9/5
would cost at least √2 ∫_{5/4}^{9/5} (s²−1) ds > .939
in gradient and potential energy by the inequality of
arithmetic and geometric means. With exp(5)>148, for the
reference integral P₀ up to R, replacing U by w,

    |J−P₀| ≤ 4/1024 + 4(9/5)/148 < .053.

For a smooth complex field W define

    G(W) = (17/16−|W|²)W,       H(W) = (13/16−|W|²)W,
    B = (∂_t+∂_x+α)W,          D = (∂_t+α)²W−W_xx−G(W).

Along x=4θ−r write a dot for d/dr. Then
Ḃ+αB=G(W)+D and 2W_x=B−Ẇ−αW. Integrate both identities
against exp(−αr), using the initial data for W=U or w.
The integrand for differentiation in θ contains 4W_x.
For the integral through any S within the available
trajectory we obtain

    d/dθ ∫₀ˢ exp(−αr) Re W dr
      = 3 + 4∫₀ˢ exp(−αr) Re[H(W)+D] dr
        − exp(−αS) Re[4B(S)+2W(S)].

For w the pieces join with W and B continuous. For U the
residual D vanishes, W and its spatial derivative are
bounded by the convergence in 299, and B stays bounded by
its first-order equation. Thus the endpoint term tends to
zero, and differentiation through the infinite integral is
justified by the integrable majorant. In particular

    J′(θ) = 3 + 4∫₀^∞ exp(−αr) Re H(U) dr.

We can now compare J′ with P₀′ without tracing errors in
U_x along a single path.

Use the archived upper bounds Uⱼ for |w|² on step j,
j=0,…,319 (row number j+1). On the segment between U and w
the squared radius is at most Uⱼ+1/64 since Uⱼ≤36 and
(12+1/1024)/1024<1/64. Thus H has Lipschitz constant at most
1+3(Uⱼ+1/64), by its two derivative eigenvalues.
Define

    M = (1/16) Σⱼ (64/65)ʲ [1+3(Uⱼ+1/64)].

The factor bounds the weight at step start. In the files
Uⱼ is `upper` divided by 2¹⁶⁰. Let Iⱼ be `integral` divided
by 16²·2²⁴⁰·lcm(1,…,49), bounding the time integral of the
spatial RMS residual as in 156. The residual has at most
769 spatial modes, so its supremum costs a factor below 28
by Cauchy–Schwarz. With cₙ,vₙ the Fourier coefficients of
w and w_t at 20, set

    A = Σₙ [(3+|n|)|cₙ|+4|vₙ|].

This bounds |4B+2w| by expansion at the endpoint. In the
tail |H(U)|<9/2 by the radius bound. Consequently

    |J′−P₀′| ≤ 4M/1024 + 112 Σⱼ Iⱼ + (72+A)/148.

Require this last expression below 5/4. The two field
estimates rely on the earlier independent trajectory replays.

## Integrate each polynomial piece

For step j, mode n from −128 through 128, take its real
coefficient

    wⱼₙ(v) = Σ_{p=0}^{16} aⱼₚₙ vᵖ / 2⁸⁰,    r=(j+v)/16.

Let zₙ=−(1+in)/64. Substitute into P₀, giving the real part
of Σ Cₙ exp(inθ), with

    Cₙ = (1/16) Σⱼ exp(j zₙ) ∫₀¹ wⱼₙ(v) exp(v zₙ) dv.

Replace exp(vz) by its degree 40 Taylor polynomial E(vz).
Integrate products exactly, using ∫₀¹ v^{p+k} dv=1/(1+p+k).
Use fixed-point powers for exp(jz) and for exp(inl/256)
at angles θ=l/256. Use the bases E(z) and E(i/256),
rounding both coordinates down to multiples of 2⁻⁹⁶.
Start at one and apply the same rounding to each product
with the rounded base. For negative angular powers use
conjugation of the rounded positive power. Use no further
rounding before reporting.

With |z|<2.01, each Taylor error is bounded by
9·2.01⁴¹/41! < 2⁻⁹⁸. Each rounded base has error <2⁻⁹⁵.
Power errors through 210,000 are below 2⁻⁷⁵. In fact
the next is bounded by 1+2⁻⁹⁵ times the old error plus
2⁻⁹⁴, giving at most j·2⁻⁹³ at exponent j by induction.
The product of the three exponentials in a sampled term
then has error below 2⁻⁷³. Require

    Σ_{j,p,n} |aⱼₚₙ| /(16·2⁸⁰) < 10,000.

Thus 10⁻⁹ covers the arithmetic error even after multiplying
by |n| for the derivative. This covers evaluation of the
approximate trigonometric polynomial P (using the replaced
Cₙ with exact angular functions) as well. For P versus P₀
alone the same coefficient error bounds apply everywhere,
without rounding the angular factor.

## Five uniform tests

Define B₂=Σₙ n²(|Re C̃ₙ|+|Im C̃ₙ|) with the computed
coefficients. Then |P″|≤B₂. For each row below sample
every integer l in the closed interval. Use θ=l/256.

| l range | Quantity required positive |
| --- | --- |
| 0…342 | J |
| 342…356 | −J′ |
| 356…632 | −J |
| 632…650 | J′ |
| 650…1610 | J |

For field rows subtract .053 + 2·10⁻⁹ + B₂/(8·256²)
from the smallest signed sample. Linear interpolation
of P has that last error by the second derivative bound.
For derivative rows subtract 5/4 + 2·10⁻⁹ + B₂/512
using the nearest sample. Thus strict positivity reaches
the entire closed interval. The last endpoint exceeds
2π by π<22/7. Passing all rows gives existence by opposite
signs at each bracket's ends and uniqueness by strict
monotonicity. For a control predict that merely using
.060 as the value uncertainty would leave l=1538
unresolved, even without an interpolation cost.

Use standard Python. In `arcs.csv` save each range, the
quantity, the earliest minimizing index, signed minimum
rounded down in millionths, total allowance rounded up
in millionths, and the margin from these displayed bounds.
Save B₂ and the computed derivative discrepancy bound
rounded up in millionths. Test the .060 control separately.
Keep all rows, rejecting each failed test individually.
Any missed uniform test leaves the full partition open.

Use `regions.py` for the field coefficients and direct
power integrals. Independently in `check.py` recover the
moments of E(vz) by integration by parts using

    (d/dv)E(vz) = z E(vz)−z⁴¹v⁴⁰/40!.

Check the arithmetic bounds, including the earlier input
scales, all samples and control. No new launch or solution
of the wave equation is needed. Converting certified signs
into possible turns still requires the previous proofs.
