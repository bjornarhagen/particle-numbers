# 257 · Does the cubic put the fold too high?

[241](../241-branch/) missed four accuracy forecasts for how one
crossing splits into three. The numerical correction in
[244](../244-cusp/) suggests a stronger failure. The cubic even gives
the wrong count for some launches arbitrarily close to the transition.
Try to prove this for the continuous wave of [246](../246-critical/)
and [248](../248-global/), with x modulo 8π, θ=x/4 and

    u_tt+u_t/2=u_xx+(1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin θ+b sin(2θ)+c cos θ].

## What guided the tests

Use the critical launch b★,c=0 and time T★ certified by 246. Its
residual sizes and the small widths of both intervals motivated a
calculation with five polynomial fields. The
[244 coefficients](../244-cusp/coefficients.csv) guided all targets.
A preliminary substitution of its 512-site row in the formulas below
gave roughly −69, −147 for the zero-cosine corrections and −101,
−239, +510 at ρ=5/4. No new wave was computed to choose the tests.
Use only the certified 246 intervals as numerical inputs. The claims
about all positions and all times also require 248.

## Calculate on the moving curve

Write u=R+iI and solve R=0 locally for t=τ(x,b,c). At x=c=0 let
T(b)=τ(0,b,0), s=I_x(T(b),0,b,0). Use the notation and
[Taylor calculation of 244](../244-cusp/PLAN.md#corrections-on-the-real-zero-curve).
The regularity and signs assumed there follow from 246. A prime
means differentiation along the central event. Evaluate at b★.

    v=R_t,    T′=−R_b/v,    T″=−(R_bb+2R_bt T′+R_tt T′²)/v,
    A=−I_xb−I_xt T′,         s″=I_xbb+2I_xbt T′+I_xtt T′²+I_xt T″,
    H=−R_xx/(2v),            v′=R_bt+R_tt T′,
    H′=−((R_xxb+R_xxt T′)/2+H v′)/v,
    B=I_xxx/6+H I_xt,        D=I_c,    D′=I_bc+I_ct T′,
    B′=(I_xxxb+I_xxxt T′)/6+H′ I_xt+H(I_xbt+I_xtt T′),
    K=−(R_xxxx/24+H R_xxt/2+H² R_tt/2)/v,       M=−R_xc/v,
    E=I_xxxxx/120+H I_xxxt/6+K I_xt+H² I_xtt/2,
    F=I_xxc/2+H I_ct+M I_xt,                    V=R_xxt/2+H R_tt.

At this point u=u_x=0, so the equation gives R_tt=R_xx−v/2,
I_xtt=I_xxx−I_xt/2. Write

    μ=b−b★>0,   X=√(A/B),    G=−H X²,    C=−2AX/(3√3 D),
    x=X√μ y,    c=C μ³ᐟ² ρ,               k=2/(3√3).

For bounded y,ρ the scaled height I(τ,x)/(A X μ³ᐟ²) is

    P+μ f+O(μ²),    P=y³−y−kρ,
    f=s″y/(2A)+B′y³/B+EA y⁵/B²+D′Cρ/(AX)+FXC y²ρ/A.

The time difference (T−τ)/(G μ) is y²+μ g+O(μ²), and the scaled
signed determinant (R_t I_x−R_x I_t)/(v A μ) is
P_y+μ(f_y+h P_y)+O(μ²), with

    g=−(H′ X² y²+K X⁴ y⁴+M X C yρ)/G,    h=(v′+V X² y²)/v.

The real speed on the graph is v(1+μ h)+O(μ²). Here v in the scale
is the critical value. Reflection makes the scaled functions even in
√μ, and smooth Taylor expansion gives the same remainder orders
after y,ρ differentiation.

### Predictions

The positive fold occurs at ρ=1+κ μ+O(μ²). At y=−1/√3,ρ=1 we have
P=P_y=0, P_yy≠0 and P_ρ=−k. The implicit function theorem for the
scaled height and its y derivative gives κ=f/k there. Thus

    κ=k_s+k_B+k_E+k_D+k_F,
    k_s=−3s″/(4A),     k_B=−B′/(2B),    k_E=−EA/(6B²),
    k_D=−D′/D,         k_F=−FA/(3BD).

Predict **−29<κ<−28**. Then for all sufficiently small positive μ
the exact wave has just one zero throughout 1−28μ≤|ρ|<1 where the
cubic predicts three. At |ρ|=1−30μ there are three. This uses the
true scale C, the uniqueness and reflection of the fold in 246 and
the exclusion of other events in 248. No explicit upper bound on μ
is forecast.

For simple roots of P at fixed ρ let y₁=−f/P_y there. The coefficients
of μ in the scaled position, time difference and determinant are

    y₁,       2 y y₁+g,        6 y y₁+f_y+h P_y.

Use y=1 for the positive outer event at ρ=0. Call the first two
corrections η,γ. Then the pair time precedes the center by
G μ(1+γ μ+O(μ²)). Measure the share of γ explained by moving the
position in the leading time formula. For ρ=5/4 use the only real
root, checking that P changes sign between 1.18565896 and 1.18565898.
This tests the cases responsible for the misses in 241.

| Quantity | Required open interval |
|---|---:|
| A, B, D | (.556,.557), (.01515,.01518), (−.0540,−.0538) |
| X, G, C | (6.057,6.059), (22.42,22.43), (24.07,24.08) |
| k_s, k_B, k_E | (−1.9,−1.7), (−13.7,−13.5), (−18.3,−18.1) |
| k_D, k_F | (−7.6,−7.3), (12.1,12.4) |
| κ without E, κ without F | (−10.8,−10.4), (−41.3,−40.8) |
| η, γ, 2η/γ | (−70,−68), (−148,−145), (.93,.95) |
| Three corrections at ρ=5/4 | (−102,−100), (−241,−238), (507,514) |

## Five polynomial fields

Take b₁ to be the midpoint of the b★ enclosure of 246 rounded to the
nearest multiple of 2⁻⁴⁸, ties up. Require |b★−b₁|≤δ=10⁻¹¹
and |T★−4.39213548172|≤4·10⁻¹¹.
Use [the construction of 246](../246-critical/PLAN.md#enclose-the-continuous-wave-and-two-tangents)
for w,p,z centered at b₁ and add two fields d,e. Form the polynomial

    W(β,c)=w+βp+c z+β²d+βc e,     β=b−b₁.

Use subscripts j=00,10,01,20,11 for coefficients of β and c.
Corresponding physical fields are u,u_b,u_c,u_bb/2,u_bc. Start d,e
with zero data and cancel the coefficients 20,11 of the residual of
W by the same nearest rounding as in 246. Both use modes ±80.
For the cubic W² conj(W) the two extra terms besides its linearization
at w acting on d,e respectively are

    p² conj(w)+2wp conj(p),
    2[p z conj(w)+w z conj(p)+w p conj(z)].

Like z the stored e field omits a common i. Check the full residual
for each j through time degree 48 and modes ±384 for w and ±336 for
the others. Use I_j for the integrated RMS bounds as in 246. Enforce
exact initial data and joins. Keep its 71 steps, length l=1/16, local
degree 16 and scale S=2⁸⁰. Let g₀ denote its growth multiplier computed
on w. The following bounds apply throughout |β|≤δ, c=0.

### Shift the reference and the residual

Introduce formal increments a,b′ in β,c and a spatial variable y′.
Use the five coefficients j in a,b′ of W(β+a,b′) as the references.
For coefficientwise bounds form the polynomial L(a,b′,y′) of absolute
sums of W, **before shifting**, with each spatial derivative of order m
divided by m!, through m=4. Use the same derivative sums as 246.
In the error calculation X denotes a polynomial bound, separate
from the position scale above.

* X=L(δ+a,b′,y′).
* J_j is coefficient j of the shift a↦δ+a of the polynomial of I_j.
* N is the shift a↦δ+a applied **after** deleting from L³ all
  parameter terms with the five listed indices, at every spatial order.

The residual terms in these five indices are measured directly. All
other terms come from the cubic and are covered by N. Thus for each
shifted reference equation the integrated RMS residual is bounded
by J_j+l N_{j,0}, and the integrated supremum for m spatial derivatives
by 28·96ᵐ J_j+l m! N_{j,m}. Here and below the final index is the
power of y′. Conjugation preserves all the bounds.

### Control errors by increasing derivative order

Use the 246 shifted energy Y_j of the error in coefficient j. Write
d_{j,0}=5Y_j and use d_{j,m} for the bound on its m-th spatial
derivative for m≥1. It also bounds both characteristic combinations
of order m−1 as in 246. Start at zero. On each step process j in the
given order through respective spatial orders 5,3,2,1,0.

When updating each quantity let Z be the polynomial of the errors
already updated on this step, in the same variables as X, using
d_{j,m}/m! and zeros for missing entries. Set

    M_{j,m} = m! [(X+Z)³−X³]_{j,m}.

For Y_j first use m=0. The difference of the two cubic products
contributes a linear term acting on the current error, plus terms
bounded by M_{j,0}. Indeed for nonzero j the coefficient of the
current error is the derivative of the cubic at u. Replacing its
highest coefficient by that of the reference leaves only differences
involving lower indices. For j=00 use the mean derivative between
the two fields. This gives the update

    Y_j ← g₀ [Y_j+J_j+l(N_{j,0}+M_{j,0})].

Require the same 246 bounds U≤6, λ<128 for the growth argument,
δ P₀+δ² D₀≤1/4096 for the shift in w using absolute sums of p,d,
and Y_00<1/4096. This closes the radius and growth bounds by continuity.

For m from zero through one less than each required order, use the
updated errors. In particular Z now **includes** d_{j,m}/m!. In the
characteristic equation the linear, noncubic terms contribute
17 d_{j,m}/16 and the cubic difference is bounded directly by M_{j,m}.
The formal powers of y′ implement the product rule. Thus

    d_{j,m+1} ← d_{j,m+1}+28·96ᵐ J_j
                 +l (17 d_{j,m}/16+M_{j,m}+m! N_{j,m}).

Every dependency of spatial order m occurs among the available
indices. Round each Y and each positive-order d update upward to
2⁻¹²⁸ spacing. Use d_{j,m+1}+d_{j,m}/4 for the time derivative
error at spatial order m. Evaluate the references on the axis at
the central time, adding absolute derivative sums for the time
window and the shift in β. Restore factors of i for c derivatives,
and multiply the 20 coefficient by two for second b derivatives.
Round all stored quantity intervals outward to 2⁻⁸⁰ spacing.

## Records and rejection

Record complete residual summaries, derivative sums and error bounds
in `steps.csv`. Save all axis bounds, derived quantities and controls
in `bounds.csv`. Require the full replay of 246, then an independent
check of all initial data, joins, bivariate residuals, errors and
intervals. A fast check may accept polynomial summaries and the raw
axis estimates. Keep all misses. An error in any input, coefficient
or bound withdraws the dependent claims. A missed magnitude target
may still permit a sign conclusion. Even success cannot certify the
finite-distance counts near the fold tested in 244.
