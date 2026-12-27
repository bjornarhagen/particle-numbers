# 316 · Which side owns an exact boundary?

[312](../312-regions/) found two simple roots a,b of an
incoming-wave integral J. They give four special offsets
in each late 8π cycle. At the exact offsets the leading
test reads zero. Can the small motion of a real crossing
decide which set of winding counts actually occurs?

## Prediction and scope

Use the same damped wave U and launch family as in 312.
For a fixed offset τ take T=8πk+τ and
θ=(2π+τ)/4 modulo 2π. Keep the launch coefficients
through any fixed finite d≥2. After taking any sufficiently
large k, allow any sufficiently small positive upper
bound on (mean |P|³)^(1/3), at most 2⁻⁴². Here iP_x is
the perturbation to the initial velocity. Each answer
can use a different smooth real periodic P. A zero leaving
winding undefined remains possible at these offsets.

Let x₀(T) be the real-part zero of U(T) near 2π.
Predict that for all sufficiently late times x₀(T) lies
strictly on one side of 2π and approaches it more slowly
than exp(−T/4). Predict these **exact sets of defined
windings** by the direction of displacement.

| θ | x₀(T)<2π | x₀(T)>2π |
| --- | --- | --- |
| a | Every integer | −1, 0, +1 |
| b | −1, 0, +1 | Every integer |
| a+π | Every negative integer | Every integer |
| b+π | Every integer | Every negative integer |

We test for a strict sign and use the resulting column.
No direction is assumed in advance. The numerical brackets
for a,b from 312 still delimit their locations. We do not
supply exact numerical values or an explicit starting k.

## A slow part of the settling wave

Put θₓ=x/4, ρ=√(15/16), α=1/4, and w=exp(iθₓ)U+ρ.
Use spatial mean for the real L² inner product and norms.
By reflection w has even real part and odd imaginary part.
It tends to zero in C¹ by 299. Direct expansion gives

    w_tt+2αw_t+Kw=N(w),
    Kw=−w_xx + (i/2)w_x + 2ρ² Re w,
    N(w)=ρ|w|²+2ρw Re w−|w|²w.

For n≥1 the coefficients of cos(nθₓ) and i sin(nθₓ)
give the symmetric matrix

    Kₙ = [ n²+30   −2n  ] / 16.
         [ −2n      n²  ]

The constant real mode has stiffness 30/16. Reflection
removes the constant imaginary mode. The smaller eigenvalue
of Kₙ is (n²+15−√(225+4n²))/16 ≥ 13n²/240 by concavity.
The only eigenvalue below α² occurs at n=1, with

    λ=(16−√229)/16,      φ=t cos θₓ+i sin θₓ,     t=(√229−15)/2,
    ν=√(α²−λ),           β=α−ν.

Here .09<ν<.10, .15<β<.16 and ‖φ‖<1. The slow mode
decays as exp(−βT) in the linear equation.

For any field f with the same symmetry set

    p_f=f_t+αf,       E(f)²=‖p_f‖²+⟨Kf,f⟩.

The eigenvalue bounds give

    ‖f‖ ≤ E(f)/.23,     ‖f_x‖ ≤ √(15/13) E(f),    sup |f| ≤ 12 E(f).

For the last inequality use
sup |f|²≤‖f‖²+8π‖f‖‖f_x‖ from [168](../168-scale/).
If f_tt+2αf_t+Kf=F, differentiating gives

    E E′ = −α E² + ⟨p_f,α² f + F⟩.

In particular if ‖F‖≤L‖f‖+r, then

    E′ ≤ [−α+(α²+L)/.46] E+r.                         (1)

Use 2·.23‖p_f‖‖f‖≤E². Integral bounds extend through
E=0 by continuity or positive regularization.

## Certify a sign for all later times

At a candidate time S let E(w)≤H≤1/20000.
While E(w)≤1/20000 the whole field stays within .0006
of zero in the w coordinates. The derivative of N has
norm at most 6δ+3δ² on |w|≤δ by the product rule.
With δ=.0006, (1) gives a coefficient strictly below −.10.
Thus for every s≥0

    E(w)(S+s) ≤ H exp(−s/10),
    ‖N(w)(S+s)‖ ≤ 160 H² exp(−s/5).

Indeed |N|≤(3+.0006)|w|² and 12(3+.0006)/.23<160.

Write R=⟨φ,p_w+νw⟩. Its equation is

    R′=−βR+⟨φ,N(w)⟩.

Thus exp(βs)R(S+s) has a limit C with
|C−R(S)|≤160H²/(.20−β)<4000H² for H>0.
The complementary coordinate ⟨φ,p_w−νw⟩ has decay rate
α+ν with the same forcing, hence is O(exp(−s/5)).
For the projection f of w orthogonal to φ use the energy

    ‖p_f‖²+⟨(K−α²)f,f⟩.

On this subspace all eigenvalues of K are at least 13/60,
so K−α² remains positive. The square root of this energy
controls the H¹ norm of f. Its derivative
is bounded above by −α times itself plus ‖N(w)‖, since
the α² term in (1) now cancels. Thus f is O(exp(−s/5))
in H¹. Together with the bound on the omitted tail in C
this proves, also uniformly in space,

    w(S+s) = C φ exp(−βs)/(2ν‖φ‖²) + O(exp(−s/5)).

At x=2π the real part of U equals Im w. Its spatial
slope converges to ρ/4 there. By the mean value theorem
the displacement x₀(S+s)−2π, divided by exp(−βs),
therefore tends to

    −4C/(2ρν‖φ‖²).

## How a small displacement changes the test

Let d₀=(x₀(T)−2π)/4. The two weighted integrals in Q₊
and Q₋ of [299](../299-transient/) are respectively

    J(θ+d₀)+O(exp(−αT)),      J(θ+π−d₀)+O(exp(−αT)).

For the second formula use reflection and
(−x₀+T)/4 ≡ θ+π−d₀ modulo 2π. The tails are bounded by
uniform boundedness of U. Exactly one of the two arguments
at d₀=0 is a root and the other has strictly positive J
by 312. At a root use J′(a)<0 or J′(b)>0. If C≠0 the
term linear in d₀ dominates the discarded tail. The smaller
of |Q₊|,|Q₋| then grows at least as a positive constant
times exp(νT). The other grows as exp(αT).

Apply the sign rule of [306](../306-pair/) with these
rates. Its proof only needs both magnitudes to dominate
T². The two windows in that proof can now shrink with T.
First fix T, then choose neighborhoods with the same
signs and at least half the magnitudes at their centers.
The slope and height bounds on U still hold. Outside
these neighborhoods the real part has a positive absolute
minimum for this T. The pulse images stay separated
because none of the four residues is in 2πℤ. All smallness
requirements on P or its pulse widths come after these
choices. Substituting the signs gives the table above.

## Continue the original trajectory

No new trajectory or projection pilot. We inspected the
earlier plans, the 156 endpoint error, and portions of the
saved [168](../168-scale/) coefficient rows for scale.
Use the second trajectory in [156](../156-persist/).
Take the saved Y128 bound at step 208 divided by 2¹²⁸.
Carry it through the 112 steps of 168 up to time 20,
using the original Y with mass 3/2, formulas and rounding
of 156 on the stored upper, lower and integral entries.
Keep this tighter smooth bound separate from the binary
comparison in 168.

At time 20 drop field modes outside [−64,64]. Add the
exact Y norm of the dropped endpoint, rounded **up**
to a multiple of 2⁻¹²⁸.
Indeed if f=exp(iθₓ)d then by integration by parts

    ⟨Kf,f⟩ = ‖d_x‖²−‖d‖²/16 + 2ρ²‖Re f‖².

Thus E(f)≤Y(d). This gives the first error for continuation
in the E norm.

Use the construction of 156 with **degree 12**, H₀=8 steps
per unit time, scale 2⁸⁰ and frequencies −64,…,64 in the
original field coordinates. Use exact joins, doubling the
input coefficients of the first derivative when changing
step size from 1/16 to 1/8. Start every later step from
the preceding endpoint and its slope. Continue through
time 72 for 416 steps. Keep the integrated residual bound
I over one interval as in 156. Its denominator from the
archived integer numerator for this extension is

    16·H₀·2²⁴⁰·lcm(1,…,37).

The polynomial is a comparison curve for the proof. The
true trajectory retains the original initial data. Write
the rotated comparison as W, meaning exp(iθₓ) times the
polynomial plus ρ. The error e=w−W satisfies (1) with
forcing N(w)−N(W) minus the rotated residual. Rotation
has norm one.

Put D=2¹²⁸ and ρ₀=floor(Dρ)/D. To bound N(w)−N(W),
temporarily assume |e|≤1/2048. On each step use real
Fourier coefficients of the rotated polynomial W with
ρ₀ in place of ρ. For each time power let hₙ be the
coefficient of exp(inθₓ), with omitted entries zero.
Sum the following quantities over all time powers,

    A₀ = sum of |h₀|+Σ_{n>0}|hₙ+h_{−n}|,
    B₀ = sum of Σ_{n>0}|hₙ−h_{−n}|.

Put A=A₀+1/D+1/2048 and B=B₀+1/2048. They bound the
absolute real and imaginary parts for every point on the
segment from W to w. For z=a₁+i b₁ the quadratic part
of N has derivative with rows ρ(6a₁,2b₁) and ρ(2b₁,2a₁).
Thus take

    L=6A+2B+3(A²+B²),
    g=−α+(α²+L)/.46.

For g≥0 require g<8H₀. Given error bound E_in, use

    E_out = [(8H₀+g)/(8H₀−g)]⁴ (E_in+I)    for g≥0,
    E_out = E_in/(1−g/H₀)+I                  for g<0.

Round E_out up to the next multiple of 1/D or keep equality.
The first factor bounds exp(g/H₀) by 156 and the second
uses exp(−g/H₀)≥1−g/H₀. Require
12 max(E_out,E_in+I)<1/2048. This includes partial
steps since for g<0 the error is then bounded by E_in+I.
The assumed maximum error follows by continuity. An error
failure invalidates further propagation from this point.

## Tests before scoring

* In `steps.csv` keep the 416 steps with all polynomial
  coefficients, upper and lower squared radius bounds and
  integrated residual numerators in the conventions of 156.
  Include each E_out times D, blank from a failed bound.
  Predict valid propagation through 72.
* In `capture.csv` test S=52,56,60,64,68,72. For each
  candidate compute E of the rotated endpoint with ρ₀ in
  place of ρ. Use the exact quadratic form above with
  the endpoint data. Round this norm upward to a multiple
  of 1/D and add 2/D and the propagated error to get H.
  Indeed the stationary shift by at most 1/D has E below
  2/D because α²+30/16<4.
* Enclose t and ν in the eigenvector formula by enclosing
  √229 with consecutive multiples of 1/D, then rounding
  each derived endpoint out to a multiple of 1/D.
  Evaluate R for the rotated endpoint at all four pairs
  of t and ν bounds. The resulting extrema cover the
  coefficient by separate affinity. For a real Fourier
  sequence hₙ in rotated coordinates the inner product
  with φ is [t(h₁+h_{−1})+(h₁−h_{−1})]/2.
  Only field modes 0 and −2 enter before rotation.
  Allow an additional 3 E_out/2 for the R error, since
  ‖φ‖(1+ν/.23)<3/2.
* Save H rounded up and the resulting R bounds rounded
  out in units of 10⁻¹². Require the displayed H≤1/20000
  before using the tail estimate. Enlarge the displayed
  R interval by 4000 times the square of the displayed
  H on each side and round outward in the same units.
  Require a strict sign for C and agreement of all
  successful signs. Predict at least one such success,
  specifically at time 72. Leave any failed condition
  unresolved for that checkpoint. The limits C refer
  to different time origins, so only their signs need agree.

* As a control also propagate the old Y with mass 3/2
  on the new polynomial, starting at time 20 with the
  same combined bound. Use the 156 stability test with
  H₀=8 and the new residual scale. Predict loss of
  certification (Y≥1/4096 or another step condition
  fails) before time 72. Report the first failed step.
  This is only a comparison of estimates.
* Verify the eigenvalue, damping, Sobolev and tail
  inequalities by exact arithmetic. Use standard Python.
  In `boundary.py` reuse the generator of 156 for the
  extension. In `check.py` independently reconstruct
  all joins, the scalar bounds and projections. Use
  `--replay` for independent full residual verification
  via `full_bounds` of 156, checking the entire cube
  including frequencies beyond the cutoff. Require this
  full replay for the result and rely on the earlier
  full checks of 156 and 168.

Reject failed tests separately. If no checkpoint certifies
a sign, retain the table only as a conditional result.
If the signs conflict, leave the conclusion open. A
successful proof depends on the continuous equation,
reflection of U and the precise launch family in 312.
There is no assumption of reflection for P.
