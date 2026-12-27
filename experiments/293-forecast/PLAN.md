# 293 · A turn forecast with arbitrarily energetic short waves

## What we will try to predict

Use x modulo L=8π and θ=x/4. Start the continuous wave at

    u_tt + u_t/2 = u_xx + (1−|u|²)u,    u(0)=1,    u_t(0)=i v.

Take smooth real periodic v. Use launch information alone for
each new forecast. We rely on two earlier trajectory proofs
for the long waves, [156](../156-persist/) and [167](../167-power/).
The question is how much can change outside those two frequencies.
There is no limit on the initial energy, on the largest speed,
or even on the largest value of its spatial integral.

Write ‖g‖ₚ=(mean |g|ᵖ)^(1/p) over the ring. Suppose we know
the mean c₀ and the complex coefficients c₁,c₂ of v, using
cₖ=mean v exp(−ikθ). For the rest of v require a prior bound

    v = c₀ + 2 Re(c₁ exp(iθ)+c₂ exp(2iθ)) + P_x,     ‖P‖₃ ≤ δ.

A periodic primitive P with that bound suffices. Knowing the two
coefficients alone would give no such bound. Use c₁≠0 and set

    exp(is) = i c₁/|c₁|,        D = 2i c₂ exp(−2is).

For z in {1,−1,i,−i}, test

    c₀² + [(2|c₁|−2)² + |D−z|²]/2 ≤ β²,       β = 2⁻³².

If a test passes, predict **−Re z**. Otherwise abstain. The
four disks are disjoint. To see the meaning, put φ=θ+s and

    b = 2 sin φ + (Re z) sin(2φ) + (Im z) cos(2φ).

The recorded low part equals b+e with ‖e‖₂≤β by orthogonality.
At e=P=0, a shift preserves winding, complex conjugation
reverses it, and reflection in space reverses it. These
symmetries give the four base answers from the two references.
The proof below also applies to arbitrary smooth e with this
RMS bound if a decomposition v=b+e+P_x is known.

### Predictions to score separately

1. With δ=2⁻⁴² the answer holds **eventually** for every
   accepted launch. A bound on P in mean cube allows a tall
   narrow spike. Neither its height nor the energy in its
   derivative need stay bounded. We expect the same proof
   with δ=2⁻²⁴ to fail for both references.
2. At **every positive multiple of 4π** the predicted winding
   already holds uniformly. A common waiting time for
   continuous observation is a separate issue.
3. For either nonzero answer, at **each prescribed t≥12 outside
   those ticks**, and for any finite d≥2, we can leave all
   launch coefficients through d exactly as in the base example
   and make u(t,x)=0 somewhere. This defeats a uniform promise
   of defined winding there. It makes no prediction of the
   integer on either side of that zero.

The first two predictions will use the same bound for the part
left after subtracting two waves. A failed proof of the third
would leave the others intact. No new trajectory or numerical
pilot was run. We used the earlier reported checkpoint bounds,
including the tighter time-12 calculation in 156, to choose
the tests and tolerances.

## Remove the fast motion twice

The free wave in [168](../168-scale/) can be large at individual
points here. We need to control the cubic force on those spikes.
Take α=1/4 and write

    M = (∂_t+α)² − ∂_x²,        G(y) = (1+α²−|y|²)y.
    Z(t,x) = i exp(−αt) [P(x+t)−P(x−t)]/2,       y = u−Z.

Then Mu=G(u), MZ=0 and ‖Z‖₃≤δ exp(−αt). Subtract also the
response R with zero initial data to the quadratic and cubic
terms in Z. Treat the complex plane as a real vector space.

    MR = Q = −|Z|²y − 2 Re(conj(y) Z) Z − |Z|²Z,
    A = y−R,        MA = G(A)+H,
    H = G(A+R)−G(A) + DG(A+R) Z.

This is the expansion of G(y+Z). A starts at 1 with velocity
i(b+e). Since y is obtained directly from the smooth solution
and the free wave, R is well defined without solving an implicit
equation. Global smooth existence for each finite smooth input
is as in [138](../138-refine/).

Assume temporarily |A|,|y|≤7 and δ≤1. Then

    ‖Q‖₁ ≤ 21 ‖Z‖₂² + ‖Z‖₃³ ≤ 22δ² exp(−2αt).

The forced wave formula integrates Q(s) over an interval of
length 2(t−s), multiplied by exp(−α(t−s))/2. An interval of
length l contains at most floor(l/L) full periods and a remainder.
Thus half its absolute integral costs at most (l/2+L/2)‖Q‖₁.
Using L/2<13 and integrating exp(−αs) gives

    ‖R‖∞ ≤ 88(t+13)δ² exp(−αt) ≤ 1144δ²,
    ‖H‖₂ ≤ 147 [δ+88(t+13)δ²] exp(−αt) = h(t).

Indeed the derivative of G has eigenvalues 17/16−r² and
17/16−3r² at radius r, of magnitude below 147 in the ball.
The second subtraction lets us use a spatial integral for Q.
Bounding the RMS of a cubic in Z directly would require a sixth
moment.

## Reach a low energy for A

Use the second polynomial reference w in each older calculation.
Apply any needed symmetry to it as well. Keep the error norm
of 156 on a=A−w,

    Y² = ‖a_t+αa‖₂² + ‖a_x‖₂² + (9/4)‖a‖₂².

The extra source contributes at most h to Y′ by Cauchy–Schwarz.
Start at Y=β. On each step require Y<1/4096 and 1144δ²<1/2000.
These imply |A|≤6+5/4096 and |y|<7 by the radius and embedding
bounds of 156. Hence the estimates hold by continuity through
every passing step.

Use H₀=16 steps per time unit and S=2⁸⁰. Read U,V from the
upper and lower columns of the earlier steps divided by S²,
and I from the integral column divided by
16 S³ H₀ lcm(1,…,49). Require 0≤V≤U≤36. Put

    B = max(53/16−V+1/64, 3(U+1/64)−53/16),
    λ = max(0,B/3−1/4),       q = λ/(8H₀) < 1.

On step n starting at t₀=(n−1)/H₀ take

    h₀ = 147 [δ+88(t₀+13)δ²] (64/65)^(n−1),
    Y_new = ((1+q)/(1−q))⁴ (Y + I + h₀/H₀).

Round just Y_new upward to a multiple of 2⁻¹²⁸. Both terms of
h decrease, and exp(1/64)≥65/64. As in 156 this is an upper
bound through the entire step, including partial steps.

At T=12 for 156 and T=10 for 167 read J scaled by 16 S⁴ from
the target tables and check the upward rounding of √J to a
multiple r of 2⁻⁸⁰. Use the physical energy with an integral,

    E(A) = ∫ [(|A_t|²+|A_x|²)/2 + (1−|A|²)²/4] dx.

The endpoint argument in 156 gives E(A(T))≤(88/7)(r+6Y)².
For later times the forced energy identity gives

    E′(A) = −∫ |A_t|²/2 dx + ∫ Re(conj(A_t) H) dx ≤ (L/2)h².

As a bound on all future work include the entire integral of
h² from zero. Our final test is

    (88/7)[(r+6Y)² + 147²(2δ² + 60·88δ³ + 458·88²δ⁴)] < .937.

Indeed the moments of exp(−t/2) of orders 0,1,2 are 2,4,16.
While E(A)≤.937 some point has radius below 2 by the potential
term. Traveling at most L/2 from there adds at most √(L·.937)
to the radius by Cauchy–Schwarz. Even adding 1/2000 leaves a
bound below 7. This closes both bootstrap assumptions forever.

Every such A stays above radius .001 after the checkpoint. In the
radial barrier proof
of [156](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring),
starting at a minimum radius ≤.001 instead of zero loses at most
√2·.001 on the two legs together, leaving more than .937. For
the branch with maximum below .95 keep the same minimum potential
density on the full ring. The integrand removed at the lower end
is at most one before the √2 factor.

Now vary (e,P) linearly from zero to their actual values. For
each fixed finite time the solution and the subtractions vary
continuously along this smooth path, by the finite-time energy
estimate as in [167](../167-power/) with bounds allowed to depend
on the fixed path. Therefore A(T) inherits the reference winding.
It persists for all later A. The same holds for u=A+R+Z whenever
t≥T and ‖Z‖∞≤1/2000, by straight interpolation. This happens
eventually since P is bounded for each launch. At t=4πk the two
arguments in Z coincide modulo L, so **Z vanishes exactly**.
Already 4π>12. Large energy in spatial derivatives of u is
compatible with this argument.

## Try to break the answer between ticks

Fix the base b with nonzero forecast, a finite d≥2 and t≥12
with 2t nonzero modulo L. Write U for its unperturbed solution.
Its winding gives a positive and a negative real value at two
positions. Use a lifted interval [a,c] with Re U(t,a)<0 and
Re U(t,c)>0.

For a trial position X in that interval and a signed height
parameter B in [−10,10], center a smooth real bump at X+t.
Take peak 2 exp(αt) B and a fixed shape supported within distance
ε of its center, of absolute value at most one before scaling,
equal to one there. Periodize it, then **subtract its Fourier
projection through d**, including its mean, to get P. Use
v=b+P_x. For these fixed d,t the projection is O(ε) in sup norm
since each coefficient is bounded by the normalized absolute
integral. Thus ‖P‖₃=O(ε^(1/3)) uniformly on the rectangle and
no coefficient through d changes. Once ε is small enough to
miss X−t,

    Z(t,X) = iB + O(ε).

At the same time A(t) tends uniformly to U(t) as ε tends to zero.
For example apply the same Y estimate directly to A−U, starting
at zero without a residual, on [0,t]. Both fields have radius
below 7 by the passing estimates, so the growth rate is bounded
by a fixed constant and ∫₀ᵗ h tends to zero using the actual
primitive bound. The embedding controls the sup norm. R also
tends uniformly to zero.

The continuous map (X,B) ↦ u(t,X) for this family therefore has
negative and positive real parts on the left and right edges.
Its imaginary parts on the lower and upper edges are negative
and positive since |U|<7. Straight interpolation on the boundary
to the map (X−(a+c)/2)+iB preserves these signs, so the boundary
winds once around zero. A nonvanishing map on the whole rectangle
would contract that loop. This gives an exact zero somewhere,
including both components of the nonlinear remainder. The launch
may depend on the prescribed time.

## What the scripts will check

* Use `bounds.csv` for each reference and each δ=2⁻ʲ with
  j=12,…,48. Keep the first failed step or the final step,
  the last rounded Y numerator, the final energy bound rounded
  up in millionths if reached, and the outcome. Decide the energy
  test before rounding. Check monotonicity of passing results.
  Either miss at j=42 counts against the common forecast.
  A pass at j=24 rejects the corresponding failure prediction.
  Failed bounds leave the actual dynamics open.
* Test the low-mode calculation independently with exp(is)=1,i,
  (3+4i)/5 and all four z. Use 2|c₁|=2, c₀=0 and D=z+η
  with η=0,2⁻³³,2⁻³¹. Require the base answer for the first
  two and abstention for the last. Use exact arithmetic. Include
  these as internal checks. The small positive real part at z=i
  should still give zero, a control against using just its sign.
* For the four exact centers add the same velocity kδ sin(kθ)/4
  at k=2⁴⁰,2⁸⁰,2¹²⁰ and δ=2⁻⁴². Its primitive is −δ cos(kθ).
  Check its mean square velocity k²δ²/32 and the common initial
  energy divided by π, 4(5/2+k²δ²/32). This family has identical
  power at every frequency across the four answers for each k.
  The formula extends to arbitrarily large integer k.

Use a separate checker for the scalar propagation, the checkpoint
tests, the constants and the launch controls. The prior bounds
on the two polynomial references require the full replays in
156 and 167. The analytic steps, including the boundary winding
argument for a zero, require mathematical review. The scripts
neither generate a narrow pulse nor evolve any new wave.
