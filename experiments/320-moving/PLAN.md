# 320 · A window that moves and shrinks every cycle

The map in [312](../312-regions/) and [316](../316-boundary/)
is for any **fixed** time offset in sufficiently late cycles.
What if we can change that offset from one cycle to the next?
We predict a new set of possible turn counts in every
sufficiently late cycle. The range of observation times
allowing it shrinks exponentially.

## Predictions

Use the original solution U of 312 on the 8π ring. As there,
allow smooth real periodic P adding iP_x to the initial
velocity. Keep all initial coefficients through any fixed
finite d≥2 and let (mean |P|³)^(1/3) be arbitrarily small.
Choose one observation time first, then take any sufficiently
small positive ceiling on this norm, always ≤2⁻⁴². The
ceiling can depend on the time. Each answer can use a
different P. A zero leaving winding undefined is a separate
possibility by [293](../293-forecast/).

Let a,b be the two roots of J from 312. At time T put

    θ=(2π+T)/4 modulo 2π,     α=1/4,     ρ=√(15/16),    A=ρ/4.

For each root c=a,b and each sufficiently large k, let T*
be the time with θ=c in [8πk,8π(k+1)). We predict a
nonempty closed interval just **before** T* giving one
of two exact sets of defined windings

* every integer ≥−1, or
* every integer ≤+1.

Neither set occurs at any fixed offset for all sufficiently
late cycles. We give the sign test deciding between them.
For the times with θ=c+π we test two intervals just **after**
that boundary, one allowing every integer and one allowing
exactly the negative integers. All interval lengths are
asymptotic to a positive constant times exp(−T*/4), where
T* denotes the corresponding boundary time in each case.
We do not classify the whole transition or claim optimal
lengths.

We also try to sharpen the locations of a,b and count all
opposite pairs on the 402-point grid in [306](../306-pair/).
No new solution of the wave equation or numerical pilot.
The choice of tests uses the earlier enclosures through
time 72 including the strict sign in 316.

## Locate a moving window

Use Q_σ,L_σ at the upper crossing x₀(T) as defined in
[299](../299-transient/). Let D(T)=x₀(T)−2π. By 316,

    D(T) ∼ d₀ exp(−βT)     with d₀>0 and .15<β<.16.

Also D′(T)→0. The estimate on the derivative field U_x
in 299 bounds U_xt in L². Since U_t tends to zero in L²
by [170](../170-settle/), the one-dimensional inequality
of 168 makes U_t tend to zero uniformly. Use implicit
differentiation at the real zero and Re U_x→A>0 there.

For θ near c take σ=+1. For θ near c+π take σ=−1. Write
s=T−T*. Reflection in the second case gives exactly

    Q_σ(T) = −σ exp(αT) I(T)/2,
    I(T) = ∫₀ᵀ exp(−αr) Re U(r,4ξ−r) dr,
    ξ=c+[s+σD(T)]/4.

Near T* the opposite Q tends to +∞ for σ=+1 and −∞ for
σ=−1, at rate exp(αT), since J(c+π)>0. For s→0 we have

    I(T)=J(ξ)+O(exp(−αT)),       I′(T)→J′(c)/4.

The second estimate follows by differentiation since U_x
is uniformly bounded, ξ′→1/4 and the upper endpoint term
vanishes. All estimates on a small fixed neighborhood of
T* converge uniformly to the corresponding functions of s.

Fix any bounded interval q₁≤q≤q₂ with q₁<q₂. Solve
I(T)+2σq exp(−αT)=0 near T*. At small fixed offsets on
opposite sides the signs disagree for large k since J
has a simple root. The derivative has fixed strict sign
throughout this neighborhood. Thus for each q there is
exactly one nearby solution. All converge to T* in the
sense s→0, uniformly in q. The mean value theorem at c
gives s=−σD(T)+O(exp(−αT)), so the entire interval is
on the claimed side. By implicit differentiation the
solutions are strictly monotone in q. The time interval
has length asymptotic to

    8(q₂−q₁) exp(−αT*) / |J′(c)|.                    (1)

In particular the width is smaller in order than its
distance to the fixed boundary.

## A second integral decides which loops fit

On these time intervals L_σ tends uniformly to

    L = − lim_{R→∞} [∫₀ᴿ Re U Im U(r,4c−r) dr
                     + ρ²(1+cos(2c−R/2))].

Here Re U Im U means the product at the displayed argument.
Reflection flips the imaginary part for σ=−1, canceling
the change of sign in L_σ. To see convergence, subtract the
limiting twist −ρ exp(−ix/4). Its product of real and
imaginary parts is −ρ² sin(x/2)/2. The integral of this
product along 4ξ−r from R to T is

    ρ² [cos(2ξ−R/2)−cos(2ξ−T/2)].

The second cosine tends to −1 since 2c−T*/2 is π modulo
2π. The difference from the twist is integrable in time,
uniformly in x by 316. The limit follows by first keeping
a fixed finite piece, then sending its length to infinity.
The other L coefficient is at worst O(T).

At a real zero use f for the incoming displacement on the
σ path, g on the opposite path. At the upper crossing the
limiting height and horizontal velocity of [299](../299-transient/)
at **fixed T** are

    b_T+f+g,
    V_T(f,g)=a_T+L_σ f+q f²+L_{−σ} g+Q_{−σ} g²,

where (a_T,b_T)=(Re U_x,Im U) at the crossing tends to
(A,ρ). Now consider large k on our time intervals.

### Near θ=c

Predict L≠0,1/2. With its enclosure [l,u] define

    h = 1/2                          if u<0,
        (1−1/(2l))/2                 if l>1/2,
        min(1,1/(2u)−1)/2            if 0<l≤u<1/2.

Set q*=L²/ρ. Choose

    q₁=(1−h²)q*,        q₂=(1−h²/4)q*.

These constants depend on the true limiting L. We will
certify a positive lower bound on their difference.

The scalar quadratic V(f)=A+Lf+qf² has a strictly
negative minimum. With z=√(1−q/q*) in [h/2,h], its two
roots are

    −ρ/[2L(1±z)].

If L<0 or L>1/2, both have strictly positive height ρ+f.
Call this case **above**. If 0<L<1/2 both have strictly
negative height. Call this case **below**. These follow
from the definition of h, uniformly for the whole q range.

For large k, V_T≤0 is confined to the same strict
half-plane of heights, and its minimum is strictly negative
there. Indeed set g=0 and use the scalar minimizer to
obtain a negative value. Conversely, from V_T≤0 complete
the square or use

    V_T ≥ a_T+L_σ f+q f²+Q_{−σ} g²/2−L_{−σ}²/(2Q_{−σ}).

Then f stays bounded and g→0 because Q_{−σ} grows
exponentially. Any limiting point of a sequence with
V_T≤0 has V(f)≤0 for a subsequential limit q, hence
lies strictly on the predicted side. This excludes
all counterexamples for sufficiently large k.

### Near θ=c+π

On the interval 1≤q≤2 the two Q have opposite strict
signs. At each chosen T the two pulses in 299 can
therefore make loops of either sign. The pulse heights
can depend on T and the shifted images miss the windows
because c is neither 0 nor π/2 modulo π. This gives every
integer.

For a second interval put B=2+2 max(|l|,|u|) and choose
−B−1≤q≤−B. This time Q_{−σ} tends to −∞. The scalar
quadratic V is negative on f≤−ρ. At −ρ it is at most
ρ[1/4+|L|−Bρ]<0 and its derivative there is positive.
The same boundedness argument applied to −V_T shows
that V_T is strictly negative whenever b_T+f+g≤0
for all sufficiently large k.

## Turn the inequalities into exact sets

Keep one of these late times fixed. In the upper window
where Re U crosses from left to right, each strict velocity
rule on a **closed** half-plane of heights persists for u.
Indeed the signed quadratic in the rule has positive
definite quadratic part. On the indicated half-plane
it is bounded below by a positive multiple of 1+f²+g².
At infinity this follows by positive definiteness, and
on compact sets by strict positivity. Allow small changes
of the coefficients and of the height cutoff by continuity
using these same two regions. Now shrink the spatial
window and apply (1) of [306](../306-pair/), including its
uniform error O_T(‖P‖₃)(1+f²+g²). This handles all allowed
pulse shapes, even ones with very high peaks. Reflection
gives the lower-window rules with height and velocity both
negated. In its formula substitute the negatives of the
two incoming displacements in exchanged order. Reflection
is used only for the background coefficients. Away from
these two windows Re U stays bounded away from zero for
fixed T and the real part of u keeps its sign.

As in 306, compare each arc of u with the corresponding
arc of U traced in reverse, closing the ends by straight
connections. The two correction windings add to the change
from −1. Count a crossing of the negative imaginary ray
by the sign of the real slope, and on the positive ray
use its negative. Only one chosen ray per closed curve is
used. For defined winding the crossings on that ray are
finite and transverse by the strict velocity rule.

* **Above.** In the upper window every crossing below zero
  moves right. Count on the negative ray. The reversed
  background does not meet it. In the lower window every
  crossing above zero moves left. Count on the positive
  ray. Both corrections are nonnegative. To make any
  number of counterclockwise loops, use the negative
  minimum of V_T at positive height and a large negative
  g alone for positive velocity at negative height.
  The scaled arcs and the return to the unaltered
  background are justified just below. Thus the answers
  are exactly the integers ≥−1.
* **Below.** In the upper window count on the positive
  ray. Each new crossing there moves right, contributing
  −1. The reversed background contributes +1. In the
  lower window use the negative ray. The new crossings
  move left, also contributing −1, with +1 again from
  the reversed background. Each correction is at most
  one, giving total winding at most +1. Arbitrarily many
  additional clockwise loops are possible using the
  negative minimum below zero and zero profiles above.
  The two remaining answers 0,+1 are reached by flipping
  one or both crossings as detailed below. Thus all
  integers ≤+1 occur.
* **Second interval near c+π.** In the upper window all
  crossings below zero move left. In the lower window
  crossings above zero move right. The same count as in
  the first case now makes both corrections nonpositive.
  Large negative g alone gives negative velocity below
  zero. Zero profiles give positive velocity above.
  Clockwise loops therefore give exactly the integers ≤−1.

For any prescribed finite number of loops use the two
profile pairs of opposite heights and velocities just
specified. As in 299, start on the left for counterclockwise
loops or the right for clockwise loops. Give the lower leg
and then the upper leg lengths 2/|V_T| in the scaled
coordinate. Smooth transitions costing less than 1/4 in
total horizontal travel preserve the orientation. Aim the
profiles by the continuous shift argument of 299, subtract
the finite Fourier projection, and then take widths tending
to zero. At fixed T the limiting scaled curve stays away
from zero. The shifted images near x₀±2T stay away from
both crossings, because the limiting residue avoids 2πℤ.
Thus the winding correction of the original curve equals
the signed number of loops. No loops gives the original −1.

For the separate flips in case **below**, use only the
large-Q path (g) in each chosen window. With f=0 the upper
velocity is positive for all g once k is large because

    a_T−L_{−σ}²/(4Q_{−σ}) → A > 0.

Use the reflected path below. For the upper crossing use
a pulse of height −3 in g, and +3 below. The shifted images
miss both windows. Taking the windows small also separates
the starting centers even for both pulses together. The
unused path displacement in each is uniformly small after
projection as the widths shrink. Thus strict monotonicity
in each window survives by (1) of 306 and continuity for
these bounded profiles. Center each pulse at the actual
zero of the respective real part using the intermediate
value argument or the two-coordinate rectangle argument
of 306. At the opposing edges the real part keeps the
sign of Re U independently of the other trial center.
Each changed crossing now contributes one additional
turn relative to the background, as required.

## Enclose the two roots and the two values of L

Use the existing reference polynomial W through 72,
from the second [156](../156-persist/) trajectory followed
by [168](../168-scale/) and [316](../316-boundary/).
This W is the comparison in the original field coordinates.
No new trajectory is needed. Rely on those full replays.

Let Δ be 12·(33/32) times the largest saved E128 divided
by 2¹²⁸ in 316. This bounds |U−W| uniformly. Indeed on
a step with negative growth g≥−1/4, the incoming error
plus integrated residual is at most (33/32) E_out by
the 316 recursion. On a positive growth step E_out
itself works. This includes the incoming bound of the
first step. It dominates the old Y at time 20, which
by monotonicity also covers earlier times. Use the
respective maximum-norm factors 12 and 5.

For each step of length 1/H use 16 equal panels in local
time v in [0,1]. Here H=16 before time 20 and H=8 after.
Let aₚₙ be the signed integer coefficients at angular
index n and local time power p, divided by the common
scale 2⁸⁰. With zₙ=(1+|n|)/(4H), define

    M_m = Σ_{p,n} |aₚₙ| Σ_{i=0}^{min(p,m)}
          binom(m,i) p!/(p−i)! zₙ^{m−i},    m=0,…,4,
    M_θ = Σ_{p,n} |n aₚₙ|.

These bound the time derivatives in v of W on a ray
with or without weight exp(−αr), and the angular
derivative respectively. Require M₀<100 on each step.
Use composite Simpson integration. The respective
quadrature bounds for J through 72 and
I₇₂=∫₀⁷² Re W Im W on that ray are

    E_J = Σ_steps M₄/(180 H·16⁴),
    E_I = Σ_steps [Σ_{m=0}^4 binom(4,m) M_m M_{4−m}]/(360 H·16⁴).

Indeed the second integrand is Im(W²)/2. For completeness
on two adjacent panels with unit panel width, Simpson
integrates every cubic exactly. The cubic Hermite
interpolant matching values at −1,0,1 and derivative at
0 has pointwise remainder bounded by
sup |f⁽⁴⁾|·x²(1−x²)/24 by repeated Rolle. Its integral
is bounded in error by sup |f⁽⁴⁾|/90. Rescale and sum.

At a node r=j/(16H) use the jth power of
exp((−u−in)/(64H)), u=1 for J and 0 for I₇₂. Use the
absolute time index j, including the offset 20 after
the join. Multiply by exp(inθ) using powers of exp(iθ)
with conjugation at negative n. For the tail cosine
multiply the second power of exp(iθ) by the sixteenth
power of exp(−36i/16). Compute every base by degree 40
Taylor expansion about zero, rounding both coordinates
down to multiples of 2⁻⁸⁰. From one, use successive
multiplication by the rounded base with the same rounding
after each step. No other rounding in the integrations.

All base arguments have modulus <3. The base Taylor error
is below 21·3⁴¹/41! <2⁻⁸⁵. With rounding the error stays
below 2⁻⁷⁹. The next power error is at most 1+2⁻⁷⁹ times
the previous error plus 2⁻⁷⁸. By induction use j·2⁻⁷⁷,
less than 2⁻⁶³ up to j=9216. Hence each product of
the two powers has error below 2⁻⁶¹. With M₀<100 and
length 72, 10⁻⁹ suffices for each integrated result
even after allowing for the product and tail cosine
in the L calculation.

For J the overall error bound on the computed value is

    B_J = E_J+4Δ+7.2/60000000+10⁻⁹.

The tail uses |U|<9/5 and exp(18)>60000000. For each
bracket in 312 use 20 bisections on the computed J,
replacing the endpoint whose predicted sign matches
the result at the midpoint. Treat an exact zero in the
computation as positive for this choice only. Use the
final midpoint c₀ as a candidate. These choices need no
certification because the proof uses **only** the final
residual and the certified original bracket.

Use |J′|>.47 within both brackets by 312. Round
(|computed J(c₀)|+B_J)/.47 **up** in units of 10⁻⁹
to obtain d_c. The true root differs from c₀ by at
most d_c by the mean value theorem. Estimate L by

    −computed I₇₂(c₀) − (15/16)[1+computed cos(2c₀−36)].

Allow error

    B_L = E_I + Σ_steps (M₀+Δ)Δ/H
                + d_c [2+Σ_steps M₀ M_θ/H] + .0011 + 10⁻⁹.

Here the two sums cover the field error and the angular
uncertainty in the squared field. The 2 allows for
the derivative of the cosine term. The remaining tail
difference from the twist is below .0011. Indeed with
H₇₂ from 316 the supremum of the field difference at
72+s is at most 12H₇₂ exp(−s/10), so the cost is at
most 120H₇₂(1+6H₇₂).

## Tests fixed before scoring

Use standard Python in `moving.py` and an independent
`check.py`. Read the three polynomial tables and the
saved `arcs.csv` of 312 and `capture.csv` of 316. Compute
all stated bounds by integer or rational arithmetic.
Use frequency sums first for J. For the product integrate
the pointwise field at both angles. In the checker use
independent expansion of the Simpson weights, complex
powers and local field polynomials.

* In `roots.csv` save c₀ as a fraction, d_c in billionths,
  the signed computed J rounded down and B_J up in the
  same units. Save the resulting [l,u] for L by outward
  rounding to millionths. Predict d_c<10⁻⁵ and u−l<.02
  at both roots. Require both intervals for L to avoid
  0 and 1/2. No case above or below is presupposed.
* Using the closed root enclosures determine which
  indices 1,…,402 have l/128 strictly between a and b.
  Here l denotes the earlier grid index, independent
  of the lower endpoint for L. Predict none unresolved
  and exactly 146 opposite pairs. This estimate comes
  from the displayed values near the roots in 299.
* In `windows.csv` keep one row per root with the
  classification above or below, h, the lower bound
  3h² min(l²,u²)/4 for q₂−q₁ and a lower bound on
  the leading width coefficient in (1). Use fractions.
  For the latter multiply the preceding bound by 8/30.
  Indeed |J′|<30 by 312, since |P′|≤B₂ for that
  trigonometric polynomial. Require positive bounds.
  For the partner windows verify Bρ>1/4+max(|l|,|u|)
  using ρ>.96. Both partner q intervals have length one.
* As sign controls take synthetic L=−1,1/4,1 using exact
  point enclosures. Require the respective cases above,
  below, above. At both q endpoints check strict heights
  of both scalar roots using the displayed root formula.
  Test the crossing count by tracing one through four
  rectangles both ways with signed displacements ±2 and
  heights ±1 as in 299. Taking q=2q* must remove all
  negative scalar velocities by completing the square.

Reject each miss separately and keep the other results.
A failure to certify a root leaves its moving comparison
open. A sign failure for L leaves that root's first
classification open. The actual small pulses and the
existence, exclusion and length claims depend on the
proof. No starting k or uniform pulse width is predicted.
