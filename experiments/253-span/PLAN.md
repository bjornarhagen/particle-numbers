# 253 · Can one calculation cover a whole band of launches?

Use the continuous wave of [246](../246-critical/), with **no cosine**,

    u_tt+u_t/2=u_xx+(1−|u|²)u,       x modulo 8π,
    u(0,x)=1,   u_t(0,x)=i[2 sin(x/4)+b sin(x/2)].

Let b₁ be the midpoint of the 246 enclosure of b★ rounded to the
nearest multiple of 2⁻⁴⁸, ties up. Test

    b=b₁+αd,      −1≤α≤1,      d=129/2²⁰.

Predict that every b≤b★ in this interval has exactly one zero for all
time and the winding changes from 0 to −1. Above b★ predict exactly
three zeros, with the two off-axis zeros together before the central
one, giving 0 → −2 → −1. Include the exact critical launch.

## Prior evidence and dependencies

The [241](../241-branch/) sweeps suggested the ordering. The verified
local result of 246 is required for the axial slope signs in a narrow
strip and the local degree at the transition. We chose the interval
to include μ=b−b★=±2⁻¹³. At positive μ of that size, the
[244 numerical tests](../244-cusp/events.csv) with c=0 found outer
positions near ±.06638 and times near 4.389157 and 4.391847. Use
those earlier observations to choose a finite gap test below. No new
pilot on this interval was run.

The patch, charts, derivative and energy methods are from
[248](../248-global/PLAN.md), including its exploratory corner and
energy estimates. Only its code and analytic ideas are used here.
This test independently recomputes all necessary bounds and requires
no 248 numerical conclusion. A failure there would require checking
whether the same problem affects this calculation.

## Interpolate the launch, then test its full residual

Use three real Fourier references w₋,w,w₊ for b₁−d,b₁,b₁+d. Each
uses the complete [156](../156-persist/PLAN.md) construction through
time 13 as specified in 248, with integer scale S=2⁸⁰, step length
h=1/16, local time degree 16 and modes ±128. The velocity rows at
modes ±2 are ±bS/32 for the respective launches. Retain the full
residual integrated RMS bounds I₋,I₀,I₊ including time powers through
48 and modes through ±384. Define

    p=(w₊−w₋)/2,    r=(w₊+w₋)/2−w,    F=w+αp+α²r.

These are exact polynomials. F starts at the correct field and velocity
for *every* α and preserves the joins. The quadratic interpolant of the
three residuals uses weights (α²−α)/2, 1−α², (α²+α)/2. Their magnitudes
are bounded by |α|, 1, |α| respectively. For F the linear terms in the
equation follow this interpolation exactly. In F² conj(F) a power αᵏ
of degree k≥3 is replaced by α for odd k and α² for even k when
interpolating. The discrepancies are all bounded by |α|.

Use absolute derivative coefficient sums as in 248. Write W_m,P_m,R_m
for the purely spatial sums for w,p,r, respectively, and form W(y)=
Σ W_m yᵐ/m! through m=2, likewise P,R. For order m let N_m be m!
times the coefficient of yᵐ in

    P³+6WPR+3WR²+3P²R+3PR²+R³.

These are all the cubic terms of α degree at least three, bounded
by the product rule. Thus the integrated RMS residual for F is at
most I₀+|α|(I₋+I₊+hN₀). The integrated supremum of its m-th spatial
derivative is at most

    28·96ᵐ[I₀+|α|(I₋+I₊)] + |α| h N_m.

## Affine error bounds

Use U,V for w and growth multiplier g of 156. Require U≤6, its growth
test and all error prerequisites. Starting at zero update

    Y₀ ← g(Y₀+I₀),      Y₁ ← g(Y₁+I₋+I₊+hN₀),       E_i=5Y_i.

Round all energy and characteristic updates upward to 2⁻¹²⁸ spacing.
Write Y=Y₀+Y₁, E=E₀+E₁. Require Y<1/4096 and
6(P₀+R₀+E)<1/64. Thus all radii between F and u stay below three
and the squared radius differs from that of w by less than 1/64.
As in 246 this closes the growth bound by continuity on each step.
The actual 156 error norm for u−F is bounded throughout by
Y₀+|α|Y₁ and the position error by E₀+|α|E₁.

Through step 71 start the following at zero and use fresh values
in the order given. Put X_m=W_m+P_m+R_m, I=I₀+I₋+I₊.

    f₀ += 27hE₀ + 28 I₀,
    f₁ += h(27E₁+N₀) + 28(I₋+I₊),       f=f₀+f₁,
    g₂ += h(27f+18E X₁+N₁) + 28·96 I,
    g₃ += h(27g₂+18E X₂+18f(2X₁+f)+6E X₁²+N₂) + 28·96² I.

The [246 characteristic argument](../246-critical/PLAN.md#derivatives-through-order-three)
gives errors f₀+|α|f₁, g₂, g₃ for the first three spatial derivatives.
For time and mixed space-time derivatives use f+E/4, g₂+f/4.

## The patch and its complement

Write u=A+iB. Use exactly the [248 rectangles and bisection rule](../248-global/PLAN.md#cover-every-earlier-time-and-position),
including the depth limit 22. For a derivative of order (a,b), use
the corresponding absolute coefficient sums W_ab,P_ab,R_ab in
physical coordinates. The second subscript here counts spatial
derivatives.

* For every ordinary exclusion test use the same component-wise Taylor
  bound on w as in 248. Add E and, for the same component of p,
  its absolute center value plus P₁₀ h_t+P₀₁ h_x. Also add R₀.
  Require this total below the corresponding absolute component of w
  at the center, in at least one of the two components.
* In the patch, 4.375≤t≤4.40625 and 0≤x≤8 atan(1/64), use the first
  derivative variation of each tested derivative of w as in 248.
  Add P_ab+R_ab and the appropriate error bound for u−F. Require

      A_t<−.30,    −.06<B_xt<0,    A_xx<0,    B_xxx>0.

To check a unique axial root T(b) and the slope s(b)=B_x(T(b),0),
evaluate at (t₀,0) with t₀=4.39213549. Define

    r₀=|Re w|+E₀,        r₁=|Re p|+R₀+E₁,
    s₀=|Im w_x|+f₀,      s₁=R₁+f₁.

Require r₀+r₁ below .30 times the distance of t₀ to each time
edge of the patch. The signs on the two time faces at x=0 give
existence. The time derivative gives uniqueness and

    |T(b)−t₀|≤(r₀+|α|r₁)/.30.

Thus |s(b)−α Im p_x|≤s₀+|α|s₁+(.06/.30)(r₀+|α|r₁).
For |α|≥2⁻¹⁴ predict that s has sign opposite to α. Require

    −Im p_x > 2¹⁴s₀+s₁+(.06/.30)(2¹⁴r₀+r₁).

Require the remaining interval |α|≤2⁻¹⁴ to lie within the
246 b window, with the full b★ enclosure in its interior. The
246 time window lies inside the patch, so its root is the same one.
This supplies the signs of s on both sides and exact equality at b★.

## All times and all positions

At time 13 bound the 156 norm of u−w by Z=Y+‖p‖_Y+‖r‖_Y,
where ‖v‖_Y² is the mean of |v_t+v/4|²+|v_x|²+9|v|²/4.
Compute both reference norms by Parseval, rounding square roots
up to multiples of 2⁻⁸⁰. Require Z<.01. Then |w|≤√6,
|u−w|≤5Z, so |w|+|u|<5. The squared norm comparison constant for
the energy in 156 is at most 1+1/36+25/(2·(3/2)²)<9. With J for w
and the same rounding for √J require

    (88/7)(√J+3Z)²<.939.

This excludes zeros at and after time 13. The winding at 13 is
constant over the interval of b by continuity. Determine it at b★.
The [248 patch argument](../248-global/PLAN.md#the-patch-needs-no-inversion-of-a-singular-derivative)
uses the four signs and s=0 to exclude any off-axis event there.
The critical center has local degree −1 by slightly reducing b in
the 246 local result. Thus the winding at 13 is −1.

At any other b the axial root has signed determinant A_t s. At
positive x in the patch, integration from zero gives A_x<0,
B_t<0 and B_xx>0. Any off-axis zero occurs earlier than the
central one by strict decrease of A in time and position there.
Since B(t,0)=B(t,x)=0, strict convexity gives B_x(t,x)>0.
Thus A_t B_x−A_x B_t<0. Reflection gives the same sign at the
partner. All zeros are simple for b≠b★ and hence finite in number
by compactness. The total degree −1 forces precisely the claimed
counts and time order.

## Two controls

1. Omit the middle launch and interpolate the two endpoints linearly.
   Write the reference as m+αp with m=w+r. The residual discrepancy
   has bound 3M₀P₀²+P₀³, where M₀ is the absolute sum for m. Use
   the larger of I₋ and I₊ plus h times that discrepancy, the same
   g based on w and initial error zero. For each step require the same
   two error tests as above using this Y and E=5Y. Record the first
   failure. Predict at least one failure by time 13. Failure would
   show a limitation of these linear interpolation bounds.
2. At b=b★+2⁻¹³ predict a gap between pair and center strictly between
   .002 and .0034. Also require b★−2⁻¹³ inside the tested span.
   Include the whole b★ enclosure in these tests. Bound F at the
   following positions and times using the implied α interval,
   interval arithmetic on the quadratic and error E.

| y=tan(x/8) | Earlier t | Later t | Required signs |
|---:|---:|---:|---|
| 0 | 4.39184 | 4.39185 | A positive then negative |
| .0075 | 4.3895 | 4.3898 | A positive then negative, B negative at the earlier time |
| .009 | 4.3885 | 4.3888 | A positive then negative, B positive at the later time |

   On that positive spatial interval every position has a unique
   time of A=0 in the patch by monotonicity and the end signs.
   Since B_t<0, its value at that time changes from negative on the
   left to positive on the right. This puts the positive crossing
   inside the spatial interval. Its time is between 4.3885 and
   4.3898 by monotonicity. Compare the resulting gap bounds to the
   targets separately from the full count.

## Records and limits

Save complete residual and error summaries in `steps.csv`, partition
and margin summaries in `boxes.csv`, and parameter, slope, energy,
stress and gap comparisons in `tests.csv`. Use integer and rational
arithmetic with outward bounds. Keep missed forecasts. A fast audit
may rely on polynomial and box summaries. Full replay must verify
each input, join and complete bivariate residual and independently
check the coefficient combinations, error bounds, all chart decisions
and all terminal and gap tests. The complete 246 replay is a prerequisite.
A failed comparison withdraws only the dependent conclusions. There is
no prediction here for a nonzero cosine or a larger b interval.
