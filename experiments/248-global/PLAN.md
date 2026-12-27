# 248 · Is there any other crossing at the transition?

[246](../246-critical/) studies a local change of the zero set in a
two-parameter family. A second simultaneous change elsewhere on the ring,
or a later slip after an apparently stable winding, could still invalidate
a prediction for the whole wave. Try to rule both out at the critical
launch itself. If this works, extend the result to an open neighborhood
by continuity.

Use the same period 8π, θ=x/4, u=R+iI and

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    u(0,x)=1,   u_t(0,x)=i[2 sin θ + b sin(2θ) + c cos θ].

Require the full replay and local proof of 246. Take its closed interval
for b★ and its time bound T★. The exact solution there has c=0,
u(T★,0)=0 and I_x(T★,0)=0. Reflection makes R even and I odd.
Our prediction is **one spacetime zero over all time at that launch**.
No additional zeros should intervene in the local changes studied in 246.

## Selection and pilot

The coarse searches in [241](../241-branch/) suggested no remote
crossings for nearby launches. The driver of 246 completed its 71-step
calculation and reported no missed forecasts before this plan. Its full
replay remains a prerequisite. We chose a patch centered on x=0 containing
the 246 time window, with physical half-width about .125. We looked at
its corners and the terminal energy in a separate binary64 pilot.

The pilot used b=1.1722992, c=0, 512 equally spaced sites starting at
zero, Fourier differentiation with frequency ℓ/4, nodal nonlinearity and
classical fourth-order Runge–Kutta with 128 steps per unit. At times
4.375 and 4.40625 evaluate the Fourier series at x=0 and x=8 atan(1/64).
Across these four points the results rounded outwards were

| Measurement | Pilot range |
|---|---|
| R_t | (−.391,−.379) |
| I_xt | (−.015,−.009) |
| R_xx | (−.474,−.461) |
| I_xxx | (.047,.059) |
| radius | (.0029,.0092) |

At those two times the absolute Fourier coefficient sums for spatial
orders zero through five were all below 3. At time 13 the energy
estimated by a nodal mean with Fourier spatial differentiation was
about .90328. This pilot informed the choice to keep the patch and to
test time 13. It cannot check an exact critical point or the intervening
signs. The new tests require strict margins for the full patch, every
other space and time point and the terminal comparison.

## The patch needs no inversion of a singular derivative

For 4.375≤t≤4.40625 and 0≤x≤8 atan(1/64) predict

    R_t<0,      R_xx<0,      I_xt<0,      I_xxx>0.

Since R_x(t,0)=0, any positive-x zero of R has R(t,0)>0 and hence t<T★.
Then I_x(t,0)>0 by I_xt<0 and I_x(T★,0)=0. But I(t,0)=I_xx(t,0)=0
and Taylor's formula gives

    I(t,x)=x I_x(t,0)+x³ I_xxx(t,ξ)/6 > 0

for some 0<ξ<x. This excludes a common zero. Reflection covers negative x.
The negative time derivative gives uniqueness on the axis. This step
requires the *exact* vanishing of the axial slope for b★. It makes no
claim of a single zero in the patch for every b inside its enclosure.

## A new reference centered on the certified interval

Read `b_star` and `T_star` from the 246 bounds. Require its time
interval strictly inside the patch. Round the midpoint of the b interval
to the nearest multiple of 2⁻⁴⁸, ties up, and call this number b₁.
Let η be the largest distance from b₁ to the two endpoints. Its use is
important because the error allowed at launch is multiplied across 208
steps. As a stress test run just the error propagation with the broader
initial budget 2⁻²⁶ of the original local search about the new center.
Predict failure of its Y<1/4096 condition before or at time 13.

Use the [156](../156-persist/PLAN.md) real Fourier reference w for b₁
with no cosine. Use step variable σ=16t−j+1 on step j, time degree 16,
spatial modes −128 through 128 and scale S=2⁸⁰. The launch is exact
since the second sine contributes ±b₁S/32 to the time-degree-one row
at modes ±2, and the first contributes ±S/16 at modes ±1. Use the
same joins, nearest cancellation, complete residual integral I_j
through time degree 48 and modes ±384, and upper and lower squared
radius bounds U,V as 156. Start Y at η. This covers the initial RMS
error. Apply the same upward-rounded Y recursion. Require Y<1/4096
and U≤6 throughout. Then E=5Y bounds |u−w| everywhere on each step,
for every b in the closed enclosure with c=0.

Through step 71 use the [246 characteristic estimates](../246-critical/PLAN.md#derivatives-through-order-three).
The initial characteristic differences equal the velocity difference
and its first two spatial derivatives. Start (d₁,d₂,d₃) at
(η,η/2,η/4). Here there is no tangent correction to w. Write M_ab for
the sum of absolute Fourier and time coefficients after taking a
physical time and b physical spatial derivatives. These use 16ᵃ times
the falling time factorial and (|ℓ|/4)ᵇ. Use the freshly updated bounds
on each step in order and round upward to multiples of 2⁻¹²⁸,

    d₁ += 27E/16 + 28 I_j,
    d₂ += (27d₁+18E M₀₁)/16 + 28·96 I_j,
    d₃ += (27d₂+18E M₀₂+18d₁(2M₀₁+d₁)+6E M₀₁²)/16 + 28·96² I_j.

These d values bound the spatial derivative errors in increasing order.
The errors for R_t and I_xt are bounded by d₁+E/4 and d₂+d₁/4.

## Cover every earlier time and position

Use the two charts for 0≤θ≤π in [183](../183-slips/PLAN.md). For
0≤y≤1 the exact angular unit is

    exp(iθ)=[±(1−y²)+2iy]/(1+y²).

The first chart uses the positive sign. In both charts |dx/dy|≤8.
Reflection covers the other half. On each step and chart cover the
closed square in (σ,y). On step 71, first chart only, use these
initial rectangles instead.

* Cover 1/2≤σ≤1 with the full y interval by exclusion.
* For 0≤σ≤1/2 cover 2⁻ᵏ≤y≤2¹⁻ᵏ by exclusion for k=1,…,6.
* On 0≤σ≤1/2, 0≤y≤1/64 test all four derivative signs of the patch.

For a rectangle of full widths Δσ,Δy put h_t=Δσ/32 and h_x=4Δy.
At its center evaluate the components of w,w_t,w_x exactly. The
variation bound for each component A of the reference wave is

    |A_t| h_t + |A_x| h_x
        + (M₂₀ h_t² + 2 M₁₁ h_t h_x + M₀₂ h_x²)/2.

This is Taylor's theorem along the straight segment in physical
coordinates from the center to the tested point. Require |A| larger
than its variation plus E for at least one component. Keeping separate
first derivatives can help near a cubic contact where one component
changes much more slowly than the other.

On the patch, for each required derivative of order (a,b), use instead
its reference center value with variation M_(a+1,b) h_t + M_(a,b+1) h_x.
Add the corresponding derivative error above. Require all four strict
signs. If an exclusion or sign test fails, bisect the longer physical
bound h_x or h_t, choosing time on a tie. Limit depths to 22 in
each coordinate measured from the full square. Use the other direction
if the chosen one has reached its limit. Retain any unresolved
rectangles and reject the corresponding test. No extension of the
search is planned.

## Beyond time 13

At time 13 require the [156 energy comparison](../156-persist/PLAN.md#terminal-energy-and-winding)

    (88/7)(√J+6/4096)² < .939,

with its upward rounding of √J to a multiple of 2⁻⁸⁰. Here J is the
normalized energy of the reference wave in 156. Also test the stricter
forecast of an upper bound below .925. The .939 bound and monotone
energy suffice to exclude all later zeros. A failure of the broader
initial budget stress test is only a limitation of that estimate.

## What transfers to nearby launches?

If all proof tests pass, the critical solution has no other spacetime
zero. At that point the signed local degree in (t,x) is −1. Indeed,
perturb b slightly downward with c=0 in a small isolating disk.
The local result of 246 gives just one simple negative zero and
continuity keeps the boundary nonzero. The local degree is unchanged.
Likewise a double fold zero has degree zero by perturbing c toward
the side without that pair in a small isolating disk.

Take a small open spacetime neighborhood of the critical zero on
which the 246 graph proof applies. Its complement through time 13 is
compact, with strictly positive minimum modulus at the critical launch.
Continuity in b,c preserves this separation in a sufficiently small
parameter neighborhood. The time-13 energy depends continuously on the
same parameters, so it stays below the barrier after shrinking again.
The local proof then counts **all** events for all nearby launches.
The winding starts at zero and changes by each local degree, using
increasing x on the final time face. Predict the following alternatives.

* At or below b★ there is one change from 0 to −1.
* Above b★, for c=0 expect 0 → −2 → −1. For 0<|c| below the true
  local fold magnitude expect 0 → −1 → −2 → −1.
* Exactly at a fold there is a simple negative event and a later
  double zero with no net change. Above the fold magnitude there is
  just the single negative event.

In each case the final −1 persists. Winding is undefined at a zero.
The fold scale in 246 is asymptotic. These conclusions give no
numerical lower bound on the neighborhood size and do not rule out
other transitions far from b★.

## Verification and records

Use integers and rational arithmetic. Record trajectory and propagated
bounds in `steps.csv`, coverage and sign decisions in `boxes.csv`,
and the input interval, stress result and energy tests in `terminal.csv`.
Retain missed forecasts. The fast audit may accept the polynomial and
box summaries. A full replay must independently verify all initial
conditions, joins and complete residuals, every error bound, all
chart and partition decisions and the terminal comparison. It also
requires the 246 proof and its complete replay. Failure of either the
patch or a single exclusion leaves the global count open. A failed
energy test leaves later times open.
