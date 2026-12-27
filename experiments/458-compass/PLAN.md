# 458 · Can the snapshot tell us where to look?

[456](../456-ripple/) moved the initial arrows by a sine
ripple of unknown orientation. At two opposite sites the
arriving waves have the same added phase. Can we find that
pair using just the brightness at one time?

## Predictions

Use exactly [456's setup](../456-ripple/PLAN.md#prediction),
including the push and the scaled time T. The hidden winding
is n≥1,000,000, and 0<δ≤1/4 measures the ripple in radians.
Write θ=x/R for the camera angle in radians, χ=θ+ψ for the
shifted angle, and J(θ)=exp(T/2)|u(T,x)|² for brightness
in units of the old cutoff. The two sites we want satisfy

    χ=π/2 modulo π.

The added phase at launch was δ sin χ. Its values at the
two arrival points differ by 2a cos χ, where a=δ sin(T/R)>0.
Call the desired sites nodes of that difference. We make
no assertion that the wave itself vanishes there.

Use opposite-point readings

    S(θ)=[J(θ)+J(θ+π)]/2,      D(θ)=[J(θ)−J(θ+π)]/2.

* Near a bright return the **exact maxima of S** locate the
  nodes. At a reversed return they are the **minima**.
  We specify both regimes below. The statement concerns
  the full nonlinear solution, not only its leading term.
* At **every** count in range, either S or D suffices to
  locate the diameter. A single test at zero selects which.
* Given n≤N and a lower bound on δ, predict a finite search
  to within **1/N radian**. Use at most
  10+4⌈log₂ N⌉ individual brightness readings. Allow
  independent absolute errors at most ε≤δ²/(64N) in J.
  Use the lower bound on δ when setting the error budget.
  The search assumes exact positions and arithmetic and
  repeated access to a frozen frame. The charge counts
  readings, not a full pre-recorded grid or the cost of
  steering the camera.

This tests location only. Whether the site gives the
arithmetic label is a separate question for [457](../457-nodes/).
We assume one sine ripple. Arbitrary phase errors can break
the symmetries we use.

## Two symmetries and two estimates

Set C=cos(2π nα), H=sin(2π nα), where α=(3−√5)/2. The
leading brightness from [456](../456-ripple/PLAN.md#the-two-returning-waves)
is cos²(π nα+a cos χ). Its opposite combinations are

    S₀=(1+C cos(2a cos χ))/2,
    D₀=−H sin(2a cos χ)/2.

As a function of χ the **exact** J is even. Translating
the launch to χ gives exp(i nχ+iδ sin χ) up to one constant
phase. Reflection about χ=0 with complex conjugation preserves
this profile, the real push and the equation. Use uniqueness.
Thus S is even and π-periodic. D is even and changes sign
after π. In particular S′ vanishes at both 0 and π/2,
D′ vanishes at 0 and π, and D vanishes at π/2. Primes here
denote derivatives in χ. We will prove

    |J−J₀| < .001,       |S″−S₀″| ≤ .68 δ²,
                         |D″−D₀″| ≤ .052 δ.                       (1)

The δ² in the middle matters for very small ripples.
The first order error cancels between opposite sites.

## Why the choice works

Choose S if the measured S(0) differs from 1/2 by at least
.4. Let σ be the sign of this difference. By (1), including
measurement errors, C has sign σ and |C|≥.796. For
0<χ<π/2 put d=min(χ,π/2−χ). Then

    σ S₀′=|C| a sin χ sin(2a cos χ)
          ≥ .95 |C| a² sin(2χ)
          ≥ .95·.796·.9²·(4/π) δ² d.

Use .9δ<a≤δ, sin z≥.95 z on [0,1/2] and the chord bound
for sine. The derivative error is at most .68 δ² d since
it vanishes at the two ends. Hence σ S′≥.09 δ² d. Thus
σ S has its maxima **exactly at the nodes** and minima on
the perpendicular diameter. This proof works whenever
|C|≥.796, even independently of the branch selection.

Otherwise choose D. Since cos(2a cos ψ)≥7/8 we have
|C|≤.804/(7/8), so |H|>.39. For 0<χ<π put
d=min(χ,π−χ). Then

    sign(H) D₀′=|H| a sin χ cos(2a cos χ)
               ≥ .39·.9·(7/8)·(2/π) δ d.

Again use (1) and the endpoints. This gives
sign(H) D′≥.13 δ d. D has its only zeros on the nodes,
and the two values at θ and θ+π have opposite signs away
from them. No prior knowledge of H is needed.

## Find the diameter

Write q=⌈log₂ N⌉. We count each request afresh, except
that the initial opposite pair gives both S(0) and D(0).

**S branch.** Use

    Z(θ)=σ [S(θ+π/4)−S(θ−π/4)].

By symmetry and monotonicity this has the sign of sin(2χ),
with zeros exactly on the two perpendicular axes. If d is
distance to the closer axis in radians then

    |Z| ≥ .09 δ² (π d/2−d²) ≥ δ² d/16.

Indeed for 0≤χ≤π/4 integrate the derivative bound for σ S
from π/4−χ to π/4+χ. The other sectors follow by reflection
and interchange.

Evaluate Z at zero. A positive value puts the desired
positive-to-negative crossing in [0,π/2]. A negative value
puts it in [π/2,π]. Bisect that interval q times and take
its midpoint. In this operation and the initial comparison,
trust a measured sign only when its magnitude exceeds 2ε.
Otherwise we are within 64ε/δ²≤1/N of some axis. Compare
σ S at the current angle and a quarter turn farther. Take
the larger. Indeed within π/8 of an axis, the true gap is
at least .09 δ² times the integral of d from π/8 to 3π/8,
or .09 δ²·3π²/64. This exceeds 2ε. Stop immediately.
This costs at most 2+4+4q+4 readings.

**D branch.** Bisect [0,π] using the sign at zero and at
the midpoints. After q+1 iterations take the midpoint.
Trust signs only above ε in magnitude. Otherwise stop at
the current angle. Integrating the derivative bound from
the nearest node gives |D|≥.13 δ(πd/2−d²/2)≥δ d/16,
now for d the distance to that node. Thus a stop costs at
most 32ε/δ≤1/N radians. This branch uses at most 2+2(q+1)
readings.

Both midpoint errors are at most π/(4·2^q)<1/N. Return the
chosen angle and its opposite. The requested readings lie
on a grid of 4·2^q sites, even if the final estimate falls
between those sites.

## Controlling the derivatives

Use [456's integral equation](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase)
for y=exp(t/4)u with leading field z and force

    F(t,y)=17y/16−exp(−t/2)|y|²y.

For this proof vary ψ with x fixed. This differentiates
the ripple without differentiating the fast rotation.
On brightness it is the same as differentiating χ.
All data are smooth. Translation in space with a constant
phase change also gives the solution's smooth dependence on
ψ. Use the equation through time 3. By 456 both fields lie
in the disk of radius 1.01. On this disk the operator norms
of the first three derivatives of F in its complex argument,
viewed in two real dimensions, are at most 2, 6.1 and 6.
For the first use the radial and tangential eigenvalues in
456. For the others differentiate the three factors.

Let Eⱼ(t) be the supremum in position and ψ of the jth
ψ derivative of y−z in absolute value. Write P for average
and O for half difference under ψ↦ψ+π. Put W equal to
the corresponding supremum of |P(y−z)″|. We claim, with
k=n/R, R=5/2 and h(t)=cosh(√2 t)/k,

    E₀≤5.5h,    E₁≤52 δh,    E₂≤260 δh,    W≤3320 δ²h.          (2)

### The part known from the two traveling copies

First substitute z in the force integral. For a launch or
traveling copy remove exp(i kx). The resulting factor and
the average of the two factors have bounds 1, δ, 1.25δ
and 2δ for ψ derivatives of orders zero through three.
Their second and third derivatives after applying P have
bounds δ² and 3δ². For this last claim the averaged
ripple factor is cos(δ sin χ). Differentiate twice to get

    δ sin χ sin(δ sin χ)−δ² cos²χ cos(δ sin χ).

The third derivative follows by one more differentiation
and |sin χ cos χ|≤1/2. Constant phase shifts of the copies
do not change these bounds. The odd part of each factor
has length ≤δ.

Apply the force to the averaged factor. For derivatives
one through three the corresponding bounds are 2δ, 4δ and
10δ. For example the third is bounded by
2·2δ+3·6·1.25δ²+6δ³ on the unit disk. After P, the
second and third derivative bounds are 16δ² and 43δ².
Indeed P(AB)=P(A)P(B)+O(A)O(B), also for a matrix acting
on a vector. In the term with the highest derivative,
the odd part of the derivative matrix costs at most 6δ.
This gives second and third constants at most

    2+6·1.25+6,       2·3+6·2+3·6·1.25+6/4.

After removing the carrier, one spatial derivative
equals one further ψ derivative divided by R. The same
holds for the force by rotation symmetry. Thus integrating
the carrier by parts as in 456 bounds the known contributions
to E₀,E₁,E₂,W by

    5.5/k,      16δ/k,      34δ/k,      130δ²/k.

For launch bounds l,l′ and force bounds f,f′ the numerator
is at most l+3l′/R+3f+9f′/(2R). These use respectively
the endpoint and interior terms of the two integrals.

### The remaining force difference

In every row below let e denote the error on the left.
After the known contribution, bound the remaining integrand
by 2e+L. The integral in supremum norm then costs at most
∫₀ᵗ(t−s)(2e(s)+L(s))ds. If the known part is A/k and
L≤B h(t), iteration gives

    e ≤ A h(t) + B t sinh(√2 t)/(2√2 k)
      ≤ (A+1.061 B) h(t).

Indeed the first expression solves the equality by twice
differentiating and the iterated remainder tends to zero
as in 456. Also h≤35/k=87.5/n. Apply the rows in order.

1. For E₀ use L=0. For E₁ use L=6.1 δ E₀ from the change
   in the first derivative matrix. This gives the first two
   bounds in (2). In particular |y′|≤1.005δ. Also
   |O(y−z)|≤π E₁/2≤82 δh by the mean value bound, hence
   |O y|≤1.01δ.
2. For E₂ differentiate twice. The leading error costs
   2E₂. The change of derivative matrix on z″ costs
   6.1·1.25δ E₀. The change of second derivative on
   z′,z′ costs 6δ² E₀. Changing the two arguments costs
   at most 6.1·2.005δ E₁. Thus L≤211δh and (2) follows.
3. For W apply P to those same differences. In the leading
   term the even part costs 2W. The odd product costs
   6.1·1.01δ E₂. The even product of the matrix change
   with z″ costs 6.1 E₀ δ². The odd product costs at most

       (6.1·82 δh + 6·1.01δ E₀)·1.25δ.

   To see this, express the matrix change as the integral
   of the second derivative acting on y−z along the straight
   segment from z to y. Its odd part has one term for the
   odd error and one for the odd change of the second
   derivative. Every point on the segment has odd part
   bounded by 1.01δ. The two remaining terms cost the
   same 6δ² E₀ and 6.1·2.005δ E₁ as before. These bounds
   give L≤3000 δ²h, proving the last row.

Finally |J−J₀|≤2.01 E₀. Without averaging, the second
derivative error is bounded by

    2(1.01 E₂+1.25δ E₀+2.005δ E₁) ≤ 52000 δ/n.

The same holds on taking O. On taking P the bound becomes

    2(1.01·3320+1.01·260+5.5+82·1.25+2.005·52) δ²h
      ≤ 680000 δ²/n.

Here the first two terms bound the even and odd products
of y with (y−z)″, and the next two those of y−z with z″.
This proves (1).

## Checks before scoring

Use the Fibonacci numbers F₀=0,F₁=1. For j=31,48 use
n=Fⱼ+l, l=0,2,4 in order, and take N=2^q with q=21,33
respectively. Record six rows of `controls.csv` with

    j,l,n,q,C,H,branch

Round C,H **down** in units of 10⁻¹². Predict the selection
at zero is forced, even for the allowed errors and any
orientation. Use branch +1 for S with maxima at nodes,
0 for D, −1 for S with minima there. Predict +1,0,−1 in
that order at each j. Check the derivative and decision
constants with rational bounds, including cosh(3√2)<35.

For each row use δ=2⁻ᵇ in order b=3,8. Set ε=δ²/(1024N).
Test ψ=π u/v with (u,v) in order

    (0,1), (1,2), (1,8), (1,3), (2,7), (10,11).

Record 72 rows of `tests.csv` with fields

    n,b,u,v,branch,steps,reads,angle,error

Count bisection midpoint comparisons in steps, including
any final one close to zero. Use the reading conventions
above, including the extra four readings if Z is too small.
Save angle for the returned θ modulo π in units of
π/(4N), and error for its distance from the node modulo
π in units of π/(4Nv). Both are integers.

These are **certificates of the search path** from (1) and
reflection, not new trajectory runs. Check that every nonzero
comparison used for bisection has magnitude strictly above
twice its measurement error, so its branch is forced. Each
true zero must lead to a stop for every allowed report.
Require the final error below 1/N. Predict exact answers for
the first three orientations. For the last three predict
no early stops. In order, predict recorded errors 1,1,3 at
q=21 and 1,1,1 at q=33. In particular the result should
agree for all three types of return.

The driver uses the given Fibonacci counts by iteration,
Machin's formula, square root by integer floor and direct
reduction of nα for the trigonometric controls. Follow
the search using the signed sectors and distance bounds.
The checker uses the alternating Fibonacci errors of 456,
the sum of atan(1/2) and atan(1/3), bisection for roots
and separate series bounds. Locate the true axis first
and verify the dyadic cells containing it and their
boundary separations, using the correct initial half.
Use exact rational arithmetic or rigorous outward bounds
throughout. No pilots or external data. Retain all misses.
Unresolved comparisons or disagreement leave the affected
claims open. Check all rows by default with extra reporting
under `--details`. Use standard Python only.
