# 241 · Where do the two extra crossings come from?

[183](../183-slips/) has a single crossing at x=0. [213](../213-symmetry/) has a reflected pair, followed by a crossing in the opposite direction at x=0. Only the amplitude of the second sine changes. Test whether the pair **comes out of the central crossing itself**. A pair arriving from elsewhere, a turn of the central branch in time, or further changes of sign would challenge this explanation.

Use the [156](../156-persist/) equation, with x modulo 8π, θ=x/4 and physical position measured from zero,

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    u(0,x)=1,      u_t(0,x)=i [2 sin θ + b sin(2θ) + c cos θ].

Write u=R+iI. Use J=R_t I_x−R_x I_t for signed crossings. The main sweep fixes c=0 and varies b from 1 to 5/4. The letter c denotes the cosine as in 213. We know the endpoint results of 183 and 213, the c=1/4 result of [203](../203-packet/), their pilots, and the [189](../189-perturb/) cosine response at b=1. There was no new numerical pilot. Tests at the earlier launches check the implementation. The intermediate launches and local scaling tests are new.

## A conditional calculation

For c=0 reflection conjugates the wave. Thus R is even and I odd in x. Follow the first descending axial zero R(T(b),0)=0. Suppose v=R_t stays negative. Near the event solve R(t,x)=0 for t=τ(x,b,c) and measure

    q(x,b,c)=I(τ(x,b,c),x),      s(b)=I_x(T(b),0) at c=0.

Then q_x(0,b,0)=s(b) and J=R_t q_x on the graph. At a simple zero b★ of s, evaluate the following derivatives at (T(b★),0,b★,0). Predict

    A=−s′(b★)>0,          H=−R_xx/(2v)<0,
    B=I_xxx/6+H I_xt>0,    D=I_c<0.

The sign of D is a separate prediction. Reflection gives τ(−x,b,−c)=τ(x,b,c) and q(−x,b,−c)=−q(x,b,c). In particular I_t=0 at the symmetric center. By the smooth dependence used in [199](../199-imaginary/), Taylor expansion with μ=b−b★ gives

    τ=T(b)+H x²+O(x⁴+|μ| x²+|cx|+c²),
    q=−A μ x+B x³+D c+O(μ²|x|+|μ x³|+|x|⁵+|c|(|μ|+x²+c²)).

The mixed term H I_xt in B enters because different positions reach the imaginary axis at different times. Predict that omitting it changes B by more than 10% of |B|. Compare the predicted spatial scale with and without this correction, retaining any wrong sign.

At c=0 the center remains a root. The quotient q/x extends smoothly and evenly. Its x derivative divided by x tends to 2B, so for sufficiently small positive μ it has one nearby root on each side and for negative μ neither. The new roots have positions ±X√μ+O(μ³ᐟ²), where X=√(A/B). Each occurs earlier than the center by G μ+O(μ²), where G=−H X². Both have J<0 and the center has J>0. At μ=0 the center has zero determinant. This is a pitchfork in the **positions of spacetime zeros**.

### Break the symmetry

Let

    C=2 A X/(3√3 |D|),     c=ρ C μ³ᐟ²,     y=x/(X√μ).

For fixed ρ and μ>0 the leading tests, including determinant and time, are

    y³−y−2ρ/(3√3)=0,     (T(b)−t)/(G μ) → y²,     J/(v A μ) → 3y²−1.

These formulas assume D<0. Reverse ρ if D>0 and count the sign forecast as missed. After dividing q by A X μ³ᐟ², substitution gives the cubic with O(μ) correction on bounded y, also in any fixed number of y and ρ derivatives by smooth Taylor expansion. Thus each simple root persists. There are no further zeros approaching the center with unbounded |y| since then q/x³→B. At |ρ|=1 the double root has nonzero second y derivative and nonzero ρ derivative of the cubic. Applying the implicit function theorem to the scaled equation and its y derivative gives nearby double roots at ρ=±1+O(μ). Locally two simple roots merge and disappear there, since solving for ρ gives a strict extremum in y. This cusp prediction is conditional. Whether this wave has the required derivatives is a numerical question here.

At 0<ρ<1 predict the right, left and middle roots in that time order, with signs −,−,+. At negative ρ reverse their positions. For |ρ|>1 predict one negative event. In the small-ρ limit the separation of the first two times divided by |c| grows like 2|H|X|D|/(A√μ), by differentiating the two simple outer roots. A cosine that tends to zero can therefore remove a pair if μ shrinks sufficiently fast.

## Find the transition before testing the scales

1. At b=1+j/32 for j=0,…,8 with c=0 predict one descending axial root in [3,5.5], decreasing T and decreasing s, with one change of sign in s. Bisect that sign change 26 times, recalculating T at every b. Use the final midpoint for b★. If the change is ambiguous report it and withhold the scaled forecasts. Keep the endpoint comparisons with the time intervals of 183 and 213. The tolerance for the numerical time at 183 is 10⁻⁵ beyond its interval.
2. Use centered b differences of s, reevaluating T(b) at each changed b. For centered c differences of I hold t=T(b★) fixed. Use increments 2⁻¹⁰ and 2⁻¹² for both tests, taking the smaller increments for A and D. Measure v,H,B from the field derivatives at the central event. As a translation control also take the response D₂ to cos(2θ) by the same smaller increment at fixed t. Predict |D+b★D₂−2s(b★)|<10⁻⁵ since a shift of the launch by x changes the velocity profile at rate [cos θ+b cos(2θ)]/2. Predict less than .2% change in A,D on reducing the increments. Report v,H,I_xxx/6,H I_xt,B separately.
3. Require b★ to agree within 2·10⁻⁵ and T(b★) within 10⁻⁴ across solvers and grids, and v,A,H,B,D,X,G,C within 1% of the finer Fourier value. Use each method's own estimated transition and scales for its subsequent launches. Check all signs separately. An unusable scale stops the dependent tests. Do not fit these scales to the extra event positions or times.

## Try to break the prediction

* **Full sweep.** Count events through time 13 for the nine b values, and also at b=5/4 with c=±1/4. At c=0 predict a single negative axial event below b★ and the reflected negative pair followed by a positive axial event above it. Compare the pair and center at b=5/4 with 213's time intervals and the two nonzero c cases with all three time windows of 203. Predict reflection to within 10⁻⁵ in position and time with equal signs.
* **New launches.** Take μ=2⁻⁸,2⁻¹⁰,2⁻¹². Use b=b★−μ with c=0 and b=b★+μ with ρ=0,±1/8,±1/2,±5/4. At the smallest μ add ρ=±9/10,±11/10. For negative μ predict a single negative central event. For positive μ compare all observed events sorted by x to all real simple cubic roots sorted by y. Test the counts, signs, ordering and reflection above. For the two smaller μ predict maximum absolute errors below .06 in y, .10 in the scaled time and .25 in the scaled determinant. Retain all errors including the largest μ. For ρ=0 predict errors below 2% in the positive x divided by X√μ and time gap divided by G μ at the smallest μ. As a sensitivity test at |ρ|=1/8 predict the measured split times √μ divided by |c| within 5% of 2|H|X|D|/A at the smallest μ.
* **Look elsewhere.** For every counted launch predict all detected events within |x|<2, 2.5<t<6, minimum nodal |u| outside that region above .001, and winding −1 at 13. Compare the winding on every plateau between distinct event times with the sum of signs so far, grouping reflected events at c=0. As a sampling control, count transitions seen on the original grid at the solver time steps. Predict at least one launch where this count misses a change visible at a plateau midpoint on the finer spatial readout.

## Numerical methods and records

Use binary64 NumPy. The main method uses Fourier collocation with the second derivative multiplier −(n/4)² at signed Fourier index n, nodal cubic and classical fourth-order Runge–Kutta on the field and its velocity. Take 256 and 512 sites with respectively 64 and 128 steps per time unit. Nodes begin at x=0. For local measurements use polynomial interpolation on 10 neighboring sites and 6 neighboring times, differentiating that polynomial. Locate all axial sign changes and refine the times. Scan the whole ring for spacetime cells whose four corners span zero separately in each component. Try Newton iteration in time and space there. Record unmatched attempts alongside the zeros. A corner test can both miss events and suggest spurious ones.

Independently search the central region at the scaled launches. On |x|<1/2 use x=(j+1/2)/256 and find descending R zeros at each x on [3,5.5]. Follow adjacent zeros separated by less than 1/8 in time. Seed a solve wherever q changes sign between them. Combine the two searches, retaining finite solutions with |u|<10⁻¹⁰. Merge duplicates within 10⁻⁶ in both t and x, using circular distance. Record the residuals. Require matching counts and signs on both grids and agreement in time and position within .001. At plateau midpoints evaluate the interpolated spatial field on 2¹⁶ and 2¹⁷ equispaced sites by Fourier resampling. Require agreement of both polygon windings. Use principal angle sums for the native grid.

Use an independent replay with eighth-order centered spatial differences on 512 sites and 128 steps per unit. For z=exp(t/4)u, let a=z_xx+F(t,z) with F=(17/16−exp(−t/2)|z|²)z. Take one step by a fourth-order Taylor expansion, then use

    z_next=2z−z_old+h²a+h⁴( a_xx+d²F/dt² )/12.

Here h is the time step. In the total derivative use z_tt=a and z_t=(z−z_old)/h+h a/2, accurate through O(h²). This gives local residual O(h⁶) in the centered equation. Use a separately implemented zero search, interpolation and winding check. Recompute the scales and test the new launches and controls. Require the same sign and count comparisons and .001 position and time agreement with the finer Fourier sweep. The fast check may rely on stored numerical records.

Keep the axial measurements and transition in `axis.csv`, all event times, positions and determinants in `events.csv`, whole-ring and plateau checks in `scans.csv`, and derivative, scaling and prediction checks in `controls.csv`. Save failed forecasts and report replay differences. A missed threshold, unresolved count or grid disagreement withdraws that numerical conclusion. Loss of an endpoint match calls the corresponding solver into question. The moving-zero argument needs all its sign hypotheses even if the fitted exponent looks right. Neither finite grids nor this local calculation exclude hidden zeros between samples, establish a unique transition on the entire amplitude interval, or prove protection after time 13.
