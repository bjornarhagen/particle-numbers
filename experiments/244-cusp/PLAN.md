# 244 · Can a higher-order correction predict where two crossings disappear?

[241](../241-branch/) found a simple rule for the number and order of crossings near one change of the second sine amplitude. It missed four numerical forecasts for their sizes. Here we predict the next term using only derivatives of the wave at the central crossing. Then test it at two new amplitudes, including launches that the previous study could not distinguish.

Use the equation, physical coordinates and [notation of 241](../241-branch/PLAN.md#a-conditional-calculation), with b the coefficient of sin(2θ) and c the coefficient of cos θ. Write u=R+iI and solve R=0 locally for time τ(x,b,c). At c=0 write T(b)=τ(0,b,0). Define q(x,b,c)=I(τ(x,b,c),x). Let b★ denote the zero of the slope s(b)=q_x(0,b,0) identified numerically in 241. Assume its local nondegeneracy and all signs used there. As in 241 the argument below is conditional. The numerical tests give no rigorous enclosures of a continuum solution.

## Corrections on the real zero curve

Evaluate field derivatives at (T(b),0,b,0). A prime denotes total variation along this central event with b. Define

    v=R_t,      H=−R_xx/(2v),        B=I_xxx/6+H I_xt,       D=I_c,
    K=−(R_xxxx/24 + H R_xxt/2 + H² R_tt/2)/v,              M=−R_xc/v,
    E=I_xxxxx/120 + H I_xxxt/6 + K I_xt + H² I_xtt/2,
    F=I_xxc/2 + H I_tc + M I_xt,                           V=R_xxt/2+H R_tt.

At c=0, τ=T+H x²+K x⁴+O(x⁶) by substitution in R=0. Since reflection makes τ even under simultaneous reversal of x,c, its additional term of lowest weight is M xc when x counts once and c three times. The other terms involving c have weight at least six. For q the same reflection gives odd parity and

    q=s x + B x³ + E x⁵ + (D+F x²)c + higher terms.

Indeed at the center I_t=0. The motion in time contributes H I_xt to the cubic and contributes to both E and F through the terms involving H,K,M. All remaining terms have weight at least seven. The real speed on the graph is v+V x² up through weight two.

Now take coefficients at b★, and use the scales of 241,

    μ=b−b★>0,     A=−s′,       X=√(A/B),      G=−H X²,       C=2 A X/(3√3 |D|),
    x=X√μ y,      c=ρ C μ³ᐟ²,      k=2/(3√3).

With P(y,ρ)=y³−y−kρ the dimensionless predictions are

    q/(A X μ³ᐟ²) = P + μ f + O(μ²),
    (T(b)−τ)/(G μ) = y² + μ g + O(μ²),
    J/(v A μ) = P_y + μ (f_y + h P_y) + O(μ²),

    f = s″ y/(2A) + B′ X² y³/A + E X⁴ y⁵/A
                  + D′ C ρ/(A X) + F X C y² ρ/A,
    g = −(H′ X² y² + K X⁴ y⁴ + M X C y ρ)/G,
    h = (v′ + V X² y²)/v.

Here J=R_t q_x on the graph. Taylor expansion in √μ gives the displayed errors uniformly on bounded y,ρ sets with any fixed number of derivatives in these variables. The time expansion uses the actual T(b) at that amplitude.

At a simple root y₀ of P let y₁=−f/P_y, evaluating the right hand side at y₀. Predict the corrected position, time and determinant by adding to the three leading values y₀,y₀²,3y₀²−1 the respective increments

    μ y₁,      μ(2 y₀ y₁+g),      μ(6 y₀ y₁+f_y+h P_y).

These are first corrections at fixed ρ away from ±1. The division by P_y prevents their use at the folds.

## A separate prediction at the fold

For positive ρ, P has a double root at y_d=−1/√3, ρ=1. The scaled equation and its y derivative have an invertible derivative in (ρ,y) because P_ρ=−k and P_yy=6y_d are nonzero there. Hence the double root persists at a nearby ρ. Since P_y vanishes at that point of the leading equation, the shift of y contributes only at the next order to the value equation, giving

    ρ_fold=1+κ μ+O(μ²),      κ=f(y_d,1)/k.

The negative fold follows by reflection. Predict **κ<0**. Thus there should be a small strip just below the old threshold where the cubic predicts three crossings and the wave has only one nearby crossing. This test uses a measured height at a local extremum as well as a count, since two positions can be extremely close there.

## Prior knowledge and numerical choices

The sign and size forecasts use the misses in 241. In particular its right-hand position at ρ=0 fell short of the leading scale by about 1.6% at μ=2⁻¹², and most of its 3.38% time discrepancy disappeared on inserting that position. With ρ=.9 the two negative positions appeared closer together than the cubic prediction. We chose the new μ between and below earlier tests. No new wave or fit to higher derivatives preceded this plan.

Use 241's Fourier solvers at both resolutions and its independent eighth-order finite-difference solver, reusing the wave methods. For the Fourier grids use each b★ from the star row of 241's axis table. For finite differences repeat 241's independent bisection. Recompute every scale from field derivatives. Retain both grids and the independent replay, even when their accuracy scores differ.

1. On each grid take b=b★+j e and c=l e for j,l=−2,…,2 and e=2⁻¹⁰. Locate the central time at c=0 and hold it fixed for all c derivatives at that b. Use the centered five-point first and second derivatives in b and first derivative in c. For the Fourier grids differentiate the 241 interpolation polynomial at the axis, using the ten spatial nodes from −4 through 5 and the six time nodes from two before through three after the lower tick. For the independent calculation use its nine-node centered interpolation. Record the derivatives, scales, five contributions to κ and total κ. Expect differences of less than 1% in X,G,C,κ compared to the fine Fourier computation. Include a control dropping E alone in κ. Predict it changes κ by more than 20% of |κ|.
2. Use μ=2⁻¹¹ and 2⁻¹³. At each take ρ=0,±1/2,±5/4 for the regular tests. For the near-fold tests take both signs of 1+w κ μ with w=0,.8,1.2. Use each method's own coefficients. If κ≥0 or 1+1.2 κ μ≤0 report the failed forecast and withhold the near-fold test at that setting. Do not fit any parameter to the new crossings.
3. Search the local curve on −1.5≤y≤1.5 for each launch. Solve for its time near T(b), initialized by the quadratic time estimate, requiring |R|<10⁻¹⁰ and R_t<−.1. Find stationary points by changes of sign in q_x=J/R_t sampled at intervals no larger than .05 in y. Refine both derivative zeros and value zeros by bracketed solves to width below 10⁻⁸ in y. Require two interior stationary points, a maximum at negative y and a minimum at positive y. Include these extrema as endpoints in the value search. Retain the signs and scaled heights there. This tests the local mechanism. It makes no further search for remote events.
4. For the regular tests compare the leading and corrected root forecasts with the measured results ordered by x. Predict the counts, signs and order of 241. At each μ and on every grid predict that the corrected **maximum** absolute error across regular events is less than one third of the leading maximum, separately in each of the three dimensionless variables. Retain individual deteriorations. At ρ=0 predict the corrected time gap is within 1% of the measured gap at both amplitudes. Require reflected positions and times to agree within 10⁻⁵ in scaled units. Compare the measured scaled positions and times across grids to within .002 and the scaled determinants to within .01.
5. For each near-fold launch measure Z, the scaled q at the negative maximum for positive ρ, and minus the scaled q at the positive minimum for negative ρ. Predict Z<0 and one local negative crossing for w=0,.8, then Z>0 and three crossings in the order predicted by 241 for w=1.2. The latter two signs bracket a change within 20% of the predicted shift. Linear interpolation through those two heights gives a further estimate of κ by taking the ρ magnitude at zero height, subtracting one and dividing by μ. Predict agreement within 10% of |κ|. The interpolation is a diagnostic. The primary test uses the measured signs, independent of interpolation. Require the same reflection and cross-grid checks as above.

Save `coefficients.csv`, `folds.csv`, `events.csv` and `controls.csv` for the two Fourier grids. Independently replay the launches using the finite-difference solver and a separate implementation of the curve measurements and checks. A missing bracket, small real speed, contradictory order or grid disagreement withdraws the corresponding claim. Any missed precision comparison stays in the report. These computations cannot certify the continuum coefficients or the number of true zeros on an interval.
