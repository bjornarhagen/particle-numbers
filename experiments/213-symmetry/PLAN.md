# 213 · Why two negative steps can happen together

[203](../203-packet/) used two sine waves and a cosine to produce three separate steps 0 → −1 → −2 → −1. Here we remove the cosine and then allow small changes of its amplitude. Can reflection force two events to share one time, and does a small cosine actually separate their times?

Use the same continuum equation and angular coordinate θ=x/4 on a ring of length 8π,

    u_tt + ½ u_t = u_xx + (1−|u|²)u,
    u(0,x)=1,        u_t(0,x)=i[2 sin θ+(5/4)sin(2θ)+c cos θ].

Write U_c for its solution, u for U₀ and δ=2⁻⁴⁴. We predict that for every |c|≤δ there will be exactly three simple spacetime zeros over all time. Two have negative orientation in time and position on 3.9375<t<4, and one has positive orientation on 4.1875<t<4.25. Predict protection by energy below .939 by time 20.

For c=0 the first two events should have positions near ±.745 and equal times, then the last should occur on the axis x=0. Thus the available windings should be 0,−2,−1. For c>0 expect the event at positive x to move **earlier** and the event at negative x to move **later**. The reverse should hold for c<0. The intermediate −1 should then last between .5|c| and 1.2|c|. The proof will use a finite difference bound at every such nonzero c. It will also imply a nonzero time derivative at c=0.

This does not predict a linear law up to c=1/4 in 203. Even if both cases pass, transitions or changes of order at other amplitudes would require separate analysis.

## Selection and scouting

In [203's pilot](../203-packet/PLAN.md#selection-with-no-certified-data-from-the-pilot) the two sines without the cosine gave a sampled change by −2, then a change by +1. Here a separate read-only binary64 pilot estimated the event positions and their responses. Use n=512,1024,2048 uniform sites beginning at x=0, time step Δ=5.12/n, centered update to time 4.5, old layer one minus Δ(1+Δ/4) times the velocity at c=0, and its tangent update with the derivative of the force. The tangent starts with zero field and velocity i cos θ. On each tick change of winding, take the smallest sampled field magnitude on 0≤θ<π. Form the two-column matrix of centered time and spatial differences there. Multiply its negative inverse first by the field and then by the tangent to estimate the zero displacement from that site and the zero's response to c.

At the finest grid these two positive-side or axial events had approximate times 3.940115 and 4.220318, positions .744584 and 0. The first event had y=tan(x/8) about .093343, with samples from all grids in .09334 to .09337. Estimates of the first time response were −.42835,−.42047,−.41659. Position responses on the finest grid were about −.735 and −2.06 respectively. Jacobian determinants there were about −.041 and +.016. We use these numbers to choose candidate boxes and tests. None of them certifies a sign.

## All times, positions and amplitudes

Use one reference polynomial w for u, exactly as in [203](../203-packet/PLAN.md), with H=16, degree 16 in local time σ, scale S=2⁸⁰, modes ±128 including all intermediate indices and the cosine coefficient removed. Thus the nonzero initial time-degree-one coefficients are ±S/16 at modes ±1 and ±5S/128 at modes ±2. All coefficients are real in this Fourier basis.

Apply the complete [156 error propagation](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping) including the full residual and all prerequisites, starting with Y=δ. This covers the initial RMS difference for every allowed c. On step j the position allowance E=5Y_j and derivative allowance

    D=δ+596 E+E/4+28 Σ_{l≤j} I_l

apply to U_c and its physical time and space derivatives relative to w. This is the 203 estimate with the initial pointwise velocity change included. Use the same upper energy comparison and dominance test at integer times 13 through 20. Stop on the first energy success. A failed dominance test alone does not affect this argument.

Use the four 203 charts with the same exclusion and signed determinant alternatives. Only steps 64 and 68 admit orientation instead of exclusion, negative at 64 and positive at 68. These are full time steps, requiring no partial windows. All other rectangles must exclude zero, including the time endpoints of both windows. Test the 203 polygons at times 4.125,4.5 and the protected endpoint. Predict respective windings −2,−1,−1 and require the same sign controls. As in 203 the orientations, exclusions and winding differences give the exact counts. They provide no automatic synchronization.

## Localize each event

Use two proposed centers in (time,position) coordinates,

    right   (3.94010, 8 atan(.09333)),    step 64,
    center  (4.22032, 0),                 step 68.

The words right and center refer to space at c=0. Test each with squares of half-width r=1/1000,1/2000,1/4000,1/10000,1/32768 in both physical time and space, keeping all successes and failures. The left square is the spatial reflection of the right one.

Evaluate w and its real 2×2 derivative matrix J₀ with columns V=w_t,W=w_x at the center by exact rational arithmetic. Let M_ab bound |∂σ^a ∂θ^b w| as in 203. Uniformly over the square the derivative columns for U_c differ from V,W in absolute value by at most

    A=D+r(256M₂₀+4M₁₁),       B=D+r(4M₁₁+M₀₂/16).

For invertible J₀ put P=J₀⁻¹. Use the maximum row sum for matrix norms and maximum absolute coordinate for vector norms. Test

    L=‖P‖(A+B)<1,        ‖P w(center)‖ + ‖P‖ E < r(1−L).

Indeed (t,x)↦(t,x)−P U_c(t,x) then maps the closed square into its interior and is a contraction. Its unique fixed point is the desired event. In particular each tested passing box contains the same event. The left event is at the same time and opposite position as the right event for −c since

    U_c(t,x) = conjugate(U_{−c}(t,−x)).

The analogous relation holds in the center box. At c=0 it forces that event to lie at x=0. The count in the previous section then excludes any additional event.

## A finite time and position test

For 0<|c|≤δ put z=(U_c−u)/c. It has zero initial field, velocity i cos θ and linear forcing H z with H equal to Df averaged along the line between the two solutions, for f(u)=(1−|u|²)u. Bound it with the [189 tangent construction](../189-perturb/PLAN.md), using the 213 trajectory w. Compute through step 68 only.

In detail the reference ξ has modes −80 to 80, the same scale and degree as w, and initial velocity i cos θ. Remove a common i from its stored coefficients, giving real entries with S/32 on both modes ±1 at initial time degree one. In the residual replace the cubic by 2|w|² ξ+w² conjugate(ξ). After removing i the second term has a minus sign and reverses the mode index of the tangent. Retain all degrees through 48 and modes −336 through 336. Use the same nearest rounding, complete residual integral I* and 156 growth multiplier as in 189.

Start Y*=0 and use the per-step source allowance I*+42 E N₀₀/16 where N_ab denotes the corresponding derivative coefficient sum for ξ after scaling. Round Y* upward to multiples of 2⁻¹²⁸. This bounds the effect of H−Df(w) uniformly for the whole amplitude interval. Every point used in H is within E of w, so the radius-seven derivative comparison of 183 applies. Averaging preserves the shifted derivative bound of 156. The error |z−ξ| is at most 5Y*. Thus throughout each candidate square,

    |z−ξ(center)| ≤ Z=5Y* + r(16N₁₀+N₀₁/4).

Use intervals in real and imaginary components for V±A, W±B, ξ(center)±Z, denoting the three vector intervals by V₁,W₁,Z₁. Define det(g,h)=Re g Im h−Im g Re h. Check that det(V₁,W₁) excludes zero. Using interval operations, test the following enclosures for the shifts of each event relative to c=0,

    Δt/c ∈ −det(Z₁,W₁)/det(V₁,W₁),
    Δx/c ∈ −det(V₁,Z₁)/det(V₁,W₁).

This is Cramer's rule applied to the average derivative of U_c on the segment joining the two events, with z evaluated at the original event. Both events are in the same square. The smooth dependence proved by [199](../199-imaginary/PLAN.md) and the implicit function theorem at a simple zero extend these bounds to the derivatives at c=0.

Predict at least one passing square for each event, with the following strict bounds,

| Event | Time shift divided by c | Position shift divided by c |
|---|---:|---:|
| right | (−.60,−.25) | (−1.0,−.4) |
| center | (−.1,.1) | (−2.5,−1.7) |

The center time derivative at zero is exactly zero by reflection. For the left event reverse the right time interval and keep the position interval. These imply the predicted duration of the intermediate state. Include the control of discarding the real part of ξ in the right event measurement, and test the corresponding effect on the time prediction. This last rule measures a different, artificially restricted response and cannot replace the full one.

## Verification and limits

Use rational or integer arithmetic for both implementations. Save `steps.csv` with density, residual, Y and derivative bounds, `tangent.csv` with tangent integrals, N₀₀ and errors, `boxes.csv` with rectangle counts and orientations, `events.csv` with each local contraction and displacement test, and `controls.csv` with the energy, polygon, directional and artificial comparisons. Retain missed forecasts. Use the generators in 203 and 189 as deterministic recipes, omitting large coefficient files. Reconstruct the candidate coefficients in memory during a full audit. Independently verify every rounding decision by the complete residual, joins and initial data as well as the energy, coverage, windings, tangents and displacement calculations. A fast check may rely on stored intermediate values. Require full replay to certify any numerical prediction.

Failure of a comparison withdraws the dependent conclusion. In particular the local time test alone cannot establish that these are the only events. No claims are made about the minimum amplitude needed for a visible time difference or a finite sampling rate that resolves all nonzero amplitudes.
