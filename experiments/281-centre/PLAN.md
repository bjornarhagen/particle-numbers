# 281 · Is the apparent right-angle scattering a double turn?

Two +1 vortices approach on the x axis. Two +1 readings then separate on the y axis. [55](../55-collisions/) left a degree-two collision unresolved. [59](../59-recheck/) and [78](../78-geometry/) confirmed a later interval with four positive and two negative zeros near speed .97.

**Predict a different local history at .97.** Before the center changes sign, two off-center points on the y axis each split into a positive and a negative zero. The incoming positives meet the inward negatives at a center zero with degree **zero**. The outer positives are already away from the center. The second center sign change creates four inner zeros with total degree zero while the two outer positives remain. This predicts the regular counts

    2 → 6 → 2 → 6

inside |x|≤2, |y|≤12 from time 5.75 through 9. The first six-zero interval could be shorter than a single time step. Predict a different, degree-two center event at speed .90.

These are predictions for explicitly defined numerical fields. The analytic result below is conditional on the signs and regularity of a continuous solution. Neither agreement between grids nor an interpolation sign test proves those hypotheses for the exact partial differential equation.

## Symmetry and the local degree

Use u=R+iI satisfying u_tt=Δu+(1−|u|²)u on the plane, with the same centered head-on product launch as 59. At initial time, both u and u_t obey

    u(−x,y)=u(x,−y)=conj u(x,y).

Indeed each factor at launch time t has form

    g(√(X²+y²)) (X+i y),    X=γ(x±(6−vt)),    γ=(1−v²)^(−1/2).

Differentiate the product at zero to obtain the velocity. Reflections exchange factors up to conjugation and two canceling signs, or just conjugate both. The equation preserves the relations for a unique symmetric-domain solution. R is even separately, I odd separately. Both spatial first derivatives vanish at the center for smooth fields.

Suppose u is C² and vanishes at (t★,0,0). Put

    C=R_t,     A=R_xx/2,     B=R_yy/2,     D=I_xy

there. If ABCD≠0, then with τ=t−t★,

    R = C τ + A x² + B y² + o(|τ|+x²+y²),
    I = x y (D + o(1)).

The second identity follows by integrating I_xy over the rectangle from the origin using the exact zeros on both axes. Thus nearby zeros must lie on the axes. At the event the center is isolated. On a small counterclockwise square the imaginary signs in successive open quadrants alternate, starting with sign D. The real signs on the axes are sign A and sign B. Counting positive-real-ray crossings gives the local winding

    sign(D) [sign(A)−sign(B)].                                       (1)

The implicit function theorem gives the two time graphs τ=−A x²/C+o(x²), τ=−B y²/C+o(y²), strictly monotone for small positive radii by the derivative expansions. Each x root has degree sign(AD), each y root −sign(BD) by the spatial determinant. Thus two roots can change axes at a degree-two event if AB<0. If AB>0 four appear or disappear on the same side of the event. The equation additionally gives R_tt=2(A+B) there. A temporal crossing alone says none of this about degree.

### What a grid at the center can say

Use grid **vertices** x=i h, y=j h including both axes. Use the full first quadrant, impose the exact symmetry by conjugate ghosts at negative neighbors, and force the zero imaginary component on both axes. Interpolate linearly in time and bilinearly in space. At any strict interpolated real center sign crossing define

    C = slope of the center on the straddling step,
    A = R(h,0)/h²,     B=R(0,h)/h²,     D=I(h,h)/h²

evaluated at the interpolated crossing time. These are finite-grid definitions. Inside the four adjacent cells I=Dxy there. On the axes R now varies as A h |x| and B h |y|. Therefore (1) is **exact for the interpolant** whenever the three signs are nonzero. The same signs give the same degree for another reconstruction in the first cell, taking the real part bilinear in x²/h²,y²/h² and again I=Dxy. It preserves all vertices, is smooth across the axes locally, and has true quadratic terms A,B. The root distances from the center scale differently with time in the two reconstructions. Regularity and speeds of zeros in one do not carry over.

## Recover the intervals between the sampled times

At every axis knot, list every strict crossing time of its real value over [4,T], from adjacent samples by linear interpolation. Require nonzero samples. Use radii from 0 outwards on the positive axes. All signs and counts below refer to the trilinear interpolation, conditional on the checks that follow.

1. Initially at t=4 every value in both traces should be negative. At a knot first crossing α gives a change to positive, second crossing β back to negative. Predict at most two. Assign +∞ to missing times. Along x the first times should strictly decrease from the center through the last knot. Along y predict first a strict decrease to a unique interior minimum at knot J, then a strict increase up to a possibly empty suffix of infinite values. In both traces the second times should strictly increase with radius up to a possibly empty suffix of infinite values. In each adjacent pair require the later first crossing earlier than the earlier second crossing when either second crossing exists.
2. At any time an edge with opposite real endpoint signs contains exactly one zero on the axis. An endpoint zero counts only once. Thus a consecutive spatial interval of positive values has boundary roots, except where it ends at the edge of the observed region. On the x axis the last knot should remain positive throughout [5.75,T]. On y the last should stay negative there. The initial x root pair persists up to the first center event. A new positive interval on each y arm begins at the time of knot J. It then spans the center after the first center crossing. The second center crossing opens a negative interval on each axis.
3. Exclude all zeros off the axes using each space-time cell. Either all eight R corners have one strict sign, or all I corners **off the axes** have one strict sign. In the latter case a point strictly inside the quadrant has a positive weight on at least one off-axis corner, all axis imaginary values being zero. Check this in every slab of [5.75,T], including boundaries between slabs. Also require **positive** off-axis I corners in cells touching an axis where the R test fails. For a point lying on a cell face apply the argument to a containing cell.

From these checks the sign of a simple x root is the sign of the outward real slope, and the sign at a y root is its negative. This follows directly on a small loop by the sign of I on each side of the axis. The same reasoning covers a root on a grid knot where the two neighboring slopes agree in sign. At a y minimum the real signs on both sides agree and the local index at that instant is zero. The first positive y interval therefore gives a negative inner zero and a positive outer zero on each side. The central crossings use (1). This argument gives the count between samples without differentiability of the grid field. It makes no assertion about the identity, velocity or causal transport of a core across an event.

## Matched computation

Use [59's radial solver](../59-recheck/recheck.py) for g=f/r, spacing 1/96 unless stated. Interpolate g through four consecutive half-step samples as in 59, with the even extension at zero. Differentiate the same cubic for the slope. At radius zero take the product-rule term multiplying the vanishing factor to be zero. The centers are at ±6 with equal inward speed and no offset. This is the same launch prescription as 59 sampled on an aligned grid. Keep the centered second-order update and Taylor start. Take either the standard five-point Laplacian or the nine-point one in 59. Crop one outer layer per step after including every predecessor in the rectangular numerical cone. Reflected inner edges are exact under the launch symmetry in real arithmetic. Check that every required initial radius is inside the tabulated profile.

Use the following tests. Main grids have time step h/2, T=9, half-widths 2 and 12. The short runs have T=6.125, half-widths 1 and 6 and step 1/256.

| Speed | Stencil | h | Extra choice |
|---|---:|---|---|
| .97 | 5,9 | 1/16, 1/32, 1/64 | Main grids |
| .97 | 9 | 1/32, 1/64 | Short runs |
| .97 | 9 | 1/32 | Main grid with radial spacing 1/192 |
| .90,.75 | 9 | 1/32 | Control on main grid |

For the controls test center events only. For all .97 runs test the corresponding graph and exclusion claims above. In short runs the second crossing is beyond the end and is treated as missing.

## Pilot and what it determined

[55](../55-collisions/) case 35 already shows the center changing sign near 5.98 and 8.32. In [59](../59-recheck/) case 25 the first sampled y roots after the x approach are already more than 3 from the center. The later y pair is more than 10 away before the four inner roots are seen. These observations prompted the separate y-axis timing test.

A read-only pilot used exactly the .97 nine-point main h=1/16 recipe above, including the quadrant crop and profile. It inspected crossing times on both axes and nearby imaginary signs. It gave center events about 5.98417, 8.32668 and the following A,B,D respectively,

    (4.023,.0151,.780),    (.217,.0429,.0683).

The minimum first y time was about 5.97735 at y=1.8125, only .00682 before the first center event. This motivated the windows, slope and separation ranges below and the time-refined short runs. The pilot is a reference in the tables. Its center and axis values are **not** new confirmation. The independent stencil and finer resolutions have not been tried here. No pilot was used for the .90 and .75 tests.

## Forecasts

* For every .97 main run expect exactly two center crossings on [4,9], and for every short run one. Require first center time in (5.94,6.04), C in (2.8,4), A in (3,6), B in (.001,.06), D in (.4,1.2). Require second time in (8.2,8.45), C in (−.9,−.35), A in (.1,.4), B in (.01,.1), D in (.02,.15). Predict degree zero at both. In the .90 control expect one crossing and degree +2. At .75 expect none.
* Predict both axis graph tests and all off-axis exclusions. Expect first y minimum radius in (1,2.5), leading the first center by (.003,.015). Require at least one sampled time strictly in that interval in each time-refined run. As a test against under-sampling, predict at least one nonpilot main grid will have no such time. Separately test whether **all** main grids miss it. If exclusions or axis tests fail, keep center signs separately and identify the affected slabs. At t=9 expect exactly six zeros, with positive x radius within .08 of 1.49, negative y radius within .12 of 3.12 and positive y radius within .1 of 11.47.

* For each stencil require that the 1/32 to 1/64 changes in the three event times (first y minimum, first center, second center) are below .008 and smaller than the 1/16 to 1/32 changes. For the first y lead test the same contraction **separately**, requiring the last change below .0015. Check if a **common** open interval with six zeros exists for all main h=1/64 and short h=1/64 histories. Predict yes. Do not require such an intersection across all coarse grids. At h=1/64 expect the range of each first-center coefficient A,B,D,C across the two main and one short histories below 20% of its smallest absolute value. In the radial refinement expect changes below .0002 in the three times and below .001 in both B values compared to the h=1/32 nine-point main run. None of these tests bounds a continuum extrapolation.
* As internal checks compare the event indices from axis signs to winding on the boundary of the smallest centered four-cell square. Negating the imaginary component must reverse every nonzero degree, including on the synthetic quadratic (A,B,D)=(1,−1,2). Switching B to +1 should give degree zero on that example with the same center trace and sign change in time. Report the nearest-neighbor time offsets divided by h² and compare their signs with −A/C and −B/C. Interpolation across a time-step boundary need not give exact agreement of the ratios.

## Evidence and independent tests

Use NumPy in binary64 for both solvers, loading only 59's profile solver as a shared input. Use separate update code and express the product launch and interpolation independently. Save axis event brackets with their endpoint real values in `axes.csv`, center diagnostics in `events.csv`, per-slab exclusion and axis-neighbor bounds in `boxes.csv`, and forecasts in `controls.csv`. Keep failed checks. The checker must replay all fields and recompute the sign tests. Use ray crossings on the smallest square from the stored event data or replay. Check temporal ordering in the stored brackets by integer ratios of the binary64 endpoints.

Require absolute differences below 2·10⁻⁸ in raw values and reported times on replay, below 2·10⁻⁵ for rescaled coefficients and offsets divided by h². Require agreement on event counts and signs independently of these tolerances. Record as unresolved any axis knot sample with absolute value ≤10⁻¹⁰, a required strict crossing order gap ≤10⁻¹¹, or any inconclusive slab sign margin ≤10⁻¹⁰. The slab margin is the minimum across cells of the better of the real and off-axis imaginary same-sign bounds. For axis-adjacent cells needing the imaginary test use the **positive** imaginary bound. Near ties have to pass on both implementations.

No claiming a global count where a required exclusion, order or control for that count fails. The axis statements concern the rectangle only. All statements about sampled PDE values refer to the computed interpolation, with floating error challenged by replay rather than a proof of roundoff control. A disagreement between refined grids in event order, degree, lead scale or coefficient signs precludes a common interpretation of that part. The first sign change does not by itself prove an encounter of the two incoming cores.
