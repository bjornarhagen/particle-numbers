# 287 · When does the central crossing stop carrying two turns?

At speed .90 the center crossing on the aligned grid in [281](../281-centre/) has degree +2. At .97 the first crossing has degree zero and happens just after the first y-axis split. The sign of the real field one step out on y changes. The time difference between the earliest y-axis crossing and the center also changes substantially with grid spacing.

**Predict a quartic transition.** A change of sign of the coefficient of y² leaves a negative term in y⁴. Just above the transition speed the squared radius of the earliest y crossing should grow linearly with excess speed. The time by which it precedes the center should grow quadratically. Test both predictions against held-out launches around a separately estimated transition at each resolution. Compare with a competing sixth-order law and try to break the interpretation by changing the clock, profile precision and stencil.

This is a study of axial data and of the degree in the first cell. It does not count all zeros in the plane or certify a solution of the wave equation.

## What a smooth crossing would imply

Assume a jointly smooth family u=R+iI near a centered zero at speed v★, with the separate reflection and conjugation symmetries proved for the launch in [281](../281-centre/PLAN.md). Write T(v) for the nearby center time, and evaluate the following quantities at (T(v),0,0,v),

    A=R_xx/2,     B=R_yy/2,    C=R_t,    D=I_xy,     Q=R_yyyy/24.

Suppose A,C,D>0 there. Then T is smooth by the implicit function theorem. Since I=xy(D+o(1)), local zeros can lie only on the axes. On y=0 the x pair of degree +1 approaches the center from times below T. On x=0 let τ(y,v) be the time graph of zeros and measure the signed lead

    G(s,v) = T(v)−τ(√s,v),     s=y²≥0.

A positive lead means the off-center zero happens first. Reflection makes τ even. Thus G is smooth up to s=0. This follows for any desired number of derivatives by retaining enough terms in Taylor's formula for τ and its derivatives. In particular

    G(s,v) = c(v)s − d(v)s² + O(s³),
    c = B/C,   d = −[Q − R_tyy c/2 + R_tt c²/2]/C.

Indeed substitute t=T−G into R(t,0,y,v)=0. Suppose at v★ that

    c=0,      κ=dc/dv>0,      d★=d(v★)>0.

By continuity, G is strictly concave in s throughout a fixed small neighborhood. For v≤v★ the graph decreases away from the center. Thus both y roots, each +1, exist for nearby times **after** T. At v=v★ the y distance starts as ((t−T)/d★)^(1/4). The center degree at T is +2 even there. In [281's loop argument](../281-centre/PLAN.md#symmetry-and-the-local-degree), replace the negative quadratic real term along y by the negative quartic.

For v>v★ the first y time is attained off-center at a unique local maximum s_f(v)>0 of G, counting positive radii. This gives two simultaneous births on opposite arms. Just before T there is one negative inner and one positive outer zero on each arm, since the outward real derivative has the sign of G_s there. At T the center degree is zero and only the outer roots survive locally. As δ=v−v★ decreases to zero from above, differentiating and substituting in the expansion gives

    s_f = κδ/(2d★)+O(δ²),
    Δ = G(s_f,v) = κ²δ²/(4d★)+O(δ³),
    Δ/(c s_f) → 1/2.

These are local statements. They cannot exclude an earlier event at a distant radius. They require all the sign hypotheses. For example, if the first opposing term instead were −e s³ with e>0 and d★=0, the displacement term d(v)=O(δ) would be lower order on the scale s≈√δ. The local maximum there would have s_f∼√(κδ/(3e)), Δ∼(2/3)κδ s_f and ratio 2/3. This is a different geometric explanation with the same signs at positive δ.

## Why a launch has to be tested at several scales

At a grid knot near the center the relevant signed statistic is G(h²,v), rather than c(v) alone. In a smooth family with G≈c s−d s² it does not become positive until c≈d h². Even with samples of the exact solution the earliest **knot** can stay at the center for positive c. For the pure quadratic in s the maximizing index changes from j to j+1 when c=d h²(j²+(j+1)²), by subtracting adjacent values. The same formula illustrates a second effect of resolution, a staircase of observed radii. Neither this bias nor the finite-wave solver's own shift of the transition is controlled by an exact crossing time of the interpolated center.

For a uniform grid with a positive time slope at the crossing and its immediate y neighbor, the sign of T−τ(h) agrees with the sign of R(T,0,h) when both have a single increasing crossing. Thus on that grid a positive first lead gives degree zero if A,D>0 there. A negative one gives +2. No differentiation of the numerical data with respect to launch speed is needed for this sign test.

### Pilot and choices

One exploratory calculation used [281's driver](../281-centre/centre.py), the nine-point stencil, h=1/16, step 1/32, radial spacing 1/96, half-widths 1 and 3, through time 8. We inspected .90,.935,.95,.96,.965,.97, then two secants in the .95 to .96 bracket and offsets .0002 and .001 from the second estimate. We used the first linearly interpolated y crossing at each knot and the three-radius estimate below. The second secant gave about .9589784. Near it the slope of c was about .43 and d about .00084. The earliest y leads at the two offsets were about 2.17·10⁻⁶ and 5.62·10⁻⁵. In the second secant run c was slightly positive but the first knot lead negative. This pilot fixed the radii, calibration speeds, orders of magnitude, candidate law and test ranges. The same coarse recipe is a reference, not independent validation. The substantial change in B at .97 in 281 is why we use a new speed calibration on each grid.

### Protocol

Use the same .97 **launch prescription** as 281, changing the speed in both boosted factors and in the velocity. Use the same even extension and cubic radial profile. Keep the full numerical cones of |x|≤1, |y|≤2 through T_end=6.375. Use these grids, writing k=1/h and m=1/dt.

| Name | Stencil | k | m | Radial spacing |
|---|---:|---:|---:|---:|
| n16, n32, n64 | 9 | 16, 32, 64 | 2k | 1/96 |
| f32, f64 | 5 | 32, 64 | 2k | 1/96 |
| clock | 9 | 32 | 128 | 1/96 |
| profile | 9 | 32 | 64 | 1/192 |

For every y radius jh from zero to 2 require negative initial sign at time 4, one crossing to positive through T_end, all sample magnitudes above 10⁻¹⁰. Use linear interpolation on the crossing step and compute the crossing exactly as a ratio of binary64 values. As a timing control fit a cubic through the two bracketing samples and their nearest outside neighbors. Require a strictly positive derivative throughout the step by all three quadratic Bernstein coefficients. Keep both versions. The cubic control estimates clock bias. It is not the trilinear interpolant.

In each version let T be the center time and τ(y) the time at radius y. Set s=y² and form G(s)=T−τ(y). Fit G(s)/s as a quadratic in s at radii 1/8, 2/8, 3/8. Use the intercept for c and the negative slope at zero for d. These fixed radii target the smooth axial shape and keep the subtraction scales the same across grids. They do not give exact derivatives.

1. Measure c at .957, .961, .965. Use the three pairs (c,v) for quadratic interpolation of v at c=0 in the **linear-time** version. Let v₀ be this prediction rounded to the nearest 10⁻⁷ in speed.
2. At v₀±.0003 measure c,d in both versions. For each version compute the secant slope κ and the zero of that secant line. Let v̂ be the **linear-time** secant zero rounded to the nearest 10⁻⁷. Use the same v̂ to anchor the remaining runs. Round by floor(10⁷ v+1/2) in positive speeds and use integer ticks for all additions. An unavailable calibration or an estimate outside (.956,.966) stops the affected grid with a reported failure.
3. At v̂ estimate d. Use this d and the linear-time κ to predict s_f and Δ at the four positive held-out δ=.0002, .0004, .0008, .0016. At −.0002 and −.0008 predict opening at the center. These six speeds were not used in the fit. The predictions concern the actual grid knots without fitting a parabola at the measured maximum.

The velocity contains the derivative of a local cubic radial interpolant. At a moving stencil boundary this derivative can jump. We make no continuity claim about the computed field in speed. We have only measured secants and signed tests at specified launches. The smooth theorem is conditional on the local hypotheses above.

### Forecasts and controls

* In both temporal versions expect increasing c across the three starting speeds with a zero bracket. At the two closer speeds require another zero bracket, κ in (.3,.6) and the two secant roots separated by less than .0002. At v̂ expect linear-time |c|<3·10⁻⁶ and both versions of d in (.0005,.0013). Require all linear-time center events in (5.93,6.11) with C>2, A>1, D>.3 in the [281 conventions](../281-centre/PLAN.md#what-a-grid-at-the-center-can-say). Check the sign identity between the nearest time difference and B, including at the calibration speeds. A zero at equality is unresolved.
* On the six held-out launches per grid require a unique maximum of linear-time G at a knot j, increasing strictly from zero radius to that maximum then decreasing strictly through y=2. Require gaps above 10⁻¹¹ on all adjacent comparisons. For negative δ require j=0 and central degree +2. For positive δ require 0<j<2k and central degree zero. Also test whether the sign of the nearest time difference is unchanged with the cubic clock on these launches. A miss on this last test limits the interpretation across interpolations.
* For positive δ compare the measured linear-time y_f=jh and Δ=G(y_f²) with

      y_pred = √(κδ/(2d)),     Δ_pred = κ²δ²/(4d).

  Require |observed/predicted−1|<.20 in both quantities on every grid. At k=64 tighten both limits to .10. As an additional contrast at k=64 compute z=Δ/(c y_f²) using **the held-out run's own** fitted c. Predict |z−.5|<.075 for every such launch, so the quartic limit is closer than 2/3. At k=64 predict Δ(.0016)/Δ(.0002) in (50,80), compared with 64 and 8^(3/2) for the quartic and sixth-order limits. These finite ranges are empirical forecasts. No asymptotic order follows from a fit on four points.
* For the nine-point main sequence predict that v̂ increases from k=16 through 64. Require the last change to be below .0014 and below 60% of the preceding change. For both common k predict v̂ higher on the five-point grid, with a difference below .0004. Test the tempting stronger assertion that the degree at exactly .961 is **different** at n16 and n64. This test is separate from the estimates relative to v̂. Compare clock and profile with n32, requiring shifts below .0005 and .00004 respectively.

### Evidence and limits

Keep `samples.csv` for each y crossing and its outer neighbors, including minimum absolute sample and sign diagnostics, and the nearest x and diagonal values at the center step. Use `events.csv` for crossing, center coefficients, fitted shape and measured first lead. Use `fits.csv` for the speed estimates and `controls.csv` for every decision. Retain misses. The checker reconstructs all decisions from the saved binary64 inputs, using its own cubic and fit calculations. Use [281's independent checker](../281-centre/check.py) to replay all launches with `--replay`. Use the recorded launch speeds for replay, verifying their selection from the original samples and comparing the alternate secant estimates before rounding. Both solvers share [59's radial calculation](../59-recheck/recheck.py).

Require agreement of the crossing brackets and all discrete conclusions, raw inputs and crossing times within 2·10⁻⁸, and rescaled A,B,C,D, fitted c,d,κ and unrounded speed estimates within 2·10⁻⁵ on replay. Require agreement of the held-out maximizing knot and decisions independently of tolerance. A failed bracket prevents a speed estimate for that grid. A failed graph condition prevents a unique-knot claim. A missed power-law or control forecast must be reported separately from the exact linear-interpolation sign test. Agreement cannot by itself exclude boost, radial-profile, lattice-dispersion or clock bias in a putative continuum critical speed.
