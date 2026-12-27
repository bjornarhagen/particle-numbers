# 290 · Is the center turning earlier, or has the profile changed?

This test uses [287](../287-passage/PLAN.md) data. It was designed after reading 281 and the disclosed coarse speed pilot, **before scoring 287**. It reuses the same launches to ask why the y coefficient B can cross zero as speed increases.

**Forecast that most of the difference in B is a timing effect.** At higher speed the center changes sign earlier. The contrast along y decreases through zero. If the higher-speed center time falls before that zero and the lower-speed center time after it, the two launches can have different degrees even with very similar y profiles at any one time.

The stronger explanation that changing speed *only* changes which time we read makes a separate prediction. The y contrasts at a fixed time would agree across speeds. Try to break that explanation by measuring how far apart the two y-contrast zero times are and whether one fixed-time observation can resolve the two profiles.

## An exact identity

For a smooth launch family put b(v,t)=R_yy(v,t,0,0)/2. Write T(v) for the center sign crossing, Y(v) for a zero of b, and B(v)=b(v,T(v)). Where both zeros are simple,

    dB/dv = b_t(v,T) T′ + b_v(v,T),
    Y′ = −b_v(v,Y)/b_t(v,Y).

At T=Y this gives dB/dv=b_t(T′−Y′), with both derivatives evaluated at the same event. It is the relative movement that matters.

At finite spacing use the linearly interpolated values and

    b(v,t) = [R(v,t,0,h) − R(v,t,0,0)] / h².

At T this is exactly B in [281](../281-centre/PLAN.md). At other times subtracting the center removes uniform changes in the real field. Lower and higher launch speeds have labels L and H. For instance b_H(T_L) is the higher-speed y contrast sampled at the slower launch's center time. Define

    Δ = b_H(T_H) − b_L(T_L),
    D = [b_H(T_H) − b_H(T_L) + b_L(T_H) − b_L(T_L)] / 2,
    S = [b_H(T_H) − b_L(T_H) + b_H(T_L) − b_L(T_L)] / 2.

Then Δ=D+S without differentiability or a small error assumption. D averages two changes made by varying the observation time within a launch. S averages two changes made by varying the launch at fixed time. This treats the two orders of comparison symmetrically. Also give the separate fixed-time changes at both endpoints. A small average alone might hide cancellation between large changes.

Only b at a launch's own center crossing enters its degree. An exchange of observation times is a diagnostic on the stored fields. At a different time there need not be a central zero at all. D and S measure differences along the given family and do not isolate force terms or describe changing the equation.

## Data and protocol

Use 287's two **held-out symmetric pairs** about its rounded calibration speed v̂ on each of seven schemes. Set (v_L,v_H)=(v̂−δ,v̂+δ) for δ=.0002 and .0008. Do not recenter on the measured B values. Use `samples.csv` for the four temporal samples around the crossing of the center and of its nearest y neighbor. Cross-check the calibrations and events from `fits.csv` and `events.csv`. Require the 287 replays, both contributing launches to have the prescribed single sign changes and positive A and D of 281, and distinct launch speeds from the calibration probes. The symbol D in this study's algebra refers only to the timing term.

Compute with rational numbers representing the saved binary64 values exactly. For each launch use only the **intersection** of the two saved time ranges of its center and its y neighbor. Require both intersections to contain the interval [T_H,T_L]. On that interval b is piecewise linear. Include all interior knots when bounding derivative or solving for Y. Accept an exact zero on a temporal knot once. A range failure precludes that comparison. No extrapolation of a wave sample is allowed.

If b_H and b_L both decrease strictly on this interval, are positive at T_H and negative at T_L then each has one zero Y. For a simple timing-only comparator, freeze one launch profile and predict both endpoint values from it with their actual clocks. Test the signs of both endpoints under **either** frozen profile. The maximum error is the larger of the two absolute fixed-time changes. At u=(Y_L+Y_H)/2 test whether b_L(u), b_H(u) have distinct signs with appreciable margins. Strict monotonicity and Y_L≠Y_H already imply opposite signs. The margin requirement below makes this a quantitative test. Hold T_L and T_H fixed throughout.

## Tests and rejection

The .97 coarse center slab in 281 gave a y-contrast slope near −.30 in time, and the coarse 287 pilot around .959 suggested T′ near −4.4 in speed. Their product is about 1.3. This is close in size to C·.43, the estimated change of B per unit speed using the pilot derivative of B/C and an order-three center slope. The estimates use different speeds. This is motivation for the tests below, not a fitted law for the finer grids.

For each of 14 comparisons predict the following.

1. Require both saved ranges to suffice, T_H<T_L and 3<(T_L−T_H)/(2δ)<6. Require .7<Δ/(2δ)<2.
2. Require every b slope over the interval in (−.5,−.12). Predict positive b at T_H and negative b at T_L in **both** profiles, with all four margins above .2Δ.
3. Predict |S|<.30Δ and each absolute fixed-time endpoint change below .40Δ. Require |Y_H−Y_L|<.30(T_L−T_H). As a stronger test predict **S>0**. This last sign is tentative. A negative result means the fixed-time change opposes the timing contribution on that pair.
4. Reject pure timing at a finite scale if |Y_H−Y_L|>.003(T_L−T_H) and b_H(u),b_L(u) have opposite signs with both magnitudes above .001Δ. Predict this rejection on every pair. Failure means the comparison did not resolve this much fixed-time change.

For each δ require the sign of S to agree between n64 and f64. Test separately if it is the same on **all seven** grids. For each grid require S/Δ to differ by less than .08 between the two speed spans.

Use independent standard-library driver and checker, writing `clocks.csv` and `controls.csv`. Check both orders of differences and exact Δ=D+S. Include a synthetic profile b_L=−t=b_H on [−1,1], where S=0 and timing gives everything. Include b_L=−1−t/10 and b_H=1−t/10 on that same interval. The own endpoint signs at T_L=1,T_H=−1 are unchanged but frozen profiles fail, and the interval contains neither profile zero.

Retain all misses and test each available pair. Failure of a speed bracket in 287 limits interpretation relative to a transition. Missing time coverage or failed single crossings preclude the corresponding result. The identity by itself establishes no dominance. Results about trilinear fields have no guarantee of agreement for other time interpolation or the continuum wave equation.
