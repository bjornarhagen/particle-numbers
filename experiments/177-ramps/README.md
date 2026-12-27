# 177 · Recovering the winding from four intensity maps

**Four prepared copies suffice for any nonvanishing polygon with at least five sites.** Normalize each site to radius one and apply four different phase ramps. After one grid tick, measure the squared radius at every site. The answer is the winding of the original polygon. The [proof](PLAN.md) assumes exact preparation, calibrated intensities, a known orientation and the stated update.

This is a measurement of the current wave. It requires copies of the displacement at a checkpoint. It does not infer which turn a fresh binary launch will take later.

## How local measurements add up

A site interacts with both neighbors. After a ramp the new intensity mixes the two adjacent phase increments. Write their unit complex directions as E_left and E_right. In the response as a function of ramp angle,

* the first Fourier coefficient gives E_left + E_right after scaling,
* the second gives E_left E_right after scaling,
* the constant is known because the unperturbed radii are all one.

The four measurements recover the two complex coefficients. A quadratic equation gives the two edge directions in either order. Take their principal arguments between −π and π. Add both arguments at every site and divide by 4π, since each edge occurs twice.

The second coefficient matters. On 32 sites one example alternates angle steps π/4 and −3π/4. Its conjugate reverses both steps. Every adjacent pair has zero sum of directions on both polygons, so the first coefficient vanishes. The products are opposite and the windings are −4 and +4. The [same construction](controls.csv) works at 576 and 1,152 sites.

A fifth measurement can also recover an unknown common positive gain. [179](../179-gain/) shows when a careful choice of four ramps already handles that uncertainty.

## A continuum counterpart

Measure the initial radial acceleration after rotating displacement and velocity together through ±qx, where q=2π/L. The difference between the two accelerations gives the local phase gradient multiplied by 4qr, where r is the original radius. Integrating the recovered gradient and dividing by 2π gives winding. These two ramps change the copies' winding by one up and down. A four-copy version using shifts ±sin(qx) and ±cos(qx) preserves the input winding on all copies.

Both formulas recovered every [tested continuum winding](continuum.csv), including ±137. The lower planned acceleration errors preserved the rounded answer. The larger errors moved the readings far enough to round incorrectly. This computation uses accelerations at the launch instant. It does not test how accurately a finite time sample estimates an acceleration.

## When can noise erase the answer?

All 56 [grid tests](grid.csv) agreed with direct winding, including the two [160](../160-binary/) profiles. The largest error before rounding was below 3.5 × 10⁻¹³. The independent replay used a real trigonometric interpolation and a matrix eigenvalue calculation to recover the two directions.

The [error test](PLAN.md#a-bound-for-calibrated-measurement-errors) passed for every tested grid signal through intensity errors of 10⁻⁴. At 10⁻³ it still passed 14 of 56 trials with four ramps and 24 of 56 with five. All [tested alternating error patterns](noise.csv) rounded correctly even there. A failed guarantee leaves open the effect of other error patterns.

There is no positive tolerance valid for every polygon. Move one vertex so an edge passes very close to the origin, first on one side and then the other. The two [32-site controls](controls.csv) had windings 0 and 1 but intensity differences below 10⁻⁹. The proof makes this gap arbitrarily small.

Run `python run.py 177` to reproduce the tables and `python experiments/177-ramps/check.py --replay --details` for the independent checks. Omitting `--replay` skips reconstruction of the 160 trajectories.
