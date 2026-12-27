# 206 · The same two clock images, two possible answers

**Starting from rest, the two waves end with opposite turns. Giving each its original free-wave velocity, both end with one counterclockwise turn.** This compares two ways to supply initial velocities to the damped nonlinear wave. Each uses exactly the same initial shapes A and B as [201](../201-movies/).

In that earlier free Schrödinger model the two shapes have identical density images at every multiple of π/8. Their true windings stay −3 and +1 throughout. The comparison with [156's continuum equation](../156-persist/) has a different outcome.

| Initial shape | Initial velocity | Winding history | Times of changes | Energy first reaches .939 |
|---|---|---|---|---|
| A | zero | −3 → +1 → −1 | (4.625,4.875), (5.375,5.75) | (16,17) |
| B | zero | +1 throughout | none | (7,8) |
| A | free-wave velocity | −3 → −1 → +1 | (6.625,7), (8.75,9.125) | (15,16) |
| B | free-wave velocity | +1 throughout | none | (8,9) |

All intervals are open. At a change the winding is undefined. Each final winding persists forever.

## Which information is missing?

Take θ=x/4 on a ring of length 8π. Use modes −3,−1,1,3 with amplitudes (6,3,2,1) for A or (2,1,6,3) for B, divided by √50. Call the resulting complex field U.

The free equation i ψ_t=−ψ_xx fixes its initial velocity i U_xx. Its time coordinate in 201 is τ=t/16. The damped wave

    u_tt + ½ u_t = u_xx + (1−|u|²)u

needs both U and an initial velocity. Using zero or i U_xx can change the answer even with U fully specified. For A, the two choices lead to opposite final turns.

## Why can four turns change at once?

All four initial data sets reverse the sign of the field and velocity halfway around the ring. This symmetry persists. A zero on one side must have a simultaneous partner of the same orientation on the other. At rest there is another symmetry. Reflecting the ring conjugates the unrotated field. Away from the axes θ=0 and θ=π/2 and their opposite points, a zero then needs three simultaneous companions.

For A from rest, the first interval excludes both axes. The [signed count](polygons.csv) is +4. Every possible zero in the interval has positive orientation, so there are exactly four. They must occur at the same time. The next interval has just two negative zeros. The axis θ=0 is excluded, so these occur at π/2 and 3π/2. For A with free-wave velocity, each of its two intervals contains exactly two positive zeros. Their shared half-turn symmetry synchronizes each pair.

## What breaks the clock coincidence?

In the free model the fundamental time difference between the two mode groups follows from 3²−1²=8. The free densities match again at t=2π. In the nonlinear wave the initial difference of mean density accelerations, A minus B, is −.48 at rest and −.18 with free-wave velocities. At t=2π compare intensities at positions θ=0 and θ₁=π−2 atan(1/2). For

    I_A(0) I_B(θ₁) − I_A(θ₁) I_B(0),

the [verified intervals](controls.csv) lie within (−.672,−.671) at rest and (.362,.363) with free-wave velocity. Even separate intensity normalization in each image cannot hide that distinction.

Several features change between equations. To isolate one, remove just the cubic −|u|²u from the damped wave. Now the ±1 modes eventually outgrow the ±3 modes, and within ±1 the stronger mode decides the winding. A ends with −1 for **both** velocities. The cubic therefore changes A's result with free-wave velocity. The linear comparison allows unbounded growth, so it has a different reason for eventual stability of the integer.

## Verification

A [pilot](PLAN.md#pilot-used-to-choose-the-windows-and-checks) selected the windows and clock comparison. The mathematical checks use a separate construction. Rotate the normalized fields by a common phase π/4 to replace 1/√50 by (1+i)/10, making the initial values exact in the chosen coefficient scale. This changes neither winding nor density. Follow the [203 method](../203-packet/) with only odd modes and check every discarded residual term. The [step records](steps.csv) specify the error estimates on 800 steps across the four launches. The [chart and axis tests](boxes.csv) left no unresolved rectangle. The [energy intervals](endpoints.csv) bracket a sufficient threshold against future zeros at the neighboring integer times. In all four cases the actual last zero, if any, was earlier.

Run `python run.py 206` to regenerate and `python -B experiments/206-clockwave/check.py --replay --details` to verify. The full check regenerates the polynomial in memory and independently verifies every coefficient by the rounding inequalities, initial values and joins. It also reconstructs the complete residual by a different convolution, all bounds, rectangle decisions, winding counts and clock comparisons. Without `--replay` part of the recorded evidence is taken as input. The result concerns these four continuum launches. A reconstruction rule for unknown nonlinear states or measured atomic rings would require further assumptions.
