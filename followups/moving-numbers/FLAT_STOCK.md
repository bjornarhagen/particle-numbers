# A smooth stock and a smooth direct reading

Experimental · [Uniform law](UNIFORM_WINDOW.md) · [Quadrature](flat_stock.py) · [Independent convolution](flat_grid.py) · [Contact rule](PAIR_CONTACT.md)

**A smooth cloud can carry a hidden input that one smooth measurement returns exactly, even with a vertical bias.** There is no need for a lattice or a discontinuous edge in this example. We do supply a uniform interior and a known range of position errors.

## Keep a flat interior

Let X be integrable and centered, with a smooth density equal to a positive constant p on [−A,A]. Take X independent of the disturbance (S,Y), where |S|≤R<A and Y has finite mean absolute value. Observe u=X+S, v=Y+bu. Every conditional density of u has the same value p on [−d,d] with d=A−R.

Choose any smooth nonnegative even bump B on [−1,1] vanishing with all derivatives at the two ends, positive on the interior. Set

    J = ∫ t² B(t) dt,     f(u) = (u/d) B(u/d) / (p d² J),

using zero outside the reading interval. Conditional on any disturbance, the mean of f vanishes by oddness and the mean of u f equals one. Thus mean v f(u)=b. If Y is centered, the ordinary mean still reads b times the mean shift. This is a localized slope measurement, using a supplied reference density. It can also be the observable of one [reciprocal copy](PAIR_CONTACT.md). The bounded f and its bounded derivative ensure complete motion for every finite d>0. Small d makes those bounds large.

## A concrete stock with no point masses

Add an independent uniform coordinate on [−0.8,0.8] to a smooth variable on [−0.2,0.2] with density proportional to B(5x). The result is smooth everywhere, supported on [−1,1] and equals 1/1.6 on [−0.6,0.6]. The test uses B(t)=exp(−1/(1−t²)) inside the unit interval. One calculation integrates the actual intersection of the reading window and each displaced uniform interval. Another constructs the convolution on three meshes.

At R=0.3, the calibration multiplier 1/(p d² J) is about 253.24. Increasing the calibrated radius to 0.55 raises it to about 9,117. These are multipliers of an unnormalized bump. Multiplying B by a constant changes the multiplier and leaves the actual f unchanged. With calibration frozen at 0.3, a shift of 0.6 with unit height bias gives about 1.027 instead of zero.

This construction guarantees a range. It does not show the best range of this stock. A slight change of shape can remove the exact plateau. A [phase reader](SMOOTH_PHASE.md) depends on a different property, a single cancellation. Smoothing and preserving the conditions of a particular observer are different operations.
