# 199 · Every order with imaginary velocity alone

**Any finite walk from winding 0 to winding −1, in steps of +1 and −1, can occur with an arbitrarily small RMS change to the imaginary launch velocity.** All steps occur at distinct times. The initial field stays exactly one. There is no real velocity component. The equation is the damped continuum wave of [156](../156-persist/) on a ring of length 8π.

The construction is an existence result. Its pulses can become very narrow, their velocity peaks and derivatives can grow, and their positions depend on the exact crossing of a modified launch. It gives no common resolution at which all of the intermediate turns will be observable. The theorem concerns the particular continuum equation studied here.

## Why this needed an extra argument

[192](../192-ripples/) created many zeros with odd imaginary velocity. Reflection then forced pairs of zeros to occur at the same time. [194](../194-order/) used a smaller real velocity component to separate them by choosing the shift of each crossing time.

How can imaginary velocity alone give control over the real part? The force f(w)=(1−|w|²)w changes in its real component by −2 Re(w) Im(w) per unit change in the imaginary component. On the original wave this coefficient has opposite signs at reflected positions. Two suitably arranged incoming pulses would cancel the very effect needed to sort the events.

We first change the smooth launch by i(a+b cos x). The change can have arbitrarily small amplitude. We need to control two numbers independently at the shifted crossing.

* B is the slope in space of the real component at that point. We want B=0, so the time at which the real part vanishes is locally flat as a function of position.
* I sums the conversion coefficient along both wave paths arriving there. We want I>0, so two incoming pulses can act together on the real component.

Both were zero before the change. The [proof](PLAN.md) uses the inverse function theorem to get B=0 with arbitrarily small positive I. This requires checking a determinant of their two responses to a and b.

## Which determinant matters?

The [planned interval test](controls.csv) put the determinant between **2.50014878 and 2.50490302**, using 16 integration slabs per step. The coarser test with just one slab per step still excluded zero. A floating-point pilot informed the choice of directions. These intervals use separate rational bounds.

| Response at the actual crossing | Constant direction i | Four-cycle direction i cos x |
|---|---:|---:|
| Position shift per unit amplitude | .18354 to .18355 | −3.31881 to −3.31880 |
| B derivative | −1.21606 to −1.21605 | 1.98101 to 1.98102 |
| I derivative | 3.58820 to 3.58914 | −7.90522 to −7.90288 |

Both directions shift the original zero in position, with no first-order shift in time. Holding the original position fixed gave a different determinant between 1.03347 and 1.03439. That computation also excluded zero, but it measures different quantities. At the moving point, the curvature of the original wave times the position shift adds to the derivative of B. The paths used to compute I also move, contributing the spatial derivative of the original field along both rays. The unusually large position response to i cos x makes both corrections substantial. See the [full intervals](slopes.csv).

## How the order is set

Fix one such asymmetric background. Take two narrow pairs of pulses aimed at its actual event. Each pair is specified by a primitive whose derivative changes the initial velocity.

1. The smaller primitive has opposite signs on the two incoming paths. It places the desired number of simple zeros using the construction of 192.
2. The larger primitive has the same sign on both paths. Its direct imaginary signals cancel to leading order at the crossing. The waves have traveled through different backgrounds, so the real responses produced along the way add a term proportional to I. Choose this primitive using the derivative of the rank interpolation from 194.

For pulse width h, the second primitive has size of order h^(3/4). Its velocity change costs order h^(1/4) in RMS but can reach order h^(−1/4) in peak magnitude. Relative time shifts are a positive factor times h^(7/4) times the differences in assigned ranks, up to smaller errors. They eventually have the assigned order. The [scaled graph argument](PLAN.md#where-can-its-zeros-hide) excludes any additional zeros. The total RMS can still be kept within the 156 bound for permanent winding −1.

## Verification

Use the full [156](../156-persist/) and [183](../183-slips/) checks, and verify the [194 interpolation](../194-order/). Then run `python run.py 199` and `python experiments/199-imaginary/check.py --replay --details`. The full independent replay verified both [linearized wave references](tangent.csv), including all residual tails, and the [ray integration bounds](quadrature.csv). Without `--replay` the latter are conditional on the stored residual integrals. The determinant and interpolation computations support the analytic proof. They do not simulate the limiting family of narrow pulses.
