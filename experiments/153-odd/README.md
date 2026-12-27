# 153 · Two sine waves and one winding

**At time 3/2 the continuum field has winding −1.** The exact integer calculation also guarantees the same answer if the initial velocity is changed by any smooth periodic perturbation of root mean square at most 2⁻¹⁶. The field began at winding zero, so it must have vanished somewhere before this time. This certificate gives no count of those events and no permanence guarantee.

The [plan](PLAN.md) selected one case after a small numerical screen. We start the continuum equation u_tt + .061u_t = u_xx + (1−|u|²)u on a ring of length 2π with

    u(0,x) = 1,
    u_t(0,x) = i (5 sin x + 2 sin(2x)).

The velocity is everywhere perpendicular to the field and vanishes at both axes. It has no defined winding around zero. The question concerns the field at T = 3/2. The launch differs from [147](../147-continuum/) where the velocity already went around a point on the negative real axis.

## Why two harmonics matter

Each sine alone admits a reflection that preserves the launch. By uniqueness, the whole wave then has that reflection symmetry. At any time without zeros the path in field space is retraced in reverse, forcing zero winding. The two terms here have no common such reflection.

One symmetry remains. Reflecting x to −x conjugates the launch, so u(t,−x) is the conjugate of u(t,x). At 0 and π the field is real. If the two signs differ, the first half of the ring accumulates an odd multiple of π in angle. Reflection and conjugation make the other half accumulate the same angle. This determines the parity only. We must still check the absence of zeros and count the turns.

Changing the sign of the second sine reflects the launch by x ↦ π−x. The same input distribution and Fourier magnitudes then give the opposite winding whenever winding is defined. Removing either term restores the reflection that forces zero. Neither observation by itself proves that a nonzero winding occurs.

## How to check a continuum claim with integers

The [error proof](PLAN.md#error-bound-through-the-final-time) compares the actual solution with a curve w given explicitly by its Fourier coefficients in space and polynomial coefficients in time. The curve and its first time derivative match across every time boundary. The exact equation determines the residual of this reference, including all frequencies produced by the cubic term. No sampling of the cubic is involved.

Write Y for the weighted error norm in the plan. The test bounds Y by integrating a differential inequality on each interval. It must keep 3Y/2 below 1/32 from the start. This places the continuum field in a disk of radius 1/32 around w at each point. The same argument covers smooth perturbations of the initial velocity via their root mean square. No reflection condition is imposed on those perturbations.

The final reference curve is sampled on the unit circle at rational points. A derivative bound and a bound on the gaps cover every intervening arc, including the joins between quadrants. Each true arc and its reference chord lie in the same disk excluding zero. This gives a homotopy to the reference polygon. The driver counts crossings of the positive real axis. The checker uses the positive imaginary axis. Both count one endpoint of a crossing interval, which lets the ray pass through a vertex without double counting.

## Arithmetic audit

The [driver](pure.py) packs spatial coefficient rows as integers. Multiplication then performs an exact spatial convolution. The [checker](check.py) can instead multiply the full two-variable polynomials in one product, with room for 6K+1 frequency coefficients per time row. To see why both methods work, suppose the largest absolute input coefficient is C and the polynomial has N possible terms. Fixing the first two factors and an output index determines the third index. Thus N²C³ bounds the magnitude of every cubic coefficient. A digit base larger than twice this bound and an added half-base in each output position let us read signed digits without carries. Conjugating the field reverses the spatial index alone.

The [step table](steps.csv) gives the integers in increasing time degree, then increasing frequency within each row. Its residual is the numerator over 1000 S³. The energy128 column encodes the bound on Y in units of 2⁻¹²⁸. In the [attempt table](attempts.csv), points is the count **per quadrant** and floor40 is the smallest sampled radius rounded down in units of 2⁻⁴⁰. Derivative is the numerator over S of the spatial derivative bound. A perturbed row reuses the reference polygon even if its error estimate fails. Only rows marked covered establish the field winding.

## What passed

The first attempt with eight frequencies on either side of zero failed the error test at step 10. The second used frequencies −32 through +32, time degree 12 and 48 steps, with coefficient denominator 2⁶⁴. This reached T with Y below 1.48 × 10⁻⁸ for the exact launch.

The [terminal reference](endpoint.csv) has real values about −.235266 and +.753099 at the axes. The smallest radius at the 1024 sample points exceeded .23526, and the derivative bound was below 3.645. Even using the full allowed pointwise error 1/32 and the angular gap 2/256, the exact field stays above radius .175 everywhere at T. The two crossing counts agree on −1.

At perturbation radii 2⁻⁸ and 2⁻¹² the error bounds failed at steps 19 and 43. The bounds passed for each tested exponent from 16 onward, with Y below .001914 at the largest successful perturbation radius. A failed bound does not exhibit a perturbation which changes the answer.

Use `python run.py 153` from the repository root to reconstruct the tables. Use `python experiments/153-odd/check.py --details --replay` to verify them. The full replay verified all 58 steps, including the failed attempt. Omitting `--replay` leaves the calculation conditional on the saved residuals.
