# 158 · Phase at fixed power

**Two launches with identical power at every frequency have different winding magnitudes at time 3/2.** The first makes one clockwise turn, the second none. At least one intermediate phase puts the exact continuum field through zero at that same time.

## Rotating the second harmonic

Keep the first harmonic fixed and change the phase of the second.

    v(x) = 5 sin x + 2 sin(2x+φ)

The second harmonic has twice the frequency of the first. These two waves describe a spatial profile on a ring of circumference 2π. At time zero the field is the constant 1, its velocity i v, and damping is .061. The winding counts how many turns the field makes around zero as x goes once around the ring.

A power measurement at either frequency gives the same number for every φ. Even the full autocorrelation stays the same. At every separation y the average of v(x)v(x+y) is 12.5 cos y + 2 cos(2y). The mixed terms integrate to zero because the frequencies differ. Equal power leaves the relative timing of the two oscillations undetermined.

A measurement using three factors *can* respond to the phase. The mean cube of the spatial derivative is 75 cos φ. In the Fourier product, two copies of the first harmonic at frequency 1 meet a copy of the second at −2, giving a constant term. This phase-sensitive measurement motivates the [sign test](PLAN.md#predictions-and-rejection-tests).

Write λ = tan(φ/2). Choosing a rational λ makes both cos φ and sin φ rational. It lets us express each launch exactly while varying the phase continuously between test points.


## Six halvings

The [plan](PLAN.md) specified both the launch family and the selection of each midpoint. All eight certified curves used 32 spatial modes on each side of zero, time degree 12, 48 steps, 64 scale bits and 256 samples per quadrant. The final two columns give winding at time 3/2 and distance from zero to the closest chord of the reference polygon. The distances are rounded for display.

| Test | λ | W | Closest chord |
| --- | ---: | ---: | ---: |
| Start | 0 | −1 | .235266 |
| End | 1 | 0 | .118372 |
| 1 | 1/2 | −1 | .154934 |
| 2 | 3/4 | 0 | .006041 |
| 3 | 5/8 | −1 | .094254 |
| 4 | 11/16 | −1 | .042397 |
| 5 | 23/32 | −1 | .017751 |
| 6 | 47/64 | −1 | .005745 |

For these eight exact launches the terminal pointwise error of the polynomial is less than 8.4 × 10⁻⁹. Including chord interpolation and rounding raises this error bound to less than .000080. Even the closest chord has ample clearance. Every row also covers initial velocity changes of normalized L² norm at most 2⁻¹⁶. The larger tested radii 2⁻⁸ and 2⁻¹² failed the error bound in every case. Those failures leave the dynamics at larger perturbations open.

## Why a change of winding forces a zero

Suppose the terminal field avoided zero at every phase between two measurements. Varying the phase would continuously deform the first closed curve into the second without touching zero. The two windings would then have to agree. The [energy argument](PLAN.md#predictions-and-rejection-tests) gives the needed continuity in the launch phase.

Each successful halving step retains two endpoints with unequal windings. The result locates at least one phase where the **terminal** curve has a zero. There can be multiple such phases in the interval. This argument does not tell us how many zeros any particular launch encounters on its way to the terminal time.


Here **47/64 < λ < 3/4** is an open interval of width 1/64. Its endpoints have different windings, and neither endpoint has a terminal zero. The two winding values in the table exhaust the *tested* phases. We make no assumption of monotonicity, and there is no permanence result here.

## Can the sign of the third moment predict winding?

At λ=1 the launch is invariant under x ↦ π−x. The same holds at all later times, forcing zero winding whenever the curve avoids zero. At λ=262143/262144 the mean cube of the derivative is strictly positive, yet the winding is still zero. This follows from the certified velocity tolerance at 1 and the exact [distance between launches](PLAN.md#exact-references). The sign rule W = −sign(cos φ) fails.

The failure is visible even at λ=3/4 where the derivative moment is 21. This and λ=0 give two positive moments with different windings. The magnitude of the moment still distinguishes them. The result concerns a spatial wave model. Equal power alone does not imply matching velocity histograms or equivalence under other measurements.

## Verification

Generate the study with `python run.py 158` at the project root. Run `python -B experiments/158-phase/check.py --details` for an audit using the supplied error summaries and terminal coefficients. Add `--replay` to verify the full calculation from the launches.

* [Attempts](attempts.csv) records λ, spatial degree K, time degree, steps per unit H and precision b. The exact case starts without any error. Input k denotes an initial velocity perturbation of root mean square at most 2⁻ᵏ. Winding is reported only when the error and polygon tests both pass.
* [Steps](steps.csv) stores the upper bound on the normalized error Y in units of 2⁻¹²⁸, together with the growth constant and scaled residual integral. Divide the scaled residual by 1000 S³ H and by the least common multiple of the integers from 1 to 3p+1 to get I in the [plan](PLAN.md#exact-references).
* [Endpoint](endpoint.csv) stores the real and imaginary integer coefficients bₘ. For λ=a/q in lowest terms the common denominator is S=2ᵇ(a²+q²). The full replay reconstructs every intermediate polynomial without requiring copies of the intermediate coefficient arrays.
