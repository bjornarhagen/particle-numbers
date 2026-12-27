# 189 · One crossing without exact symmetry

**Every smooth periodic velocity change with maximum magnitude at most 2⁻²⁹ preserves the single zero of [183](../183-slips/).** The zero still has negative orientation. Winding goes from 0 to −1 and stays there. The initial field is exactly one. Both real and imaginary parts of the velocity may change, and no bound on its derivatives is needed.

The measured displacement depends on the direction of that change. For a concrete example add

    i ε [a sin(x/4)+b cos(x/4)],     |a|+|b|≤1.

For 0<|ε|≤2⁻⁴⁴, the [planned test](PLAN.md) certified that the shifts in time and position divided by ε are within .01 of **−2.212 a** and **−.345 b** respectively. A positive sine increment moves the crossing earlier. A positive cosine increment moves it toward negative x. The latter breaks the original symmetry. We use signed position measured near zero on the ring of length 8π.

## Why there is still just one zero

The approximation from 156 bounds the field at every point. It excludes zeros outside a small strip around the known event. Within the strip we separately bound both first derivatives by integrating the wave equation along its two directions of travel. At each time the imaginary component increases from negative to positive across the strip. Following its unique zero, the real component decreases from positive to negative. Thus the entire field vanishes exactly once.

The [stability table](stability.csv) tests maximum perturbations of size 2⁻ᵖ. For p=32 the event stays within 7.43·10⁻⁶ in position and 1.23·10⁻⁶ in time of the original crossing. All p from 29 to 44 passed. At p=28 the required energy error estimate failed on step 197. This leaves that case unresolved. Applying a single worst error from time 13 over the entire calculation would have required p≥36 among the tested sizes. The stepwise test compares each early box to its own error, which is much smaller then.

## Directional test and a miss

We constructed [two auxiliary waves](tangent.csv) for the two harmonic directions. Their residuals control the **finite** velocity differences divided by ε. The exact difference equation uses the derivative of the force averaged between the two actual fields. The full [derivation](PLAN.md#certify-the-direction-of-motion) bounds the error of replacing this derivative by one evaluated on the reference polynomial.

The [displacement estimates](shifts.csv) passed the .01 test at powers 44, 40 and 36. The prediction centers from the auxiliary waves were −2.2114496 for sine in time and −.3447779 for cosine in position. The reflected and mixed [sign tests](controls.csv) also passed.

**At p=32 the planned sine estimate missed.** Its maximum error allowance relative to the forecast was .01549. For cosine it was .00835, still within tolerance. The sine sign was secure. This failure concerns the precision of the proof.

## Separate refinement after scoring

The following hand calculation improves the p=32 estimate. It retains the original failed entry. Use the notation of [the local inversion](PLAN.md#invert-the-local-two-dimensional-measurement). Keep the actual averaged Jacobian J and actual secant operator H fixed, even on a mixed input. The solution with that H and the multiplication by −J⁻¹ both act linearly, so we can bound each direction separately before combining.

Let w₁ denote the two-component shift response assigned to the unit sine direction in this calculation. Its nominal vector is P=(−2.2114496…,0). The planned inequality gives ‖w₁−P‖∞<.015. At p=32 the tables give field error e<.000607, row-sum error r<.000474, D<.000231 and X<.00000743. The coefficient bound M₁₁ of the step-78 polynomial is less than .156. Since the imaginary time derivative of the reference vanishes on the axis, the lower left entry of J is bounded in magnitude by D+4 M₁₁ X.

Apply the two rows of J₀(w₁−P) separately. Bound the field discrepancy by e, the term (J−J₀)(w₁−P) by .015 r, and the contribution of (J−J₀)P by the corresponding first-column bound times 2.212. Adding the sine forecast's time bias below .000551 gives

    time error ≤ [.000607+.000474(2.212+.015)]/.377314+.000551 < .005,
    position error ≤ [.000607+(.000231+4·.156·.00000743)2.212+.000474·.015]/.120194 < .0095.

The existing cosine bound is below .00835. By |a|+|b|≤1 the refined error is below .01 at p=32 even for mixed directions. This argument does not assume the mixed input preserves symmetry.

## Verification and limits

First verify [156](../156-persist/) and [183](../183-slips/) fully. Then use `python run.py 189` and `python experiments/189-perturb/check.py --replay --details`. The independent checker initially reused its record argument name for the field r. Renaming that argument allowed the full replay to finish without changing any computed table or tolerance. It verified both complete residuals including spatial and temporal truncation tails. The fast option without `--replay` is conditional on the stored residual integrals.

The stability result concerns maximum perturbation size. Small root mean square alone can permit many more zeros, as [192](../192-ripples/) shows. The displacement formulas refer to just the two displayed directions.
