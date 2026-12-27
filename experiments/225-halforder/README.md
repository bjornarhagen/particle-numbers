# 225 · Counting the cost of short wavelengths

For the continuum wave of [156](../156-persist/), the limiting peak cost for a winding below −2 rises by **54% to 57%** when the tolerance moves from RMS to the half-order norm. In [217](../217-variational/) the cost is the infimum of ρ times the maximum change in imaginary launch velocity, as the norm allowance ρ tends to zero.

* RMS cost **1.08654 < C₀ < 1.08865**, from [221](../221-adjoint/).
* Half-order cost **1.67868 < C₁/₂ < 1.69579**, from this test.
* The intermediate costs increase strictly with the order. The [projection proof](PLAN.md#strict-growth-independently-of-truncation) uses only that the constant direction has nonzero real slope response B(1). By itself it gives C₁/₂/C₀>1.00086.

To reach below −2, the launch must change the incoming wave while keeping its real spatial slope zero to first order at the moving event. A constant velocity offset cannot meet that constraint on its own. The half-order norm charges more for every nonconstant component. This leaves a smaller range for the change in the incoming wave, so the peak required to offset the curvature rises.

## Bounding the unresolved frequencies

We used the polynomials on the initial line from [221](../221-adjoint/) to integrate the cosine responses through index 64. For the lower response bound we keep just the resolved modes and minimize over the slope correction. For the upper bound we choose one correction and subtract a **lower** bound on known power from the total RMS power estimate. All remaining modes carry at most the weight of the first omitted mode. The bounds therefore include every frequency.

| Last index integrated | Lower cost bound | Upper cost bound |
| ---: | ---: | ---: |
| 4 | 1.21203 | 3.77406 |
| 8 | 1.46547 | 2.01200 |
| 16 | 1.60579 | 1.78137 |
| 32 | 1.66180 | 1.71326 |
| 64 | 1.67868 | 1.69579 |

At 64 the half-order response satisfies 3.13170<S₁/₂<3.16360. Charging the entire RMS estimate to the unresolved frequencies lowers the resulting cost guarantee from 1.67868 to 1.57225. All four single-direction comparisons overlapped [199](../199-imaginary/), and reversing the signs broke all four. Every [forecast](PLAN.md) passed.

This result concerns smooth imaginary velocity changes in that continuum model. It also applies to the least cost of any chosen finite walk reaching below −2, by 217. It does not specify the pulse widths or time separation achievable at a given finite tolerance.

## Replay

Run `python run.py 225` from the repository root for a new build. Run `python experiments/225-halforder/check.py --details` to check the archived data. The checker independently evaluates the phasor and local moments by Horner recurrences, recomputes the two-trace Gram matrix and verifies every enclosure and control.

* [modes.csv](modes.csv) gives centers and per-mode integration errors for the nominal traces. Include 221's functional error separately for the true response.
* [bounds.csv](bounds.csv) gives outward enclosures of the intermediate values and cost endpoints.
* [controls.csv](controls.csv) records signed margins and pass flags.
