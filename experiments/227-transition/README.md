# 227 · A fourth-power threshold for the launch norm

For smooth imaginary velocity changes to [156's continuum wave](../156-persist/), consider a tolerance ρ measured at order σ. The [Fourier norm](PLAN.md) charges more for short wavelengths as σ increases. As ρ tends to zero, **the threshold for a winding below −2 lies within order ρ⁴ above one half**.

Write ℓ for the limit of (σ−1/2)/ρ⁴, approaching from σ≥1/2. With C the [half-order peak cost](../225-halforder/),

    ℓ★ = 1/(2C²),       0.17387 < ℓ★ < 0.17744.

For ℓ>ℓ★ a deep excursion is impossible at sufficiently small ρ, regardless of the allowed peak. For ℓ<ℓ★ the least peak multiplied by ρ tends to

    C √[2/(1+√(1−ℓ/ℓ★))].

This also holds for any chosen finite unit-step walk from 0 to −1 that visits a winding below −2. At ℓ=ℓ★ the proof gives **only a necessary lower bound** C√2 along any successful subsequence.

| ℓ/ℓ★ | Factor on C, approximately | Enclosure for the limiting cost |
| ---: | ---: | ---: |
| 0 | 1 | 1.67868 to 1.69579 |
| 1/4 | 1.03528 | 1.73790 to 1.75561 |
| 1/2 | 1.08239 | 1.81699 to 1.83551 |
| 3/4 | 1.15470 | 1.93837 to 1.95812 |

At equality C√2 lies between 2.37401 and 2.39820. Whether an excursion exists there cannot be inferred from these bounds.

## Why the fourth power appears

The launch must do two things at once. Its smooth part changes how an imaginary pulse affects the real part of the wave. The pulse must supply large values at **two separated points**, where the incoming rays start. A single peak estimate would miss a factor of two in the required squared norm.

To see the scale, let δ=σ−1/2>0. The squared maximum of the average of those two values for a unit-norm launch grows like 2/δ. If the fraction of squared norm used by the smooth response is x², the remaining norm allowance is at most about ρ√(1−x²). The needed average grows as C/(ρx). Comparing the two sizes gives

    ℓ C² ≤ 2 x²(1−x²).

The right side peaks at x²=1/2. The [lower proof](PLAN.md#lower-bound-from-the-two-samples) makes this division rigorous by first holding finitely many low frequencies fixed. In the [construction](PLAN.md#placing-two-large-samples-at-a-moving-event), two Fourier sums place the large values at the moving event's actual incoming sites. A much finer pair of pulses sets the order of the individual crossings. Exact cancellation of the curvature there keeps that second cost negligible. The result has no uniform bound on how narrow the pulses become or how closely events occur in time.

## Checks

All 40 [comparisons](controls.csv) passed. [costs.csv](costs.csv) uses the verified 225 endpoints. The separate [kernel controls](kernels.csv) use antipodal sites for a direct check by summing only the even modes. At the eight tested settings, imposing equal unit values at both sites cost between 1.93 and 2.01 times the squared norm of imposing one value. A sufficient comparison using just the diagonal kernel failed as predicted at order 3/4 and index 8. The direct two-site bound still passed. These controls test the normalization. The moving-site argument uses the estimates in the proof.

Use `python run.py 227` to rebuild and `python experiments/227-transition/check.py --details` for the independent checks.
