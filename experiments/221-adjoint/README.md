# 221 · The limiting peak cost is about 1.088

**1.08654092 < C₀ < 1.08864052.** This is the limiting cost of taking the winding below −2 in [156's continuum example](../156-persist/). Keep the initial field at one and change the initial velocity by i b(x), with b smooth and real. The cost is the peak absolute value of b times the allowed root mean square (RMS) change ρ, in the limit ρ→0.

For example, for all sufficiently small ρ,

* a peak cap of **1.08/ρ** rules out a visit to −3,
* a peak cap of **1.09/ρ** permits any finite sequence of one-turn changes from 0 to −1, including visits to −3.

This uses [217's threshold proof](../217-variational/). It gives no specific ρ where the estimates start to apply. The narrow pulses of the construction can require very high frequencies, and the turns can be too close together in time for a prescribed clock to resolve.

## Why solve a wave backward?

At the original crossing, two linear measurements matter. B measures the change of the real spatial slope at the moving event. I measures the change of how the incoming paths convert vertical motion into horizontal motion. To leading order a visit below −2 requires B=0. The previous question was how large I can then be per unit RMS.

Instead of trying launch directions one at a time, we formed three backward waves on the triangle of points that can influence the crossing. [Integration by parts](PLAN.md#characteristic-coordinates-and-greens-identity) gives a weighted integral of the launch perturbation for each of the three responses. The weights are the backward waves' values at the initial time. This recovers the action on **all** launch directions at once.

The two response vectors for B and I then come from combining these weights. Project the vector for I perpendicular to B to impose the constraint. The length of what remains is S₀.

| Quantity | Certified interval rounded outward |
|---|---:|
| Unrestricted response norm of B | (5.13817, 5.14009) |
| Unrestricted response norm of I | (21.41168, 21.42124) |
| S₀, response norm after imposing B=0 | (4.87827, 4.88770) |
| Single incoming integral P used in the curvature | (−2.51221854, −2.51221827) |
| Numerator of the cost, divided by S₀ to get C₀ | (5.3106812, 5.3106869) |

Ignoring the slope constraint overstates the available response by a factor greater than four. The [bounds](bounds.csv) also narrow the original [217 estimate](../217-variational/) of C₀ from an interval spanning over a factor of 4,000.

## What failed, and what was checked

The original [allowance comparison](PLAN.md#correction-before-scoring) failed. We expected changing I to H=I+4B to tighten the error because H has much smaller norm. Independent review before scoring found the flaw. Adding the two error allowances independently in that combination loses at least as much as the smaller norm can save. We retained both tests. The resulting allowances were about .008716 for I and .009461 for H.

The revised test combined the shared coefficient of the event displacement before taking absolute values. This preserved cancellation and reduced the allowance to .004707 rounded up. All three methods have exactly the same projected nominal norm. The [four directional checks](controls.csv) overlap the independent forward calculations of [199](../199-imaginary/) on the constant and cosine directions. Reversing their signs fails each comparison, as intended.

The [3,160 cells](panels.csv) cover the whole characteristic triangle. The computation bounds the departure of each polynomial from its equation, including the discarded orders, and its action on every normalized tangent wave. Each [trace](traces.csv) carries the second component on one part of the initial line. Use x₀=left+width·z, 0≤z≤1. The X, Y and U fields are integer coefficients in ascending powers of z, divided by 2⁸⁰. The physical position is λx₀ as specified in the [plan](PLAN.md).

Run `python run.py 221` to regenerate and `python -B experiments/221-adjoint/check.py --details` to verify. The independent replay uses a separate transformation of the forward reference, polynomial multiplication, mixed-derivative recurrence, trace integration and norm calculations. The result requires the analytic proof and cited upstream checks. The exploratory grid supplied no error bounds.
