# 217 · A single limiting cost for reaching −3

**As the tolerance shrinks, the first excursion below −2 costs as much to leading order as any prescribed longer walk that reaches below −2.** The cost here is the peak change in [156's](../156-persist/) initial velocity, multiplied by the tolerance. The changes are smooth and purely imaginary. The initial field stays one.

For tolerance ρ in normalized Fourier norm of order σ, with 0≤σ≤1/2, let A be the largest absolute velocity change around the ring. The [threshold proof](PLAN.md) gives a constant Cσ.

* For any fixed C<Cσ, the cap A≤C/ρ forbids winding below −2 for all sufficiently small ρ.
* For any fixed C>Cσ, the same cap permits **every finite walk from 0 to −1 in unit steps** for all sufficiently small ρ. Each walk can have all its events at distinct times.

Thus the infimum of ρA for reaching below −2 tends to Cσ. Equality at the cap and the optimal cost for walks confined to higher windings remain open here. No uniform lower bound on time gaps or feature widths follows.

## Why can a linear measurement give this cost?

A deep negative excursion needs enough spatial variation in the times of the crossings. First consider the shape on the scale of the allowed RMS change. Finding even one reversal of the order of those times forces the first variation of the real spatial slope at the event to vanish in the limit. Call this linear condition B=0.

The remaining freedom can change the sum of two conversion integrals along the incoming waves. Call its first variation I. The important quantity is

    Sσ = largest |I| allowed by B=0 and unit norm, interpreted as a supremum.

This gives a threshold from a linear optimization on the **unchanged** wave. For its curvature k, spatial slope s, single-ray conversion P and damping factor d as in [209](../209-curvature/),

    Cσ = |4k−2Ps| / (d Sσ).

The proof of necessity keeps the perturbed conversion coefficients until the last cancellation. A coefficient error as small as the tolerance can matter when it multiplies a peak of inverse tolerance. All the events are confined to a much narrower strip around the moving event, where the coefficient variation is small enough. The [synthetic controls](controls.csv) show the size of the error if we freeze at the unchanged values instead.

For sufficiency, spend almost all the budget on a smooth direction close to the best one. Adjust a constant so the real slope vanishes exactly. Then use [214's tapered pulses](../214-peak/) with the actual conversion measurement to cancel the original curvature and set the time order.

## How closely have we bounded it?

| Tolerance | Certified limiting cost |
|---|---:|
| RMS, σ=0 | .001139 < C₀ < 4.700 |
| Half-order, σ=1/2 | .001139 < C₁/₂ < 4.854 |

Cσ is nondecreasing with σ. The [upper cost bounds](bounds.csv) use just a constant and one cosine from [199](../199-imaginary/). The lower bounds use an energy estimate for **every** direction on a shrinking [cone](cone.csv). The main calculation with energy parameter 3/2 and equal weights gave a lower bound above .000468. The strongest of the tested bounds used parameter 2, weights 3/4 and 1/4, and the 16-slab integral. All planned comparisons passed.

The large gap measures the weakness of these bounds. It gives little information about the best waveform. The [calibration](PLAN.md#calibration-tests-and-rejection) used existing tables. Run `python run.py 217` to regenerate and `python -B experiments/217-variational/check.py --details` to check the exact calculations independently. The threshold also needs the analytic proof and the verified inputs listed in the plan.
