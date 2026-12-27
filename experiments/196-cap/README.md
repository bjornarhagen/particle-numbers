# 196 · A sharp threshold for extra zeros

**The critical maximum change in launch velocity is between .40617461064 and .40617461218.** This number belongs to one particular continuum wave. Below any fixed smaller cap, sufficiently small RMS changes preserve one simple zero. At the exact cap and above, smooth purely imaginary velocity changes with arbitrarily small RMS can create any odd number of simple zeros. All the examples retain a permanent winding of −1.

These statements concern a maximum cap **on the perturbation**. They describe what is possible as its root mean square (RMS) tends to zero. They give no uniform tolerance for RMS right up to the threshold. Some zeros may occur simultaneously. The count refers to points in space and time.

## Where the number comes from

The [156 launch](../156-persist/) starts at the constant field 1 on a ring of length 8π, with velocity i[2 sin(x/4)+sin(x/2)] and damping 1/2. Its only zero is on the symmetry axis at t₀ near 4.8707084491 by [183](../183-slips/). The field at the crossing changes in perpendicular directions with time and position. The magnitude of the time derivative is about .377314 and the spatial slope s is about .120194. The spatial derivative is easier to reverse.

A small RMS change makes the field uniformly close for the entire period in which a zero can form. The derivatives are more sensitive. At the crossing the wave carries in velocity values from two starting positions, attenuated by d=exp(−t₀/4)≈.295917. Half the sum contributes to the time derivative and half the difference to the spatial derivative. If the launch change has magnitude at most A everywhere, the two contributions together have matrix norm at most dA, apart from terms vanishing with RMS.

This gives the exact threshold **A★=s/d**. Below it the perturbed derivative matrix stays close enough to the original matrix to preserve local invertibility even after averaging between any two nearby points. Two zeros would contradict that fact. The [proof](PLAN.md#below-threshold-control-both-columns-at-once) excludes all remaining points by the earlier wave bounds. At least one crossing is necessary to change winding from 0 to −1.

## Why equality allows extra zeros

Above A★ two narrow pulses can almost cancel the spatial slope, leaving as many small sign reversals as desired. The [bounded-slope construction](PLAN.md#above-threshold-design-a-bounded-slope) uses a slowly varying cutoff to keep the maximum velocity change under control. Narrowing the pulses then makes the RMS as small as desired. For 2N+1 simple zeros the orientations give N gains and N+1 losses.

At equality we first add a wider perturbation that leaves the launch velocity unchanged on two small intervals around the incoming starting positions. It still produces just one simple event, by symmetry on the same axis. Its first-order effect on the ratio of spatial slope to attenuation depends on the integral

    I = ∫₀ᵗ⁰ [17/16 − (Re u)² − 3(Im u)²](r,t₀−r) dr.

The exact sign check gives **I < −6.477**. Choose the sign of the wider perturbation to lower the threshold. Then place much narrower pulses entirely inside the two untouched intervals. The maximum changes do not add because the velocity perturbations have disjoint supports. This is an [existence proof](PLAN.md#at-equality-change-the-background-first) using the true event coordinates and sufficiently small widths. It does not specify a practical resolution or permit arbitrary positioning errors.

## Checking the integral

On the first 77 complete steps of the [156 reference](../156-persist/steps.csv), enclose both field components on short pieces of the incoming path. Subtract lower bounds for their squares. Charge the positive term for the whole event time and discard any further negative contribution. Each number below is an upper bound rounded up.

| Pieces per step | Through step 16 | Through step 32 | Through step 77 | Step 77 with factor 3 replaced by 1 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.154 | −3.520 | −4.803 | 1.316 |
| 8 | .538 | −4.823 | −6.477 | .620 |

Even one piece per step sufficed. Dropping the additional weight on the imaginary component lost the sign test. The [enclosure of A★](constants.csv) also depends on precision. The coarser bounds on s and d would give only about .4040 to .4102.

Run `python run.py 196` and `python -B experiments/196-cap/check.py --details`. The independent check reconstructs all 693 [ray enclosures](ray.csv) and 20 [comparisons](controls.csv). It requires the full 156 and 183 replays for the underlying wave bounds. The arbitrary counts and threshold conclusion rely on the analytical argument, including the local reduction in [192](../192-ripples/).
