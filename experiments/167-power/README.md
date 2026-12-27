# 167 · Identical initial power, different permanent turns

**Changing only relative phase gives zero permanent turns in one case and −1 in the other.** This holds for the continuum damped wave on length 8π. The energy and frequency powers at launch agree exactly. The two tests together rule out any general rule for the final magnitude based on those powers alone.

Start the field at 1 with velocity i v. Write θ=x/4. The two initial velocities below use the same two frequencies.

| v | Winding | Protected from time | Upper energy bound then |
| --- | ---: | ---: | ---: |
| 2 sin θ + cos(2θ) | 0 | 10 | .721940 |
| 2 sin θ + sin(2θ) | −1 | 13 | .896670 |

The first row is new. The second is the established [156 result](../156-persist/). The protection times are sufficient checkpoints. We do not infer how many earlier turns may have appeared and disappeared in either case.

## Why we know the first answer is zero

The first velocity is invariant under θ↦π−θ. Reflection preserves the wave equation and reverses winding. At every time the field avoids zero it must therefore have zero winding. We still need a guarantee that zeros eventually stop.

Translating the profile gives 2 cos θ − cos(2θ), even in space. This allows the [reference calculation](PLAN.md#one-new-continuum-calculation) to work directly with the real and imaginary parts of an even Fourier polynomial. We bound the error of that polynomial in the full continuum equation. At time 10 the resulting upper bound on actual energy is below .939, the level that excludes later zeros on this length.

The [first reference](attempts.csv) ran out of error allowance at step 61. The second used spatial frequencies through 128, degree 16 in time and 16 steps per time unit. Its [energy bounds](targets.csv) were about 1.571 and 1.071 at times 8 and 9. Neither sufficed. It passed at 10.

Both results hold for smooth initial velocity perturbations of root mean square at most 2⁻³², with initial position fixed. The first two larger tested tolerances in this study, 2⁻¹⁶ and 2⁻²⁴, failed the error test. A failed tolerance does not prove a change of winding.

## A sign change is unnecessary

Vary the phase in v = 2 sin θ + cos(2θ−s) from s=0 to s=π/2. Every member has the same initial energy 10π. Every two-point velocity correlation is identical. The mean cube of the spatial derivative of v is 3 sin(s)/32. For s=2⁻⁸⁰ it is positive, as it is for s=π/2. Yet this tiny phase change stays inside the first tolerance, so the permanent turns are still different. Measuring the sign of the cubic quantity misses that distinction.

At **every fixed time from 13 on**, some intermediate phase must produce a zero. Otherwise the two final winding numbers would be connected through curves avoiding the origin, which is impossible. The phase can depend on the time.

## No common settling time

Take s★ to be the first phase outside the open set giving both energy below .939 and winding zero at some finite time. At s★ energy never drops below .939. If it did, all sufficiently nearby phases would have the same protected winding. Those to its immediate left already settle to zero winding. That would put s★ inside the open set. The argument proves existence without requiring a single transition across the whole interval.

All phases s★−2⁻⁸⁰·10⁻ⁿ for n≥1 settle to a unit constant. However, their energy stays above .85 at least through **time 18+.88n**. This follows from the [finite-time continuity estimate](PLAN.md#a-boundary-between-eventual-outcomes). The error bound shrinks with n because exp(2.6·.88)<10. Changing .88 to .89 reverses that inequality. In the [clock checks](clocks.csv) the weaker comparison first failed at the sampled n=256. That failure sets no upper bound on the delay.

The [phase convergence proof](PLAN.md#why-every-launch-in-d-converges-to-one-constant) uses zero total charge and damping to bound the total late drift of the mean angle. Different launches can settle to different angles. Shifting each trajectory to its first energy .85 and taking a subsequence also gives an orbit defined for all real times. Its energy tends to at least .939 in the past and to zero in the future. This argument does not identify a particular stationary field in the past.

## Verification

Run `python run.py 167` from the project root. Use `python -B experiments/167-power/check.py --details` for the saved [step bounds](steps.csv) and clocks. Add `--replay` for independent reconstruction, using conjugation and reversal of Fourier modes to form the cubic. The second endpoint separately requires the [156 replay](../156-persist/).
