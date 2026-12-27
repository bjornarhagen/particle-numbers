# 34 · Can the same energy keep one 3D cloud together and disperse another?

**Yes, for these launches.** One pattern kept more than 99.8% of the starting charge inside radius 30 at every sample. At the same added energy the other left only 1.3–8.7% there at time 6,000. The brightest point anywhere in the box ended below 0.15% of its starting power in every spreading run.

[28](../28-shaping/) compared only the first excursion in a closed box. [32](../32-after/) followed the motion for much longer with a distant absorber under spherical symmetry. Here we let the cloud change shape freely on a 3D grid and damp the fields near the outside of the box.

## Change only the phase pattern at launch

Take the compact profile [matched to each grid](../23-cube/) at 0.25 above its own charge minimum. Rotate the local phase of v by k times one of the patterns below. Keep the profile, rotation rate and initial power at each point fixed. All nonzero pushes on the same grid have the same total charge and added energy. This uses the launch energy of [24](../24-release/) before damping. The charge at an individual site uses adjacent time layers and can vary slightly at launch.

* Standard uses r²/(100 + r²). Quadratic uses r² times a constant giving the same leading gradient cost.
* Uneven adds 0.4 times the normalized angular pattern of 24. Adjust k for every pattern using the **finite** phase energy of 28. The target is the cost of a standard push at 0.85 times its predicted threshold. On the main grid this adds 0.000858 to about 65.27.
* Reverse each launch. Negative k initially moves charge outward. Positive k sends it inward. A further control on each grid has no imposed flow.

The entries below give **charge inside radius 30 at time 6,000 as a percentage of the starting total**. We used every interior point for the evolution, with real u and complex v. The unused imaginary part of u stays zero in these equations. No reflection or spherical symmetry is imposed.

| Spacing | Half-width | Pattern | Outward start | Inward start |
| ---: | ---: | --- | ---: | ---: |
| 1 | 64 | Standard | 99.93% | 99.86% |
| 1 | 64 | Quadratic | 8.69% | 6.82% |
| 1 | 64 | Uneven standard | 99.94% | 99.91% |
| 1 | 64 | Uneven quadratic | 8.17% | 6.53% |
| 1 | 80 | Uneven standard | 99.94% | 99.92% |
| 1 | 80 | Uneven quadratic | 2.76% | 1.25% |
| 0.75 | 63 | Uneven standard | 99.95% | 99.88% |
| 0.75 | 63 | Uneven quadratic | 8.50% | 6.79% |

## Could damping explain the difference?

We revisited the saved histories after seeing the results. Pair each quadratic launch with the standard launch on the same grid with the same direction and angular pattern. Initially the charge inside radius 12 differed by less than 0.0026% of the total. At the first sample where the quadratic case held less than half the starting charge inside 12, its partner still held 89.15–89.99%. This happened at times 780–1,200. Net charge removed by damping was below 0.013% in all eight quadratic runs up to that sample. Direct removal of charge is much too small to account for the early difference. This comparison cannot rule out waves reflected from the damping region. The difference also depends on the amount of added energy. At size 1.05 both patterns led to expansion in [28](../28-shaping/) and [32](../32-after/).

## What left the box?

The first drop below 10% inside radius 30 occurred between times 1,530 and 2,010. Each spreading run later crossed back above 10%. The remaining charge at this radius depends on the outer edge and the measurement time. During the last 1,500 units the peak power |v|² anywhere in the cube stayed below 0.7% of its launch value. The center of the |v|⁴ distribution moved less than 0.003 throughout. There is no sign of a bright cloud simply moving outside the measuring sphere.

At the largest later rebound inside 30, the sphere contained 29.64–38.89% of the starting charge. That was 78.17–84.52% of what remained in the box. Yet the peak power anywhere was below 1.6% of the initial peak at each rebound. A substantial amount of charge came back in a diffuse state. A single radius crossing is weak evidence for permanent dispersal.

We used time step 0.4 times the spacing. Let s = max(|x|,|y|,|z|). The damping coefficient increases quadratically from zero at s = 48 to 0.8 at the wall, starting at 64 for the wider box. The wall itself stays at the vacuum. Use centered differences for velocity and account for the charge removed by damping at every step. For each site the loss increment equals the coefficient times half a time step times the sum of the two adjacent charge densities, integrated over that site's volume.

By the end the absorber had removed 72–83% of the starting charge in the quadratic runs. The balance of total charge in the box plus accumulated loss agreed with the target within 4 × 10⁻¹⁰. The no-flow control also leaks a little. On the main grid it lost about 0.0016 of 65.04 units. Moving the damping region farther away reduced this to about 0.000009. This is a finite-box comparison with a specific weak asymmetry. A long-lived core could still change or disperse after our observation.

Run `python run.py 34` for [the launches](trials.csv), [histories at intervals of 30](history.csv) and two projected power sequences in the build folder. Set `OPEN_GRID` to `main`, `wide` or `fine` for one grid. `python verify.py` checks the comparison, the charge balance and the peak power.
