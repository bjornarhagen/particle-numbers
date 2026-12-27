# 29 · Do faster walls separate more easily?

**Changing speed by a small amount can add a collision or prevent separation during the entire observation.** On the main grid we saw separation after three meetings at speed 0.1884, two at 0.1988 and one at 0.265. At 0.213 and 0.240 we saw no separation by time 240. Zooming in near a band of three meetings revealed thinner bands with more meetings.

This reproduces the known resonance windows of the φ⁴ equation. See [Campbell, Schonfeld and Wingate](https://www.sciencedirect.com/science/article/pii/0167278983902890) and [Goodman and Haberman](https://roygoodman.net/publication/gh-siads-05/gh-siads-05.pdf). The interesting questions for this project are how finely our measurements can resolve the windows and what happens when we release the constraint on the field direction.

## Which part of the model?

In [04](../04-core/) set the second field and damping to zero. Keep the first field real and let it vary along one axis. This is an invariant choice of initial data. Set X = x/√2 and T = t/√2. A wall H(X) = tanh X joins the two vacua −1 and +1. Launch opposite walls from X = ±8 at speeds ±v using

```text
u_TT = u_XX + 2u(1 − u²)
γ = 1/√(1 − v²)
u(X,0) = H(γ(X + 8)) − H(γ(X − 8)) − 1
u_T(X,0) = −vγ [H′(γ(X + 8)) + H′(γ(X − 8))].
```

Use reflection at zero, a fixed vacuum at the outer edge, a sixth-order centered second derivative and a symmetric fourth-order time step. Each step composes three drift-kick-drift steps with relative lengths a, 1 − 2a and a, where a = 1/(2 − 2^(1/3)). The main grid has spacing 1/8 and time step 1/40. The fine grid halves both. The largest sampled relative energy errors were 8.1 × 10⁻⁶ and 5.0 × 10⁻⁷ respectively. The launch energy agreed with 8γ/3 for two distant walls to within 6 × 10⁻⁸ in relative terms.

Count a meeting each time the field at zero crosses from positive to negative, requiring recovery above 0.5 before counting again. After a meeting and recovery, watch for the field to cross from negative to positive at X = 4, 5 and 6 in that order. A new meeting resets the three detectors. Stop on the final crossing or at the observation limit. A pair may come back after passing 6. A pair still inside at the limit may separate later.

## Two clocks in the collision

The field can store a disturbance in the shape of each wall. [30](../30-tilt/) derives a small-oscillation period of 2π/√3 ≈ 3.628 on a resting wall. A second meeting at the right phase can return energy to the motion. Here are the broadest two-meeting windows on the main grid, using the sampled speed nearest each interval's midpoint.

| First and last sampled speed | Representative speed | Time between meetings |
| --- | ---: | ---: |
| 0.192615–0.203375 | 0.198000 | 12.586 |
| 0.224050–0.228825 | 0.226450 | 16.384 |
| 0.237150–0.239625 | 0.238400 | 20.175 |
| 0.243975–0.245450 | 0.244725 | 23.942 |

Regressing the time between meetings against the consecutive window index gave 3.731 per window on the main grid and 3.721 on the fine grid. Use all two-meeting windows with at least five sampled speeds, 12 and 13 respectively, breaking midpoint ties upward. The interval increment is close to one more oscillation but differs by about 3%. We have no exact equality. The moving walls interact, deform and radiate.

## How much detail can we trust?

* Test speeds from 0.18 to 0.27 at spacing 0.000025. Refine by factors of ten and fifty on [0.1875, 0.1935] and [0.1878, 0.1888]. The first observed one-meeting separations were at 0.260600 and 0.260625. The broad windows are clear on both grids. However, 543 of 7,361 common speeds changed classification. These counts include the extra sampling near complicated boundaries.
* Moving the outer wall from 160 to 224 left all 91 tested classifications unchanged. At speed 1 a reflection from the initial wall region cannot get back to a detector by T = 240. With width 256 and T = 420, another 11 of 901 shared speeds reached the last detector. Other runs vary the spatial and time steps independently.
* [33](../33-zoom/) resolves finer bands after accounting for a shift in speed with resolution. Finite scans cannot prove an infinite fractal. [30](../30-tilt/) shows how a tiny imaginary component can change the meaning of a zero crossing.

Run `python run.py 29` to generate [18,417 collision summaries](scan.csv), [two-meeting windows](peaks.csv), [central traces](events.csv) and six sampled fields in the build folder. In `peaks.csv`, `middle` is the middle **sample** in sorted order, taking the upper one for an even count. The first window crosses a change in spacing, so its middle sample differs from the speed midpoint used above. The `outgoing` column is the average speed between X = 4 and 6. The scan stores the first five meeting times. Unused times are zero. `python verify.py` rebuilds the windows, fits and classifications.
