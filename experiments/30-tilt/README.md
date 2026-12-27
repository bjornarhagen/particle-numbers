# 30 · Does a wall survive when the field can turn?

**A zero of the real component can arrive almost exactly on schedule while the field stays far from zero everywhere.** At speed 0.1988 the [real pair in 29](../29-windows/) meets twice. An outgoing zero reaches X = 6 at time 79.9245. Give both walls the same growing sideways disturbance with seed ε = 10⁻³³. The same detector still sees two meetings and an arrival at 79.9348. At that instant the field magnitude at the detector is **0.837**. The minimum across the whole interpolated line is **0.818**. The undisturbed vacuum has magnitude 1.

| Spacing | Time step | Arrival for real pair | Arrival with tilt | Magnitude at X = 6 | Minimum anywhere |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.125 | 0.025 | 79.92448 | 79.93480 | 0.83715 | 0.81761 |
| 0.125 | 0.0125 | 79.92349 | 79.93374 | 0.83654 | 0.81708 |
| 0.0625 | 0.0125 | 79.92348 | 79.93374 | 0.83653 | 0.81763 |

These seeds already lift the zeros at launch by a tiny amount. The two components occupy separate floating-point numbers. A component of size 10⁻³³ is representable beside one of size 1. Its initial squared effect on the large component is below rounding precision. An exactly zero transverse component with zero velocity stays zero. These runs establish sensitivity to particular disturbances. They give no estimate of a physical noise level.

## Why π and e both enter

Use the first field u = U + iV of [04](../04-core/) in one space dimension. V is the sideways component of **u**. The second field of 04 is absent. Turn off damping and put X = x/√2 and T = t/√2. A stationary real wall H = tanh X connects −1 to +1.

```text
u_TT = u_XX + 2(1 − |u|²)u
U = H + a        a_TT = a_XX + (2 − 6H²)a      to first order
V = b            b_TT = b_XX + (2 − 2H²)b      to first order
```

Write C = sech X = 1/cosh X. Using H′ = C² and C′ = −HC, the spatial operators on the right send HC to −3HC and C to +C, respectively. The wall can **oscillate** in shape as HC cos(√3 T) or **turn** away from the real axis as C exp(T). In one shape period the growing disturbance multiplies by **exp(2π/√3) ≈ 37.62** in the linear approximation.

The growth rate 1 is the largest possible for a localized linear mode of the resting wall. Write Dₙ = d/dX + nH. Integration by parts gives Dₙ† = −d/dX + nH. The real operator is −D₂†D₂ and the transverse one is 1 − D₁†D₁. The squared norms of Dₙ acting on disturbances are nonnegative, and D₁C = 0. A uniform rotation of the entire wall and its end values gives b proportional to H, a stationary direction.

| Resting wall test | Prediction | Spacing 0.125, step 0.025 | Spacing 0.0625, step 0.0125 |
| --- | ---: | ---: | ---: |
| Shape period | 3.62759873 | 3.62760034 | 3.62759879 |
| Transverse growth rate | 1 | 0.999999900 | 0.999999997 |
| Delay to V(0) = 0.1 after shrinking seed by 10⁴ | ln(10⁴) ≈ 9.210340 | 9.210336 | 9.210340 |

[modes.csv](modes.csv) gives the maximum spatial residuals of both mode equations and independent measurements from the nonlinear evolution on |X| ≤ 64. Release H ± 10⁻⁵ HC from rest. Project the difference onto HC and time ten cycles between downward zero crossings. In separate runs set V = V_T = ε C with ε = 10⁻¹² and 10⁻⁸. Measure the logarithmic growth of the smaller seed at X = 0 from T = 2 to 8 and compare the two threshold times.

## How small is small enough during a collision?

Choose a tolerance on the largest sampled |V| from launch through the **real reference** arrival at X = 6. With speed 0.1988, the same pairs of seeds straddle each tolerance on both grids below. Each entry in the last two columns gives the measured maximum for the smaller and larger seeds. We chose these brackets after estimating the amplification along the real trajectory.

| Bends and initial velocity | Tolerance | Tested ε below and above | Spacing 0.125, step 0.025 | Spacing 0.0625, step 0.0125 |
| --- | ---: | --- | --- | --- |
| Same, growing | 0.10 | 9.75 × 10⁻³⁵ and 10⁻³⁴ | 0.09915 and 0.10169 | 0.09905 and 0.10158 |
| Same, growing | 0.01 | 9.75 × 10⁻³⁶ and 10⁻³⁵ | 0.00994 and 0.01019 | 0.00993 and 0.01018 |
| Opposite, growing | 0.10 | 2 × 10⁻³² and 2.4 × 10⁻³² | 0.08825 and 0.10583 | 0.08820 and 0.10577 |
| Same, V_T = 0 | 0.10 | 1.9 × 10⁻³⁴ and 2.1 × 10⁻³⁴ | 0.09627 and 0.10636 | 0.09617 and 0.10625 |

These brackets depend on the observation time, disturbance and tolerance. For example, reversing the bend on one wall changes the magnitude at the outgoing X = 6 crossing for ε = 10⁻³³ from 0.837 to 0.00437 on the first grid. Starting both bends with zero transverse velocity gives 0.478 there. A trigger on U alone misses this distinction.

### Predicting the delay

Follow the exactly real collision R and carry along a small test displacement η. Give η the same initial transverse data as V with ε set to 1. Its linear equation η_TT = η_XX + 2(1 − R²)η includes both encounters. It has no effect on R. Multiplying its peak by ε predicts when V will become noticeable. The real component U responds only to second order initially because reversing V leaves U unchanged.

Here are times for speed 0.1988, same bends, growing launch and spacing 0.125 with step 0.025. The first three time columns use the threshold max |V| = 0.1. The last uses max |U − R| = 0.1.

| ε | Isolated moving wall | Test displacement on R | Full pair | Real component changes |
| ---: | ---: | ---: | ---: | ---: |
| 10⁻¹⁵ | 32.872 | 32.720 | 32.722 | 34.792 |
| 10⁻²⁰ | 44.620 | 45.656 | 45.658 | 47.733 |
| 10⁻³³ | 75.163 | 77.570 | 77.572 | 79.857 |
| 10⁻³⁴ | 77.513 | 79.905 | 79.907 | 82.186 |

The real pair meets at T ≈ 34.710 and 47.370. At ε = 10⁻¹⁵ the magnitude at the first middle crossing is already 0.820. At ε = 10⁻²⁰ it is about 10⁻⁵ there and 0.699 at the second crossing. Neither run completes the outgoing sequence by T = 100.

Across all 63 perturbed runs, the test displacement predicted the first 0.1 crossing within 0.0052 time units and the first 0.01 crossing within 0.000028. This compares linear and nonlinear solutions **on the same grid**. Changing grids shifted the latter times by up to 0.00192 among matched trials. The isolated-wall estimate can miss by more than 9 time units. The linear test predicts early growth only.

## Launch and measurements

For speed s, let γ = 1/√(1 − s²). At T = 0 use the real start of 29. To specify the velocity as well, differentiate these expressions in T before setting T = 0.

```text
ξL = γ(X + 8 − sT)                    ξR = γ(X − 8 + sT)
U = tanh ξL − tanh ξR − 1
L = exp(T/γ − s ξL) sech ξL           R₁ = exp(T/γ + s ξR) sech ξR
V = ε (parity · L + R₁)
```

For an isolated wall these growing modes follow by changing to the moving wall's coordinates in the linear equation. Their individual peaks occur at tanh ξ = ±s, with magnitude ε exp(T/γ + s atanh s)/γ. Solving for 0.1 gives the isolated estimate. The pair uses this superposition only at launch. The zero-velocity control (`rest`) uses V = ε (sech ξL + sech ξR) and V_T = 0.

Same bends have parity +1. The initial field path from left to right stays in the upper half-plane and winds zero times about the origin. Opposite bends have parity −1. For X > 0, R₁/L = exp(2sγX) cosh ξL / cosh ξR > 1 at launch. Thus V is negative on the left and positive on the right. With U positive in the middle and both ends at −1, the path winds once. Odd symmetry keeps V(0) = 0, so every real middle crossing in this case is also a full zero. These statements concern the initial winding and symmetry. The runs do not isolate a causal effect of winding on amplification.

* [collisions.csv](collisions.csv) contains 75 records including 12 real controls. Repeated controls carry different test displacements or grids. Follow the real detector of 29. Count downward crossings of U(0) through zero, rearming above 0.5. After recovery require upward zero crossings at X = 4, 5 and 6 in order, resetting on each new middle hit. Stop counting at the first completed sequence. Columns `abs1` through `abs3` give |V| at the first three hits and `abs4` through `abs6` at the outgoing crossings. A blank means absent or inapplicable. These are finite-time observations. They cannot establish permanent escape or capture.
* At each completed sequence interpolate in time to the X = 6 crossing. Minimize |u| along every straight segment joining neighboring spatial samples. The winning segment and its closest point give `left6`, the two complex endpoints, `where6` and `min6`. This measures the interpolant at that instant. It gives no bound between time steps or on unresolved spatial structure.
* [history.csv](history.csv) saves each detector and both steps around crossings, with regular samples every 0.5 or 5 time units. The maxima of |V|, |η| and |U − R| are `peak`, `tangent` and `difference`. The summary columns `peak_until` and `gain_until` use maxima through the real reference arrival or the run limit if absent. Times use linear interpolation. We run to T = 100 at speed 0.1988 and T = 120 at the five other speeds. Only 0.1988 has grid checks here.

We use the sixth-order spatial difference and fourth-order time step of 29, reflecting at X = 0 and fixing the outer vacuum at X = 160. The maximum relative drift of the discrete energy sampled every unit of T was below 7 × 10⁻⁶. Run `python run.py 30` to regenerate the tables.

The local [checks](check.py) reconstruct the events and repeat the opening example on both main grids. They evolve both sides of the center in complex arithmetic out to |X| = 224 with the same discretization. The tilted arrival time, detector magnitude and minimum magnitude each agreed with the smaller box within 10⁻⁷.

For background on real scalar collisions see [Campbell, Schonfeld and Wingate](https://www.sciencedirect.com/science/article/pii/0167278983902890) and [Goodman and Haberman](https://epubs.siam.org/doi/10.1137/050632981). The transverse tests here use the two components of u.
