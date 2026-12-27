# 93 · A turn can disappear from a shadow

**One ring gave three answers at the same instant.** At time 448, the original view wound around zero five times. Looking from two tilted directions gave four and three turns. Later the counts were four, zero and zero. The full three-component arrow stayed close to unit length everywhere.

This happened on three grids. By the end all three views gave two turns. The disagreement between views was temporary. The loss of three turns from the starting count persisted through the measurement.

## One trajectory, three views

Start with five turns in the xy plane. Give the arrows near the middle of the ring a small velocity perpendicular to it. The third component Z lets an arrow point straight at the viewer. At that instant its projection can vanish even while the arrow itself is long.

These are readings from run 152, with mesh spacing 0.5. Each entry gives the winding and the shortest projected radius around the ring. The two other grids gave the same integers at the listed times.

| Time | xy | +60° | −60° |
| ---: | ---: | ---: | ---: |
| 0 | 5 · 0.999 | 5 · 0.500 | 5 · 0.500 |
| 448 | 5 · 0.627 | 4 · 0.140 | 3 · 0.200 |
| 704 | 4 · 0.428 | 0 · 0.338 | 0 · 0.257 |
| 4,096 | 2 · 1.000 | 2 · 0.500 | 2 · 0.500 |

The original projection first lost a turn between 503.0 and 503.2. Divide that space–time cell into triangles either way. Both interpolations locate the zero at about 503.158 with **Z = +0.99967**. Their positions differ by about 0.0018 in space. Two more turns disappeared in the step ending at 783.4. Each tilted projection lost five turns and regained two. The count depends on which direction we look along.

## What changed from the original ring

We extended the [two-component wave](../72-slips/) to a vector F = (X,Y,Z). All three components share the same force. A penalty μ resists displacement in Z.

    F_tt + F_t/32 = F_xx + (1 − |F|²)F − μ Z e_z

If Z and its initial velocity vanish, this reduces exactly to the earlier model. In this test we **supply** the initial integer n. Every run starts with the same physical wavelength 160 and wavenumber k = π/80. A ring of n turns has length 160n. The starting radius makes the helix stationary before the push. The tilted views use (X cos θ − Z sin θ, Y). We project one solution without changing its motion.

Related geometry occurs in [Kim, Takei and Tserkovnyak's study of phase slips in magnetic wires](https://arxiv.org/abs/1509.00904). They model thermal fluctuations in spin dynamics. Our wave is deterministic and the arrow length can change.

The [plan](PLAN.md) gives the equations, thresholds and exact controls. We used a centered positive pulse (even in position) and a pulse of equal integrated squared speed with opposite signs on the two sides (odd). Our main comparison used μ = 0.5 k² and velocity scale 0.01 k.

| Initial turns | Final xy, even pulse | Final xy, odd pulse | First xy loss, even | First xy loss, odd |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 2 | 1 | 503.2 | 680.8 |
| 4 | 1 | 2 | 503.2 | 673.0 |
| 5 | 2 | 1 | 503.2 | 673.4 |
| 6 | 1 | 2 | 503.2 | 673.4 |

The event times above are step endpoints at spacing 0.5. At spacings 1, 0.5 and 0.25 the eight final counts agreed. Corresponding xy event times spanned at most 0.5 time units. Each case passed both primary tests on all three grids.

* The original projection lost turns. Its radius exceeded 0.9995 along every spatial bond at each solver time step from 3,072 to 4,096, the last quarter of the run. We detected no further slips in that interval.
* Two views disagreed at some point while both minimum radii exceeded 0.1.

**None of the eight lost every turn.** At μ = 0.25 k², complete loss with a recovered projection did occur, for example from five turns with the even pulse. At μ = 0 the even pulse gave a final winding of zero at all four counts but the projection became small. Those runs failed the recovery test. Across all 280 trajectories the three views always agreed at the final sample. We have no guarantee about subsequent evolution.

## Why a full zero is excluded

The [energy bound](PLAN.md#a-lower-bound-on-the-full-arrow) applies to the continuum equation. The starting energy is too low to shorten the full arrow to zero on a closed loop. It guarantees length above 0.12 for n = 2 through 6 and above 0.04 for n = 7. This includes piecewise linear interpolation of the initial nodal data. When μ ≥ 1 the potential also bounds the xy radius the same way. All 16 runs at μ = 1 kept their xy winding. This stronger protection applies specifically to xy.

An independent exact example has a uniform initial vertical velocity. In that case the xy circle stays centered, but its tilted projection is an ellipse that moves across the origin. The comparison inequality in the plan guarantees loss of all turns in that tilted view by time 372.754, with xy still carrying the original integer at the transition. Integrating the two amplitudes gave 276.439. This argument proves the possibility of a changing projection. The localized losses in xy above are a numerical result.

We checked the discrete field separately. In each of 27,589,017,600 space–time cells we took the component of each corner along the first corner's unit vector. The smallest of these components exceeded 0.99824. That lower bound on the full length extends throughout each cell for any convex combination of its four corners, including both triangulations and bilinear interpolation. The solver saved the weakest cell of each run. This test covers the numerical interpolation. It is not an error bound on the continuum solution.

## Why the pulse shape matters

With an exactly odd pulse, reflection acts as (X,Y,Z) → (X,−Y,−Z). Both fixed points of reflection stay on the X axis. Their signs are protected by the full length bound. Whenever the xy winding is defined and the field preserves this reflection, the angle change on one half of the projected ring determines that on the other half. The fixed signs determine whether the count is even or odd. Two such readings can differ only by a multiple of two.

All 124 odd launches on reflection-symmetric meshes kept that parity at the solver time layers. Splitting every space–time cell along one diagonal can break reflection between layers. Run 172 started with five and finished with one. Two arrows passed opposite poles in the step ending at 673.4. Two more did so at 918.6. Each pair subtracted two turns. Their signed areas on the sphere canceled.

To check this, count signed crossings at the two poles as Q₊ and Q₋. Let H be the signed spherical area swept by the normalized arrows in units of a hemisphere. The [area calculation](PLAN.md#checks-on-every-spacetime-cell) includes an endpoint term ΔC.

    change in winding = Q₊ + Q₋
    H + ΔC            = Q₊ − Q₋

**Correction to the last statement of the [plan](PLAN.md).** Write ΔW for the change in winding. Then H = ΔW exactly when ΔC = −2Q₋, and H = −ΔW exactly when ΔC = 2Q₊. A negligible endpoint correction and net crossings at just one pole suffice for approximate agreement in magnitude. They are not necessary. A nonzero correction can cancel the contribution from the other pole.

In the five-turn even run the final H was −3. Reversing the velocity gave +3 while leaving the same final winding. In the odd run H stayed within 10⁻⁶ of zero at the saved times. During motion the endpoint correction can matter a great deal. At 704 in run 152, H was −4.278 while xy had lost just one turn. The correction was +3.278. Across all views and saved times the largest residual in the second identity was below 2.4 × 10⁻¹³. All 16 velocity reversals preserved the xy history at the saved times and exchanged the tilted views.

## Which modes can grow?

For a small vertical displacement with wavenumber q the continuum growth condition is k² > μ + q². The even pulse excites q = 0. Exact odd symmetry excludes that mode, so the longest allowed wave has q = k/n. The odd instability thus starts below μ/k² = 1 − 1/n². This gives a size threshold without reference to primality.

* At μ = 0.90 k² the odd mode reached the target from four turns onward among n = 3 through 6.
* At μ = 0.95 k² it did so for 5, 6 and 7, and stayed below the target for 2, 3 and 4.
* At μ = k² and 1.1 k² neither pure pulse changed the winding in the main tests. Here μ = k² is distinct from the much stronger control μ = 1.

The prediction used the actual discrete wavelengths and time step. For the two main grids, pure pulses of strength 0.01 and n = 3 through 6, it got all 128 crossing decisions right. Among 74 crossings of the mode threshold 0.01, the worst timing error was below 0.076%. This is a prediction of early growth. The integer remaining after a large excursion is more sensitive. For instance, reducing the even pulse by a factor of ten at n = 6 and μ = 0.5 k² changed the final winding from one to three.

## Late outcomes can depend on tiny symmetry errors

The final xy winding and recovery decision agreed for all 120 matched runs at spacings 1 and 0.5. The extra 0.25 meshes and shorter steps also agreed on the final integer at the tested settings. Timing differences grew near the threshold. For the odd five-turn case at μ = 0.95 k² the first loss came at 14,994.0, 14,863.8 and 14,831.7 on the three grids, respectively.

Translating the mesh relative to the odd pulse removes exact reflection. At spacing 0.5 change the offset from half a cell to one eighth. The initial mean vertical velocity is then about −5.1 × 10⁻¹⁵ to −2.5 × 10⁻¹⁵ across these four rings. It is small but the uniform mode can grow. At μ = 0.95 k² the late results changed.

| n | Symmetric odd pulse | Shifted mesh | Odd with 1% even added |
| ---: | ---: | ---: | ---: |
| 3 | 3 | 1 | 2 |
| 4 | 4 | 3 | 3 |
| 5 | 3 | 4 | 4 |
| 6 | 4 | 4 | 5 |

These are final xy windings at time 32,768. In the shifted three- and four-turn runs the nominal odd mode was predicted to stay small. It crossed the target late, with the mean vertical component already larger than 0.86 in magnitude. These were the two failed forecasts among 264 runs with a pure pulse. For mixed pulses we made no single-mode forecast. The shifted runs show why late signs and parity require care even where early mode predictions work. This is one shift at one resolution. We have not established a continuum outcome for general asymmetric perturbations.

## Recheck

Run `python run.py 93` from the project root to regenerate the data, or `python experiments/93-shadows/check.py --details` to check the saved measurements and print per-run results.

* [trials.csv](trials.csv) contains one row per launch. Multiply ticks by `dt` for model time. Numeric `scale` multiplies k². The value `hard` sets μ = 1. The maximum discrete energy ledger residual was below 4.7 × 10⁻¹⁴ and the maximum absolute xy charge below 6.4 × 10⁻¹³.
* [history.csv](history.csv) records views `0,p,m` in the order xy, +60°, −60°. The solver checked each step. The table keeps regular samples and selected events.
* [events.csv](events.csv) stores the full corners of every detected crossing patch. There were 546 xy patches, all with signed change −1 in these launches. Tilted views also had positive changes. No views were flagged unresolved. Both diagonals agreed on the net change on every step.
* [profiles.csv](profiles.csv) contains selected whole rings. Rows with stride 16 are for sparse replay. Stride 1 retains every node, including nine frames around the first xy loss in each five-turn example. The [independent checks](check.py) reconstruct the crossings and verify the wave update directly on those short intervals.
