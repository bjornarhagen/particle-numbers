# 27 · Can a wave make 137 copies of itself?

**Yes, if we choose the time.** A narrow pulse on a ring gave 137 copies with equal weights at 1/137 of a cycle. At 1/135 it gave 135, even though 135 is composite. The count depends on the reduced denominator and whether it is even. The pulse does not select 137 on its own.

The same equation gave rough graphs when we started from a sharp step. With π and e as clock readings, the measured roughness fell within the range seen at 32 randomly chosen times. Smoothing the starting edges made the fine detail disappear.

## What we put on the ring

This is a comparison model. We supply the ring and let the waves travel along it. We can connect it to the small waves of [04](../04-core/) by linearizing v about the vacuum u = 1, v = 0 without damping. On a ring of radius R, mode n has angular frequency √(1 + n²/R²). Take the branch rotating as exp(−iωt), remove the common factor exp(−it) and write x for position in turns. Put τ = t/(4πR²). One mode then contributes

```text
aₙ exp(2πi n x) exp(−2πi τ νₙ)
νₙ = 2n² / (1 + √(1 + n²/R²)).
```

At fixed n, increasing R gives νₙ → n². With that replacement we have the free periodic Schrödinger equation in scaled units. After one cycle every mode returns because n² is an integer. We use this limiting equation unless a radius is given. Neither the nonlinear interaction nor a moving core is present.

## How many copies?

The Gaussian pulse uses coefficients proportional to exp(−n²/(2m²)) for |n| < 8m, scaled to mean power 1 for the linear calculation. The comparison with 04 assumes small physical amplitude. A larger m makes a narrower pulse. At m = 256, on a grid of 65,536 samples, we counted connected intervals where power |ψ|² exceeded half its maximum.

| Cycle fraction | 1/135 | 1/136 | 1/137 | 1/138 | 1/139 | 2/137 | 2/274 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Bright intervals | 135 | 68 | 137 | 69 | 139 | 137 | 137 |

This is a fractional revival, also known as the [Talbot effect](https://arxiv.org/abs/1303.3604). At a reduced fraction p/q the phase factor hₙ = exp(−2πi p n²/q) repeats every q modes. Expand that short sequence in its q Fourier components. Each component shifts the original waveform, giving

```text
ψ(x,p/q) = Σⱼ cⱼ ψ(x − j/q,0)
cⱼ = (1/q) Σₙ hₙ exp(2πi n j/q),       j,n = 0,…,q−1.
```

In |cⱼ|², group pairs of modes by their difference d modulo q. Summing over the first mode cancels a group unless 2pd is a multiple of q. At odd q only d = 0 survives and each weight has magnitude 1/√q. At even q a second term from d = q/2 gives |cⱼ|² = [1 + (−1)^(j + q/2)]/q. Only half the translates remain.

The copies add as **complex waves**. If they overlap they can interfere. For a broader pulse with m = 32 at 1/137, the translated sum still reproduced the field, but the bright-interval counts were 30, 46 and 64 at 25%, 50% and 75% of peak power. For all the exact fractions tested with m ≥ 128 those three thresholds gave the predicted count.

## Can we tell α from 1/137?

The [2022 CODATA adjustment, page 44](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=44) gives the fine-structure constant α = 0.0072973525643(11). We inserted its central value as a fraction of one cycle. That reading comes about 0.00000191751 cycles before 1/137. The equation has no electromagnetic coupling.

We measured how strongly the power repeats 137 times per turn. The contrast is the magnitude of its 137th Fourier coefficient divided by mean power. The second column below divides that contrast at α by its value at 1/137. The third measures the squared magnitude of the spatially averaged complex overlap with the exact revival.

| Pulse bandwidth m | Contrast retained | Squared overlap |
| ---: | ---: | ---: |
| 128 | 95.63% | 98.11% |
| 256 | 83.65% | 78.48% |
| 512 | 48.96% | 30.19% |
| 1,024 | 5.75% | 7.89% |
| 2,048 | 0.0011% | 1.98% |

The distinction depends strongly on bandwidth. At m = 512 the half-peak count at α was still 137 even after half the contrast had gone. Doubling the number of samples changed both contrast and overlap by less than 10⁻¹². The half-peak count could change when the field had many small ripples.

An equal time shift **after** 1/137 gave the same contrast and overlap within 10⁻¹⁰. The reason follows from the phase change −2πδn² over a shift δ. The power harmonic at q pairs modes n and n − q. Their phase difference changes linearly with n, while the overlap sums the individual quadratic phases with weights |aₙ|². Replacing the broad Gaussian sums by integrals gives

```text
contrast retained ≈ exp[−(2πm q δ)²]
squared overlap   ≈ 1/√[1 + (2πm² δ)²].
```

These estimates agreed within 10⁻¹⁰ in absolute value for the tested offsets about 1/135, 1/137 and 1/139. The factors of 2π convert turns to radians. The Gaussian pulse shape gives the exponential contrast law. In particular the contrast falls to 1/e of its original value at a shift of about 1/(2πm q).

**Does it survive the original dispersion law?** At 1/137 with m = 256 we kept νₙ exact and compared the field to the limiting revival. The squared overlap rose from 0.038 at R = 256 to 0.464 at R = 4,096 and 0.99922 at R = 65,536. Even small frequency errors can build up over a full cycle. The limiting phase error at fixed τ is of order n⁴/R², so increasing the number of active modes can also spoil a revival.

## A fractal test that can fail

Now start with amplitude 1 over a quarter of the ring and zero elsewhere. In the ideal periodic Schrödinger equation, [Chousionis, Erdoğan and Tzirakis, Theorem 3.10](https://www2.math.uconn.edu/~chousionis/frfil.pdf#page=11) proved that the graph of power has upper Minkowski dimension 3/2 for almost every time for step data like this. That result leaves open individual times such as π or e. Each finite Fourier sum we compute is smooth.

Our test counts squares needed to cover the graph across a **finite range of scales**. If halving the square width multiplies the count by two, the slope is 1. A factor of about 2.83 gives a slope of 1.5. We fit a straight line to log count versus log bins at five resolutions, doubling the number of bins at each step. Since the limiting wave repeats every cycle, π and e give the same clock readings as π − 3 and e − 2.

| Clock | 32–512 bins | 256–4,096 bins | 1,024–16,384 bins |
| --- | ---: | ---: | ---: |
| 1/7 | 1.00 | 1.00 | 1.00 |
| 1/137 | 1.26 | 1.03 | 1.00 |
| α as entered | 1.47 | 1.45 | 1.40 |
| 16/113 | 1.20 | 1.03 | 1.00 |
| π − 3 | 1.41 | 1.50 | 1.48 |
| e − 2 | 1.46 | 1.46 | 1.42 |
| √2 − 1 | 1.44 | 1.47 | 1.42 |

The 1/137 pattern looks rough at coarse scales. Once we resolve the steps, its slope approaches 1. At π − 3 the graph stays rough even though the clock is within 0.00000027 of 16/113. For the middle window, 32 uniform clock samples with seed 27 gave a range of 1.42–1.64 and a median of 1.45. The steepest was draw 12. After seeing it we compared that reading with the nearby fraction 2/11, which gave 1.00. A single slope can overshoot 1.5.

The finite decimal we entered for α is itself rational. Its rough appearance over these scales says nothing about whether the physical constant is rational or what the limiting dimension would be.

### Controls and reproduction

* The table uses coefficients ¼ sinc(n/4) times the taper 1 − |n|/M for |n| < M, where sinc(x) = sin(πx)/(πx). We set M = 262,144 and sampled at 8M points. At π − 3 the middle slope increased from 1.24 to 1.39 to 1.46 to 1.50 as M increased from 4,096 by factors of four. At M = 65,536, doubling the sampling density changed the middle slope by less than 0.0002 for all ten main clocks. Multiplying the starting coefficients by exp(−n²/(2·24²)) to keep the edges smooth brought those slopes within 0.002 of 1. Moving the input α by one reported standard uncertainty in either direction changed its largest-grid middle slope by less than 0.0001.
* At B bins per turn, each square has side 1/B. Include the right endpoint of each bin when finding the vertical span S of the sampled power graph. A uniform vertical offset gives an expected count of 1 + BS in that bin. Sum over bins and average over four horizontal offsets spaced a quarter bin apart.
* A useful negative control is the root mean square change of the complex field over distance 1/B. By Parseval's identity its square is Σₙ 4|aₙ|² sin²(πn/B), independent of time. It misses the distinction between a few abrupt jumps and many small changes. We also record the mean absolute change, which can distinguish them.

Run `python run.py 27` for [copies.csv](copies.csv) and [scales.csv](scales.csv). In the first file radius zero labels the quadratic approximation. The second file records the clock inputs, spectral cutoff, smoothing flag, sample count and measurements for each scale. Run `python verify.py` to test the shifted Gaussian reconstruction, phase errors, sampling controls and roughness comparisons.
