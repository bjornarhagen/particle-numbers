# 40 · Can we predict the outgoing wave before releasing the cloud?

**We can predict both size and phase for the first few harmonics.** At w = 0.988 the second harmonic agreed within 0.032% in all 12 launches. At 0.9895 the third agreed within 0.44%. The fourth needed a longer wait. Near the eighth, the measurement often failed by orders of magnitude.

[39](../39-radiation/) used a phase push that excites a mixture of motions. Here we launch only the calculated linear vibration. We restore the original charge and let the nonlinear force generate the higher harmonics. We use [37](../37-spectrum/) to choose the first frequency that can propagate in vacuum. Its angular frequency is the cloud rotation plus **n times** the breathing frequency. Nothing in this choice tests primality.

## Predictions and measurements

Let a be the amplitude of the breathing oscillation in the central magnitude |v|. We predict the complex coefficient C such that an outgoing wave has amplitude |C| aⁿ in the radial variable r v. Write Ĉ for the measured coefficient after removing the phase of the rotation and n times the phase of breathing. A relative error |Ĉ/C − 1| counts both a change in magnitude and a phase shift.

| w | n | Time interval | Launches | Range of relative error |
| ---: | ---: | ---: | ---: | ---: |
| 0.988 | 2 | 30,000–80,000 | 12 | 0.011–0.032% |
| 0.9895 | 3 | 30,000–80,000 | 12 | 0.086–0.431% |
| 0.98985 | 4 | 30,000–80,000 | 12 | 6.25–28.80% |
| 0.98985 | 4 | 80,000–240,000 | 18 | 0.23–4.05% |
| 0.98995 | 5 | 80,000–240,000 | 6 | 1.42–3.74% |
| 0.99001 | 6 | 80,000–240,000 | 6 | 2.44–9.99% |
| 0.99005 | 7 | 80,000–240,000 | 6 | 16.1–48.7% |
| 0.990074 | 8 | 80,000–240,000 | 6 | 47% to over 2,600,000% |

The longer fourth-harmonic runs followed the poor first result. They include six new weaker launches. We then selected four new frequencies and kept the longer windows fixed. At n = 8 all four runs with spacing 0.25 gave errors above **3,000 times** the prediction. At spacing 0.125 the two errors were 47% and 69%. The closer a line is to the edge, the more a small shift in frequency matters. For one launch the breathing fit reached its lower search bound of 97% of the linear rate. [41](../41-wavelength/) removes that restriction and measures the wavelength from the spatial samples.

### What came back from the boundary?

For the fourth harmonic, a launch of 0.0002 on the main grid gave an outgoing magnitude within 0.34% in both directions of the initial displacement, yet the complex error reached 1.87%. The incoming amplitude was about 1.41% of the outgoing amplitude. Increasing the outer radius from 896 to 1,280 brought that fraction down to 0.070%.

The absorber starts at radius 352. From there its damping γ increases as the sixth power of fractional distance through the layer, reaching 0.6 at the wall. A separate vacuum calculation predicts the reflected fraction. At frequency f, use S = 2 sin(fd/2)/d and D = sin(fd)/d, where d is the time step. Start at zero for the ratio z of successive radial values at the wall. Step inward through the damping layer via

```text
z ← 1 / [2 + h²(1 − S² + i γ D) − z].
```

At radius 352 the magnitude of (z − exp(−ikh))/(exp(ikh) − z) predicts the incoming fraction. This agrees within 0.000004 in absolute fraction for all 18 longer fourth-harmonic runs. All 12 shorter measurements at 30,000–80,000 differ by over 0.02. Steady reflection alone cannot explain those early signals.

## How to calculate C

Use angular time dependence exp(ift) and outward spatial dependence exp(−ikr). In the frame rotating at θ/d, write the real field as U and the complex field as A + iB. Keep Z = iB, so the squared magnitude is A² − Z². The algebra below uses Fourier coefficients, which need not be real.

1. Start from U, A, Z = F, V, 0. Obtain the linear vibration frequency σ and its mode from the symmetric matrix of [37](../37-spectrum/). Use three inverse iterations at 1.000001 σ. Normalize the positive first coefficient of A at the center to 1/2 so adding the negative frequency gives a unit cosine.
2. At perturbation order j retain the coefficient of exp(ijσt). To reach frequency j at order j, each factor in a product must supply its highest positive harmonic, or be part of the steady background. Lower harmonics, including the changes in the mean and frequency, enter at later orders for this line.
3. From terms already known, take the **negative** coefficient of order j in the three polynomials below. Multiply the resulting source by h²r and solve the matrix of 37 at jσ for the three new coefficients multiplied by r.

```text
U [U² + g(A² − Z²)]
A [gU² + 16(A² − Z²)]
Z [gU² + 16(A² − Z²)]        g = 4.5
```

Below the threshold use decaying exterior solutions. At j = n the upper component A + Z becomes a traveling wave. Continue it by the ratio exp(−ikh) per grid site with

```text
f = θ/d + nσ
[2 sin(fd/2)/d]² = 1 + [2 sin(kh/2)/h]²
C = r (Aₙ + Zₙ) exp(ikr)       in the vacuum tail.
```

The strongest approximation is that a linear mode and its leading nonlinear harmonics describe the finite launch. Even if the wave is well resolved, Ĉ can differ from C at nonzero amplitude.

## How to measure Ĉ

We perturb the two starting layers with the linear mode. An adjustment to the older layer restores the target adjacent-layer charge. All launches use real u and complex v in spherical symmetry. The main grid has h = 0.25, radius 896 and d = 0.1. The wide grid increases the radius to 1,280. The fine grid uses h = 0.125, radius 896 and d = 0.05. Quadrants count quarter turns of breathing phase.

Sample every five time units. In each window apply a sine-to-the-eighth taper. Estimate the carrier from phase drift after removing the known reference rotation. Search for a breathing peak of |v| within 3% of σ. Divide the distant Fourier signal by the carrier phase factor and the complex breathing amplitude raised to n. Fit outward and inward waves at 41 radii from 160 to 320 using k from the **measured** temporal frequency. The table records the fit residual, the magnitudes in the inner and outer ten sensors and two comparison frequencies offset by ±0.4 times the breathing rate. Those comparison bands can contain the much stronger signal near the threshold. They are poor estimates of a uniform noise floor.

Run `python run.py 40`. The reference groups are [predictions](predictions.csv), [launches](launches.csv) and [signals](signals.csv), then [extended launches](extended.csv) and [late measurements](late.csv), then [higher orders](higher.csv), [starts](starts.csv) and [measurements](measured.csv). Each launch has two shorter intervals and their union. These are repeated analyses of the same signal.

`python verify.py` checks the coefficients by Fourier projection of the full cubic equations on a shorter grid, tests recovery of synthetic signals with a known reflection, and checks the launch charges and all 234 measurements. [42](../42-decay/) uses C to predict how quickly breathing fades.
