# 39 · Can we hear the cloud's harmonics far away?

**At w = 0.988 the second harmonic travels outward.** Doubling the push gave four times the outgoing amplitude on all three grids. The third and fourth harmonics of this cloud also showed the expected factors of about 8 and 16. Closer to the minimum charge, the first frequency that can travel was much harder to isolate. In one case a weaker, higher harmonic was easier to identify.

We gave a rotating spherical cloud a small inward current as in [17](../17-radial/). Its center expands and contracts. Call the amplitude of this vibration A and its angular frequency σ. If the background turns at angular frequency Ω, we look for signals at Ω + nσ. These are the upper sidebands of the rotating field v. The word *harmonic* refers to the multiple of the breathing frequency added to Ω.

[37](../37-spectrum/) predicts which sidebands can travel in vacuum. We also check whether each observed signal has the right spatial pattern and how it changes when we double the push. In a weak, single-frequency vibration the leading contribution to harmonic n can scale as Aⁿ. Multiplying n oscillating factors adds their frequencies. This gives a test for a coherent signal, with no guarantee that its coefficient is large or even nonzero.

## Doubling the push

The first three numeric columns give the factor by which the **fitted outward amplitude** changed from kick 0.0008 to 0.0016. The center vibration amplitude increased by factors between 1.999 and 2.006. The last column gives the largest relative spatial fit error among the three grids at the larger kick.

| Profile w | Harmonic n | Base | Wider box | Finer grid | Largest fit error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.988 | 2 | 4.000 | 3.999 | 4.000 | 0.00300% |
| 0.988 | 3 | 7.998 | 7.998 | 7.998 | 0.0000956% |
| 0.988 | 4 | 15.90 | 16.12 | 15.86 | 0.0644% |
| 0.9895 | 3 | 2.865 | 18.895 | 0.848 | 40.05% |
| 0.9895 | 4 | 16.62 | 16.09 | 16.13 | 0.106% |
| 0.98985 | 4 | 2.415 | 2.306 | 2.427 | 32.6% |

At w = 0.988 the fitted second-harmonic amplitude divided by A² ranged from 2.0877 to 2.0983 across all eight releases. The third-harmonic amplitude divided by A³ ranged from 10.25 to 10.32. The fourth-harmonic fit weakens at the smallest kick. Its relative error rose to 6.4% at 0.0004.

At w = 0.9895 the first allowed harmonic is the third. On the base grid at kick 0.0016 its fitted amplitude was 5.93 × 10⁻⁹. The fourth was just 1.18 × 10⁻¹¹, yet it gave much better agreement across boxes and kick sizes. At w = 0.98985 the first allowed harmonic is the fourth. Its large fitted amplitude changed by more than a factor of three when we widened the box. **These pulse runs leave the first allowed signals at 0.9895 and 0.98985 unresolved.** [40](../40-emission/) follows up by launching the calculated vibration mode directly and computing the outgoing amplitude from the model.

## A pulse leaves a tail

The initial phase change in v is kick × r²/(100 + r²). It excites a range of frequencies. Fast waves from that burst can leave early while slower ones linger. A change in the box can also change which waves return. Here are the base-grid values for the first allowed harmonic at kick 0.0016.

| w | n | Frequency above threshold | Wavelength | Group speed | Estimated time to radius 320 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.988 | 2 | 0.003964 | 70.5 | 0.0888 | 3,602 |
| 0.9895 | 3 | 0.002022 | 98.8 | 0.0635 | 5,037 |
| 0.98985 | 4 | 0.000885 | 149.4 | 0.0421 | 7,608 |

Our sensors span radii 160 to 320. The last wave fits only about once across the array. We use times 10,000 through 50,000. Even slower components of the burst can arrive during that window. At the smallest two base-grid kicks, doubling the push gave factors of 2.16 and 2.10 for the two unresolved lines. This is consistent with contamination by a response linear in the push. The data do not separate all sources of contamination.

The nearby frequencies at Ω + (n ± 0.4)σ also show why a single reading can mislead. At w = 0.988 and kick 0.0016 the lower comparison frequency for n = 2 was closer to the threshold. Its root mean square amplitude across the array exceeded the target by a factor of 8.5 on the base grid. These comparison readings sample the surrounding spectrum. They cannot serve as a uniform noise estimate.

## How much comes back from the boundary?

Use the actual damping profile to predict the reflection of a steady sinusoid in the linear vacuum. The table gives inward amplitude divided by outward amplitude at w = 0.988, n = 2 and kick 0.0016.

| Grid | Spacing h | Step d | Outer radius R | Predicted reflection | Fitted ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Base | 0.25 | 0.1 | 640 | 0.002969 | 0.002974 |
| Wider | 0.25 | 0.1 | 896 | 0.00001858 | 0.00001858 |
| Finer | 0.125 | 0.05 | 640 | 0.002893 | 0.002897 |

Widening the damping layer reduced the returning component by a factor of about 160. The fitted outward amplitudes on the base and wider grids were 7.2127 × 10⁻⁸ and 7.2124 × 10⁻⁸. For the unresolved third harmonic at w = 0.9895, the base-grid prediction is 0.0293 and the fit gives 0.298. The finer-grid prediction is 0.0265 and the fit gives 0.993. Steady reflection alone cannot account for those fits.

For angular frequency f write the radial wave as r v = Yⱼ exp(i f t), with r = jh. The discrete vacuum equation with damping gives

```text
s = 2 sin(fd/2)/d                          b = sin(fd)/d
γⱼ = 0.6 [max(jh − 352, 0)/(R − 352)]⁴
Yⱼ₊₁ + Yⱼ₋₁ = [2 + h²(1 − s² + i γⱼ b)] Yⱼ.
```

Start with z = Yⱼ₊₁/Yⱼ = 0 one step inside the fixed outer wall. Replace z by 1/[2 + h²(1 − s² + i γⱼ b) − z] at each site from radius R − h down to 352 + h. In the undamped region, match outgoing exp(−ikr) and incoming exp(ikr) waves. Their reflected-to-incident amplitude ratio is |(z − exp(−ikh))/(exp(ikh) − z)|. This calculation uses the same discrete damping layer and the measured frequency, independently of the sensor amplitudes.

## Measurement and checks

* [trials.csv](trials.csv) covers 24 releases. We sample every five time units. To track the fast carrier, remove the known rotation 2 asin(wd/2)/d before unwrapping the central phase. Add back the rotation after fitting the drift. Estimate σ from the strongest central |v| oscillation within 7% of the linear prediction. Use normalized sin⁸ weights over the window. A is twice the magnitude of the weighted Fourier coefficient of the mean-subtracted |v|. The maximum sampled charge discrepancy including absorption was below 10⁻¹¹.
* [lines.csv](lines.csv) covers n = 1 through 6. The threshold is 2 asin(d/2)/d. Above it solve s² = 1 + [2 sin(kh/2)/h]². The group speed is d sin(kh)/(h sin(fd)). Fit both traveling waves by least squares to the complex Fourier coefficient of r v at 81 radii spaced by 2. The residual is the root mean square mismatch divided by the root mean square signal. These are amplitude measurements. They do not give a radiated energy or a lifetime.
* Below threshold the traveling-wave fit is blank. At w = 0.988 the first harmonic falls off by a factor of about 55,000 between the first and last 20 sensors. The ratio matches exp(−122κ) within 0.4%, where κ = 2 asinh(h√(1 − s²)/2)/h and 122 is the distance between the two groups.

Run `python run.py 39` to regenerate both tables. The [checks](check.py) reconstruct the steady states, bracket the predicted frequencies, inject synthetic waves of known direction, test the fit summaries and calculate the reflection ratios. The tables retain summaries of the time series. Repeating the nonlinear evolution is needed to change the observation window.
