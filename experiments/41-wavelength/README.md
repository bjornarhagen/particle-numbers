# 41 · Can we measure the wavelength from the field?

**Yes for the fifth harmonic and the stronger seventh-harmonic launches. The eighth remains uncertain.** For the stronger seventh harmonic, the wave number read from the field agreed with the grid dispersion law within 0.017% over the long interval. The outgoing wave's complex coefficient still differed from the small-amplitude prediction by 22–29%. A good wavelength measurement can coexist with a substantial error in amplitude or phase.

[40](../40-emission/) calculated a wave number from the temporal frequency, then fitted outward and inward waves at that wave number. Here we first estimate the wave number from 97 complex field readings between radii 144 and 336. The center of the cloud still determines which temporal frequency to examine.

## What the sensors saw

Each row covers both initial displacements and two choices of time weighting over 80,000–560,000. The wide grid has spacing h = 0.25, time step d = 0.1 and outer radius 1,280. The fine grid uses h = 0.125, d = 0.05 and radius 896. Damping starts at 352. The launch amplitude is the initial displacement of the central magnitude along the linear vibration of [37](../37-spectrum/).

| Harmonic n | Grid | Launch amplitude | Wavelength from sensors | Difference in k | Spatial fit residual |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5 | Wide | 0.0003 | 134.6–134.9 | <0.00013% | <0.0011% |
| 7 | Wide | 0.0003 | 183.3–190.9 | 0.012–0.017% | 0.051–0.200% |
| 7 | Wide | 0.0002 | 170.7–173.1 | 0.33–0.79% | 1.41–2.46% |
| 8 | Wide | 0.0003 | 306–586 | 3.73–25.48% | 3.01–13.77% |
| 8 | Wide | 0.0002 | 217–253 | 0.19–6.44% | 10.73–18.09% |
| 8 | Fine | 0.0003 | 144–152 | 0.17–0.64% | 1.21–2.74% |

The difference is |k measured / k predicted − 1|. The residual is the norm of the field left after fitting the two waves, divided by the norm of the original field at that frequency. These ranges describe the runs and the choice of window. They are not statistical uncertainties.

The fine eighth harmonic looks promising over the full interval. Its complex coefficient error is still 40–88%, and its wave number differs from the prediction by up to 11% in the first 160,000-unit interval. The wide and fine grids also differ in time step, absorber width and distance of the harmonic above threshold. This comparison cannot establish convergence. For the weakest readings, dividing by a small amplitude raised to the eighth power can magnify contamination enormously.

## Separating time and space

1. Repeat 12 launches from 40. The profile parameters w are 0.98995, 0.99005 and 0.990074 for n = 5, 7 and 8. Restore the original charge on the older layer. Sample every ten time units. Weight each interval by sinᵖ(πs), where s runs from 0 to 1 and p is 8 or 16.
2. Find the strongest nonzero Fourier peak of the central magnitude over the sampled band, then refine its frequency σ. Estimate the carrier Ω from the phase drift after removing the reference rotation 2 asin(wd/2)/d. Take the temporal Fourier coefficient of r v at f = Ω + nσ at each radius. The selected n comes from 37. It also agrees with the first harmonic above threshold using the measured rates.
3. Let Y(r) be the complex reading at radius r. For a mixture of outward and inward waves at the same k, the following identity holds for any separation L.

```text
Y(r) = A exp(−ikr) + B exp(ikr)
Y(r−L) + Y(r+L) = 2 cos(kL) Y(r).
```

Use L = 12, or six sensor steps. Estimate the real cosine by least squares over the 85 interior readings, then take k = acos(cosine)/L and wavelength 2π/k. Fit A and B using all 97 readings. Dividing the readings by the common complex normalization from 40 leaves k unchanged and gives the outgoing coefficient Ĉ. The comparison value for k comes from the measured f and the discrete vacuum relation

```text
[2 sin(fd/2)/d]² = 1 + [2 sin(kh/2)/h]².
```

## What limits the measurement?

The wider frequency search matters in one launch. For the wide eighth harmonic at 0.0003 and initial phase zero, 40 reached its lower search bound of 97% of the linear breathing rate. Here the peak is at 96.235%. Even after that correction the expected wavelength is about 437 units. The sensors span only 192 units, too short to see half a cycle.

Both measurements can suffer from aliasing. Time samples cannot distinguish frequencies separated by 2π/10. The reference rotation selects the carrier branch. The cosine selects 0 < k < π/12. Other wave numbers can give the same cosine, and even the full set of radii cannot distinguish k from k + π. Reducing L to 2 keeps the stronger seventh harmonic within 0.24% of the predicted k in the long interval. It increases the worst discrepancy for the weaker seventh harmonic to nearly 10%.

Run `python run.py 41` for [launches](trials.csv), [measurements](signals.csv) and [complex readings](sensors.csv). The six windows per launch include three consecutive intervals, the combined interval and two repeated measurements with a different taper. The saved readings are Fourier coefficients. Rechecking the original time traces requires a rerun. `python verify.py` independently reconstructs every spatial fit using centered sines and cosines. A synthetic test imposes a reflected wave with k deliberately different from the dispersion prediction. Another tests an alias of the six-step cosine.
