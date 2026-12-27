# 45 · Does a cleaner start reveal the weakest line?

**The seventh harmonic has a reproducible wavelength. The eighth still fails a cross-grid check.** Adding the predicted mean shift and second harmonic improves the initial vibration in every case. At the eighth harmonic, a good start still leaves us measuring a very small signal close to the threshold for traveling waves.

[44](../44-start/) brought a charge measurement close to its prediction for all 18 third-harmonic launches. Here we apply that same correction to all 12 cases of [41](../41-wavelength/), without changing sensors, box sizes, windows, the peak search or the spatial fit. We keep the original target charge and nominal amplitude. No outgoing harmonic is prepared.

## What improved?

In the long interval from 80,000 to 560,000 the largest relative difference between actual and requested breathing amplitude dropped from 10.96% to 0.33%. The two initial directions gave much more similar frequencies. The following table uses both directions and both time weights for each entry.

| First allowed n | Grid | Launch amplitude | Largest k error in 41 | Largest k error here | Complex coefficient error here |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5 | Wide | 0.0003 | 0.000124% | 0.000037% | 3.49% |
| 7 | Wide | 0.0003 | 0.0167% | 0.0087% | 23.4–24.0% |
| 7 | Wide | 0.0002 | 0.789% | 0.202% | 13.4–23.3% |
| 8 | Wide | 0.0003 | 25.48% | 17.95% | 1,093–3,157% |
| 8 | Wide | 0.0002 | 6.44% | 12.16% | 151–233% |
| 8 | Fine | 0.0003 | 0.636% | 0.450% | 46.1–53.0% |

The k error compares the spatial wave number inferred from 97 sensors with the one predicted from the measured time frequency. The coefficient error compares amplitude and phase against [40](../40-emission/). It includes finite-amplitude effects. Getting the spacing right gives no guarantee that the coefficient is right.

At n = 7 and launch amplitude 0.0003, the sensor wave numbers span 0.03370–0.03373. This corresponds to a wavelength near 186. The measured breathing rate is about 98.4% of its linear limit. The outgoing wave depends on the small difference between the combined frequency and the propagation threshold, so using the measured rate matters here.

At n = 8 the wide grid gives a particularly sensitive test. For the larger positive displacement, changing only the weight from sine to the eighth power to sine to the sixteenth power changes the normalized complex coefficient relative to the prediction from about 12.5 + 2.6i to −25.4 − 17.4i. On the finer grid the phase fit improves, but the wave number and distance above threshold also change. We do not have a grid-independent measurement of the eighth-harmonic strength.

## Reproduction

Run `python run.py 45`. [Corrections](corrections.csv) use the notation of 44. [Trials](trials.csv), [signals](signals.csv) and [sensors](sensors.csv) have the same keys as in 41. The wide grid has spacing 0.25, time step 0.1 and outer radius 1,280. The fine grid has spacing 0.125, time step 0.05 and outer radius 896. Both start damping at radius 352. Both use the 97 radii from 144 to 336.

`python verify.py` recomputes the second-order corrections on a shorter domain, checks each starting charge and compares the central oscillation amplitude in all 72 windows against the corresponding uncorrected run. It then reconstructs the outgoing and reflected waves from the saved complex readings using the independent sine and cosine fit of 41.
