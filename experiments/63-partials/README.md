# 63 · When do two notes share a harmonic?

**A 220 Hz string and a 275 Hz string can both vibrate at 1,100 Hz.** That is the fifth harmonic of the lower note and the fourth of the upper. Retune the upper note to the equal-tempered major third, about 277.183 Hz, and its fourth harmonic moves to 1,108.731 Hz. The two components together pulse about 8.73 times per second.

We also found two cloud vibrations from [37](../37-spectrum/) close to a musical fifth. At least one of the three targets matched in 43% to 48% of our comparison scans. We found no convincing evidence that the clouds prefer musical tunings.

## How notes overlap

A partial is one frequency component of a note. A harmonic is a partial at a whole multiple of the fundamental. On ideal flexible strings, for upper-to-lower frequency ratio p/q, the lower string's pth harmonic and the upper string's qth harmonic coincide. In 12-tone equal temperament the ratio after n semitones is 2^(n/12). The two rules agree exactly at the octave. See UNSW on [string harmonics](https://www.phys.unsw.edu.au/jw/strings.html) and [tuning](https://newt.phys.unsw.edu.au/jw/tuning.html).

| Interval | Exact ratio | Shared frequency for the exact ratio | Equal-tempered upper note | Partial frequencies in equal temperament | Measured beats per second |
| --- | ---: | ---: | ---: | --- | ---: |
| Octave | 2/1 | 440 Hz | 440 Hz | 440 and 440 Hz | 0 |
| Perfect fifth | 3/2 | 660 Hz | 329.628 Hz | 660 and 659.255 Hz | 0.744 |
| Major third | 5/4 | 1,100 Hz | 277.183 Hz | 1,100 and 1,108.731 Hz | 8.730 |

The last column measures the modulation in the summed pair of partials. Squaring two added cosine waves gives a cross term at the difference of their frequencies. Its rate predicts the beats. Equal frequencies give a constant contribution. This explains the alignment without a nonlinear interaction between the two strings. With only the two fundamentals present the selected pair disappears in each example. In the octave control the upper note still supplies 440 Hz by itself.

## What stiffness changes

We chose a string pinned at both ends. The tension term in its equation is proportional to the second spatial derivative. Bending adds a term proportional to the negative fourth derivative. The same sine modes then have squared frequencies proportional to j² + B j⁴. See [Daniel Russell's stiff-string model at Penn State](https://www.acs.psu.edu/drussell/Demos/Stiffness-Inharmonicity/Stiffness-B.html). We normalize to keep the actual fundamental f₁ fixed,

    fⱼ = j f₁ √[(1 + B j²)/(1 + B)].

With B = 0.0004 on both strings, even the simple-ratio tunings produced beats. The measured rates were 0.264, 0.658 and 1.971 per second for the octave, fifth and third. Stiffness increased the beating in the equal-tempered fifth to 1.404 but **reduced** it in the equal-tempered third to 6.785. For that third, the lower string's fifth partial rises by more than the upper string's fourth. We chose B for a controlled comparison. No particular instrument was measured.

## Do our clouds independently give similar ratios?

Earlier work calculated nine positive trapped breathing frequencies at distinct settings w. We tried all 36 pairs directly, without shifting them into one octave. One pair fell within five cents of any of the three exact intervals. A cent is one hundredth of an equal-tempered semitone. The signed distance from ratio r to target R is 1,200 log₂(r/R) cents.

| Source | w = 0.984 | w = 0.978 | Ratio | Distance from 3/2 |
| --- | ---: | ---: | ---: | ---: |
| 37, finest grid | 0.01464465 | 0.02195345 | 1.499077 | −1.07 cents |
| 37, h = 0.25, dt = 0.1 | 0.01465805 | 0.02197973 | 1.499499 | −0.58 cents |
| [38](../38-ringing/), same h and dt, radius 320 | 0.01465910 | 0.02189758 | 1.493787 | −7.19 cents |

These are angular frequencies per model time unit. The near fifth passed on all seven calculation settings of 37. Repeating settings on the same profiles tests numerical sensitivity. It does not add independent examples.

Only one grid in 38 recorded both launches. It measured peaks of the charge inside radius 12 after weak pushes. Those peaks miss the five-cent cut. The late record lasts 16,000 time units, with nominal frequency resolution 2π/16,000, about 31 cents at 0.022. The predicted third and second multiples of the measured frequencies would drift apart by only 0.46 cycles over that entire window. A padded spectrum locates peaks more finely than it separates close lines. The comparison cannot resolve a beat or establish exact tuning. These are **two different clouds**. The harmonics of their breathing motion would have to be present and measured separately. In [39](../39-radiation/) the emitted frequencies also include the cloud's own rotation.

We chose the question after seeing these data. The [plan](PLAN.md) specifies two sensitivity checks. In each we repeated the entire search, counting pairs within five cents of at least one target.

* Moving each sampled w within its nearest-neighbor interval and interpolating log frequency gave at least one match in **4,320 of 10,000** scans.
* Holding all 36 ratios fixed and shifting the three target intervals together by up to 100 cents gave at least one match in **4,844 of 10,000** shifts.

These counts depend on the original scan, the tolerance and the controls. They illustrate how often a search can produce a tempting match. They are not probabilities that a physical system selects an interval.

## Reproduction and listening

Run `python run.py 63` from the project root for [beats](beats.csv), [comparisons](comparisons.csv) and [control scans](nulls.csv). The [calculation](partials.py) uses NumPy and the saved tables from 37 and 38. Run `python verify.py` to [check](check.py) pluck amplitudes by quadrature, beat rates, the original frequencies and the two control distributions.

We start each string at rest with a triangular displacement of unit height, plucked at 11% of its length. We retain the first twelve sine modes. For a peak at fraction d the coefficient of mode j is 2 sin(πjd)/[(πj)² d(1−d)], obtained by integrating the two linear pieces. We sample 31 equally spaced interior positions at 16,384 samples per second for 16 seconds. Projection onto the selected spatial sine mode separates its motion from the others. We use a pickup at one eighth of the length. To measure modulation, add the two selected contributions, square, smooth with 1,025 Hann weights and sample every 128th point. We locate the largest nonconstant power oscillation with a Hann-windowed, padded Fourier transform. All twelve present pairs agreed with the predicted rate within 0.001 Hz. That is a numerical check on ideal signals with specified mode frequencies.

For an optional listening example, run `python -B experiments/63-partials/listen.py /path/to/new.wav` with a new destination. The [script](listen.py) checks the samples before writing. The four three-second examples start at 0, 3.5, 7 and 10.5 seconds. First come the full flexible strings with a simple-ratio major third, then its equal-tempered version. Next come the isolated partials in the same order, with equal amplitudes to make the pulses easy to hear. The examples have matched RMS levels and 50 ms fades. The audio is synthesized from string displacements. It contains no cloud recordings.
