# 63 · When do two notes share a harmonic?

This is a new calculation with a deliberately tuned string model and an **exploratory** comparison with earlier cloud measurements. We saw the saved tables of 37 and 38 before selecting this question. Those runs did not test music.

## Controlled notes

Use a lower fundamental of 220 Hz. Compare an octave, fifth and major third in simple ratios 2/1, 3/2 and 5/4 with 12-tone equal temperament at 12, 7 and 4 semitones. For ratio p/q test the lower string’s pth partial and the upper string’s qth. The predicted beat rate is the absolute difference in their frequencies.

Construct plucked strings from their first twelve normal modes. Test both ideal flexible strings and a stiffness correction B=0.0004, keeping the fundamentals tuned. Include controls with fundamentals alone. Use actual motion to measure the selected partials, their presence or absence and the beat rate. Require agreement within 0.01 Hz for present pairs. Predict a stationary shared partial in every exact ratio for ideal strings, a moving beat in the equal-tempered fifth and third and loss of exact alignment even for simple ratios with stiffness. With only fundamentals the selected pair should be absent.

## Independent model frequencies

Use **every** distinct pair of the nine measured positive breathing frequencies in the finest h=1/32, R=128 scan in [37](../37-spectrum/). Count direct ratios within 5 cents of any of those three exact targets, with no octave folding or tuning of the clouds. Keep every comparison, repeat on coarser grids and report changes. Where available, check the same two launch parameters against [38](../38-ringing/) using the inner response at kick 0.0002. Include finite-time frequency resolution. Distinguish breathing frequencies from emitted sidebands. A ratio alone cannot demonstrate two measurable partials or phase locking.

How easy is it to find at least as many matches in a full scan? Use two controls.

* Draw 10,000 sets of nine profile parameters, one uniformly within each original parameter’s nearest-neighbor interval, clipped to the sampled range. Interpolate log frequency linearly through the tabulated values. This keeps the broad frequency trend and density of the scan. Use NumPy PCG64 seed 63.
* Keep all 36 ratios. Shift the three targets together by 10,000 equally spaced midpoints from −100 to +100 cents and repeat the count.

These controls describe sensitivity to sampling and the placement of targets. They cannot supply a population probability for physical clouds.

For an optional listening example, play 220 Hz with the two tunings of the major third, then isolate their selected partials in the same order. Use four three-second examples separated by half-second silences. Check the waveform in memory. The main calculation will not create an audio file.
