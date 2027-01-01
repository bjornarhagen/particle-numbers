# The median with finite waves and uncertain sensors

Experimental · [Three candidates](MEDIAN.md) · [Error calculation](median_window.py) · [Full evolution](median_field.py)

The receiver has no information about which of the three [carrier profiles](MEDIAN.md) was launched. At time two take one average near each center s=1/6, 1/2 and 5/6. Multiply all three by 2073600 N⁴, double the last two, take the median and round once. **This recovers the ordinary integer product for all three carriers** under the following assumptions.

Use the inputs of the [original crossing test](SIMPLE_ZERO.md), with the same areas, amplitude and slope bounds before scaling. Set ε=1/2 and send each multiplier at strength α=1/(24N). Each receiver can take any positive average of total weight one within distance 1/(90N) of its center. Allow absolute errors of 5 × 10⁻⁸/N⁴ per average. All other parameters are exact.

## Error proof

For each possible carrier, two of the three rescaled central heights are one. Consider just those two reliable cells.

1. Their local coordinates differ from the centers by at most 1/(30N) because the carrier is compressed into thirds. The [height calculation](CROSSING_WINDOW.md) contributes at most 36/30²=0.04 after multiplying by the largest product.
2. Earlier cells have total area zero. The global primitive within the measurement window has magnitude at most 1/(90N). The [higher moment estimate](CARRIER_ERROR.md) with up to twice the gain costs less than 0.00049.
3. The normalized nonlinear remainder scales as α² after dividing the observed velocity by α². With the extra factor of two for the sensor weights this contributes at most 2 × 0.163125 × (20/24)²=0.2265625.
4. Raw noise costs at most 0.20736.

The sum is below 0.475 for either reliable sample. All estimates survive positive averaging. The median of three lies between any two of them, so the third reading can take any value. This argument does not allow an extra failed sensor in addition to the unreliable cell. It does not cover a change of net carrier area in earlier cells.

## Full nonlinear checks

Using separate polynomial panels for the three cells and four time slots, the characteristic [integral solver](INTEGRAL.md) evolves all interaction terms. At each of three resolutions the code compares 48 combinations of signed launches, carrier rows, shifts and a finite averaging aperture. The largest median error was below 0.04 in these noiseless examples. These simulations check the proposed signs and layout. The argument above supplies the uniform bound.

As a control, shift all three sensors by 1/30 with two ordinary inputs of three. The computed values after rescaling are about 5.972, 5.972 and 11.944. The median rounds to six instead of nine. The position and carrier assumptions remain important.

The impossibility of a common linear reader in the ideal continuous problem does not itself rule out a different linear rule followed by rounding on a finite set.
