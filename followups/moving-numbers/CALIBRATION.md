# How much of the precision cost was in the estimate?

Experimental · [Wave equations](TRAVELLING.md) · [Original bound](RESOLUTION.md) · [Sharper proof](WEDGE.md) · [Signed replay](calibrated.py) · [Rational check](wedge_check.py)

**For the same three-input task the sufficient output gain falls from about 2.55 trillion to 3.90 million.** Neither number is an optimum. Both come from proving the effect of mutual forces stays small enough to round the final result.

## What changed

In the first estimate every wave was allowed to affect the measured area for the entire duration. In the [sharper analysis](WEDGE.md) the final receiver can only see events within its backward wave cone. Each incoming pulse also has a known beginning and end. The proof charges the errors from a passing wave over the relevant portion of that cone. The device and the initial pulse shapes have the same specification. We can now use a much stronger coupling.

Take three signed inputs with magnitudes up to 3. The following choices both suffice under the model assumptions.

| Inverse coupling | Absolute gain on the final integral | Additional absolute area error safe below |
|---:|---:|---:|
| 29,930 | 2.55 × 10¹² | 9.39 × 10⁻¹⁴ |
| 37 | 3.90 × 10⁶ | 7.76 × 10⁻⁸ |

The gain ratio is (29930/37)², about 654,350. At depth eight and input capacity ten the improved sufficient gain is still about 1.66 × 10⁶⁰. A bound can improve greatly while a physical demonstration remains far away.

For a separate stress test, the split solver at 48 cells per unit with inverse coupling 32 recovered all 125 triples of integers from −2 through 2 by rounding. Its largest scaled error was below 0.009. With (3,−2,2) and inverse coupling 37, the split solver gave −12.000350 at resolution 256. The [independent displacement solver](displacement.py) gave −11.999891. Both round to −12. The theorem bounds the ideal continuum error. Finite grids introduce a different error.

## Why a small residual mattered

Send the second control wave before the first. Within this geometry the later stage can never meet an incoming signal at the required place. The exact continuum output is zero. The split solver nevertheless reports 0.00003339 at resolution 128. Doubling resolution reduces the reading to 0.00000840. The sharper audit identifies a small stationary remnant of a supposedly departed wave in the numerical update. The independent solver removes the known free wave analytically and gives zero.

For subsequent studies use a causal zero test alongside energy conservation, reversal and refinement. Inspect the allegedly empty region after passage. Check a sign or alternative spelling separately from the absolute product size. Preserve both the coarse and refined estimates so the cost of an approximation remains visible.
