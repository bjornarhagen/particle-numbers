# 266 · The shifted value really is above 2

**Four consecutive costs suffice with unknown offset, even if a value can be supplied at an undefined cost.** The missing exclusion in [259](../259-single/) holds. The true shifted value lies between **2.0016469 and 2.0039843**. It cannot be 2. The earlier forecast of distance above .01 remains false.

The model is the [232 family](../232-subsequences/) near the original launch. The unknown time is T=4πλ. Observe four ideal limiting costs at consecutive known labels N through N+3, with one common additive offset. At an exact zero of the denominator B_n allow any reported value or an erasure. Each observation has error at most ε in original units. The [259 proof](../259-single/PLAN.md#make-the-bounds-uniform) now gives exact identification at zero error and worst uncertainty proportional to ε up to c/N² for some c>0. This requires a sufficiently small reference interval and sufficiently large N. [249](../249-calibrated/) gives the matching three-reading obstruction with genuine costs.

## Why the original estimate crossed the integer

Two derivatives contained the same error in a function Ḣ. The original calculation bounded each contribution separately. That allowed incompatible errors to widen the result. Here we collect the terms before bounding them. No wave data changed.

| Calculation | Log amplitude slope κ_o | Shifted value minus 2 |
|---|---:|---:|
| 258 and 259 | −10.78020 to −10.74277 | −.000890 to .006532 |
| Regroup final arithmetic only | −10.78015 to −10.74281 | −.000882 to .006523 |
| Collect Ḣ against a single function | −10.77276 to −10.75021 | .000559 to .005075 |
| Collect all six underlying errors | −10.76718 to −10.75578 | .0016469 to .0039843 |

The [first correction](PLAN.md#a-single-derivative-instead-of-separate-error-budgets) takes q=11/12 and evaluates Ḣ against B−qH. The remaining coefficient of ⟨H,Ḣ⟩ is small and retained exactly in the identity. The second correction collects each raw trace error with its own full multiplier. The error allowance on the combined product P drops from about .14653 to .06951. We still allow adversarial errors and include coefficient uncertainty and all quadratic terms.

## What this changes for the critical error

The two failed positivity checks in [262](../262-threshold/) stand on their original inputs. With the refined slope the undivided mismatch J is between .02016 and .04875. The [threshold formula](PLAN.md#signed-exclusion-and-threshold-test) gives a coefficient between **.010788 and .026075** at λ₀. The next alternative is above .17955. The smallest coefficient requires two different exceptional positions, N+1 and N+2. Each explanation supplies a number at its own exact denominator zero to match an ordinary reading in the other list. Blanks cannot do this.

For genuine costs the corresponding minimum exceeds .55625. Thus allowing these substitutions reduces the required limiting error by more than a factor of 21. The reduction concerns the first ambiguity with N|λ−λ′|≥1/100. Its cost on a small fixed interval I, multiplied by N², tends to the minimum of the coefficient over I. The numerical bounds above are at λ₀ as I shrinks. We give no finite starting N or guarantees for raw laboratory data.

All [controls](controls.csv) passed. One implementation formed the six-trace Gram matrix, the other integrated the polynomial combinations directly. Both use the [same input certificates](PLAN.md#two-enclosures-of-p) and save [outward bounds](bounds.csv) at spacing 2⁻⁸⁰. Run `python run.py 266` and `python -B experiments/266-correlation/check.py --details`.
