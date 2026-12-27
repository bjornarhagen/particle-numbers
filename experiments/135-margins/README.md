# 135 · A useful precision and a failed optimum

**At retention 0.9, six decimal places in each of eighteen readings distinguish all 10,966 six-mark rings on 27 slots, up to rotation. Five decimal places fail.** This result uses exact inputs, the specified normalization and rounding to nearest with halves rounded up. It assumes that all eighteen scalar readings are saved. The last reading alone had exact ties at every tested retention.

We predicted a different retention would be best. **That prediction failed.** The two patterns that hide longest from the memory gave the wrong tuning rule. A pair that separates five steps earlier turned out to be harder to measure.

## What six decimal places buy

At each slot add the current bit, r times the previous bit, r² times the bit before that, and so on for t bits. Divide by the sum of the weights, cube, and average over the 27 slots. This puts each reading between zero and one. Use the same r throughout.

Compare any two rings by the **largest** reading difference in absolute value over t = 1 through 18. The smallest such separation among all pairs is δ. At r=0.9 we obtained

    δ ≈ 0.000002598594473611.

If each reading has unknown additive error at most e, all rings can be told apart **exactly when 2e < δ**. In that range no measured history can be consistent with two inputs. At the boundary, taking the midpoint of the two closest histories leaves both possible. Thus at 0.9 an error of up to 0.000001 per reading is safe. An error of 0.0000013 can cause ambiguity.

Rounding to d decimal places contributes at most half of 10⁻ᵈ. That gives a conservative precision whenever 10⁻ᵈ < δ. The actual rounding grid can do better if a bin boundary falls between two close readings. We tried every smaller precision until we found the first one that gave distinct rounded histories. We repeated the test for binary fractional bits. A binary precision of b here means rounding to a multiple of 2⁻ᵇ.

| Retention r | Minimum separation δ | Decimal places from error bound | First working decimal grid | Binary bits from error bound | First working binary grid |
|---|---:|---:|---:|---:|---:|
| 1/7 | 8.94436 × 10⁻²³ | 23 | 22 | 74 | 72 |
| 1/3 | 5.18073 × 10⁻¹⁴ | 14 | 13 | 45 | 42 |
| 1/2 | 4.13926 × 10⁻¹⁰ | 10 | 10 | 32 | 31 |
| 3/4 | 6.64424 × 10⁻⁷ | 7 | 6 | 21 | 18 |
| ℓ ≈ 0.891222 | 2.28359 × 10⁻⁶ | 6 | 6 | 19 | 19 |
| 9/10 | 2.59859 × 10⁻⁶ | 6 | 6 | 19 | 19 |
| 1 | 0 | — | — | — | — |

At r=1, even infinite precision cannot distinguish **5,388 pairs** with this history. Equal weights erase orientation. For the original [seven-slot example](../102-windows/), the largest difference occurred at t=7 at every tested retention. At 0.9 it was about 0.000674, over 250 times the worst-case separation.

This method compares a measured history against a finite catalog of candidates. The [base-seven digit decoder](../134-six/) recovers the underlying counts by a different procedure with a much more conservative rounding guarantee on raw sums. Neither test covers an uncertain retention or a changing input.

## Why the proposed optimum failed

Consider the two [reflected patterns](../126-gaps/) that agree on all seventeen-slot word counts. They differ only on the last reading of our history. Their gap is

    G(r) = 6 r²⁵ (1−r) / (27 W₁₈³),     Wₜ = 1 + r + … + r^(t−1).

This pair explains why the whole history through seventeen can never suffice. It also explains the large improvement over r=1/7. A small retention strongly attenuates a term containing r²⁵. But increasing r all the way to one makes the orientation signal vanish.

Every choice has δ(r) ≤ G(r). The [plan](PLAN.md#upper-bound-from-one-pair) locates the unique maximum of G near 0.891222. We bracketed it between ℓ = 16440139708703643547 / 2⁶⁴ and the next multiple of 2⁻⁶⁴. The expected separation there was about 2.61695 × 10⁻⁶. Instead the closest pair at ℓ was

| Integer mask | Marked slots |
|---:|---|
| 2244897 | 0, 5, 8, 14, 17, 21 |
| 2245129 | 0, 3, 9, 14, 17, 21 |

The readings first differed at t=13. That was also their largest absolute difference, only 2.28359 × 10⁻⁶. The [derivative bound](PLAN.md#two-exhaustive-tests) limits the change in this separation across the entire bracket to less than 7 × 10⁻¹⁸. Thus the predicted optimum loses to 0.9 even at the exact maximum of G. The practical choice 0.9 nevertheless attains over **99.29%** of the upper bound, by comparing its measured δ to 6u²⁵(1−ℓ)/(27 W₁₈(ℓ)³) at the upper bracket endpoint u.

## Evidence and scope

The [driver](margins.py) sorts intervals and splits the candidate list only across gaps that cannot contain a minimizing pair. The [checker](check.py) builds the readings from endpoint counts and intersects sets of candidates from adjacent bins. Both cover all 60,121,095 pairs using exact arithmetic. They agree on the failure as well as the positive results.

In [cases.csv](cases.csv), p/q is the exact retention. The columns `gap_num`, `gap_den` give δ and `last_num`, `last_den` give the minimum for reading eighteen alone. The `safe` and `grid` columns separate the strict error criterion from the first successful grid. The zero in `bracket` records the failed prediction. The [witness table](witnesses.csv) gives signed differences X minus Y as fractions for one closest pair, the pair that hides longest and the original pair. Bit j marks slot j, starting at the low bit.

Run `python run.py 135` from the project root and audit with `python -B experiments/135-margins/check.py --details`. The test concerns identification on this fixed ring. It does not establish a precision for predicting winding.
