# How much placement error can the comparison tolerate?

Experimental · [Mirrored launch](RING_GAIN.md) · [Verifier](ring_jitter.py) · [Control](ring_jitter_check.py)

Keep the five-site ±(1,2) design fixed. Give each particle, including the heavy, an independent probability e of being placed one site off, with the two directions equally likely. No error is observed. We specified two clock rates and five error levels before computing the comparison. We expected a certified saving at 10% and expected the guarantee to disappear at 50%. The second prediction failed.

| Error probability per particle | Sufficient trials, q=1/2 | Sufficient trials, q=1 |
| ---: | ---: | ---: |
| 0% | 512,463 | 559,551 |
| 5% | 648,661 | 732,858 |
| 10% | 823,905 | 962,972 |
| 25% | 1,720,775 | 2,231,322 |
| 50% | 5,967,382 | 9,449,182 |
| Independent uniform, necessary | 6,100,212 | 17,348,356 |

The target is at most 1% error under either light hypothesis. At q=1/2, 10% placement errors still leave a factor above seven between the bounds. At 50% this narrows to about 1.02. This is a comparison of bounds, without a claim about the optimal sample size or behavior between the tested points.

With errors b,x,y on the heavy, unknown light and supplied I, the relative positions become (1+x−b,2+y−b) modulo five for the positive mirror. Average the exact three-outcome law with the product error probabilities and the fair reflection before applying the likelihood bound. This order matters because the trial does not reveal its errors. The control explicitly enumerates both nominal signs. Any common shift leaves the relative positions unchanged. Any fixed shifts preserve the independent uniform control by permutation.

The classifier uses the specified error distribution. Unknown bias in positioning, a different movement law or correlated errors need a separate test. The comparison still requires the ability to place an input separately from a known light.
