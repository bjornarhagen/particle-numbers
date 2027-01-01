# From the first letter to the last letter to every letter

Experimental prediction and check · [Original table](ORDER_OBSTRUCTION.md) · [General criterion](WORD_CRITERION.md) · [Exact writer and reader](identity_sweep.py) · [Closest records](letter_gaps.py)

**The collision table never changes. Preparing each letter with zero, one or two added identity particles changes which part of the input survives.** With zero we keep only the first letter. With one we keep only the last. With two or more we keep everything.

Use L=tI+B and R=tI+C in the [binary four-species table](COMPOSITE_INPUTS.md). The readings of each letter are w=t+2, u=t and v=t−1. The order coordinate h is +1 or −1. At length n, the j-th sign is multiplied by tʲ⁻¹(t−1)ⁿ⁻ʲ. For zero and one the vanishing factors leave just one endpoint. For every integer t≥2 the [two nonzero unequal magnitudes](WORD_CRITERION.md) guarantee injectivity.

There is also a direct reader. With q=t−1, put z=(h+tⁿ−qⁿ)/2. This is the sum of the place values for L positions. Only the first place value qⁿ⁻¹ is nonzero modulo t since q and t are coprime. A nonzero remainder identifies L. Subtract that place value if present, divide by t and continue with length n−1. The decoder explicitly knows the preparation.

| Added identities per letter | Distinct packets at length ten | Particles per packet | Smallest h gap for complete codes |
| ---: | ---: | ---: | ---: |
| 0 | 2 | 683 | — |
| 1 | 2 | 39,366 | — |
| 2 | 1,024 | 699,051 | 2 |
| 3 | 1,024 | 6,510,758 | 2 |
| 4 | 1,024 | 40,330,467 | 18 |
| 5 | 1,024 | 188,666,358 | 152 |

One program uses the original table to check every word through length ten. A separate program sorts the length-ten place-value sums. Larger preparations raise the physical cost, and can enlarge the absolute spacing of records. More particles alone do not guarantee better resolution. The ordinary value changes to (t+2)ⁿ and the population is (2(t+2)ⁿ+(t−1)ⁿ)/3.

This comparison deliberately changes the input packet. The observer reads an exact difference and performs ordinary arithmetic to recover the letters. The next question is whether an autonomous receiver can distinguish success from missed delivery and extract a useful relation under a fixed resource limit.
