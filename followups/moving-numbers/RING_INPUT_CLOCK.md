# The same input frequencies can leave different traces

Experimental clock model · [Visible arithmetic](RING_SIX_READINGS.md) · [Eight-name table](RING_POSITIVE_EIGHT.md) · [Verifier](ring_input_clock.py) · [Control](ring_input_clock_check.py)

Feed a particle a sequence of independently scheduled contacts. Each new input, viewed on its own, is equally likely to be X₃ or X₄. **A later weight experiment can distinguish a repeated input from an alternating one. A change in the clock can erase the entire difference without changing the mean number of contacts.**

This uses the constructed N = 1000 table. Start with E. At each contact draw the output, keep it and discard the previous heading. The first input sign s is fair, with X₃ negative and X₄ positive. Keep the last input sign with probability (1+c)/2 on each next contact. Thus c = 1, 0, −1 give fixed, independent and alternating inputs. Use fresh independent preparations for the later ring experiment. The input correlations and the reset are supplied.

## Why the clock matters

Write b² = 1/498500. On the two real coordinates that multiply like a complex number, a contact maps

    (q,h) ↦ (−s b² h, s q).

In coordinates (q,bh) this is a quarter turn followed by shrinking by b. All other coordinates evolve identically in the three protocols because the two inputs agree there. After k contacts the expected h is zero. The expected q is zero for odd k and (−b²c)^(k/2) for even k, including q = 1 initially. Indeed the sign product at even k is a product of independent transition signs within consecutive pairs.

* With exactly two contacts, the mean q values for fixed and alternating signs differ by −2/498500.
* Choose one or three contacts with equal probability. The mean count is still two. Now the **whole source distributions coincide**. No later measurement on independent samples can recover the input correlation.
* For any independent clock, fixed and alternating produce different source laws exactly when the count has positive probability of being 2 modulo 4. Only those terms differ and they all have the same sign. Two contacts maximize the absolute gap among all such clock mixtures.

For a Poisson count of mean u, summing the exponential series gives expected q equal to exp(−u) times cos(bu√c) for c ≥ 0, or cosh(bu√(−c)) for c < 0. Even at c = 1 the first cosine zero requires u above 1,100. The prefactor is then below 10⁻⁴⁷⁷. It would be misleading to present the cosine as a readily observable oscillation.

## What the scale reads

Place the prepared source R at [Z][R][Z] with fresh fair headings. The [three-particle coefficient](RING_FOUR_SIGNATURES.md) is 10 + 2ρD(Z,R) at retention ρ. The change in D per unit change in q with other coordinates fixed is about −3892.851. The coordinate is small and its reading gain is large because of the chosen conversion. Their product is what matters.

At full retention the normalized coefficient for exactly two contacts is higher by 0.0312365 under fixed than alternating signs. With Poisson mean two it shifts from the independent baseline by about +0.0042274 for fixed and −0.0042274 for alternating signs. The code checks the full eight-label distributions at both endpoints against the two-coordinate calculation. These coefficients are not probabilities. This classical random experiment makes no claim about microscopic physics.
