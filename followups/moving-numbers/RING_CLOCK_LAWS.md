# A sign at the same time is weaker than a usable test

Experimental · [One common clock](RING_WAITS.md) · [Verifier](ring_clock_laws.py) · [Control](ring_clock_laws_check.py)

Keep the 32-site test. Three copies of one unknown light start at sites 0, 4, 16 with independent uniform signs. All hop and reaction rates are one. After a contact keep a matching parent's direction, choosing fairly between ties. Record just whether the weight has reached one by the deadline.

The earlier calculation guaranteed a sign for the probability difference throughout three time windows. A new question is whether I at **one** unknown time can match A at **another**. It can, in all three windows.

| Window | I probability from start to end | A probability from start to end |
| --- | --- | --- |
| 7–9 | 0.007111 to 0.021585 | 0.005983 to 0.019177 |
| 15–17 | 0.059219 to 0.068514 | 0.061587 to 0.073402 |
| 31–33 | 0.176011 to 0.189429 | 0.187724 to 0.202986 |

These endpoints are rounded. In each row the two exact intervals overlap strictly. Weight only decreases, so its chance of reaching one is monotone in time. The process has bounded rates, so its probabilities are continuous. Some fixed time on each side gives exactly the same Bernoulli distribution. More independent repetitions of this binary test cannot resolve that ambiguity. The conclusion is for a chosen single window and an unobserved time. It does not apply to the full histogram, a known clock, or a joint collection of windows constrained by a common offset.

## Compute both probabilities

Use the [rate-six proposal clock](RING_WAITS.md) and two offsets. Each of the three particles and three unordered pairs gets one proposal slot. A pair proposal away from contact is idle. After a merger keep two hop slots, one contact slot and three idle slots. In the two-particle recursion S is the probability of reaching weight one for parallel headings, P the corresponding value for a positive-heading particle followed at a given forward distance by a negative-heading particle.

Transform each initial sign triple so the first two signs are positive. For a meeting of equal signs, II keeps that direction, so choose the appropriate S or P entry. AA draws a fresh sign, giving the average of the two possibilities. A meeting of opposing signs gives that average under both labels. Sum over the eight starts, reflecting the positions with the signs.

The computation floors probabilities in units of 10⁻¹⁵. Each stochastic update is nonexpanding in maximum absolute error. Local rounding costs less than two units, including the possible half-sums and final division, giving at most 2k units after k proposals. Combine with the [Poisson enclosures](RING_SERIAL.md) and allow the whole omitted mass as error. Each returned interval is narrower than 10⁻⁹. The control checks against the labelled generator with no rounding for 156 cases.
