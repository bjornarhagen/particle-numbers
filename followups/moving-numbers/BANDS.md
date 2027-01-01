# A zero that still moves in a second calculation

Experimental · [Connected path](HANDOFF.md) · [Replay](bands.py) · [Polynomial check](spacing.py)

**The first answer can contribute to both AB+C and ABC during one run.** Write zero as an empty packet or as 2+x evaluated at −2. Substitute either one in any input. Every signed result stays the same. Evaluation at 1 can still see the extra three units.

## Where the five readings come from

For payload degrees at most e, put m=3e+1. Before launch each sender independently adds a marker. A and B add xᵐ, C adds x²ᵐ. Feed the marked inputs to the [three-input apparatus](HANDOFF.md) with degree bound 2m and capacity enlarged to include the markers.

    (A+xᵐ)(B+xᵐ)(C+x²ᵐ)
      = ABC + xᵐ C(A+B) + x²ᵐ(AB+C) + x³ᵐ(A+B) + x⁴ᵐ.

All five bands are disjoint. In this fixed equally spaced design m is minimal for separating the full degree ranges. The lowest band can occupy every exponent from zero through 3e. If m≤3e the next band can overlap it. This does not exclude other designs or decoding by solving simultaneous equations.

Shift each band back to zero and evaluate at the chosen integer. This is a fixed linear reading of the final snapshot. For example A=1, B=x, C=1+x at −2 give 2, 1, −3, −1, 1. The final 1 comes from the three markers. It checks only that band.

| A | B | C | AB+C at −2 | ABC at −2 | AB+C at 1 | ABC at 1 |
|---|---|---|---:|---:|---:|---:|
| empty | x | 1+x | −1 | 0 | 2 | 0 |
| 2+x | x | 1+x | −1 | 0 | 5 | 6 |
| 1 | x | empty | −2 | 0 | 1 | 0 |
| 1 | x | 2+x | −2 | 0 | 4 | 3 |

The signed and alternate readings come from the same positions. Their compatibility is explained by polynomial evaluation. At 1 and −2 they necessarily agree modulo three.

## Failure and cost

With A=1, B=x, C=1+x, move the third input and its reading 15 ticks earlier. The first three signed bands still give their intended answers, while the last two give 3/2 and 1/2. At 30 ticks early even the first band is wrong. The earlier sample sees a partial history of the first encounter. Testing only one favorable output could miss the failure.

For degree-one payloads the tested apparatus uses 6,993 masses, 142 ticks and a position grid with denominator 406121 × 2143630232101. Substituting 1 or 3+x for each input yields eight launches with the same signed row and six different alternate rows. An additional polynomial-only check covers 729 triples and tests spacing separately. Neither a natural physical scale nor an efficient implementation follows from these selected parameters.

Markers, spacing, timing and observation weights are deliberate. The common evaluation survives a change of spelling and one connected multiplication. The way the third operand enters still differs from that of the first two.
