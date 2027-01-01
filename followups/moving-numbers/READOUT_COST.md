# Is a complete history physically readable?

Experimental · [Six-weight rule](WEIGHT_COST.md) · [Population cost](EXACT_COST.md) · [Random looks](readout_cost.py) · [Substitution test](split_errors.py)

**At length twelve one exact species count recovers all twelve letters. A sensor sampling one A or B at random with replacement needs at least about 24 quadrillion looks just to distinguish the central two records at 90% average accuracy.** The physical meaning of access to a count matters.

Let N be the total population and T the combined count of A and B. For the [six-weight rule](WEIGHT_COST.md), the signed reading u equals N−2T and reads (−1)ⁿ on words. Thus T=(N−(−1)ⁿ)/2, known from the length. Then h=2·count(A)−T. The [binary inverse](WHOLE_WORD.md) uses h and n. For twelve letters N=310,970,271 and T=155,485,135. All 4,096 consecutive A counts from 77,740,520 through 77,744,615 occur. The calculation assumes a known length. A separate measurement of w always supplies it. Without that information some counts are ambiguous across lengths, for example one A can occur at length one or two.

There is essentially no protection against substitution. Replacing one B with one A moves 4,095 of the 4,096 cases to another valid word. In contrast, losing a single A or B flips the parity of the directly measured difference h. Detecting that requires measuring both species or rechecking the total. Losing a matched pair leaves h invariant.

## Readout models

The closest central cases have h=−1 and h=1. The [sampling bound](FIBONACCI_NOISE.md) for odd T requires s independent uniform looks among the A and B particles satisfying

    (1−1/T²)ˢ ≤ 0.36.

At length twelve this gives approximately 2.47·10¹⁶ looks. The bound is rounded and the detector has no identities or positions. A full scan with no revisits needs at most N inspections. Measuring only a normalized A fraction to guaranteed absolute error below 1/(2T) also works with known T. None of these costs are interchangeable.

Can a series of extra sums and products amplify the signal for that random sensor? [A processing bound](OBSERVER_LIMIT.md) addresses that question. A separate [matched-pair reaction](MATCHED_PAIRS.md) changes the measurement contract by bringing multiple particles together.
