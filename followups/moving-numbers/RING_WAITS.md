# The reversal survives equal rates and a clock error

Experimental · [32-site example](RING_SMALL_LIGHT.md) · [Conditional signs](RING_SIGN_CHANGE.md) · [Verifier](ring_waits.py) · [Control](ring_waits_check.py)

Keep sites 0, 4 and 16, the independent fair headings and the matching rule. Now **every hop and every co-located pair reaction has rate one**. No fast reaction assumption remains. As before, take the probability of one remaining particle for III and subtract that for AAA.

| Nominal time | Gap at that time | Guaranteed interval with time error up to one unit |
| ---: | ---: | ---: |
| 8 | +0.001856 | [+0.00096, +0.00258] |
| 16 | −0.003673 | [−0.00497, −0.00229] |
| 32 | −0.012654 | [−0.01360, −0.01167] |

The sign survives over each whole window. The actual time must be common to the two hypotheses, or drawn from the same distribution independently of the path. Separate, label-dependent timing errors or stopping on an observed event have no such guarantee here. The earlier 2,600-launch decision used a much higher contact rate. Transferring that count to these smaller gaps would be unjustified.

## Keep failed encounters

Use a Poisson clock of rate six. For three particles there are three possible hops and three unordered pairs. A pair proposal only acts at a shared site. For two particles retain the same clock with unused proposals idle. Let gₖ be the conditional gap after k proposals. The program propagates twice the signed contrast scaled by 6ᵏ, keeping the [same two offsets and relative headings](RING_SIGN_CHANGE.md). At a shared site replace one idle contribution by the post-reaction contrast for each available pair. A parallel pair may transmit a heading. Opposite signs always give a fair survivor under either input. A second program keeps all labels and checks 44 exact conditional comparisons including coincident starts.

## Cover the intervals between clock settings

Compute the Poisson mixture on a mesh of step 1/6 using [integer means and rational enclosures](RING_SERIAL.md). Set all gₖ beyond the longest prefix to zero temporarily. This changes the result by less than 10⁻¹⁶ on all three windows, since the largest mean 198 bounds every omitted upper tail. The program checks |gₖ|≤M with M<0.02764 on the retained prefix.

For the truncated function G(t), twice differentiating the probability mass function gives

    G″(t) = E[gₖ ((k−6t)²−k)] / t²,    k distributed as Poisson(6t).

The absolute value is at most 12M/t by the mean and variance. Linear interpolation on an interval of length h has error at most h² sup|G″|/8. Enlarge the extrema at the mesh nodes by this error and restore the omitted tail. The displayed intervals are rounded outward. This is a bound for all times in each specified interval, with no time discretization in the movement rule.
