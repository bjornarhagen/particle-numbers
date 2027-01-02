# The sign can reverse before the signal disappears

Experimental · [Delay geometry](RING_DELAY_GAP.md) · [Verifier](ring_sign_change.py) · [Control](ring_sign_change_check.py)

Take the **instantaneous-contact limit** with independent fair initial headings and three copies of one unknown light. Put them at 0,d,n/2. Let G be the probability of weight one under III minus that under AAA. These values are rounded from enclosing intervals narrower than 10⁻¹⁴.

| Sites | d | At n/4 | Four time units later | At n/2 | At n |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0 | 0 | 0 | 0 | 0 |
| 32 | 4 | +0.014178 | +0.012090 | −0.007250 | −0.047134 |
| 32 | 8 | +0.002109 | +0.003844 | −0.004219 | −0.048777 |
| 64 | 4 | +0.024706 | +0.031776 | −0.004747 | −0.035462 |
| 64 | 8 | +0.007640 | +0.012418 | −0.004066 | −0.040073 |

At d=0 the first instantaneous encounter happens before any movement. The retained direction and the new draw have the same fair law independent of the outsider. The contrast vanishes for all times. At positive separation there can be an early advantage for I, a later one for A and eventual convergence to weight one under both inputs. A single clock can miss the effect even at finite time, by continuity.

## Exact comparison

Use a rate-three proposal clock. While three lights remain, each proposal moves one of them, chosen uniformly. With two left one proposal in three is idle. Scale by three per step to work with integers. Maintain two arrays for probabilities of completing from two particles with parallel or opposing directions. For three particles keep two offsets and whether the third sign agrees with the first two. Permute particles and reflect their positions together with their signs. Reflecting only signs gives wrong values at asymmetric placements. The literal control caught this error in the first calculation.

On the contact boundary compare keeping one of the parent signs with drawing a fresh one. Opposite signs give zero difference. For matching signs the difference is half the gap between the two remaining-pair probabilities. Average over all eight initial sign choices. The [Poisson weights](RING_SERIAL.md) are rounded down and the omitted mass is added in both directions. The control checks 52 exact conditional gaps against the full labelled recursion.

## A limiting regime

For even n tending to infinity let d be the nearest integer to n^(3/8) and observe at n/4+n^(5/8). Use instantaneous reactions. The deviations of the four rate-one clocks are at most n^(9/16) with probability tending to one, by the same exponential estimate or the martingale second moment bound. The same-heading gap travels distance d before 2n^(5/8) with probability tending to zero by the second moment bound on its maximum. The [late tail](RING_MERGE.md) at n/8 is O(n^(−1/8)). Thus, with probability tending to one, the corner inequalities of the [finite argument](RING_DELAY_GAP.md) hold. The weight-one probabilities tend to **3/8 and 1/4**, giving G→1/8. The exponents are convenient choices satisfying strict scale separations.

The limit takes a growing ring and a growing observation time together. At any fixed ring size the infinite-time gap is zero. These two statements concern different experiments.
