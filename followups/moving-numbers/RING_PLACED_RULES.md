# Three known neighbours can replace five randomly placed lights

Experimental · [Random placements](RING_FIVE_RULES.md) · [Stochastic rules](RING_RANDOM_RULE.md) · [Verifier](ring_placed_rules.py) · [Control](ring_placed_rules_check.py)

Place three known labels at consecutive sites 0,1,2 on any ring with n ≥ 4. Give them independent fair persistent headings. Repeated launches of just four **mixed** triples identify the two-light output probabilities and a common positive heading retention p, given exact time laws. The cost is the ability to assign labels to particular sites. With at most two lights the reaction output can never influence a later weight reading.

## Why the middle site matters

Use f,g,q for the chances of output A from II, AA and a mixed contact. The chances that a specified first parent donates its heading to the survivor are

    a = p(1−f)/2 for II,   b = pg/2 for AA,
    c = p(1−q) for IA,     d = pq for AI.

Write s(x,y) for the corresponding entry when x is the donor candidate. For a word xyz let P be the probability of weight one. The first possible term is

    H(xyz) = 4 P⁽⁴⁾(0)/(α²κ²) − 10 = s(x,y) + s(z,y).

Two hops and two contacts are necessary. Both endpoints can hop inward first, in either order. There are then three choices of first contact. This contributes 2 × 3/4 = 3/2 after removing the rates. Otherwise an endpoint hops into the middle and reacts. A first hop from the middle would leave the last two separated by two steps. After an inward hop by x, either the outsider hops inward with chance 1/2 or the survivor moves toward it with chance (1+s(x,y))/2. The first inward hop itself has chance 1/2. Sum over both endpoints. The total is 5/2 plus the two donations divided by four. No diagonal can contribute at this minimum order.

| Labels at 0,1,2 | H |
| --- | --- |
| IAI | 2c |
| AIA | 2d |
| AII | a+d |
| IAA | b+c |

Read off c,d then a,b. Recover p = c+d, q = d/p, f = 1−2a/p and g = 2b/p. At p = 0 the reading loses all information about the table. If positive rates are unknown, one extra co-located pair calibrates them in principle. The probability of still having two has first derivative −κ and second derivative κ²+2ακ at zero, by the two possible departures and contact killing.

This is a finite-order identity. The verifier uses the full generator and the control separately enumerates shortest histories. Knowing an exact derivative differs from estimating it from noisy measurements.
