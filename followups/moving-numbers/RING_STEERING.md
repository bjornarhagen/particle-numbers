# Relative steering can replace absolute directions

Experimental control · [Timed launch](RING_TRIGGER.md) · [Copy lower bound](RING_SIX_COPIES.md) · [Verifier](ring_steering.py) · [Control](ring_steering_control.py)

Try a different motion rule. The two initial heavies share a single fair heading, hidden from the observer. Lights move fairly at each hop. In a light-heavy reaction, if the table changes the heavy species, **reverse its heading with probability p**. Otherwise continue. At heavy-heavy contact the new heavy gets a fresh fair heading. There is no permanent assignment of B or C to clockwise. Pair order remains fair.

The chosen initial correlation and the change detector are supplied. Absolute B versus C is irrelevant for all future weight histories here. Heavy-heavy contacts always make I, A and one heavy. A light changes either heavy species in exactly the same circumstances. At p=0 the coarse light and heavy process with headings closes. Redrawing the heading after every light-heavy reaction independently of type also closes it. Neither control transmits parity.

## A cost for imperfect steering

The [256-site protocol](RING_TRIGGER.md) applies in either common direction. Write x,y for its even upper and odd lower probabilities of weight below four. Even cannot reverse a heavy after successful light reduction. Odd reverses on the first light-heavy contact with probability p/2. The last stage relies only on a visible contact before any newborn motion. Thus replace y by py and keep x unchanged.

For k copies, the [shared toggle rule](RING_SIX_COPIES.md) gives the upper bound below. To see the lower bound, couple inputs differing at one light. Through light-light contacts their difference follows a single descendant. On its first heavy encounter the sign differs with probability p/2. Otherwise the two outputs agree after forgetting the absolute heavy species, which cannot affect the future. If that encounter never occurs there is no distinguishable change. Hence, for weight-only access under these rules, the worst error is at least the expression on the left. The right is achieved as an upper bound by the stated procedure.

    (1−p/2)ᵏ/2   ≤   best worst error   ≤   [1−(1−x)ᵏ + (1−py)ᵏ]/2.

| Chance to reverse on a change | Necessary copies for 1% | Sufficient |
| ---: | ---: | ---: |
| 1 | 6 | 6 |
| 0.98 | 6 | 6 |
| 0.95 | 7 | 7 |
| 0.90 | 7 | 7 |
| 0.50 | 14 | 14 |
| 0.25 | 30 | 31 |

At 0.25 there is a one-copy gap between these bounds. This model uses a shared starting direction and a rule about changes of type. The [independent fair-heading model](RING_HEADINGS.md) instead keeps the direction of a matching particle. Its fifth derivatives do not imply the parity bounds here.
