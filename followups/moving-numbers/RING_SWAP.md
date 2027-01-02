# Randomly swap the two light inputs

Experimental · [Cubic response](RING_CUBIC.md) · [Score bounds](RING_SCORES.md) · [Verifier](ring_swap.py) · [Control](ring_swap_noise.py)

Use the five-site reflected launch with a directed heavy at zero, a supplied I and an unknown light. Put the unknown in slot 2 for a fair + sign or slot 1 for a − sign. The other light takes the remaining slot. Forget the common reflection. **Keep the assignment sign.** Score +1 or −1 according to that sign if the stopped weight is two, zero otherwise. The heavy, clock and movements are unchanged.

Under I the two slots are interchangeable and the score mean is exactly zero. This remains true under any errors attached to the slots independently of the assignment. Under A the mean is half the far-minus-near two-loss gap. With independent one-site errors of common probability e in [0,1/2] the [restricted cubic coefficients](RING_CUBIC.md) give a positive lower bound 2t. The error rate may vary before each fair assignment. Declare A for a sample mean above t. The second moment about t is at most the two-loss probability plus t². Divide the centered score by 1+t to apply the bounded [moment estimate](RING_SCORES.md).

| Clock rate | Threshold t, approximate | Sufficient trials for 1% errors |
| ---: | ---: | ---: |
| 1/5 | 0.000196136 | 71,843,580 |
| 1/2 | 0.000168605 | 36,052,840 |
| 1 | 0.0000975684 | 40,225,755 |

Use the exact threshold returned by the program. This intervention can restore a test at rate one even when a [single fixed assignment fails](RING_THRESHOLD.md). It requires random assignment and a record of the coin.

A common translation preserves the contrast. Independent uniform displacements erase it. A second fair, unrecorded decision to interchange the two occupied slots also erases it. The latter moves each light at most one site and leaves the heavy fixed. The errors are correlated. Knowledge of displacement size alone cannot justify the independent error model.
