# A rare mistake can change the mean even as its probability vanishes

Experimental kinetic model · [Alternating reference](COMMON_REFERENCE.md) · [Verifier](pivot_time.py) · [Control](rare_orders.py)

**With two original heavy particles, perfect selectivity gives a mean comparison time of 2.5. As the wrong contact rate tends to zero from above the mean tends to 3.75.** The probability of any wrong contact goes to zero. The rare runs take long enough to affect the mean.

## What the clock measures

Start immediately after selection. Stop at the last heavy encounter. Exclude selection, transport and the identity collector. Let H≥1 be the original heavy population. Each currently eligible matching partner has an independent exponential clock of rate one. Give each mismatching partner a clock of rate ε. Even a wrong collision uses the actual table, with the reference **first**, and sends products to the usual destinations for the current position. Thus the reference still flips. Reversing a mixed contact can change that assumption.

For ε>0 every sequence of 2H−1 encounters can finish and produce exactly H credits. The flag then certifies exhaustion even if the reported counts are wrong.

## Probability and waiting time are different tests

On the correct path, in position zero the matching and other counts are (k,k−1) for k descending from H to 1. In position one they are (k,k) for k from H−1 to 1. Thus the chance of an entirely correct path is

    ∏(k=1,…,H) k/[k+ε(k−1)] × (1+ε)^(1−H).

For ε=0.0001 and H=1,000 this is about 0.8194. This counts histories with no wrong encounter. Some wrong histories can still leave correct aggregate readings.

Write Jₙ=1+1/2+…+1/n and J₀=0. The exact zero-rate mean is J_H+J_(H−1). For each fixed H the positive-rate limit is

    J_H + J_(H−1) + (H−J_H)/2 + H−1.

Here is why. At any step with a match available, the waiting mean is at most one. Those contributions tend to their correct-path values. The remaining steps have no available match.

* A first mistake at (k,k−1) has probability ε(k−1)/k + O(ε²). Following only matches from then on runs out of partners in position one with **two** opposite particles left. The forced wait has mean 1/(2ε). After it one ordinary match completes the work.
* A first mistake at (k,k) has probability ε + O(ε²). Following matches leaves **one** opposite particle at the final step. Its wait has mean 1/ε.

At fixed H two or more mistakes made while a match was available have total probability O(ε²). Even conditional on any partner sequence the expected duration is at most (2H−1)/ε for 0<ε≤1, since winning identity and exponential waiting time are independent at each step. Those histories therefore contribute vanishingly little. Summing the single mistakes gives the formula. This is a fixed-H limit. It does not justify interchanging limits in size and selectivity.

| H | Mean at zero | Limit from above |
| ---: | ---: | ---: |
| 2 | 2.50 | 3.75 |
| 10 | 5.76 | 18.29 |
| 100 | 10.36 | 156.77 |
| 1,000 | 14.97 | 1,510.23 |

## Can redundant counts catch the mistake?

Take separate inputs B,B. Select C in the first AX room. The reference is now B. Let the other AX supply C at zero, the second X supply B at one and the first X supply B at zero. The two X bins now disagree. Even if we count the selector's original C as a minus vote, each AX vote is opposite its respective X vote exactly as expected. The wrong relationship passes that check.

For H=2 on these inputs the probability of a wrong relationship is 1−2/[(2+ε)(1+ε)]. At ε=0.000001 that is about 1.5 per million. The control sums all six labelled orders exactly. The verifier also checks the limit by rational recursion through H=20 at ε=10⁻¹⁰. Rare waits are precisely what short simulations can miss. No measured material rates or claim about nature enter this comparison.
