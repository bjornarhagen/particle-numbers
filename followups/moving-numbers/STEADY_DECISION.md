# What if the answer may change?

Experimental · [Positive flag obstruction](FINISH_CONTRACT.md) · [Verifier](steady_decision.py) · [Control](early_race.py)

**A two-state controller eventually gives the right answer for arbitrarily many requests. Latching its first positive answer can be very wrong.**

Supply n obligations Q at launch and up to n receipts D, each allowed arbitrary finite delay or permanent loss. These are extra resources. Start one controller at F (free). Use just

    F + Q → H
    H + D → F

Here H means holding one request. Each reaction spends an obligation or receipt. With no more deliveries, every maximal run ends in F exactly when all n receipts have been processed. Otherwise it ends in H with no receipts left. The genuine empty case stays F. The numerical burden moved into the number of Q particles and their reliable preparation. No counter is needed to choose the next transition.

Even when one receipt will never arrive, F can appear repeatedly. A finite period of F need not mean completion. This distinction between eventual output and the time one may safely act on it matters in [stable chemical computation](https://arxiv.org/abs/1204.4176). The controller here is a small comparison for these inputs, with a separate acceptance rule.

## How often would a latch err?

While F, suppose each remaining Q binds at rate κ and a latch fires at rate λ, with independent exponential waits. Ignore alarms after all requests are served. With all n receipts eventually supplied, or with exactly one missing, the probability of at least one premature latch is

    1 − ∏(j=1,…,n) j/(j+r),    r=λ/κ.

Each of the n free periods with work remaining must win its own race. Waiting in H is harmless for this error. With one missing, the last successful bind leaves H permanently. The same product follows even if receipt timing changes, provided future binding and latch races remain independent at the stated rates.

At r=0.01 the early risk grows from 0.99% for one request to 7.20% for a thousand and 13.40% for a million. For any fixed r>0 the product tends to zero since the sum of log(1+r/j) diverges. This limitation concerns a simple extra latch. It imposes no general lower bound on richer timers. The verifier visits 117,777 states across loads through 32. The second program checks 2,580 risks by exact recursion including larger losses.
