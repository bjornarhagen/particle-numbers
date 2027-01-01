# The same effect with ordinary whole numbers

Experimental · [Golden rule](HIDDEN_ORDER.md) · [Integer search](integer_memory.py) · [Literal expansion](integer_emission.py)

**Twelve inputs, each worth two, give 4,096 under a single ordinary reading. They reach 1,366 different packets even when evaluated in one fixed order from the left.** The golden ratio was a consequence of one collision table. We can change the table and keep the distinction between arithmetic and history.

## Change the emission

Keep the identity I and the rule that a nonidentity meeting another nonidentity returns the opposite species of the left input. Change the number of emitted identities from one to two.

    AA = AB = 2I+B
    BA = BB = 2I+A

As before AA=AB forces equal positive weights for A and B. Their weight r must satisfy r²=2+r, giving r=2. Direct verification proves the reading p+2(a+b) on a packet of p identities, a copies of A and b of B. At the larger [coefficient cap](DROP_ASSOCIATIVITY.md), exactly 86 mixing tables work for weights (1,2,2), including 48 that neither commute nor associate. We selected this one to change a single design feature of the earlier rule. This comparison was deliberate.

For example (AA)A gives 2I+3A and A(AA) gives 2I+2A+B. Both read eight. A and I+I themselves have the same value two, yet multiplying each on the right by A gives different packets of value four. The observer works even when the inputs have different representations.

## Count the hidden states

For a left-to-right product of n letters, let Jₙ count the nonidentity particles. Each additional letter changes (p,t) into (2t,p+t). Hence

    J₀=0,   J₁=1,   Jₙ=Jₙ₋₁+2Jₙ₋₂=(2ⁿ−(−1)ⁿ)/3,    pₙ=2Jₙ₋₁.

These are the classical [Jacobsthal numbers](https://mathworld.wolfram.com/JacobsthalNumber.html). They take the place of the Fibonacci numbers. Their appearance follows directly from the output count.

If all A counts at length n−1 are reachable, appending B gives every count from zero through Jₙ₋₁. Appending A gives every count from 2Jₙ₋₂ through Jₙ. The two intervals overlap or touch at consecutive integers because |Jₙ₋₁−2Jₙ₋₂|=1. The base case has both zero and one, proving exactly Jₙ+1 packets. The limiting capacity is one bit per input, despite an irrecoverable second letter and other collisions.

At length twelve the 1,366 states have 1,366 identities and 1,365 nonidentities. They occupy a small part of the **2,100,225** nonnegative integer packets that read 4,096. For each total t from zero to 2,048 the identity count is forced and t+1 splits are possible. Reaching a packet by the specified process and merely having the same value are different conditions.

The experiments use nonnegative integers. Extending counts to signed integers preserves both polynomial laws and permits subtraction component by component. Negative populations need a separate physical interpretation. Division is outside this experiment.
