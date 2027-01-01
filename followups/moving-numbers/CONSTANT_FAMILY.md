# Which part of the rule selects the constant?

Experimental · [First table](HIDDEN_ORDER.md) · [Whole numbers](INTEGER_MEMORY.md) · [Parameter sweep](constant_family.py) · [All short fixed trees](fixed_trees.py)

**A positive reading is forced once we choose the emission count c. Increasing c above three adds no more recoverable states for a fixed grouping of twelve letters.** It can still increase the physical cost dramatically.

Keep I as identity. For nonidentities emit c copies of I and one particle opposite to the left input. For positive integer c this mixes on both sides. An arithmetic reading must give A and B the same positive weight r since AA=AB. Either square imposes r²=c+r. Thus

    r=(1+√(1+4c))/2.

The other root is a signed reading. The positive one is an integer m precisely for c=m(m−1). At c=0 the positive solution is one, the nonidentities never emit I, and mixing fails. An additional reading can then assign zero to both nonidentities.

## Change the rule before counting

For n letters, write Pₙ for the number of identities and Tₙ for the number of nonidentities. In any tree Pₙ=c Tₙ₋₁ and T₀=0, T₁=1, Tₙ=Tₙ₋₁+c Tₙ₋₂. To see independence of grouping even at integer r, take the pair of coefficients in the formal associative ring with relation X²=X+c. Packet multiplication projects exactly onto that pair. Evaluating at r comes later. T is a [Lucas sequence](https://mathworld.wolfram.com/LucasSequence.html) with parameters (1,−c).

| c | Positive weight | T₁₂ | Most packets with one fixed tree of 12 letters |
| ---: | --- | ---: | ---: |
| 1 | Golden ratio | 144 | 145 |
| 2 | 2 | 1,365 | 1,366 |
| 3 | (1+√13)/2 | 6,160 | 1,536 |
| 6 | 3 | 105,469 | 1,536 |

## Why the capacity stops increasing

In left-to-right evaluation, from a copies of A at length n−1 the new A count is Tₙ₋₁−a or Tₙ−a. At c=1 or 2 the [Fibonacci](FIBONACCI_MEMORY.md) and [Jacobsthal](INTEGER_MEMORY.md) interval arguments give all Tₙ+1 counts.

For c≥3 the length-four counts are {0,1,c,c+1,2c,2c+1}. At every subsequent step c Tₙ₋₂>Tₙ₋₁, so the two translated reflections of the previous set are disjoint. The difference is c²−c−1 at length five and c²−2c−1 at length six, both positive, and follows the same recurrence. Hence the exact count is 3·2ⁿ⁻³ for n≥4.

This is optimal over every fixed grouping. Each pair of sibling leaves loses its right letter. A tree other than the left comb contains a node with an internal right child. If that node has a left leaf, the whole right split is invisible because the left leaf contains no identities. This loses at least two letters. If both children are internal, each contains a sibling leaf pair, again losing at least two letters. Such a tree has at most 2ⁿ⁻² packets. For c=1,2 the left comb already attains the full count bound. The second program checks every shape through length eight.

These are results under one specified family of integer emissions. They explain the constants within the model. They give no evidence for a physical choice of c, and they put no such upper bound on changing the tree itself.
