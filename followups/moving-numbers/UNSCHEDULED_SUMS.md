# When does a plan survive arbitrary encounters?

Experimental search · [Binary construction](SIGNAL_COST.md) · [Verifier](unscheduled_sums.py) · [Control](sum_schedules.py)

**Fifteen is the first threshold where the shortest scheduled sum needs fewer types than a merger that tolerates every order.** Count the starting unit and the final signal. The search covers all thresholds through 32 in this restricted model.

Supply T identical tokens. One reaction consumes two active tokens and leaves a single active token worth their sum. Exactly one type represents each allowed integer value. A proper subpopulation cannot make T. The question is whether all T units must eventually coalesce when every possible contact is allowed to compete.

## A six-unit trap

With types 1,2,3,6 a planner can build two threes and join them. But three independent pairs may make three twos. Then nothing can move. The equally small set 1,2,4,6 works under every order. The issue at six is how we choose the types.

At fifteen it is also their number. The six types 1,2,3,5,10,15 give a planned construction. The partition 5+3+3+3+1 has no allowable next pair. Other sets of six fail too. Seven types suffice. One working choice is 1,2,4,5,8,10,15 with all compatible pairs enabled.

## A finite obstruction test

Remove types that cannot be built. If each surviving denomination has one construction, **every partition of T into these denominations is reachable**. Build its parts independently using disjoint input units. Hence every partition into proper parts must contain a pair whose sum belongs to the set. This is necessary even if we are free to select only some compatible reactions. It is sufficient when all compatible sums are enabled because each event reduces the number of coins.

List candidate sets in ascending order, appending one sum of two earlier entries at each step. This is the classical [addition-chain problem](https://oeis.org/A003313) for scheduled plans, with the starting unit included in our type count. The extra partition test handles the unscheduled case. The verifier rejects a branch only if repeated doubling cannot reach the target in its remaining steps. It stops at the [known binary upper bound](SIGNAL_COST.md).

| T | Types with a plan | Types for every order |
| ---: | ---: | ---: |
| 15 | 6 | 7 |
| 23 | 7 | 8 |
| 27 | 7 | 8 |
| 30 | 7 | 8 |
| 31 | 8 | 9 |

These are all the differences through 32. An independent subset search for thresholds through 14 checks the partition criterion against complete reachable-state enumeration. No large-target extrapolation is needed for the finite claims.
