# List all nonnegative real ways to count

Experimental derivation · [Unique count criterion](RING_UNIQUE_COUNT.md) · [Verifier](ring_count_components.py) · [Control](ring_count_components_check.py)

Suppose we assign a nonnegative real value to every kind of particle, read a mixture by its average value, give the unit E value one and require the expected value of every product to be the product of its input values. An assignment like this is a nonnegative character. **Once we specify which names receive a positive value, there is at most one such assignment.** The table itself tells us which choices work.

This assumes a finite commutative associative stochastic table with a unit. Individual outcomes need not respect the assignment. It applies to their average. Ordinary count assigns one to every name.

## Test the support first

A set S of names is the positive support of a reading exactly when it contains E and

* every pair inside S has some chance of an output inside S,
* any input outside S forces the output outside S.

Necessity follows from the multiplication equation and nonnegativity. For sufficiency, draw an arrow from i to k if some partner of i can produce k. Every name reaches itself by E. Two steps of reachability can be compressed into one by associativity and positivity.

Within S group names which can reach each other. There is a unique terminal group C, one which cannot reach any other group in S. Indeed any two names in S have a common successor in S by their product. In particular distinct terminal groups would be impossible.

Discard outputs outside S. This is consistent under multiplication because they cannot return. Restrict multiplication by each name i to the columns and rows in C, obtaining a nonnegative matrix Lᵢ. These matrices commute and satisfy LᵢLⱼ = Σₖ Tᵢⱼ(k)Lₖ. Their sum is strictly positive by mutual reachability. Its positive Perron vector v is unique after normalizing the entries to sum to one. Commutation forces Lᵢv = cᵢv. Here cᵢ is positive exactly on S by the two support tests. The matrix equations give a reading with c_E = 1. Any other reading with this support is positive on v. Applying it to each i times v forces exactly the same cᵢ.

## Enumerate without searching every subset

Use the mutual-reachability groups of the full table. Keep a group C if some product of two members has positive probability of returning to C. Its support S consists of all names reaching C. Names outside S cannot return. If x and y reach C, each can reach a specified member of a returning pair. Multiply these two paths and regroup as (xy) times a mixture of their partners. Some output of xy must then reach C. Also C is terminal within S because any successor in S can reach it again. Conversely any valid S is recovered from its terminal group this way. Thus there are at most as many readings as names.

In the verifier, a three-name table has readings (1,1,1) and (1,b,0). Take two independent tables with b = 1/2 and 2/3. Their nine-name product has exactly four readings. They assign 1, 1/2, 2/3 and 1/3 to the same paired input. The control checks all 94 labeled four-name commutative deterministic tables with the fixed unit that satisfy associativity. They give between one and four readings.

## Relation to earlier mathematics

This is a specialized finite argument related to [Kildetoft and Mazorchuk, Special Modules over Positively Based Algebras, Corollary 23](https://ems.press/content/serial-article-files/26333#page=20). They classify special modules using idempotent two-sided cells. The groups here use the corresponding reachability idea in a commutative stochastic setting. The proof above only uses finite matrices and the [Perron theorem](https://web.stanford.edu/class/msande310/lecture03.pdf). We make no priority claim. The next observational question is how a scale could determine those readings.
