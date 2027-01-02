# Can the last coin itself be the signal?

Experimental threshold test · [Merge controller](MERGE_DETECTOR.md) · [Verifier](signal_cost.py) · [Control](signal_orders.py)

**Yes, on unit signals with a known threshold T. Powers of two have a sharp type count in this model.** Start with no controller, fuel or stock. Each input is a single particle of the same type. Unary or binary reactions use only available particles. A particular species must become reachable with T inputs and must never be reachable with fewer. Count the input and flag types.

This is closely related to the established *flock-of-birds problem*. [Alexander Kozachinskiy](https://arxiv.org/abs/2110.12452) gives logarithmic bounds for 1-aware population protocols, where reaching a specified state witnesses a positive answer. Our count concerns positive flags in a consuming system with a promised maximum, without a requirement for every particle to agree. The doubling argument below is included to explain the local cost.

## A lower bound for any such reaction rules

Order the species by first appearance in one successful finite run. The initial type needs one unit to make. A newly seen type can be made by preparing separate copies of its at most two parents, then performing the reaction. Unused products can wait. There is no unique leader shared between these preparations. Thus the j-th distinct type can be made from at most 2^(j−1) initial particles. A flag that cannot be made early requires at least

    1 + ceil(log₂ T) types.

This proof permits several products per reaction, but no negative conditions or starting material besides the unit inputs. It is a reachability argument. It makes no efficiency claim about constructing the witness.

## An upper bound that works under every order

Allow a pair to merge exactly when the sum is another allowed denomination. Include all powers of two through the highest bit of T. Then include the running totals obtained by adding the other set bits in descending order. For 13 the denominations are 1,2,4,8,12,13. Each type is one species. Make the last one the flag.

The number of types is floor(log₂ T) plus the number of set bits of T. Every merge preserves value and reduces the number of particles by one. No partial input can signal. Suppose a full input stalls. At most one coin can equal or exceed the highest power of two in T. All smaller coins are distinct powers of two, since equal ones could merge. Their sum is too small to reach T by themselves. Thus the large coin is present and is a prefix of the chosen expansion, including possibly just the highest bit. The small coins are exactly the remaining bits. Unless the large coin is T, its next bit can merge. This proves completion.

The audit visits all 1,900 reachable multisets summed over thresholds one through 32. At T=2^k the two bounds coincide at k+1 types. This result charges an input as one unit. Replacing weighted arrivals by this stream, and preserving a separate record of which chamber they came from, are extra operations.
