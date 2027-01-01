# Can another particle make use of the stored difference?

Experimental · [Two versions of eight](INTEGER_MEMORY.md) · [Analyzer](reading_order.py) · [Program checks](same_view.py)

**A later ordinary answer cannot depend on the hidden split if the device uses only sums, packet products and decisions based on the same ordinary reading.** The split is physically present in the model. Access to it requires a measurement or operation sensitive to species.

## The obstruction

Assume the initial values in two runs agree under one additive, multiplicative reading. Feed both runs the same constant packets. A sum of matching values matches. A product of matching values matches, regardless of order or grouping. Every decision on these values follows the same branch. Induction proves equality of the visible trace for as long as the program runs. This includes programs with feedback, repeated use and a second packet acting as an observer. It assumes that timing, addressing, termination and population ceilings cannot branch on hidden counts.

For the emission rule, even choosing another real unital additive and multiplicative reader on all count packets cannot disclose the split of A and B. A zero weight for A would force B to have weight −c and then AB could vanish but BA=c+A would not. Thus AA=AB forces equal weights, including under the negative root.

## A reversible operation that crosses the boundary

Exchange the labels I and A and leave B alone. This is extra apparatus. Before exchange the two packets 2I+3A and 2I+2A+B both read eight at r=2. Afterwards the same detector reads seven and eight respectively. A second exchange restores the old packet if the measurement was nondestructive.

Let x have three counts and total s. With the ordinary measurement, then the I,A exchange and separately the I,B exchange on the original packet, the three readings obey

    yᵢ = r s − (r−1)xᵢ,
    s = (y₁+y₂+y₃)/(1+2r).

Hence the three perspectives recover every count for positive r>1. On fixed-length words with known identity and nonidentity totals, one exchange already suffices to recover the split. On general integer packets at integer r, the first two readings coincide on (r,r,0) and (0,0,r+1), so those two alone can fail.

The extra perspectives are not all arithmetic readings of the unchanged law. They move particles between species of different value. The inverse uses explicit arithmetic and multiple measurements. This distinguishes a hidden degree of freedom, a device that preserves it, and one that can use it to change a visible answer.
