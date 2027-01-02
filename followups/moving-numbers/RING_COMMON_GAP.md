# When arithmetic keeps more than the observer

Experimental · [Fixed nine-dimensional reading](RING_FIXED_VIEW.md) · [Table comparison](RING_TABLE_EQUIVALENCE.md) · [Verifier](ring_common_gap.py) · [Control](ring_common_gap_check.py)

The agreement between arithmetic and observation in the ten-name example has a precise limit. For tables with identical weight histories on all named preparations, the strongest common arithmetic keeps **at least** as much as the weight experiments. It can keep strictly more.

Let I be the smallest ideal of the first algebra containing all pair differences between the tables. Any fixed linear map preserving both products into one arithmetic must kill every such difference, and hence I. Conversely discarding I makes the products agree. The resulting product is well defined since I is also an ideal under the other table, whose difference from the first always lies in I. The [equivalence test](RING_TABLE_EQUIVALENCE.md) puts I inside the invisible ideal K whenever the weight laws coincide. Equality requires I = K.

## A strict example

Extend each [five-name table](RING_HIDDEN_FAMILY.md) by three names A,B,Z. Every old name acts as identity on the new names. Every product between two new names returns Z. These rules are associative because every old product has mass one. The common ideal of differences is still just the line X₊−X₋. It is killed by the three new names. Seven arithmetic coordinates survive.

The difference A−B remains invisible. Old partners preserve either new name as donor, and two new partners give Z regardless of the choice between A and B. The two names have identical donor rows and columns. Their difference spans a second branch ideal of mass zero. The exact rank calculation finds six observable coordinates. A common arithmetic can keep A and B separate even though no weight test here can tell them apart.

## What if the tables themselves have different paths?

Take the [positive perturbation](RING_POSITIVE_FIVE.md) at ε = 1/10. Any common arithmetic must discard X₊−X₋ because a product changes by a nonzero multiple of this difference. With a fixed table the two labels have different donation probabilities against X₊. The three-site placement [R][X₊][E] can distinguish them. This reverse example violates the equal-history hypothesis above. It shows why making the same arithmetic work across candidates can sometimes discard testable evidence.
