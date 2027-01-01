# Can we keep the original product and detect completion?

Experimental · [Encoded transport](PREPARE_LENGTH.md) · [Order test](COMPLETION_ORDER.md) · [Verifier](product_conflict.py) · [Control](monotone_control.py)

**Under the six-weight rule, any fixed assignment of nonnegative packets to words that respects concatenation fails the completion test as soon as a word and its double are both legal.** An explicit interface can repair this. The repair requires the lengths and changes the stored split.

## The obstruction

In the [six-weight table](WEIGHT_COST.md) each basis square contains at least one copy of the original species. For nonnegative integer packets x, all cross terms are nonnegative and each diagonal multiplicity xᵢ² is at least xᵢ. Therefore

    x ≤ x·x     component by component.

Let E be an encoding with E(st)=E(s)E(t) whenever the inputs and concatenation are allowed. Then E(s) is a possible prefix of E(ss) in arbitrary arrival order, or they are identical. No valid completion code can allow this. It holds even if we give up all three scalar readings. The argument does not apply to arbitrary altered tables or to a range excluding all doubled words.

Nor can one append a fixed additional circuit of sums, products, copying and nonnegative constants to separate a comparable pair. Every such operation preserves the componentwise order, including when an unknown packet is used twice. A length-dependent relabeling falls outside this argument.

## A quantitative repair

Let dₙ be the [signed change to the A count](PREPARE_LENGTH.md) at length n. The order coordinate h changes by 2dₙ. Multiply two prepared packets of lengths i and j directly. The [triangular law](THREE_READINGS.md) says that this changes the product's A count relative to the original by

    (−1)ⁱ dⱼ + 2ʲ dᵢ.

Thus one more translation by dᵢ₊ⱼ minus this amount restores exactly the prepared encoding of the concatenation. The correction depends on lengths alone. The opposite change to B keeps all arithmetic values. There are enough particles for the specified translation since its endpoint is a valid packet.

For the allowed range nine through eighteen, two length-nine inputs give an A count requiring a decrease of 3,627,224,779,009. The program tests 2,048 pairs using integer counts. A second calculation tests monotonicity on 625 packets with four probes. The corrected result can be reused once lengths have been determined. The uncorrected product still has the right arithmetic values and cannot by itself serve as the new completion code.
