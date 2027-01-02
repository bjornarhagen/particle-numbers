# One nine-position clock or two three-position clocks?

Experimental · [Four-light characterization](RING_FOUR_SIGNATURES.md) · [Five-light test](RING_UNIT_RETURN.md) · [Verifier](ring_two_clocks_table.py) · [Control](ring_two_clocks_table_check.py)

The five-particle bound for a nonsingular unit-return matrix is sharp. Here is a pair of deterministic associative models on nine named light types. They are finite examples of different ways to count.

* One clock adds positions modulo nine.
* Two clocks add each coordinate modulo three. Use the following names so that both clocks have the same opposite pairs.

| Name | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Two clocks | 00 | 10 | 01 | 11 | 12 | 21 | 22 | 02 | 20 |

The unit is 0. Only opposite pairs sum to 0, so G is the same permutation matrix in both cases. For either law, a specified parent can donate only when the partner is 0. With two zeroes its chance is p/2, with just the partner zero it is p. The next donation averages M and N therefore depend on the intermediate result only through whether it is zero. All three [four-light arrays](RING_FOUR_SIGNATURES.md) coincide. Every weight history from four or fewer particles can agree under the two laws, even with controlled starting labels and positions.

Now stack three copies of label 1 and put a unit on each of the next two sites. On one clock the stack returns 3. On two clocks it returns 0. The [unit stack formula](RING_UNIT_RETURN.md) gives the difference of the sixth derivatives at time zero, one clock minus two,

    3p α² κ⁴ / 8.

The two clocks return to zero after three equal inputs for every label, compared with only three labels for the single clock. Thus relabelling cannot turn one law into the other. **Five particles in a launch** and [five possible types](RING_HIDDEN_FAMILY.md) measure different things.
