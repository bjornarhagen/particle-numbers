# Five particles suffice to agree on every nonnegative count

Experimental proof · [Which counts exist?](RING_COUNT_COMPONENTS.md) · [Weight formulas](RING_FOUR_SIGNATURES.md) · [Verifier](ring_count_measure.py) · [Control](ring_count_measure_check.py)

**Four particles per launch suffice to read any calibrated nonnegative character of a source. If two unknown tables agree on the weight laws up to five particles, their entire lists of nonnegative characters agree.** The bound does not grow with the number of names. The number of experimental settings and repetitions can grow.

Use finite associative commutative stochastic products with the same unit E. Assume the original motion, controlled labels, independent fair headings, known positive retention ρ and rates, sufficiently large rings and exact laws. A reading is unital, linear and multiplicative on distributions. We do not assume it is positive on every name.

For a [direct recovery procedure](RING_COUNT_DECODER.md) the observer does not need to know either candidate table.

## One calibration per character

Fix the first table and a reading c with positive support S, terminal group C and normalized positive vector v on C as in the linked classification. Extend v by zero elsewhere. Pick a in C. Write qᵃ(i) = ρ Dᵃᵢ for the probability that a supplies the heading against i. This row vanishes outside S since a product involving an outside name cannot return to S.

Multiply an unknown source R by v. After dropping outputs outside S the answer is c(R)v. Therefore

    c(R) = qᵃ(Rv) / qᵃ(v).

The denominator is at least ρ c(a) vₐ/2 > 0 by reading coordinate a of av and allowing for the half tie. The three-particle experiment [a][R][a] gives qᵃ(R). With v prepared independently, use

    L([a][R v][a]) = 76 + 4 qᵃ(R) qᵃ(v) + 4 qᵃ(Rv).

L is the normalized earliest derivative in the linked formulas. Randomizing the known input v is equivalent to weighting separate named experiments. No one launch returns a real number of unlimited precision.

## Two unknown tables

Four-particle agreement gives the same qᵃ(xv) on the second table for all named x. Thus the same ratio evaluates c on any specified input distribution there. Now put the product of i and j in place of x. We cannot directly prepare that unknown distribution, but the [three-input middle stack](RING_POSITIVE_FIVE.md) recovers qᵃ((ij)v) with five particles using the lower-order readings. It agrees on both tables. By linearity, the ratio on the second table gives c applied to its own product of i and j. By the first table's equation it equals c(i)c(j). So c is a character on the second too. Reverse the roles for the other inclusion.

The verifier checks 729 triple-product identities across four readings. The control counts short histories directly in fractional examples. With ρ = 3/5 the denominator using a = E falls from 1/10 to 1/16670 as the alternative reading falls from 1/2 to 1/5000 on one name. An exact positive denominator gives no uniform protection against errors. A [separate pair of tables](RING_FIVE_NEEDED.md) shows that five particles are necessary in the worst case.
