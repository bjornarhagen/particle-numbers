# The cost of a separate receipt

Experimental · [Original ambiguity](LENGTH_OVERLAP.md) · [Same-packet alternative](PREPARE_LENGTH.md) · [Verifier](receipt_price.py) · [Control](tag_lists.py)

**For twelve possible lengths we can keep the original packets and add at most four extra particles if the receiver distinguishes two extra species.** One common end marker does not work when it can overtake the payload.

Use the unmodified six-weight writer and an agreed set of K positive lengths. Give the sender d≥1 separate species, contributing no weight to the original arithmetic. Each transmission may add at most B such particles. They can arrive before, between or after the ordinary particles. Require a nonempty packet and the [same exact completion guarantees](COMPLETION_ORDER.md).

The smallest possible worst-case B is the first integer satisfying

    binomial(B+d,d) ≥ K.

For necessity, take the nested chain A, AA, AAA and so on restricted to the approved lengths. The tags on that chain must all be distinct. Otherwise two full messages are comparable. The number of nonnegative d-tuples with sum at most B is the given binomial coefficient, by adding a slack count. This also covers tags chosen using the data.

For sufficiency list K different tag vectors by decreasing total, breaking ties arbitrarily. Give these to increasing lengths. For any two lengths, the shorter tag has at least one larger coordinate and the longer original packet has a larger total. No complete vector contains the other. At fixed length the original packets were already incomparable. The receiver accepts only an entire permitted vector including its tag. A zero tag for the longest length is legal since its ordinary particles are still present.

| Possible lengths | One extra species | Two | Three | Four |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 3 | 2 | 1 | 1 |
| 12 | 11 | 4 | 3 | 2 |
| 64 | 63 | 10 | 6 | 4 |
| 256 | 255 | 22 | 10 | 7 |

The second program enumerates all tag assignments until a feasible budget is found for chains of two to four lengths. The table counts individual tags, excluding their production, registration, clocks, storage and label discrimination.

A single identical closing token would suffice in a reliable ordered stream if it arrived strictly after the last payload and could never pass a lost particle. That changes the arrival contract. With unordered delivery a fixed token simply appends the same coordinate to both members of every ambiguous pair.
