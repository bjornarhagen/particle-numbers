# Does memory reach an ordinary yes-or-no observation?

Experimental calculation · [Input clock](RING_INPUT_CLOCK.md) · [Deadline method](RING_BLIND_DEADLINE.md) · [Verifier](ring_input_deadline.py) · [Control](ring_input_deadline_check.py)

**Yes, at a cost.** Give each preparation exactly two fair input signs. Compare repeating the first sign with always switching it. The individual frequencies agree. Feed the resulting particle R into [Z][R][Z] on a five-site ring with fresh fair headings and full retention. Hop rate is one. Record whether the total weight has reached one by the deadline.

| Pair rate | Deadline | Fixed signs | Alternating | Necessary trials | Sufficient trials |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.01680979 | 0.01677763 | 206,205,641 | 588,301,395 |
| 8 | 1 | 0.14156565 | 0.14115256 | 9,186,695 | 26,209,496 |
| 8 | 4 | 0.73206084 | 0.73207694 | 9,766,209,797 | 27,862,840,181 |

The sign reverses between times 1 and 4 at rate eight. These are rounded event probabilities with rational bounds in the program. The launch bounds apply to independent repeats of the indicated single bit with each decision error at most 1%. They exclude the cost of preparing each R. The five deadlines and two rates in the verifier are a finite comparison. No optimality is asserted.

## How the calculation works

Only the first merger can affect directions before the last loss. For Z meeting R separate three possible responses. Choose a fresh heading, keep the Z heading or keep the R heading. Run the same finite chain with each response fixed for that contact. A Z with Z contact always follows the original half-tie rule. Combine the three probabilities with weights 1−D(Z,R)−D(R,Z), D(Z,R) and D(R,Z). The preparation is independent of the new headings and first-contact time. Thus the combination is exact even when R can itself be Z.

The verifier counts integer paths and bounds the omitted Poisson tail. The control compares all eight labels at both rates against a separate enumeration of shortest histories. It checks two failures too. The same three-particle setting cannot tell X₃ and X₄ apart if they are supplied directly. If the two contacts are replaced by an equal chance of one or three, the fixed and alternating signals coincide. The extra arithmetic interaction and the choice of clock both matter.
