# When does an ordinary product help a reading?

Experimental · [Fresh comparisons](FRESH_SPLITS.md) · [Joint arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](probe_cost.py) · [Control](probe_envelope.py)

**Multiplying on the right helps some inputs. Moving the same probe to the left removes the advantage in this test.** The ordinary numerical cost of those two preparations is equal.

Take Y to be one B or one C with independent fair choice on each trial. Its orientation is unrecorded. Use the ordinary product with P=I+Y before the exposure. In the [arithmetic coordinates](RELATIVE_ARITHMETIC.md) of the binary table, write u=i−a, v=i+a−b−c, h=b−c. Then

    h(XP) = ±u,   h((X+I)P) = ±(u+1),   h(PX) = h ± v.

This follows from u(P)=1, v(P)=0 and h(P)=±1. The physical readout treats an overall exchange the same either way. The right product converts the light difference into a heavy difference without requiring an absolute label. The left product does not do that. These products multiply the prepared weight by three. Forming each product is an additional operation, with copies and all pair outputs supplied. The calculation counts prepared material and excludes the machinery and time for that conversion.

## Finite comparison

Use the same 124 pairs, clock, one-shot stopped weight, and conservative 1% likelihood bound as [before](FRESH_SPLITS.md). The operative baseline in the last columns is the cheaper of raw and single balanced stock for that particular known pair. Comparing to this choice is intentionally demanding. No universal sensor can choose it without knowing more about the task.

| Probe | Beats raw by weight | Beats stock by weight | Beats cheaper by weight | Beats cheaper by number of prepared particles |
| --- | ---: | ---: | ---: | ---: |
| XP | 49 | 74 | 26 | 27 |
| (X+I)P | 45 | 68 | 18 | 20 |
| PX | 42 | 0 | 0 | 0 |

No product won against the cheaper baseline when reduced to a single bit indicating whether any weight drop occurred before the clock. In fact PX has identical first-drop laws on both alternatives in every case. For the right product u changes by two between the alternatives. At u=−1 the two values have the same magnitude, so even the right product loses that first-drop contrast in 12 cases. Shifting moves the set of 12 cases. Here the whole stopped weight can still differ because later events use the light split.

The verifier computes lower endpoints by rounding probabilities down at each stage with 32 decimal places. All combination weights are nonnegative and the missing mass bounds each upper endpoint. Outward bounds on the affinity use integer square roots. Both endpoints give identical rounded trial counts in every nondegenerate comparison used. The control checks 1,488 algebraic identities and 48 exact smaller laws. This is a test on the frozen comparison set and one selected exposure policy, with no optimality claim.
