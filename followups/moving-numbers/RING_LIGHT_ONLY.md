# Can the packets orient one another?

Experimental · [Four readings](RING_TRIPLE_STOCK.md) · [Relative arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](ring_light_only.py) · [Control](ring_light_parity.py)

**Yes.** With fair persistent headings and survivor memory we can drop all heavy reference stock. We can also go from three copies in a single preparation to two, provided we accept one common exchange of the names B and C and can prepare a joint comparison when needed.

## Separately

Prepare **2X+I**. Keep the same rates, independent uniform launch and four readings. The stock now weighs one. Empty input has initial weight one and is recognized immediately. For every other input the prepared size is odd and at least three. S₁ gives the light and heavy totals. S₅ gives the unordered heavy counts. In the [tie equation](RING_TRIPLE_STOCK.md), the two possible prepared A counts and the prepared heavy total are all even. The left side is odd and the right side even. Thus J₅ recovers the number of A particles uniquely.

With just 2X, singleton I and A both give zero fifth contrasts. The same is true with X+I. For X+I and 2X+I the extra I is ordinary weight one in either case. The number of copies matters.

## Jointly

Write h=b−c for the original packet. Choose any packet X with |h|>0 to set the positive sign. For another Y with nonzero imbalance we only need **one copy each**, in X+Y+I. The prepared size exceeds two. Its initial totals are known. The fifth survival contrast gives the prepared product bc, hence

    (h(X)+h(Y))² = (H(X)+H(Y))² − 4bc.

Compare this with the two candidate squared sums. Their difference in magnitude is 4|h(X)h(Y)|, strictly positive. All nonzero packets can be aligned with one chosen packet. Balanced packets need no comparison. This costs r−1 additional preparation types for r>0 imbalanced inputs. Each reading still assumes ensemble data.

## Consequence for arithmetic

Take X=2I+B and let Y be either X or 2I+C. Separate observations cannot tell the two possibilities apart. The joint squared sum is four or zero. The two ordered products both weigh 16, but their absolute heavy imbalances are three and one. The program reconstructs a common orientation for 6,561 pairs and checks their sums and products against the original table.

This combines the [earlier arithmetic criterion](RELATIVE_ARITHMETIC.md) with a different physical readout. We supply a light, copies, a memory rule, and the ability to mix particular inputs. Separate measurements cannot manufacture their missing relative sign. The table defines the static arithmetic. Dynamics allow an observation of one of its relationships.
