# Remove associativity from the search

Experimental · [First screen](BLIND_TABLES.md) · [Mixing test](READER_GAP.md) · [Exact decision](drop_associativity.py) · [Independent enumeration](right_bath.py)

**Packet multiplication can depend on order and grouping while a positive reading of that packet keeps commutativity and associativity exactly.** In the larger search this occurs in 186 labeled tables. The result depends on what we required of the packets before counting.

## Keep the two layers separate

Keep the three species I,A,B and the supplied unit I. Pooling is addition. Each cross-packet pair contributes its specified output. Vary the twelve coefficients of AA, AB, BA and BB independently from zero through the cap. Filter only for one-step mixing on both sides. No commutativity, associativity, scalar weights or fixed output totals are required. Now test for a nonnegative reader preserving both scalar operations and sending I to one.

| Coefficient cap | All tables | Mixing | Admit a reading | Of these, associative | Commutative only | Neither |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,096 | 700 | 18 | 13 | 3 | 2 |
| 2 | 531,441 | 243,936 | 439 | 104 | 149 | 186 |

Every associative survivor in this particular grid also commutes. Exactly one success at each cap always returns a single particle per basis pair. Addition and the mechanics of pooling pair outputs already imply distributivity. Associativity and commutativity of the packet product remain genuine tests.

## An exact screen without choosing any weights

Use column packets. Let L be left multiplication by I+A+B. It is strictly positive on the mixing tables. Let w be its positive left Perron vector normalized at I. Any unital nonnegative arithmetic reading must equal w, since it would satisfy wL=w(I+A+B)w. This does not yet prove that w multiplies correctly.

For each basis right multiplier R take the columns v of RL−LR. For a true arithmetic reading wv=0. Conversely, if w annihilates all these columns then wR is also a left eigenvector of L for its top eigenvalue. By simplicity it is proportional to w. Testing at I fixes the factor to the reading of the right partner. Thus products are correct for every basis pair, and by bilinearity for every pair of packets.

The [integer subspace test](TABLE_CHANGES.md) applies verbatim to these new columns. Generate v,Lv,L²v and decide whether a strictly positive row annihilates their span. This yields an exact yes or no. No rounded eigenvector determines the counts. The separate check enumerates all tables in blocks, powers a different bath I+2A+3B on the right and tests every basis product numerically. It finds the same counts. Its smallest rejected maximum defect at cap two is about 0.0139 in that normalization.

## A first example

Set AA=AB=I+B and BA=BB=I+A. Exchanging A and B in a product changes which species appears. Yet their positive weights must agree because AB=AA and the weight of A is positive. Both count as the positive solution to x²=1+x. Thus AB and BA have the same scalar reading. The [history experiment](HIDDEN_ORDER.md) asks how much of the calculation can be recovered from the part the ordinary value discards.
