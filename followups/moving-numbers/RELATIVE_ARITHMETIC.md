# What arithmetic survives the loss of the labels?

Experimental theorem in the [binary table](THREE_READINGS.md) · [Physical readout](COMMON_REFERENCE.md) · [Verifier](relative_arithmetic.py) · [Control](expression_signs.py)

**Losing the names B and C once is harmless for this arithmetic. Losing them separately on each input can change a prediction.**

Take L=2I+B and R=2I+C. In isolation both have weight four and an unordered heavy split {1,0}. Compare two experiments on independently supplied inputs.

| Inputs | Sum | Ordered product | Product weight | Absolute heavy imbalance |
| --- | --- | --- | ---: | ---: |
| L,L | 4I+2B | 5I+A+4B+C | 16 | 3 |
| L,R | 4I+B+C | 5I+A+2B+3C | 16 | 1 |

A common reference detects whether the original heavy particles agree. It need never identify which is B. The two products cannot be turned into each other by exchanging B and C.

## An exact criterion

For X=(i,a,b,c) write w=i+a+2b+2c, u=i−a, v=i+a−b−c and h=b−c. These coordinates determine X. In particular b+c=(w−v)/3. All four add. The first three multiply, and the last satisfies

    h(XY) = u(X)h(Y) + h(X)v(Y).

Consider any expression F in sums, ordered products, and constants unchanged under the B/C exchange. From individually measured inputs the first three coordinates are known. The last is a linear combination h(F)=Σ λⱼ hⱼ with known integer coefficients. This follows by induction using the displayed rule. Repeated occurrences of a variable share its sign, so combine their coefficients first. A simultaneous exchange reverses every h and leaves all other coordinates alone.

Independent readings give |hⱼ|. They predict F up to exchange **exactly when at most one λⱼ|hⱼ| is nonzero**. If two or more contribute, choose their signs so all terms agree. Flipping just one strictly reduces the absolute sum. With two separate inputs the product criterion is u(X)v(Y)h(X)h(Y)=0. If X is used twice, it is a single variable and there is no independent flip.

## What has to be remembered?

The matrix G with entries hⱼ hₖ contains exactly the relational information needed on top of w,u,v. It gives |h(F)|²=λᵀGλ. Conversely single inputs and pairwise sums reveal every entry via

    2Gⱼₖ = |hⱼ+hₖ|² − |hⱼ|² − |hₖ|².

Consequently any summary predicting every such observation must distinguish different G. Storage need not be quadratic. Choose one nonzero h as positive and store the others relative to it. For r nonzero imbalances with fixed magnitudes, exactly 2^(r−1) distinct cases remain if r≥1, and only one if r=0. The [joint experiment](COMMON_REFERENCE.md) obtains these relative signs through actual comparisons.

This defines an arithmetic of **joint** descriptions. Collapsing each packet separately to an unordered pair fails even for addition. The ordinary positive reading w remains valid throughout. It does not by itself decide the extra relationship. Neither the table nor the measurement rule follows from this identity alone.

The program checks 6,561 pairs, of which 1,440 products are ambiguous under separate exchange. The control checks 4,096 signed evaluations of (X+Y)(XZ+Y), with X and Y repeated.
