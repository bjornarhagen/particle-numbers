# How much does it cost to reconnect separately measured packets?

Experimental · [What is missing](RELATIVE_ARITHMETIC.md) · [Internal comparison](COMMON_REFERENCE.md) · [Verifier](reference_cost.py) · [Control](pool_orbits.py)

Suppose each of n packets was already read on its own. Thus each magnitude |hⱼ| is available. For additional tests allow a newly prepared expression to be read the same way. Reading only w would reveal nothing about these signs.

| Additional observations | Required number | Restriction |
| --- | ---: | --- |
| Pairwise sums chosen after seeing magnitudes | max(0,r−1) | r nonzero magnitudes |
| Pairwise sums fixed in advance | n(n−1)/2 | Any subset may be zero |
| Fixed expressions, with no bound on the input | n−1 | Includes large positive integer pools |
| One tailored pool on r≥2 unit magnitudes | One | At least 2^r−2 heavy particles in that pool |

A shared reference changes the experiment. It obtains the relations at acquisition time.

## Pairwise tests

A sum reveals agreement between two nonzero imbalances since their magnitudes are known. A connected tree suffices. Without a connecting edge a component could be reversed independently, even for adaptively selected pairs. A missing pair in a fixed graph fails when exactly that pair is nonzero.

## Fixed expressions

This is a real **phase retrieval** problem with signs. The classical complement property and bound of 2n−1 total magnitude readings appear in [Theorem 2.2 and Corollary 2.3](https://arxiv.org/pdf/2010.07058#page=2), following [Balan, Casazza and Edidin](https://arxiv.org/abs/math/0412411). We give the details because the particle counts here are integers, the pools must be nonnegative and we allow products as well as sums.

For the upper bound, in addition to the n individual readings take the n−1 pools with coefficients j^k for j=1,…,n and k=0,…,n−2. Every choice of n rows is independent. Expanding along the selected coordinate rows reduces this claim to nonsingularity of any square array of distinct powers at distinct positive arguments. A polynomial with m nonzero terms cannot vanish at m different positive points. Divide by its lowest power, differentiate and apply Rolle's theorem inductively. Hence the rows are independent.

If two vectors give the same magnitudes, at least n of the 2n−1 rows agree in sign or at least n agree after reversal, assigning zeros either way. Independence forces equality up to simultaneous reversal.

For the lower bound use Xⱼ=(K,K,K+hⱼ/2,K−hⱼ/2) with even integer hⱼ. Here u=v=0. For every fixed sum and product expression with exchange-invariant constants the imbalance is therefore a fixed integer linear combination of the hⱼ, independent of K. With fewer than n−1 extra rows select n−1 columns. There is a nonzero even integer null vector on those columns. Append a nonzero even last coordinate, then reverse the first n−1 signs. Both vectors have identical readings but differ by more than a global exchange. Take K large enough for both. The other three coordinates coincide on every test. This proves necessity even with products.

## Counting specimens as well as tests

For r unit magnitudes an output with H heavy particles gives at most floor(H/2)+1 absolute imbalances by parity. Need 2^(r−1) possibilities. The pool with coefficients 1,2,4,…,2^(r−2) followed by 2^(r−1)−1 attains the bound. Fix the last sign positive. The remaining binary subset then gives each even result from zero to 2^r−2 once. In contrast, a tree needs only 2(r−1) heavy inputs across its pair tests on pure B/C specimens. Preparation, dynamic measurements and storage still cost extra.

The verifier checks 8,788 square row selections and all signed vectors with entries from −2 through 2 through dimension six. The control checks 16,382 single-pool cases and the missing-edge examples through dimension nine. There is no noise guarantee for very uneven coefficients.
