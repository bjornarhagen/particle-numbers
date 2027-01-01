# How short can the bounded disagreement test be?

Experimental finite certificate · [The two programs](CHAIN_TEST.md) · [Reachable prefix](witness_depth.py) · [Independent product bound](support_scan.py)

**Depth 26 to separate the two scalar readings by one quarter and depth 28 to disagree by one are optimal under a specific gate budget.** These lower bounds require the sole input e, unrestricted reuse, only binary addition and multiplication, and every packet coefficient kept in [−1,1]. Extra inputs, negative constants and other operations change the problem.

Keep the [two laws](SPLIT_READERS.md) with m=12 and t=1/4. Under A all reachable packets have nonnegative integer coefficients. The constant term is always zero. Every other coefficient is zero or one by the range restriction. Evaluating at t gives a number in [0,1/3). The scalar prediction is the same program applied to t. It is at least the measured reading, since discarded coefficients are nonnegative. Under B that prediction is exactly the second reading. Thus an upper bound on the discrepancy under A also bounds separation on any program admitted by both.

## Exact finite prefix

For each packet reachable by depth h keep its largest scalar prediction. Initialize e at depth zero. Retain prior entries and combine every unordered pair, separately under addition and multiplication. Reject a result outside the cube. For a fixed packet pair, larger predictions can only improve the next prediction. Reuse makes the two maximizing histories available together. Induction therefore gives an exact maximum. No scalar restriction is needed for this lower bound.

The numbers of packets through depths one to five are 2, 5, 18, 123 and 1,546. Put c=4⁻¹². The greatest discrepancy at depth five is (15061/4096)c, strictly below 4c. The code stores coefficients in base 16. A product of two admitted inputs has at most eleven contributions to a digit, so ordinary integer multiplication cannot carry between coefficients. At depth h the common scalar denominator is 4 raised to 2ʰ.

## Extend to all later depths needed

Separately enumerate every possible pair of the 2,048 binary supports, even those not reached at depth five. The independent implementation uses shifted bit sets. Reject overlapping surviving terms of a convolution. There are 186,797 admissible unordered products, including zero. The greatest local defect is

    (5417561/1048576)c < (31/6)c.

If the prior discrepancy is strictly below u c, an addition stays below 2u c. For a product expand the predicted values as measured values plus errors. The two linear terms together contribute at most (2/3)u c, the cross term at most (u c)² and the discarded part less than (31/6)c. The verifier checks exactly

    (2/3+u c)u + 31/6 < 2u

at each u=2^(h−3) for h=5,…,26. Retaining an old state also respects the doubled bound. The gap at depth 25 is therefore strictly below 2²²c=1/4, and at depth 27 strictly below 2²⁴c=1. The [explicit constructions](CHAIN_TEST.md) attain both targets one level later. This certifies depth within the specified positive gate set. It does not price copying, precision or physical propagation time.
