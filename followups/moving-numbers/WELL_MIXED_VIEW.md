# A single ordinary measurement with two added particles

Experimental · [No spatial gates](UNFORCED_WEIGHT.md) · [Identification theorem](SECOND_DROP.md) · [Joint arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](well_mixed_view.py) · [Control](contrast_stock.py)

**Prepare X+B+C. Repeat that preparation and observe only the initial ordinary weight and the times of its first two decreases. Their exact joint law determines every count in X up to exchanging B and C.** This includes empty X. No separate detector for an internal label, stationary endpoint or special collision order is required.

This result needs the specified positive and unequal pair rates, their calibration, fresh identical preparations and an ideal distribution. Two events from one run are insufficient. The measurement is a time series of one quantity. It is more informative than a single arithmetic evaluation of that quantity.

## Where the extra particles enter

Adding one of each heavy type preserves the exchange symmetry and the imbalance h. It guarantees H≥2, so the [two-drop result](SECOND_DROP.md) always applies. Subtract one from both recovered heavy counts. Among additive stocks unchanged by exchange, B+C is the smallest heavy supply. Without any heavy partners, I and A have identical weight dynamics. A first-drop law alone fails on those inputs even with a balanced additive stock.

The alternative 3X+B+C uses two more copies to avoid the exceptional derivative J. The new contrast H−h² is 3H_original+2−9h_original², always 2 modulo 3. Thus the lower-order coefficient K suffices together with the first-drop law.

In the class kX+p(B+C), k,p positive integers, three copies are the minimum that guarantee this particular contrast never vanishes. For k=1 choose any sufficiently large positive imbalance h and original heavy total h²−2p. For k=2 take a sufficiently large h of the same parity as p and original total 2h²−p. In both cases the total is at least h, has its parity and produces exact cancellation. This restriction only prices the strategy of avoiding J this way.

## Several inputs and an exact count

For n unrestricted packets, exactly **2n−1 fixed preparation types** suffice and are necessary in this interface. One type means one fixed expression in sums, ordered products and exchange-invariant constants, followed by the exact weight-trajectory law from one vessel. All preparations use the same rate model. No adaptive choices, shared hidden references or address-dependent contacts are included.

For sufficiency use n individual balanced-stock tests and n−1 weighted pools as in [sign recovery](REFERENCE_COST.md), adding B+C to each pool. The added stock does not change its imbalance. This reconstructs all inputs up to a single simultaneous exchange, which suffices for [all subsequent arithmetic](RELATIVE_ARITHMETIC.md) with symmetric constants.

For necessity take inputs (D,D,D+hⱼ/2,D−hⱼ/2). Each prepared imbalance is an integer linear form on the hⱼ, independent of D since u=v=0 on each input. The other three coordinates do not depend on h. With at most 2n−2 preparations divide the rows into two groups of at most n−1. Choose a nonzero even integer vector x killed by the first group and another y killed by the second. The two choices x+y and x−y have identical absolute values on every row but are neither equal nor simultaneous negatives. Large D realizes them as nonnegative packets. Each prepared pair therefore agrees up to its own exchange and has identical **full trajectory laws**. This is the real phase retrieval obstruction in [the earlier comparison](REFERENCE_COST.md).

The verifier checks 1,024 reconstructions, explicitly withholding J for three copies. The audit constructs 1,000 cancellations and checks 1,201 relative sign classes for four packets. Preparation count says nothing about the number of specimens to estimate a law, and the pool multipliers grow rapidly.

## Scope

The ordinary positive weight is still additive and multiplicative for static expressions. Here it is also a useful window into a process. The extra information is carried by waiting times after changing from formal products to consuming contacts. The difference between equal and mixed encounter rates is supplied by the model. The arithmetic alone does not force it.
