# Can the four experiments use less material?

Experimental cost comparison · [Identical chambers](ONE_VIEW.md) · [Balance condition](BALANCED_EXPERIMENTS.md) · [Verifier](sample_cost.py) · [Control](sample_states.py)

**Yes. With different contact permissions in two chambers the combined starting weight falls from 12W+4 to 7W+4.** Here W is the starting positive weight of X. The metric is total prepared weight, separate from the number of copies, cross-pair work, species count and elapsed time. We have no proof that seven is optimal.

All observation starts after delivery. Use the binary table and record only drops of positive weight. The first starting weight gives W+1.

| Preparation | Allowed contacts | Final drop |
| --- | --- | --- |
| AX+I | II | p=a |
| BX+I | II | q=b+c |
| 2X+I | II, BB | r=2i+b |
| 2(AXA)+I | II, BB | s=2i+c |

AX exchanges the identity and A counts. BX has b+c identities. Conjugation by A exchanges B and C while fixing I and A. In each of the first two chambers the final identity survives. In each of the last two, invisible BB encounters add identities as in the original design.

Stop when 4p+7q+r+s=4W using the current drops. All coefficients are positive and the final drops satisfy the equation. Read i=W−p−2q, then b=r−2i and c=s−2i. The verifier checks the weight and inverse on 1,296 packets. A separate reachability audit checks all intermediate reading combinations for counts through two.

## Why one input weight plus fixed stock cannot suffice

Keep the weight-change-only interface with independent chambers, no signals from preparation and ordinary positive polynomial preparations. Suppose the combined initial weight is bounded by W+K for every X, with K constant. This combined weight is itself a polynomial in W with nonnegative integer coefficients. Only one linear input term is possible and no higher powers. Consequently only one chamber can depend on the input. The others receive fixed preparations. At a fixed W one changing stream of identical drops cannot distinguish two possible packets under unbounded delays. The shorter stream can be reproduced as the beginning of the longer.

This explains a real supply in the experiment. A set of identically prepared samples is stronger than one untouched physical specimen. Ordinary arithmetic still uses one positive reading. Access to the hidden state costs additional preparation and control.
