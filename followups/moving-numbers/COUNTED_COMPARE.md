# Can the receiver tell a real zero from a missing history?

Experimental receiver · [Original counts](LENGTH_OVERLAP.md) · [Pairing reaction](MATCHED_PAIRS.md) · [Verifier](counted_compare.py) · [Control](compare_prefixes.py)

**Yes, provided both writers agree on one length and no particle can be invented, repeated or relabeled.** The receiver needs no deadline. If a particle never arrives, it keeps waiting. It cannot announce that delivery is permanently impossible.

## What is prepared

Use the A and B portion of two [six-weight packets](WEIGHT_COST.md) of length n≥1. Each contains exactly T particles of these species combined. Call the number of possible words K=2ⁿ. Swap A and B in the second portion, using the identity of the source before merging. Allow all 2T labels to arrive in any order. Discard I and C before transmission. The receiver certifies the two portions, not the discarded species.

For word indices z₁,z₂ between zero and K−1 the delivered numbers of A and B are

    a = T+z₁−z₂,       b = T−z₁+z₂.

Only a count of arrivals and a running residue of the A count modulo K are needed.

1. On each arrival advance the total count by one. If the label is A also advance the residue.
2. Below 2T return **waiting**, even if the current residue appears conclusive.
3. At 2T return **equal** if the residue matches T modulo K and **different** otherwise.

Each source can supply at most T particles, so reaching 2T certifies both under the stated assumptions. Since |z₁−z₂|<K, no nonzero difference can alias zero modulo K at the end. The same rule works for every delivery order. Terminal results can latch until reset.

## A concrete test

At length three T=17 and K=8. A genuine equality gives 17 of each. Two neighboring codes can give 18 and 16. The first 33 particles may be identical in both cases. No output is due then. If the last label of the unequal case is changed from A to B it can silently become an equality. A reference count prevents premature acknowledgment under omissions alone. It does not protect against a wrong label or replacement from a previous run.

The verifier checks all possible differences at seven lengths and a second test covers all 84 ordered word pairs through length three and 20,210 proper count prefixes, with multiplicity across word pairs. Delays require no extra samples in this model. The receiver has a supplied counter, a test for its terminal value, a known initial state and perfect label sensing. It is not yet a population of the original four species. The [memory calculation](COMPARE_MEMORY.md) asks what that controller actually costs.
