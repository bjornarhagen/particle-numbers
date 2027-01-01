# How many random launch bits does a tree need?

Experimental dynamics · [Contact gates](PAIR_COVERAGE.md) · [Two-gate repair](CONTACT_CURE.md) · [All short trees by offsets](ring_cost.py) · [Pairwise control](three_launches.py)

**With four specified incomplete sweeps on sixteen sites, four shared random bits suffice for the correct mean at the output. Independent uniform starts use sixteen bits.** Another incomplete schedule requires all sixteen. A deterministic complete sweep needs no random bits at all.

## Exact criterion

Consider a binary tree with g gates on n sites. Gate j uses n exposures with displacement multiplicities mⱼ and phase Rⱼ. The phases may be correlated, with a distribution fixed before the inputs are known. Outputs stay at the left site. Holding the root position and each gate's relative offset kⱼ fixes every leaf position recursively. Conversely each choice of leaf positions fixes these data. Single identity pulses therefore test each coefficient separately. For all input fields the mean of the total output equals the fully covered product in that same tree exactly when

    E ∏ⱼ mⱼ(kⱼ−Rⱼ) = 1    for every tuple k.

Sufficiency follows by expanding the product. This assumes one input field at each leaf, used once. A circuit copying an intermediate packet calls for a separate analysis.

For any phase vector with probability p, choose k to hit a maximum of every profile at that vector. Nonnegativity implies p≤1/∏ⱼ max mⱼ. Hence the entropy in bits is at least Σⱼ log₂(max mⱼ).

## Two schedules

* If m has one extra exposure at zero and one missing at one, its cyclic convolution operator is invertible. Indeed the constant part acts on the mean and the adjacent difference has zero kernel on zero-mean vectors. When every gate has this form, the joint mapping from phase probabilities to the coefficient array is invertible by undoing each axis separately. The independent uniform distribution is a solution and therefore the only one. Its entropy is g log₂ n.
* Set n=2ᵍ and number gates from zero. At gate j visit every displacement whose j-th binary bit is zero twice. Share one uniform phase R. For any k there is exactly one R such that bit j of kⱼ−R is zero for every j. Starting with the low bit, subtraction has a known borrow from lower bits, so that condition uniquely fixes the next bit of R. The product is then 2ᵍ=n and otherwise zero. This attains the bound of g bits.

The program tests every offset tuple through four gates. At eight sites, reusing the first profile at all three gates gives zero on 384 of the 512 tuples. In the independent control, take two sites, three gates, offsets 0,0 and launch phases R,S,R+S modulo two for fair independent bits R,S. Every pair looks independent, but eight of the sixteen pulse inputs average zero and the other eight average two. Each target is one.

These are Shannon entropies for the phase choices. Synchronization, motion, controller memory and the number of runs needed to estimate the mean are separate costs. For the shared-bit construction a pulse test has variance n−1, so reducing launch randomness can leave substantial sampling work.
