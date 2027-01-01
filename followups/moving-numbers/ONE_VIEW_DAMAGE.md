# When does a damaged reading look like another packet?

Experimental sensitivity bound · [Four experiments](ONE_VIEW.md) · [Verifier](one_view_damage.py) · [Control](damage_witness.py)

**One extra unit decrease cannot by itself forge a different valid answer at known W. Two can.** A detector that only checks the sum can still report an invalid result after one extra count. It should check the full vector and inverse. A permanent missed event can stall the unmodified reader.

Fix the initial weight W and exact starting preparations. Let L(X) be the four final decreases. All sum to 3W. Define the directed deficit from X to Y as the sum of positive parts of L(Y)−L(X). Equal totals make it symmetric. It counts how many extra unit decreases an adversary needs to make a delayed run on X appear finished for Y.

## Sharp separation

For changes (p,q,r,s) in the initial counts, write k=r+s. Fixed weight gives p+q=−2k. The first two decreases together change by −3k and the last two by 3k. A nonzero k therefore costs at least three. For k=0 the changes in the four decreases are

    (2p+r, −2p−r, p−r, −p+r).

The deficit is |2p+r|+|p−r|. This is at least 3|p|. When p=0 it is 2|r|. The minimum for W≥2 is exactly two, attained by exchanging one B and C. At W=1 it is three. The verifier compares 354,145 pairs through W=19.

The launch weight must itself be trusted. Replacing a B by C in every copy before preparation gives an entirely consistent observation of the wrong input. Separately, losing one particle of weight two during processing is not the same as one unit of sensor error.

## A stronger error model

Use 2gP+I in each chamber instead, for a positive integer g. The final vector becomes gL. At every observation allow an arbitrary error in the four decreases of total absolute magnitude at most e. A static estimate may stay wrong indefinitely. To recover the input, accept the unique candidate of weight W whose final vector is within this error budget of the current report. Otherwise wait. This rule may recognize the correct input before the final reactions. It certifies the identity of the input, not completion of every reaction.

The rule works for all W if **g>e**. The true progress is coordinatewise at most the final vector. A wrong candidate close to the reported tuple would require a directed deficit at most 2e, contradicting 2g. After processing finishes the true candidate is always within budget. This is an existence proof for a decoder, with no efficiency claim.

The bound is sharp for this scaling. At W=2 compare B and C. Delay both runs at the componentwise minimum of their final vectors. This is possible by delaying unit decreases independently. Continue one run by its 2g remaining decreases while holding the other there. Report the first g of those decreases on both runs, then report no more. On the delayed side this invents at most g. On the finished side it misses at most g. At e≥g the histories agree for an arbitrarily long time after one run is complete. A safe decision that is guaranteed to finish is impossible. The control constructs the common readings for factors one through four.
