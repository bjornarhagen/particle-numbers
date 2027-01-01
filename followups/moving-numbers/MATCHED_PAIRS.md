# Compare histories by pairing opposite species

Experimental kinetic model · [What is stored](WEIGHT_COST.md) · [Original operations](OBSERVER_LIMIT.md) · [Exact comparisons](matched_pairs.py) · [Timing checks](reaction_times.py)

**Two equal-length words can be tested for equality without decoding either word.** The test needs a new reaction, access to species labels and a way to establish completion. It is not part of the multiplication law.

Exchange A and B in the second packet. This exchange preserves the [six-weight product](WEIGHT_COST.md), as one can check on each pair. Pool the packets, stop the original collisions, then bind one A and one B into an inert pair D whenever they meet. Assign D weight twelve in the ordinary view. The reaction preserves that value and the signed difference h. If z₁,z₂ are the alternating binary codes of the two words, the pooled difference equals 2(z₁−z₂). After all possible pairs have bound, the free species indicate the result.

* No free A or B means the words agreed.
* Only free A means the first code was larger. Only free B means the second was larger. The code order includes alternating signs.
* Both free species mean the pairing is unfinished.

The two starting lengths must be equal. To distinguish an empty run from a match one must also establish delivery of both packets, for example by separate arrival records. Checking only for the absence of survivors is insufficient. On a single word, pairing without exchange leaves the sign of h, which identifies its first letter.

## A timing prediction in a stipulated model

Assume an ideally mixed vessel of volume V. Each possible A,B pair reacts at rate κ/V independently until either partner is used. This uses the usual [stochastic reaction-rate model](https://pmc.ncbi.nlm.nih.gov/articles/PMC5425731/). We have no physical rate calibration. In time units V/κ, with starting minority count m and fixed absolute excess d, the mean completion time is

    Σ from j=1 to m of 1/(j(j+d)).

Each term is the mean of the exponential waiting time at minority count j. For equal words d=0 and the sum approaches π²/6. This familiar constant comes from the sum of reciprocal squares imposed by the pair rate. For adjacent codes d=2, telescoping gives a limit of 3/4.

The slowest case is d=0 by coupling the exponential waits. For nonempty matched inputs let S be the time before the last pair. The probability of still waiting at time t is at most exp(−t) E exp(S) by conditioning on S. Independence gives E exp(S)=∏ from j=2 to m of j²/(j²−1)=2m/(m+1). Thus 5.30 units suffice for at least 99% completion. This bound does not replace delivery confirmation. At fixed concentration the required volume grows with the population.

Checks compare every ordered pair through length seven, and every equal and adjacent pair through twelve. Two equal twelve-letter words require 155,485,135 bindings. Efficient arithmetic on counts in the program avoids simulating every event.
