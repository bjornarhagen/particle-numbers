# Can the observer recover the entire packet?

Experimental construction · [Binary table](THREE_READINGS.md) · [Unordered contacts](NO_ORIENTATION.md) · [Verifier](twin_exposures.py) · [Control](doubled_samples.py)

**Two identical samples and one extra identity particle in each suffice under the three scalar readings.** The protocol needs no time bound, word alphabet or signal that the reactions have finished. It works on any four nonnegative integer counts X=(i,a,b,c). Supplying the two complete samples is a separate assumption.

The initial readings w,u,v of X give

    i=(w+2v+3u)/6       a=i−u       S=b+c=(w−v)/3.

A static observation misses the split of S. In the first vessel put X+I and enable BB and IB in either order of participants. In the second put X+I and enable CC and IC. The following calculation applies to the target type in either chamber.

## Read a lower bound during the run

Keep the initial readings w₀,v₀ including the seed. An identical pair gives I+A and one particle of the opposite type. This leaves w fixed and increases v by three. An identity removal lowers both w and v by one. Thus a single current observation gives

    r = (v−v₀−w+w₀)/3       number of target pairs processed
    j = (w+2v+3u)/6          remaining identities
    L = 2r + 1 if j=0, otherwise 2r.

The target count started at least at L. If j=0 an identity removal must have occurred since the last pair, or since the start if there was no pair. That removal needed a target particle and left it present. Each pair produces a fresh identity. At rest an odd survivor consumes every remaining identity, while an even target count leaves at least one identity. Hence L becomes exact.

Stop when the two lower bounds sum to S. Neither could then underestimate its target. This works even with independently delayed observations. The control checks all paired snapshots from 1,296 small inputs.

## A simpler version with doubled inputs

Put 2X into each vessel and permit only BB in one and CC in the other. Count events from increments of three in v. There are b and c events respectively, so the first time their sum reaches S gives the full answer. No identity seed is needed.

Selectivity matters. In this doubled version, for X=B a mistaken BB in the second vessel before any event in the first produces exactly the three readings expected for a completed X=C experiment. The control includes this false answer. Neither version can verify that the right stock arrived in the first place.
