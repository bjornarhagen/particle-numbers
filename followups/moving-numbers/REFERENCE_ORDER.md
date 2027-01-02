# What kind of reference lets a local monitor finish?

Experimental characterization · [Failure without a reference](FINISH_CONTRACT.md) · [Delivery codes](COMPLETION_ORDER.md) · [Verifier](reference_order.py) · [Control](reference_oracle.py)

**A finite family of distinct target records is recognizable precisely when no complete record fits inside a different one.** Include the reference particles in each record along with the visible changes. Count each channel separately. The monitor can use extra species and binary contacts and starts once at a known reset. The reference is part of the promised delivery, and each of its particles must be accounted for.

If the reference is present in full at launch and only the later changes need acknowledgment, the same criterion holds when no two cases have identical change vectors. Without that restriction, a larger reference with the same target is harmless. The four-chamber reader distinguishes the inputs by their final change vectors.

## Necessity and implementation

Necessity is the [smaller-run argument](FINISH_CONTRACT.md). A proper subrecord cannot demand a positive acknowledgment. For sufficiency give the monitor one controller particle in a distinct state for each possible unfinished count vector p. For each permitted next token of type j use

    controller(p) + token(j) → controller(p+unit(j)) + spent.

Replace the new controller by an inert flag exactly when the new vector is a complete record. If the only record is empty, the initial state is the flag. No other family containing the empty record can work.

All orders reach the same counts. No other token-consuming reactions compete for stock. A permanently missing token prevents any flag. After complete delivery each finite backlog drains under continued service. This construction can require many species. It also shows that satisfying the order condition does not require guessing a delivery order or detecting absence.

## The simplest reference

Merge the four streams into one stream of unit decreases. For a known bound 0≤W≤M attach r(W) labels of a single different type. The target is now (3W,r(W)). Strict decrease of r is necessary and sufficient. Because counts are nonnegative integers, r(W)≥M−W. One marker per weight unit would have the wrong sign. The minimal single-type reference counts the unused capacity.

With r(W)=M−W the verifier generates 408 waiting states and 784 pair rules at M=16. It keeps the entire partial count vector and is deliberately unoptimized. The audit tests all 511 nonempty families in a three-by-three count grid. Nineteen pass when a lone empty record is allowed. The earlier delivery code excluded that case.

This is the [delay-insensitive coding condition](https://pure.tue.nl/ws/files/2011078/8837761.pdf#page=4) applied to a monitor's input. The harder physical question is where the missing-capacity labels come from.
