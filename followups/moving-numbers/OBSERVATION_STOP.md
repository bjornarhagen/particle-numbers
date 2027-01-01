# Do all three readings tell us when to stop?

Experimental obstruction · [Compact receiver](CONTACT_REDUCTION.md) · [Verifier](observation_stop.py) · [Control](observation_prefixes.py)

**No, even a complete history of the three numerical readings can be ambiguous.** For the one-letter comparison at t=2 there is a 42-contact mismatch. Every possible history of its three readings is the beginning of a 45-contact match. The mismatch may sit forever while the match is simply waiting for its next reaction.

Give the observer every event, in order, with w,u,v before and after it. Do not give it the identities of the reacting particles, a final pulse or a bound on the waiting time. The packet is already delivered. Only the nine conserving contacts are enabled.

## A matching run for every schedule

The preparation for L against R is (7,5,6,6). L against L gives (7,5,5,7). More generally take a seeded input with D=b−a>0. Compare the two populations

    unequal  (i,a,a+D,c)
    equal    (i,a,a,c+D).

Their scalar readings are identical since b+c agrees. Every move of the first can be matched by the second, retaining this relation.

* An AB contact needs a positive a, which also supplies a B in the second population.
* A CC contact is possible because the second has more C.
* An identity removal can always be matched. If the missing partner would have been B, use C instead.

At rest the first population is C+D B. The second has D+1 copies of C. It has 3D more events to run by [the decreasing quantity H](CONTACT_REDUCTION.md). Every observed step up to that point agrees. An irreversible mismatch decision after any finite wait can be wrong. In contrast w=2 certifies equality on seeded inputs under these clean contacts, since the seed requires at least one C or an A,B pair and only C alone can then have that weight.

The audit generates complete sets of numerical histories on four small pairs. The verifier tests the matching-step relation on 6,639 transitions. This failure concerns a particular consumer and observation interface. It does not rule out a different preparation or two experiments on copies.
