# What changes if a collision spends its inputs?

Experimental receiver · [Algebraic preparation](BLIND_COMPARISON.md) · [Verifier](contact_reduction.py) · [Control](contact_paths.py)

**A match ends as one C. A mismatch ends as one C plus excess A or B.** The same four particle types and product entries suffice. Two new supplies do the work. We consume both participants in each contact, and we select which contacts are allowed. Preparation still uses the ordinary product over all cross-pairs.

## Select contacts by a conservation test

Write D=b−a for the prepared difference. Of the sixteen ordered entries, exactly nine preserve the sum of this difference when two participants are consumed and the cell contents released.

| Participants | Products | Role |
| --- | --- | --- |
| A then B | C | Remove one opposite pair |
| C then C | I+A+B | Trade two C for an opposite pair and I |
| I with any particle, either order | The other particle | Remove I |

The reverse BA cell gives B. It increases D by one. Each of the seven excluded contacts has a one-event control in the audit that spoils an otherwise correct match.

## A clock for the work, even with the wrong contacts

The linear combination of ordinary readings

    H = (4w−v)/3 = i+a+3b+3c

falls by exactly one on **every** binary-table contact, even excluded ones. This follows by checking each basis pair. For instance CC has H=6 and I+A+B has H=5. H counts work in events. It gives no time bound on how long particles wait to meet.

Assume a C or an A,B pair is present at the start. This remains true under all permitted contacts. At rest there is no pair of opposite signs, so there must be a C. Two C would permit another event. Any I could meet the C. Conservation now forces a single result on every schedule that keeps going while a contact is possible.

    final = C + max(D,0) B + max(−D,0) A
    w(final) = 2 + 2 max(D,0) + max(−D,0).

Every linear comparison has the required start because both inputs contain I and the stocks together contain all four species. The same holds for the two-input gate on delivered words. A zero output of that gate stays empty. A zero packet and an empty word are distinct.

For example at t=2 one-letter matches give (7,5,5,7) before contacts. In either direction a one-letter mismatch changes just the B,C split by one. All three arithmetic readings coincide before the contacts. The positive reading after reduction is 2 on matches and 3 or 4 on mismatches. This change spends ordinary value. The consumer does not preserve the writer's arithmetic.

## Costs and controls

Put r=min(a,b). There are k=c+r−1 contacts of type CC, k+r of type AB and i+k identity removals. Each CC adds one opposite pair, each AB consumes one, and a single C survives. This gives i+3c+4r−3 contacts, also H(initial)−H(final).

| Matched twelve-letter words at t=2 | Initial receiver population | Local contacts |
| --- | ---: | ---: |
| Linear preparation | 100,663,296 | 201,326,589 |
| Gate that vanishes on an absent input | 3,377,699,720,527,872 | 6,755,399,441,055,741 |

The cost excludes the writer and the preparation products. The audit explores all schedules from 580 small seeded populations. Only the proof covers arbitrary sizes. The output formula assumes complete delivery, selective orientation and observation at rest. A chamber still reacting can have a temporary surplus of C. Reading its present weight as a final answer can fail.
