# Can a single well-mixed sample count to three?

Experimental · [A spatial signal](STOP_INSIDE.md) · [General threshold](SIGNAL_COST.md) · [Verifier](same_weight_flag.py) · [Control](forward_thresholds.py)

**The first appearance of any single species in one vessel cannot reliably wait for a third identical packet.** Even arbitrary initial stock chosen for the target cannot fix this. The finish signal alone is already impossible, even if we sacrifice all information about the hidden counts.

Use any fixed subset of the sixteen ordered binary cells. Each allowed contact consumes its participants, releasing all products into the same vessel. There are no locations, external controls or absence tests. A successful first appearance requires a finite witness. That witness can be replayed with unused extra material present.

* A first A from a contact needs a pair of heavy particles. Until then neither heavy count can increase.
* A first B needs AC or CC. Before B exists, A and C cannot increase. Exchange B and C for the other case.
* A first I needs AA or a pair of heavy particles. Before it, A cannot increase. The only useful changes to the heavy pair are flips by left A. Trace the two particles back. Keep at most one flip each, only if the end type differs from its original type. That directed flip must have been permitted.

Thus some witness needs at most two of any one species. Keep all stock and two packets, which supply any shortfall. If the flag itself arrives with a packet, one suffices. Two are sometimes needed, since BB alone turns the second B into the first C.

## Independent check

A contact taking r to p has minimal predecessor r+max(0,y−p) for a target y, componentwise. Iterate from the target, removing dominated requirements. Each step adds requirements for one more possible contact up to extra matter. Once closed, the list describes all finite witnesses. The computation terminates for every case below. Nine contacts only delete matter, leaving 128 effective subsets. The audit compares this calculation with 16,128 forward searches from populations through five.

| Number of particles in the target | Largest single initial count in any minimum | Largest total minimum |
| ---: | ---: | ---: |
| 1 | 2 | 4 |
| 2 | 4 | 6 |
| 3 | 6 | 8 |

A first specified collision is a stronger observable. Its two required particles can need four incoming copies, as with AA followed by II on a stream of A. These bounds concern possible early witnesses under adversarial scheduling. They do not estimate typical waiting times.
