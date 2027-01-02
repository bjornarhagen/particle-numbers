# From measured drops to a positive finish particle

Experimental construction · [Fixed slots](BLANK_STOCK.md) · [Counting assumptions](FINISH_CONTRACT.md) · [Verifier](merge_detector.py) · [Control](merge_schedules.py)

**A local detector can issue an irreversible flag using a number of contact rules that grows only logarithmically with the tray capacity.** It uses new types of particles. The original four-species multiplication is still used for the samples. We explicitly supply a converter between each weight drop and the detector.

## Convert the channels

For M≥1 slots use the smaller four-sample design. Each p event or blank issues a coin worth four. Each q event issues two coins worth two and one respectively. Each r or s event issues a single coin worth one. The promised total is T=4M. No arrivals can be invented, duplicated or relabeled. Credits can arrive in any order.

Make one type for each power of two from 1 through the largest power no greater than T. Allow equal coins to merge into a single coin of twice the value. There is no merge out of the top level. Give a single controller particle the list of powers that occur in the binary expansion of T. Its states encode successive positions in that fixed list. It can consume the next required coin and advance. The last such contact emits the inert flag.

For M=12 the target is 48. The controller can take a 16 first, then a 32. If another pair consumes the desired 16 before the controller does, the protocol still works.

## Why reserving a coin early is safe

At every stage current coins plus credits already reserved by the controller equal total issued value. A flag accounts for T. Thus no flag can precede delivery of every promised credit. For a fully supplied tray, every contact reduces the number of live coins by one. If the detector stalled before finishing, there would be at most one coin at each level. This would be the unique binary expansion of the remaining target. The next requested coin would be present, contradicting the stall.

The proof covers every fixed order of required bits and any interleaving of issues, merges and reservations. It requires continued service of available contacts. A permanently missing credit can leave a silent chamber. A false positive through an invented credit remains possible.

## Cost

There are L=floor(log₂ T)+1 coin types and h+1 controller states including the flag, where h counts the set bits of T. There are L−1 carry rules and h capture rules. At one million slots these are 22 coin types, eight controller states and 28 pair rules. If T is a power of two, the top coin can itself be the flag, saving the controller.

The number of issued coins is M+3i+2(b+c). With the controller, that is also the exact number of binary contacts in this stage. A small rule set can process a large population. It does not reduce the cost of preparing the four samples or supplying signals at the chamber boundary.

The verifier checks 6,187 complete trays and every kind of single omission through capacity twelve. The audit visits 625,268 states for all targets one through 32 and every order of their set bits. It allows even arbitrary denominations arriving against the remaining budget, including all converter schedules.
