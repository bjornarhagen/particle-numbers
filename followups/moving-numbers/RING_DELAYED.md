# Can two partial answers meet late?

Experimental · [Parity rule](RING_XOR.md) · [Equal-rate estimate](RING_UNIT.md) · [Verifier](ring_delayed.py) · [Control](ring_group_contacts.py)

Two groups of lights can each reduce to a single physical answer. Their weights are both one. If the survivors later meet, the contact computes the parity of the combined group, independent of parenthesization. This part is exact. Can two such inputs still drive a timed decision if the first is already moving when the second arrives?

## A delayed launch

On 65,536 sites put the first light at n/4+8 at time −16. Let it move alone. At zero add a second light at n/4 and identical directed heavies at 0 and n/2. All hop and contact rates are one. Use the earlier unbiased light walk, opposite heavy directions by type and fair order. No more intervention. At time 22n after the second launch check weight below four. Declare odd if **at least nine of 36** independent launches are positive. Both errors are below 1%.

This assumes access to one light per group, each supplied at a specified time and site. It excludes the time and transport needed to produce those two survivors. The [simultaneous test](RING_UNIT.md) with two lights at one site uses 22 launches and a smaller track.

## Bound

The early free displacement U has mean zero and variance 16, so E|U|≤4. The initial distance at time zero is at most 8+|U|. Use the linear [two-tag estimate](RING_MERGE.md) before clipping and take expectations. At n/8 the unmerged probability in the auxiliary light-only model is at most 0.6(8+4+2)/√(n/8).

For a premature heavy encounter the first light starts at distance at least n/4−8 from either future heavy. Apply the exponential maximal bound during its free head start and subsequent motion. At r=0.4 add 16(cosh r−1) to the earlier walk exponent and deduct the distance term (n/4−8)r. The exponent is still below −n/40. This also covers the second light with a shorter window and larger distance. The clocks of both heavies start at zero. All remaining [unit-rate bounds](RING_UNIT.md) apply unchanged. They give a positive probability below 0.093 for even and above 0.444 for odd. The verifier evaluates both binomial tails exactly.

One light is a reusable answer **until consumed**. A heavy-first contact maps both possible answers to the same heavy and uses up the light. The computation has no free mechanism to duplicate its output for multiple later uses.
