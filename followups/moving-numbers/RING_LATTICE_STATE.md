# Can density and its change predict the next frame?

Experimental lattice control · [Verifier](ring_lattice_state.py) · [Control](ring_lattice_state_check.py)

A square-grid collision model gives a useful test of what a shadow can predict. **Two preparations can agree on the full density field and its recent change, yet give different laws for the next frame.** Keeping the two components of local momentum instead of the recent change closes the prediction problem at a specific turn probability.

The inspiration was a [public proposal about head-on encounters and wave patterns](https://x.com/matterasmachine/status/2137731627598106810). The source available for this comparison was a saved summary. We chose the precise rules below. This is a control for one interpretation, without attempting to reproduce the original video or infer quantum behavior from an image. The underlying grid is related to the [HPP lattice gas, section 4.1](https://publications.gc.ca/collections/collection_2020/isde-ised/Co24/Co24-3-7-98-001-eng.pdf#page=29). The usual right-angle turn there is deterministic. We vary its probability.

## A matched pair

Use a periodic four-by-four square. Every site has four bits for east, west, north and south. When exactly two opposite bits are set, turn the pair by a right angle with probability p. All other configurations are unchanged. Draw independent coins, then move all particles one square in their resulting directions. Start with two particles per site.

* In A put east and west at every site.
* In B use east on odd rows, west on even rows, north on odd columns and south on even columns. Each site has one horizontal and one vertical particle.

Both have 32 particles and zero total momentum. Both density fields can have been constant for any given finite number of previous steps at p = 1/2. In A this is possible by taking no previous turns, a positive-probability history. B stays fixed. We are comparing admissible hidden states, not claiming the two preparations have equally likely pasts.

In B the next count is two everywhere. In A at p = 1/2, each site receives four independent fair incoming bits from four distinct neighbors. The probabilities for 0,1,2,3,4 arrivals are (1,4,6,4,1)/16. The mean is the same two. The variance is one instead of zero. A display of excess density and its latest change would show two identical blank fields now. The expected square of the next density change would differ. The distinction is in fluctuations.

## Which local information suffices?

Store three small integers in each cell. These are the count, east minus west and north minus south. Exactly two local configurations share such a triple. They are the horizontal and vertical opposed pairs, both giving (2,0,0). They have identical outgoing laws if and only if p = 1/2. Then the retained field determines the next distribution by drawing outgoing patterns independently and streaming. Repeat for all later frames.

This gives **15 local states instead of 16**. It is minimal for a fixed local encoding that must predict the next density field for every initial grid. Isolate one occupied site with blank neighbors. Its four outgoing bits appear at four distinct sites, so two different outgoing laws cannot be merged. Off the half-turn setting all 16 states are required. This is a statement about possible local states. A fixed-width binary encoding still needs four bits per site.

The 1/2 comes from making two complementary probabilities equal. It is a choice of collision law, with a testable effect on prediction. It neither identifies a fundamental constant nor implies that a complex number cannot encode more information if it is defined differently.
