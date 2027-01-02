# Eight weight tests recover all but one direction

Experimental · [Ten-name table](RING_POSITIVE.md) · [Shortest histories](RING_FOUR_SIGNATURES.md) · [Verifier](ring_eight_readings.py) · [Control](ring_eight_readings_check.py)

What can we learn about a source that supplies a random particle of weight one? Assume its label distribution R on the ten names stays fixed across independent preparations. Supply one sample in each launch and choose all other inputs and positions. We know the family of rules but can leave w unknown.

**With up to three particles, the most we can recover is the total probability of each of five groups. With four, we can recover four more independent contrasts. No larger experiment of this kind can recover the last contrast.** This uses exact weight laws at positive common heading retention. The number of placements is separate from the number of launches needed to estimate a probability.

## Five groups

Order the names E, X₊₁, X₊₂, X₊₃, X₋₁, X₋₂, X₋₃, Y₊, Y₋, Z. Three-particle histories only depend on the first donation. The last output never changes the observed weight. The matrix D of matching probabilities, with diagonal ties halved, has identical rows and columns within the six X names. Thus three particles at most can tell us the probabilities of E, all X together, Y₊, Y₋ and Z.

Those totals are attainable. Write [A][B][C] for consecutive sites and L for the normalized first possible derivative of the chance of one survivor, as in the linked calculation. Choose z in E, X₊₁, Y₊, Y₋. For each choice read

    L([R][z][E]) = 10 + p (Σᵢ Rᵢ Dᵢz + D_Ez).

These four rows and the known total have rank five.

## Inside the six X names

Now let z run over the first two X names of each sign. Put R and z together between two units. Since a unit cannot donate to a nonunit, the two separate crossings of those middle particles give no correction. This leaves

    L([E][R z][E]) = 76 + 2p Σᵢ Rᵢ Tᵢz(E).

The probability of returning the unit is 7/432 for two identical X names, 5/216 for distinct names of the same sign and 1/48 for opposite signs. Within each sign group, the mean of the three probabilities is 1/48. After subtracting the other known totals, each reading gives the deviation of one X probability from its own group mean. The third deviation follows because all three sum to zero.

The verifier checks rank nine including total mass. The control counts histories for every possible input at both endpoint rules. The eight placements do not require replacement, reading a label or selecting w.

## The missing direction

The unresolved direction is U, half the difference of the two uniform X group distributions. Every shift along U that preserves nonnegative probabilities gives identical readings. The [branch argument](RING_POSITIVE.md) proves equality at **all** sizes, since all three heading branches preserve the line through U. For example an equal mixture of the three positive X names and an equal mixture of the three negative X names look exactly alike. Individual X names are distinguishable.

The nine-dimensional linear space includes total mass. A normalized source has eight free observable probabilities or contrasts, with one free hidden coordinate in the interior. On a boundary the nonnegativity constraints can force a unique distribution.
