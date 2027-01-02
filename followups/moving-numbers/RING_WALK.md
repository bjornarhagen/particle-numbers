# Can equal reaction rates reveal two different kinds of four?

Experimental · [Meeting mechanisms](ROOMS_AND_SPEEDS.md) · [Placement](MIXING_BIRTH.md) · [Verifier](ring_walk.py) · [Control](ring_linear.py)

**Yes, given one extra rule about motion.** Put two heavy particles on a ring of n≥2 sites with independent uniform starting sites. Let B step clockwise and C anticlockwise. Each particle hops independently at rate α>0. Light particles I and A choose either direction fairly at each hop. Each unordered pair at one site reacts at the same rate κ>0. Choose the order of the two inputs fairly and leave the products at the site, with independent fresh clocks.

The [table](UNFORCED_WEIGHT.md) makes both BB and BC weigh four. Their first reaction is invisible in weight. It makes I, A and one heavy. The next reaction, whichever pair it uses, reduces the weight to three. Let T measure the time from launch to this **first visible drop**.

## A prediction with no fitted reaction rates

The mean T for BB minus the mean for BC is

    (n−1)(n−2) / (12α).

With five sites and both rates one, the means are about 8.045 and 7.045 time units. Doubling the hop rate halves their difference. Changing the contact rate changes both means and leaves the difference fixed. This does not promise good precision when contacts are rare.

The gap between two particles of like direction makes a symmetric walk with rate α each way. For opposite directions the gap moves one way at rate 2α. Both pairs initially react at rate κ/n. The difference comes from later returns. After the hidden reaction, reflection relates the two possible newborn clouds. Translation removes the reaction site. The remaining time has the same distribution in both experiments and is independent of the first wait.

Write mⱼ for mean time to the hidden reaction from gap j. Summing its n backward equations cancels all moves, giving κm₀=n. Starting away from contact adds just the mean time to reach zero. For like directions this is j(n−j)/(2α), obtained by substituting in the second-difference equation with zero boundary values at 0,n. For the directed gap it is (n−j)/(2α) for j=1,…,n−1. Uniform averaging adds

    like       (n²−1)/(12α)
    opposite   (n−1)/(4α)

to n/κ. Their difference gives the formula above. At two sites both directions coincide. At fixed n the gap tends to zero as motion speeds up.

The programs solve the full pre-contact two-particle system and the three-particle delay in coordinates relative to the remaining heavy. They also check the closed means in 414 settings. The contact rule contains no lookup for BB versus BC. **Assigning opposite directions to B and C is supplied structure.** This is a model of what motion can transmit to a scale. It gives no evidence that ordinary numbers or physical particles actually move this way.
