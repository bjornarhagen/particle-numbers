# Can two recorded answers meet?

Experimental · [Evolution](records.py) · [Algebra check](contrast.py) · [Repeated use](REUSE.md) · [Force choices](FORCE.md)

**Two calculations can feed a third with no intermediate readout.** One path computes (2+x)(1+2x). Another computes (1+x)x. Each pushes on lines of initially stationary masses. Fixed links between those lines leave a later position pattern with coefficients 0, 2, 7, 7, 2 after dividing by 48. Both inputs to that interaction are records of the same kind.

The mechanism is deliberately constructed. The assumptions include unit time steps, oriented nonlinear springs, identical copies of some of the recording lines, small coupling strengths, fixed timing and a final linear measurement. The arithmetic is exact in this discrete model. The full state is much larger than the answer.

## What a number means at the link

Call a list of integer positions x with fixed integer weights a a record. Its value is A=Σ aᵢxᵢ. Use weights that sum to zero, so a common displacement cancels. A second list y with weights b represents B. For example, both (3,1) and (9,7) represent 2 with weights (1,−1). Longer lists can use the same principle. A block of positions can carry several such readings.

For each xᵢ take two copies with the same incoming displacement. Attach each to every required yⱼ. Write g(h)=4h+h³ and define the oriented force

    Gᵦ(h) = g(h+b)−g(b),     h = yⱼ−xᵢ.

Use offset bⱼ on one copy and −bⱼ on the other. The orientation is part of the link. Apply the negative of the same force to its other end. Every link gives zero at equal positions. The recentering avoids a load at rest. In real displacement before rounding the slope is 4+3(h+b)², always positive. Opposite orientations need different responses in extension and compression. These are additions to the original packet apparatus.

Subtract the impulses received by the two copies. For each i this gives

    Dᵢ = Σⱼ [G_{bⱼ}(yⱼ−xᵢ) − G_{−bⱼ}(yⱼ−xᵢ)]
       = 6 Σⱼ bⱼ(yⱼ−xᵢ)².

Therefore **−Σ aᵢDᵢ=12AB**. The pure squares cancel because each weight vector sums to zero. This uses the actual positions in the two records. Even if neither list was produced by the standard launch, the identity holds. The condition is on the values seen by the links at their working precision.

## Where these positions come from

Each source is an independent [polynomial collision](POLYNOMIAL.md) with degree at most d and at most K pulses per input. As in the [connected experiment](HANDOFF.md), fixed weak links send the site positions to the free ends of [linear paths](STRING.md). For a path site i the line carries the sum of the earlier normalized positions. At the tap time write that sum as uᵢ.

    (uᵢ₊₁−uᵢ) − (u₀−u₋₁) = 2 [xⁱ](first product).

Each coefficient is thus a balanced record. For the next product, use one pair of X line groups for each coefficient of Y. Every group receives its own copy of the same site impulses. Use the appropriate Y coefficient weights as the link offsets. Each X group can contribute all of its coefficient readings. Group the results for p and q by p+q. The total gain is 2×2×12=48. No evaluation point is needed to form these coefficients. Either evaluation at −2 or 1 remains available afterward.

## How an impulse becomes a new position record

At a tap s on a long linear path, a unit impulse at time t contributes one to position at s at t+1. An earlier impulse contributes equally to s and s+2 at t+1 whenever it contributes to either after reaching both. The infinite-line solution for an impulse of age a≥1 at distance r is one if a≥r+1 and a−r is odd, zero otherwise. Thus subtracting positions at s+2 from those at s isolates the last impulse exactly, until an echo returns.

Apply that subtraction to the difference between the two copies. Common incoming motion cancels. Taking the negative weighted sum above gives the product as a new zero-sum combination of **positions on one row**. Earlier tap impulses cancel even if they differed. The next set of links can use this same kind of weighted list directly. [The repeated-use check](REUSE.md) gives the time and scale bounds that let a reciprocal network do this without corrupting earlier records.

## What the test rules out

In the example the raw positions give 0, 96, 336, 336, 96 through the fixed linear reader after 41 ticks. The graph has 3,235 masses. Removing the nonlinear part gives five zeros. Reading eleven ticks too soon gives 12, −12, −12, 12, 0. The checker also tests 50 four-input launches and the separate algebra check varies the background and the weight vectors.

The copies, offsets, gains and pairing of channels supply structure. Addition of two records is also possible as a representation by placing their lists side by side with concatenated weights. It is a wiring choice. The final reader still performs a linear combination, and these lines do not reproduce the original incoming packets. [Changing the spring](FORCE.md) distinguishes which features of the law are required for this particular construction.
