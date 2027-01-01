# A passive product on every tick

**Experimental follow-up · 1 January 2027** · [Checker](bit_product.py) · [Table and transport](ROUTING.md) · [Earlier streaming adder](STREAM.md)

**One undriven site gives the product of the two input bits from three ticks earlier.** Another gives the part of the first input that the second input blocked. The two readings add to the first input. All sites work continuously, including through repeats and zero runs. The same construction works indefinitely for arbitrary binary streams in the specified discrete model.

This is a designed digital circuit. It uses the existing reciprocal link law with a new graph, separate filters for each sender and a prepared orientation. Neither sender needs the other bit, a measured position or a joint product table. The pulse filters are affine. The nonlinearity that matters here is rounding.

## An example

Initially A and B are zero. Each row is a separate job. The two outputs in the same row are read three updates after submission.

| Job | A | B | First site | Second site |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 |
| 1 | 1 | 1 | 1 | 0 |
| 2 | 1 | 0 | 0 | 1 |
| 3 | 0 | 1 | 0 | 0 |
| 4 | 1 | 1 | 1 | 0 |

If A is zero, this pair cannot tell which B arrived. If either sender omits a bit and the controller interprets the omission as zero, the ordinary product gives no delivery guarantee.

## What the three ticks buy

Assume the complete state at tick t is fixed before the two new bits are submitted. At update t→t+1, the external drives are each functions of just one stream and its history. All edge impulses use positions at tick t. The new positions therefore depend on at most one new bit each. A passive site's position at t+1 is independent of both. At t+2 that site can see a sum of separate functions of A and B. Its value y satisfies

    y(1,1) − y(1,0) − y(0,1) + y(0,0) = 0.

The bit product gives 1. Thus **three updates are necessary** for a direct passive position, and also for any fixed linear combination of passive positions. This assumes simultaneous updates, a fixed graph, drives confined to their respective senders, and a passive readout. A nonlinear decoder that receives both bits could multiply them itself.

## Wiring

Use the [published bounded rule](bounded.py) with grid scale 24 and cap 20. Write F(d) for its odd integer impulse. At each site add the external kick and all F(neighbor position − own position) to the velocity, then add velocity to position. No edge has a privileged direction.

There are two passive outputs Y₀ and Y₁. Four groups of six sites share them. The groups have (delay, orientation) equal to (0,+1), (1,−1), (1,−1), (2,+1). The two middle groups occupy distinct sites. Each group contains

* Two passive mixers X₀, X₁.
* Two sites U and S driven only by A.
* Two sites V₀ and V₁ driven only by B.

For j=0,1 connect Xⱼ to Yⱼ, U, S and Vⱼ. There are no other links. The total is **26 sites, 16 driven, 32 edges**. The orientations affect the kicks and starting positions, never the link law. Every output has degree four.

## What each sender does

For each group let d be its delay, σ its orientation and k=t−2−d at update t→t+1. Write a=A[k], b=B[k], w₀=b and w₁=1−b. A and B are zero at negative indices. Use the centered second difference

    Df[k] = f[k+1] − 2f[k] + f[k−1]
    D²f[k] = f[k+2] − 4f[k+1] + 6f[k] − 4f[k−1] + f[k−2].

Apply the following four kicks. Multiply each by σ.

    U       6Da + 10D²a
    S       4Da + a − 1
    V₀      9Db + 10D²b + b
    V₁      1 − (9Db + 10D²b + b)

These use only shifts, additions and multiplication by constants. Even the latest required bit k+2 is at t−d. Each sender needs its current bit and at most six past bits, shared across its groups. A direct realization still needs an external clock, filters and 16 driven contacts. With zero inputs, S and V₁ keep receiving opposite unit kicks in each local orientation. Supply these even through empty slots.

Start each output at zero. For a group of positive orientation start X₀, X₁, U, V₀, V₁, S at

    0, 2, 1, 1, 8, −1.

For a negative group replace each initial position x by 1−x. Start all velocities at zero. These prepared positions can also be reached from all-zero rest by a fixed four-update sequence of sender-only kicks. The checker derives that sequence from the wiring without any message inputs and prints it in group order, with U, V₀, V₁, S inside each group. Preparation and sustained bias are costs. Removing either breaks a control.

## Why it works

Here are the claimed trajectories in a positive group at time t. For negative groups use 1−x on every group site. The Y sites are shared and never reflected.

    Xⱼ = 2(a+wⱼ)
    U  = 1 + 2a + 10Da
    Vⱼ = 1 + 7wⱼ + 10Dwⱼ
    S  = 4a−1
    Y₀ = A[t−3] B[t−3]
    Y₁ = A[t−3] (1−B[t−3])

These formulas describe what the checker compares against. They are not used by the senders. The two initial snapshots at t=−1 and t=0 agree with them.

**A product crosses one edge.** A positive mixer is at 0, 2 or 4. For either value of the output 0 or 1 the impulse into that output is 0, 0 or 1 respectively. Only two simultaneous ones give 4. In the negative orientation the mixer is at 1, −1 or −3, giving 0, 0 or −1. Thus the current Y bit cannot change the impulse. Every group contributes σawⱼ to Yⱼ.

The four groups together deliver the second difference of the required output sequence. In particular, if P[k]=A[k]B[k], then Y₀ receives P[t−2]−2P[t−3]+P[t−4]. This gives exactly Y₀[t+1]=P[t−2]. The Y₁ proof uses the complementary bit.

**The difficult part is the reaction.** Without a compensating impulse, the kick back into a mixer contains the product too. An independent sender cannot just subtract that product. The shared site S fixes this. In local positive coordinates,

    F(S−Xⱼ) = −(1−a)wⱼ.

For a=0 the two possible gaps are −1 and −3. For a=1 the gaps are 1 and −1. The reaction from Y is −awⱼ. Combining the two gives exactly −wⱼ. The sum of the opposite kicks into S is 1−a because w₀+w₁=1. The A controller can compensate for that sum without knowing B. Both branches are essential to this argument.

**The remaining forces are linear on the attained distances.** Direct substitution in the force rule gives

    F(1+5h−2z) = h      for h=−4,…,4 and z=0,1.

For U the gap to Xⱼ is 1+5(2Da)−2wⱼ, measured as U minus Xⱼ. For Vⱼ it is 1+5(2Dwⱼ+wⱼ)−2a. The impulses into Xⱼ from these two senders therefore sum to 2Da+2Dwⱼ+wⱼ. Adding the other two contributions leaves 2Da+2Dwⱼ as required.

The reactions on U, Vⱼ, S are −4Da, −(2Dwⱼ+wⱼ), 1−a. Adding the respective drives produces the second differences of the claimed sender positions. Every group-internal impulse reverses under reflection, and the output impulse was checked for both orientations. This proves the whole invariant by induction. Four delayed copies implement the signs of a second difference, so the output is a position. No outside integration is needed.

## Which physics matters?

All attained link impulses agree exactly with the simpler integer rule F(d)=round(d/5). The checker compares both for every transition. Removing all nonlinearity would prevent multiplication at any delay, by superposition with the affine drives. The smooth cubic term is unnecessary for this construction. The orientation, integer thresholds, complementary bit, delays and wiring are deliberate. No new physical law, speed advantage or historical priority is claimed.

## Signed inputs

Encode −1,0,1 as separate positive and negative indicator bits. Four bit circuits receive the four combinations of rails. Merge the product sites of the two equal-sign circuits into one positive output. Merge the two opposite-sign product sites into a negative output. Leave the four complement outputs separate. This uses 102 sites and 128 links.

At most one of the four bit products is active in a given slot. Each merged site still stays in {0,1}, exactly the condition used by every connected mixer. The incoming second differences add. The two positions are therefore the positive and negative indicators of the signed product. Their difference is the ordinary answer. The bit proof extends to this merge. These outputs alone do not certify the delivery of a zero.

## Replay and limits

Run `python3 -B bit_product.py` here with assertions enabled. The code uses the standard library.

The checker verifies the one-step invariant over all 16,384 joint seven-slot windows. The greatest absolute position, velocity, external kick and edge separation were 21, 38, 68 and 21 grid units. Clipping at 480 is never active. It also runs 21,024 consecutive bit jobs without clearing the state, 5,009 signed jobs, and faults targeting preparation, support, bias and timing. These checks are internal. The architecture was constructed after exploring threshold gaps. An early symmetric guess for the force levels failed because the negative extreme was one level off. The final offset 1+5h handles both signs.

The output sites cannot move a fresh network initially at zero through these links. Their positions 0 and 1 are inside the force dead zone. The [path study](ROUTING.md) changes the preparation and compensation to transmit a product. The construction achieves a full-rate product inside this model. It leaves autonomous multiplication of arbitrary moving objects unresolved.
