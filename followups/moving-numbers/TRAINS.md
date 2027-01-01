# Reading a moving train without stepping through time

Experimental · [Two pulses](COLLISION.md) · [Direct snapshot](ranks.py) · [Final delays](trains.py) · [Gap experiment](GAPS.md)

**One ordered merge predicts every occupied position at a chosen tick.** This works for positive unit pulses approaching from two sides on the undisturbed chain, with spacing at least three between successive pulses moving in the same direction. The readout needs the initial coordinates and directions, not just the total number. The argument also explains why a smaller spacing can produce a different kind of motion.

## A second description

Number the starting coordinates y in increasing order. All right movers start to the left of all left movers. Assign a color 0 or 1 to each rank. For a right mover it is the parity of the coordinate. For a left mover it is the opposite parity. Starting from H₁=0, increase H by one where consecutive colors differ. Leave it unchanged otherwise.

1. Add H to the corresponding starting coordinates.
2. Move these new points by ±t. They never interact.
3. Merge the sorted positions. Subtract Hₖ from the point now at rank k. Count how many resulting points occupy each site.

For example, start three right movers at 0, −9, −18 and four left movers at 10, 19, 28, 37. The offsets are 0 through 6. At ticks five and six both leading pulses occupy site five. At tick 40 the seven occupied positions in order are −27, −18, −9, 0, 18, 27 and 36.

The offsets move with rank. They do not stay with an individual traveling pulse. This distinction allows independent uniform motion in one description to look like a collision in the other.

## Why the merge works

The parity of Hₖ is the difference of the first and current colors modulo two. All transformed right movers therefore share one parity, all transformed left movers the other. There are no ties at an integer tick. Adjacent ranks swap only when their transformed separation is one. If H changes there, subtracting it puts the two at the same physical coordinate before and after the swap. Otherwise it leaves a crossing between adjacent sites.

Call the candidate occupancy u. Write Δₜ and Δₓ for centered second differences. In the absence of holds we have Δₜu=Δₓu. Each hold replaces two outward steps from the meeting site by two stays. At each of its two contact ticks, the correction to the wave equation is minus the spatial second difference of a single unit at that site. A stack of h>0 consists of h−1 equal adjacent pairs in the ordered list. Each such pair has transformed separation one and an offset jump of one. Each is beginning or ending a hold. Summing the corrections yields

    Δₜu = Δₓ min(1,u).

This identity for the candidate also works on dense trains. With V=2−u it gives ΔₜV=Δₓ max(0,V−1). This is the [ultradiscrete Toda equation, equation 12](https://hakotama.jp/laboratory/works/public/97msttt.pdf#page=3), also [equation 7 in Nagai](https://arxiv.org/pdf/0804.2324#page=2), with parameter 1. The pulses are deficits against a background of two. The equation is established mathematics. No claim is made that every solution of the mechanical model satisfies it or that this construction has historical priority.

For the actual displacement chain define G(d)=F(45+d)−14. The force on an edge must agree with the difference in clipped occupancy on that edge. Equality of the resulting updates requires equality on every edge because both edge fields vanish outside the finite support. For nonnegative candidate rows this is equivalent to every consecutive occupied run having one constant height, either one or two. Indeed G is zero only at d=0, equals ±1 for jumps of the corresponding sign of sizes one and two, and grows in magnitude beyond that. The same argument applies at spacing 48 with its own baseline.

With parallel spacings at least three, transformed points moving in the same direction are at least four apart. If two opposite points are one apart, any third transformed point is at least three from the closer one. After the rank correction there is at least one empty site between a double and its neighbors. Larger stacks cannot occur. The run condition holds at every tick. The two initial rows agree with the prepared waves, so induction proves the claim.

## A limit and a shortcut

With right movers at 0 and −2 and a left mover at 10 the formula first disagrees at tick seven. The double touches an occupied neighbor. Move the left launch to 11 and the pulses cross freely. Three is therefore sharp as a uniform sufficient parallel spacing. Many individual tighter patterns still work.

Number the right movers 1 through n and left movers 1 through m, nearest the other train first. When i meets j, their lower transformed rank is n−i+j. The delay is the jump of H at that rank. The whole table is constant along diagonals. Each delay total is the difference between two offsets. Computing one sparse snapshot or all outgoing delays takes a linear number of arithmetic and comparison operations on ordered input. A complete table of pair events still has nm entries. Integer size, sorting unsorted inputs and writing a dense field are separate costs.

In [trains.py](trains.py) the 12,000 by 18,000 example uses the formula only. Its 29,999 boundary entries describe 216 million crossings. We did not simulate that many events. The program separately checks the finite chain for all 64 parity choices in two three-pulse trains and 80 further train pairs. The [second replay](ranks.py) checks the entire interior update over 512 cases with gaps three through six and includes the close pair failure.
