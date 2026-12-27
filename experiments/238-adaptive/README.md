# 238 · Can choosing the next reading from earlier answers help?

**Seven readings remain necessary and sufficient for an exact
turn count, even with adaptive choices**, on sufficiently long
rings of [148](../148-mixed/). With seven queries the error
threshold from [233](../233-minimum/) still holds. Our proposed
proof for eight and nine failed. It leaves open whether choosing
the next reading based on earlier answers helps at those budgets.

The observer knows n≥69 and asks about the winding at grid tick
2,100. Each of 55 possible readings uses two windows of lengths
1≤t≤s≤10 ending at the same site. Multiply the measured mean by
n s²t to recover the raw count Y(s,t) with scaled error. The
[plan](PLAN.md) gives the full error rule. Each error may be
different and need not be random.

| Number of queries | Per-mean error tested | Adaptive ambiguity established from n | Fixed choices from n |
| ---: | ---: | ---: | ---: |
| 6 | 0 | 13,577 | 6,076 |
| 7 | 1/(700n) | 21,504 | 12,878 |
| 8 | 1/(600n) | Open here | 13,624 |
| 9 | 1/(384n) | Open here | 14,003 |
| 10 or more | 1/(300n) | 69 | 69 |

The table takes the better of this study and [237](../237-short/).
With six fixed choices our new bound is 6,349, slightly worse
than before. At ten or more a single pair admitting the same answers
to all 55 readings already defeats any adaptive choice. Our new
proof starts at 75, and 237 reaches all n≥69. Each positive
threshold with **strictly smaller** errors still has a working
fixed menu at every n≥69 by 233. Our extra goal of proving all
fixed-menu bounds by 10,000 slots again failed at seven to nine.

## Why the exact result survives

When an observer can change the next question, finding a tied
pair for every possible list of six questions leaves a problem.
The answers from that pair might make the observer ask different
questions. We need the **same answers** to work along any path.

Take one central ring. Make a list of other rings of the same
length with different winding from the center. For six exact
queries we found 130 such displacements from the center. No six
readings detect all of them. Always give the center's answers.
When the observer stops, some displaced ring agrees with every
answer so far. Starting with this ring, the same responses cause
the same choices one by one. The observer therefore cannot always
distinguish the windings.

The [construction](PLAN.md#one-actual-central-ring-for-all-the-displacements)
uses counts of transitions between positive and negative groups.
Each displacement can have negative entries. For each transition
type put enough in the central count to cover its largest deficit
over all displacements. Repair the flow between the two signs
and add the same extra positive groups as needed to reach n.

At seven readings, give slightly shifted answers. Write μ=1/350
and L=⌊μ s²t⌋ for the requested reading. Give the central raw
count plus L/2 and divide by n s²t. The error fits the proposed
bound. This answer is also admissible at any displacement with
raw count change from zero through L. We found 251 displacements
for which no seven readings detect all of them.

## Why the noisy tests failed

Here are the explanations after checking the [failed choices](coverage.csv).
Use Δ for change from the center and the formulas of
[233](../233-minimum/README.md#simple-decoders-found-after-scoring).
Write Aₛ=Y(s,1) and Lₛ=Y(s,s).

* **Eight, all shifts positive.** The defeating menu uses
  (1,1), (6,1), (7,3), (8,3), (9,8), (10,2), (10,3), (10,9).
  The first four raw counts and Y(10,2)=A₁₀+A₉ are
  unchanged because the scaled intervals are shorter than one.
  The changes of Y(9,8)=L₉−A₉ and Y(10,9)=L₁₀−A₁₀
  are nonnegative, at most two and three. Their sum must
  be divisible by six, so both vanish. Parity then forces
  ΔY(10,3)=0 since it is zero or one and has the parity
  of Δ[A₁₀+A₉+Y(8,3)−Y(7,3)]. Substitution gives ΔW=0.
* **Nine, all shifts positive.** The winning fixed menu of 233
  leaves just Y(8,3) and Y(10,3) in doubt. Their changes are
  zero or one with equal parity. W changes by their difference,
  hence stays fixed. We predicted this obstruction.
* **Nine, reversing only (8,3).** In the same menu replace
  (1,1) with (8,5). Now ΔY(8,3) is zero or −1, and
  ΔY(8,5) is zero or +1. Their difference must be a multiple
  of 26 since Y(8,5)−Y(8,3) equals 26 times the group count.
  Thus both vanish, the group count is fixed, and parity
  again forces ΔY(10,3)=0.

These failures concern particular common response lists. They
give no decoder for arbitrary allowed errors.

## Choosing readings at random

Suppose an algorithm chooses its queries using a random seed.
Fix the seed and follow the common answers. Some displacement
is missed, so the output is wrong on the center or that
displacement. These can be taken from a **fixed finite list
of scenarios**. At a displaced input give the common answers
where allowed, and give its true answers everywhere else.
Set the whole error table before the observer draws the seed.

For m displacements, summing the error probabilities over the
m+1 scenarios therefore gives at least one. Some fixed input
and fixed error table produce error probability at least
1/(m+1). This only uses a successful common certificate. It
does not predict performance under random measurement noise
or on typical rings.

### Stronger exact result after scoring

With at most six exact queries the best worst-case probability
of a correct answer is of order **1/n** as n grows. A random
guess already gets that order. The group count is at most
⌊n/11⌋ and each signed gap contributes at most one turn in
absolute value, so guess uniformly among the integers from
−⌊n/11⌋ through ⌊n/11⌋.

To see the matching upper bound use an integer box of possible
inputs x in [−M,M]¹³. Write Eⱼ for the signed gap table lifting
the jth unit direction of 233. Take a common baseline with
M Σⱼ |Eⱼ(e)| copies of each edge type e, balance the two signs
by adding edges at spacing 11, and add one more edge each way.
The baseline plus Σⱼ xⱼ Eⱼ gives a balanced, connected table of
the same length for every x. The length has the form C M + 22
for a fixed positive integer C. Take M=⌊(n−44)/C⌋ for large n
and pad identically to n. Choose a ring for each table. They
differ in their thirteen counts.

Fix the observer's seed. For each x assign a missed direction
d from the finite exact certificate of 233. Every box point in
the class x+ℤd gives exactly the same answers along this path.
The queries therefore stay the same by induction, including
the stopping decision. Since W changes with each step d, at
most one such point can be right.

How many classes can one d give? Each has a first point in
the box whose predecessor by d is outside. In coordinate j
the predecessor can escape only in a boundary strip of width
|dⱼ|. Thus there are at most

    (Σⱼ |dⱼ|) (2M+1)¹²

classes, including when d has a common integer factor.
Sum over the fixed finite set of possible d, then divide by
the (2M+1)¹³ points. The success rate for a uniform point in
the box is O(1/M)=O(1/n) for **each** seed. Averaging over
seeds implies that some fixed ring has success probability
at most this large. No probability distribution on natural
launches is assumed.

## Recheck

Run `python run.py 238` with 233 available to regenerate.
The independent `python -B experiments/238-adaptive/check.py`
checks the [1,550 displacements](shifts.csv), all 55 possible
readings and the impossibility of changing W on each of the
three failed menus under the proposed shifts. Each successful
test passed the [control](controls.csv) with the winning fixed
menu and 99% of the positive error threshold. No new wave
integration is used.
