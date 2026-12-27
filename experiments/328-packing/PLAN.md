# 328 · Can one noisy reading always give the count?

[324](../324-bins/) found that a camera with 4,096 bins could
read counts 1 through 53 without a single mistake. Every count
needs at least 64 bins of its own. Could we always pack about
five sixths of the way to that limit? How much work would one
reading take?

We predict a **quadratic cost even for zero error**, and give
a way to read the count by splitting alternate bits. We prove
an exact limit for one family of positions. We then try to
beat it outside that family, even allowing a freely chosen
starting direction. The general upper limit is a guess.

## Setup

Use B=4^b bins, M=2^b and b≥1. Set one position x in turns
for counts n=1,…,N. Report the integer part of

    B n x + φ + R + T′

modulo B. Here φ is a known common starting direction in bin
units, zero unless specified. The error in turns is a sum of
independent fair bits times 1/4, 1/16, 1/64, …. Its first b
bits give a uniform R in

    A_b = {Σ_{j=0}^{b−1} eⱼ 4^j,   eⱼ in {0,1}}.

The independent tail T′ in bin units has the original error
law on [0,1/3]. See [324](../324-bins/PLAN.md) for details.
The camera gets no other information about the count. Success
at each count requires disjoint sets of reports, using either
all positive-probability outcomes or every possible sequence
of bits. Each count occupies at least M bins, so N≤M.

At a grid position x=a/B and φ=0 both conventions give exactly
the translates n a + A_b. Two counts with gap d>0 can give
the same report just when

    d a mod B belongs to D_b = A_b − A_b mod B.

Thus the largest N that works equals the **first conflicting
gap**. The elements of D_b are precisely the residues of sums
of powers of four with digits 0,1,−1. Their absolute values
before reduction are at most (B−1)/3. The first nonzero digit
from the low end is odd, so after dividing out all factors
of four no nonzero difference can be 2 modulo four. One can
also split the digits into blocks with independent signed
differences in each block.

## An explicit position and its first failure

For b=1 take a=2 and N₀=2. For b≥2 put

    N₀ = ⌊5M/6⌋.

First take **even depth** b=2r. Then M=4^r. Write

    H=(M−1)/3,    q=M/4,    J=(q−1)/3,    L=q−J=(M+2)/6.

Choose a=2M+1. For 1≤d<M the low r digits of a signed
difference representing a d must equal d modulo M. They lie
between −H and H. This leaves two possibilities.

* For d≤H the low part must be d. The high part would have
  to be 2d modulo M. If the low part is representable then
  removing the powers of four from d leaves an odd number,
  so 2d is impossible.
* For d=M−t with 1≤t≤H the low part must be −t. The high
  part would have to be 1−2t modulo M. As 2t−1<M−H this
  requires 2t−1≤H, hence t≤L.

Equality works. Take t=L, so the low part is J−q and the
high part is −H. In particular count 1 with R=J and count
N₀+1 with R=q+MH give the same report. The first conflicting
gap is M−L=N₀.

At **odd depth** b=2r+1≥3 write m=4^r=M/2. Choose
a=2(2m+1). More generally for any odd u, step 2u cannot
have a conflict at an odd gap since that gives 2 modulo
four. At gap 2j divide the product by four. A signed
difference with last digit zero divides exactly, so the
test becomes the one for step u and gap j one depth lower.
The first conflict for the chosen step is therefore
2⌊5m/6⌋=N₀. Multiply both witness offsets from the even
case by four.

For N≥3 take the least power of two M≥6N/5. Then

    N² ≤ necessary bins ≤ M² < (144/25) N².

Here the lower bound is the coverage bound for these
powers-of-four cameras. The construction covers every
error sequence. A known φ=1/3 leaves grid reports unchanged
and tolerates position errors strictly below 1/(3BN) turns
as in 324.

## Reading without a list

For the chosen even-depth step write the report as M h + l
with 0≤h,l<M. Write R=M U+V where U,V belong to A_r.
There are two possible carries c=0,1 from n+V=l+cM.
Since h=2n+U+c modulo M, try each carry and compute

    W = (h−2l−c+2H) mod M = U + 2(H−V).

The right side is in [0,M) and simply interleaves the
bits of U and H−V. Both are in A_r, since subtracting
from H complements the allowed digits. Using bitwise AND,

    U = W AND H,
    V = H − (⌊W/2⌋ AND H),
    n = l+cM−V.

Keep the candidate in 1,…,N₀ if it exists. Each retained
candidate gives back the original report by construction.
Two distinct counts cannot fit, and for a fixed count
the offset and carry are unique. A bin can also be unused.
The same reasoning works on 0,…,N₀−1 since only gaps matter.

At odd depth the second lowest bit of the report gives
the parity p of n since a is 2 modulo four. The lowest
bit gives the units digit e of R. Subtract a p+e from
the report, reduce modulo B and divide by four. This
is the preceding even-depth reading for (n−p)/2 with
offset (R−e)/4. For p=0 use 1,…,N₀/2. For p=1 use
0,…,N₀/2−1. At b=1 simply use parity to distinguish
one from two.

This takes O(b) bit operations and O(b) working bits.
Only shifts, masks, comparisons, addition and subtraction
are needed. The step and masks themselves need O(b) bits.
This cost excludes the camera and its placement.

## Where five sixths is optimal

At even depth allow **every step congruent to ±1 modulo M**.
Negating the step preserves all gap tests. Take a=1+sM.
If s is odd or divisible by four then d=q already conflicts.
Its low part q is allowed and s q modulo M is ±q or 0.
This leaves s=2h with h odd.

For each residue y modulo M there is a unique pair U,V
in A_r with

    y = U + 2h V mod M.

Indeed a collision would equate a signed difference to
2h times another one. Their first nonzero digits after
stripping powers of four cannot agree, and multiplication
by 2h cannot erase a nonzero signed difference modulo M.
There are M pairs.

Traverse y cyclically. The highest base-four digit of V
must rise from zero to one somewhere. At this transition
to y+1 write t=V(y+1)−V(y). Then L≤t≤H since all lower
digits together contribute at most J. Also

    1−2h t = U(y+1)−U(y) mod M.

Hence d=M−t conflicts. Its low part −t and high part
1−2h t are both allowed. This proves d≤N₀.

In fact only ±(2M+1) attain N₀ in this family. At M=4
there is just one choice of s equal to 2 modulo four.
For M≥16 every rise must have t=L, taking the lower digits
of V from all ones to all zeros. Translation of y by M/2
flips just this top digit of V, since 2h q=M/2 modulo M.
Consequently the same change of **lower** digits must
accompany every fall. At either flip the lowest digit of V
changes from one to zero. Since U accounts for y modulo two,
this requires y=3 modulo four before the flip.

In particular the top digit agrees at 4k and 4k+2. Also

    V(4k+2) = 1 + V(4k−2(h−1)).

The argument on the right is divisible by four, so its V
ends in zero and adding one to V adds 2h to the argument.
Thus (h−1)/2 is a period of k ↦ top digit of V(4k).
This function has period M/4 and flips under a shift by
M/8. Its least positive period divides M/4, a power of two,
so it must be M/4 itself. Hence h=1 modulo M/2, as required.

At odd depth ≥3 apply this result to all steps 2u with
u congruent to ±1 modulo m. Equality holds just when
u=±(2m+1) modulo m². Both lifts of each such class to
0≤2u<B are allowed.

## A competing odd step

At odd depth b=2r+1≥3 the previous construction uses an
even step. To test the cost of insisting on an **odd grid
step**, still for consecutive counts, take a=2m+1.
Its first conflict is

    m + (m−1)/3 = ⌊2M/3⌋.

Indeed let G=(m−1)/3 and split a difference into a low
part modulo m and a high part modulo 4m. For 1≤d≤G the
low part d and high part 2d cannot both work. The next
possibility is d=m+v with −G≤v≤G. Here the low part is
v and the high part is 2d+1. This ranges from (4m+5)/3
to (8m+1)/3. Signed high parts have absolute value at
most (4m−1)/3, so only the last endpoint works. There
v=G and the high part reduces to −(4m−1)/3.

## Exact challenges before scoring

No pilot. Use no input tables. The grid maxima through
b=6 and the zero-phase real maxima through b=4 were
already known from [324](../324-bins/README.md). They
motivated the five-sixths guess. Distinguish these from
new tests, including the effect of a free initial phase.
Use integers and exact fractions throughout. The driver
`packing.py` may use NumPy for integer masks. Give the
independent `check.py` every saved result to verify.

### Grid search

At each b=1,…,10 find the first conflicting gap for
every a=0,…,B−1. The driver builds D_b by adding signed
digits. The checker instead tests the last digit of each
residue 4u+j. For j=0,1 recurse on u one depth down,
for j=2 exclude it, and for j=3 recurse on u+1, reduced
in the lower table. At depth zero allow the only residue.

Require the first gap at the explicit step to equal N₀
and verify the collision witnesses. Check the bound and
the full equality classification in the specified family
for each b≥2. At odd b≥3 also require the first gap at
the competing step to equal ⌊2M/3⌋.

Try to reject three further guesses at each applicable
depth.

1. No grid position beats N₀.
2. At b≥2 no step **outside** the specified family even
   reaches N₀.
3. At odd b≥3 no odd step beats ⌊2M/3⌋.

Record per b in `capacity.csv` the explicit step and
first gap, the competing first gap where applicable,
the grid maximum, its least step and number of ties, the
odd-step maximum and least attaining odd step, the number
of outsiders reaching or exceeding N₀ and the first such
step if any. Leave inapplicable fields blank. Any full
classification here is finite outside the proven family.

### All positions and a free starting direction

Write Bx=a+v with a an integer and 0≤v<1. Use 0≤φ<1,
since a common integer shift rotates all reports equally.
For each n write

    kₙ = floor(nv+φ),   uₙ = nv+φ−kₙ.

The possible shifts of A_b are n a+kₙ and, when a carry
is possible, n a+kₙ+1. For success with probability one
include the second shift when uₙ>2/3. For every sequence
include it also at equality, where the carry requires an
infinite tail of ones.

For b=1,…,6 set φ=0 and find the maximum number of counts
over all real x under each convention. Predict N₀ in
each case. Save both maxima and both least positions in
`capacity.csv`. Visit all v for which some nv is an integer
or has fractional part 2/3, for n=1,…,M. At each left
endpoint the supports are contained in those immediately
to the right under either convention. Nothing changes
inside an open interval, so a least position exists and
is found this way.

For b=2,…,5 **free both x and φ** and try to fit N₀+1
counts with probability one. Predict this impossible.
If so every-sequence success also fails. The b=1 case
already follows from coverage.

It suffices to test the intersections where two distinct
counts have uₙ in {0,2/3}. In the unwrapped plane of v
and φ, fixing all integer parts and sides of these lines
cuts out open polygons, open edges or vertices. The
closures are bounded because any two different counts
bound independent linear coordinates. Within each face
the sets of reports are constant. On reaching a boundary
from either side, positive-probability supports can only
shrink. At an integer the incoming pair of shifts loses
its lower one, and at 2/3 the upper shift disappears
if present. Thus success passes to a vertex of the closure.
Reduce v and φ back to their unit intervals, adjusting
a modulo B and rotating all reports as needed. The
two-sided containment at 2/3 uses the probability-one
convention.

For i<j and specified uᵢ,uⱼ enumerate all solutions of
(j−i)v=uⱼ−uᵢ modulo one, then φ=uᵢ−iv modulo one.
Save the number of distinct vertices (v,φ), the number
of successful triples (a,v,φ) at these vertices and
the lexicographically least successful (x,φ) there if
any. Check all witnesses by direct shifts. A success
here proves a lower bound only, with no automatic claim
for every error sequence.

The driver can test all a in parallel. For each count
pair intersect masks of steps with (j−i)a+t outside D_b
for every possible shift difference t between kⱼ and kᵢ
including their carries. Ignore pairs from a single count.
The checker instead builds sets of occupied bins by
rotating the bit mask of A_b. For zero phase it may group
consecutive breakpoints with identical shifts until one
of the added counts splits the group. For free phase
independently enumerate v=k/(3d) for 1≤d≤N₀, 0≤k<3d.
Keep φ values occurring at boundaries for at least two
counts. Compare the entire vertex count and all saved
results.

### Read the count back

Use `decoder.csv` for b=1,…,10 and the stress depths
11,12,64,65,256,257,4096,4097. For the first ten use
**every** bin with the explicit position, including bins
that should never occur. Require N₀ M unique decodings,
B−N₀ M unused and no ambiguity. Recreate the report from
the count and offset on each success. The checker builds
the forward assignment from all counts and prefixes and
checks the inverse by separating base-four digits.

For each stress depth use the distinct counts

    1, 2, 3, ⌊N₀/2⌋, ⌈N₀/2⌉, N₀−2, N₀−1, N₀.

Cross them with all distinct offsets from

* 0, 1, (B−1)/3, (B−1)/3−1,
* 4^j and (B−1)/3−4^j for j=1,⌊b/2⌋,b−1,
* the sum of powers 4^j for 0≤j<b with j even, and
  the corresponding sum with j odd.

Require exact recovery of both count and offset in every
case. Verify the collision between 1 and N₀+1 at every
depth, using equal zero offsets at b=1. Save per depth
the scope, number of reports checked, unique, unused,
ambiguous, incorrect recoveries and whether the collision
witness worked. Store only totals for the large examples.

Retain each failed test separately. Disagreement between
implementations leaves affected results unresolved.
The finite searches cannot establish the general optimum.
