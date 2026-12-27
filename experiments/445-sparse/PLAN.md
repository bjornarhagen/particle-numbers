# 445 · Choose directions by looking at lengths

On a ring of 400 arrows, how many
directions do we actually need?
[442](../442-halfstep/) gave one
rule checking 100 possible counts
against 79,800 pairs of arrows.

We predict that after measuring
all the lengths we can choose at
most **14 directions** to recover
the count with the same guaranteed
error allowance. Decide which directions
to use before seeing any of them.
All the work including choosing
them will be linear in the number
of sites.

Some waves have only a short bright
part. We predict that choosing the
directions before seeing any lengths
can then cost over 50 directions on
the same ring, even if we can use
all the lengths afterward.

## Measurements and predictions

Keep [442's model](../442-halfstep/PLAN.md#model-and-predictions).
On one frozen wave take J=4M² equal
steps around a lap with integer
M≥10 and N=M². The count n is an
integer from 1 to N. At position s
the true arrow is

    u(s)=r(s) exp(2πi(ns+φ+f(s))),
    ∫r²=1,     ∫r′²≤K²,     r>0,     |f′|≤δ,      0≤δ≤1/2.

Take r,f real C¹ of period one,
integrals over one lap, K≥0 and
arbitrary start φ. All angles below
use turns. Each site has one fixed
complex reading

    v_j=u(j/J)+d_j,     |d_j|≤ν,      j=0,…,J−1.

Use exact sites and processing,
arbitrary joint errors and known
K,δ,ν. First read the lengths
w_j=|v_j|. These can equally come
from the squared lengths by taking
square roots. The second readout
gives the directions y_j of selected
v_j, with y_j=0 at zero. Keep the
same sample in every comparison.

Write x₊=max(x,0) and put

    χ=1−2δ,              L=1/2+2/J,
    A=(1−2K/(πJ))₊,      B=(1−LK/π)₊,
    U=χA/√(1+K),         V=B(B+1/J).

We predict certainty for every
wave and error list at

    ν≤max(U,V)/128.                                           (1)

We use J length readings, at most
2⌈log₂ N⌉ direction readings and
O(J) operations. The tasks are to
recover n and to tell if n is prime,
with one a nonprime. The second
can use a stored list after the
first. All lower bounds below apply
even if we only want that label.

* For K=0 at a fixed positive ν
  allowed by (1), even adaptive
  direction choices can require
  order log J calls.
* At K=πJ/8, δ=0 and the positive
  allowance in (1), even adaptive
  choices need more than J/8 sites
  in all. A list of directions fixed
  independently of length data needs
  more than J/8 positions by itself.

These worst-case statements concern
two specific choices of parameters.
For sample errors the two scales
in (1) already have matching upper
bounds up to constants, even with
all directions, by the three-turn
and four-turn collisions of 442.

## Use a long bright run when possible

For ν>0 use this rule when
ν≤V/128. Keep w_j≥T=B/4. Take
the longest consecutive run, starting
at the lowest index in a tie. If
all sites qualify, start at zero
and include the return there.

By [442, (2)](../442-halfstep/PLAN.md#a-long-stretch-works-even-at-half)
the run covers J(1−d) steps with

    1−2d ≥ B/3+1/J.                                           (2)

At the ends of any segment between
kept sites, the total angular error
is at most

    g=ν/(2T) ≤ (B+1/J)/64 < 1/60

by the sine bound there. For ν=0
use this same rule with every site
kept, d=g=0, since r is positive.

### Unwrap just a few steps

Between kept endpoints, the measured
change modulo one comes from an
actual difference of the two lifted
readings. Each lifted direction is
the true angle plus its small signed
error, with that same error at the
return after one lap. For a segment
of t laps where 0<t≤1/4 the
difference D satisfies

    |D−nt| ≤ δt+g < 1/7.                                     (3)

Starting at the run's first site
take segments from there to offsets

    1, 2, 4, …, N

doubling each time up to N and
shortening the last jump if needed.
For the first use the measured
change nearest zero since
|D|≤N/J+1/7<1/2. On subsequent
segments of length t′ take the
measured change nearest (t′/t)D.
The desired value is within
3/7<1/2 of this prediction by
(3). At the end c=4D estimates
n with |c−n|<4/7.

Split the entire run into at most
four successive segments of N
steps, shortening the last one if
needed. For each, take the change
nearest ct for its own length t.
This unwraps correctly by (3)
since 1/7+4t/7≤2/7.

Add the changes and divide by 1−d.
Before division the error against
n(1−d) is at most d/2+g. This
uses the complementary part of the
lap to bound the integrated f′
and cancellation at all interior
endpoints. By (2) and the bound
for g the error is strictly under
(1−d)/2. Round to recover n.

The doubling list uses at most
⌈log₂ N⌉+1 offsets in addition
to the start. The final segments
use at most three more sites.
The total is at most ⌈log₂ N⌉+5.

## One pair for each band of differences

The remaining case has
0<ν≤U/128, χ>0 and A>0. A
useful pair can be far apart or
very close. Let q be its shorter
circular distance in grid steps
and put t=q/J. Orient the pair i,j
in that order along the shorter
arc, starting at the lower index
in a tie. Put w=min(w_i,w_j).

### How to use the pair

Start with the integer interval
[1,N]. Take widths W starting
at N−1. At each step define

    h=⌈W/2⌉,     Q=⌊J/(2W)⌋,

and use the pair chosen below with
q≤Q. We will prove

    χ h t w > ν.                                              (4)

Suppose the current integer interval
[a,b] contains the true count and
has b−a≤W. Keep candidates n′
that pass

    dist(y_j−y_i−n′ t, ℤ) ≤ τ,     τ=δt+ν/(2w).               (5)

Since χ h t≤1/2, (4) gives w>2ν.
The angle errors total at most
ν/(2w) as before. Thus n passes.

There is only one lift z of the
measured difference y_j−y_i in
[at−τ,bt+τ]. Indeed

    2τ < (1−χ+χ h)t ≤ h t,

so the interval has length strictly
below (W+h)t≤1. We know it contains
at least one lift since n passes.
Intersect [a,b] with the integer
interval from ⌈(z−τ)/t⌉ through
⌊(z+τ)/t⌋. Its width is strictly
less than h. Thus the next width
bound can be ⌊W/2⌋. Each update
uses a constant number of operations.

Continue at those prescribed widths
until zero. This determines the
count in ⌈log₂ N⌉ steps even when
some intervals shrink faster than
required. The width schedule and
lengths alone will fix all pairs.

### A short list from the measured lengths

Use block sizes c=1,2,4,… up to
and including the largest power
of two at most J/64. At each size
partition sites 0,…,J−1 into
consecutive blocks of size c,
allowing the last to be shorter.
In each choose a site of greatest
**measured** length, breaking ties
by lowest site index. Make pairs
between each chosen site and the
chosen site in each of the next
33 blocks around the ring. Include
all pairs at every level with
repetitions allowed.

For each bound Q use the listed
pair with q≤Q maximizing

    q min(w_i,w_j).                                           (6)

Break ties by smaller q and then
lexicographically smaller oriented
(i,j). The list at c=1 always
includes neighboring pairs.

Here is the coverage property we
need. Every pair at distance
q≤J/4 has a listed pair whose
measured minimum is at least as
large and whose distance q′ obeys

    7q/8 ≤ q′ ≤ 9q/8.                                        (7)

For q<16 take the original pair.
Otherwise take the size c satisfying
16c≤q<32c. It exists since q≤J/4.
The sites lie in distinct blocks.
The shorter arc passes through at
most one shortened block. If the
end blocks are m blocks apart
along this arc, at least m−2 full
blocks lie strictly between them.
Thus q≥(m−2)c, giving m≤33.
The two chosen sites are paired
and changing endpoints moves the
distance by at most 2(c−1)<q/8.
This proves (7), including arcs
crossing the join at zero.

### Why a useful pair must be on the list

Suppose (4) fails for the chosen
pair. Every listed pair at distance
z≤Q would then have its measured
minimum at most νJ/(χ h z). Put

    k=⌈9W/8⌉   if W<J/8,
    k=W        otherwise.

We have 1≤k<N and k≤3h. Indeed
⌈9W/8⌉≤⌈9h/4⌉≤3h and
⌈9W/8⌉≤9J/64+1<N in the first
case.

Take **any** two sites separated
by 1≤q≤J/(2k). For W<J/8 we
have k≥2, so q≤J/4 and (7)
gives a listed pair with
q′≤9J/(16k)≤J/(2W), hence q′≤Q.
In the second case q≤4 and the
pair itself is listed, with q≤Q.
Since the true length and the
measured one differ by at most ν,
the original pair's smaller true
length is bounded by

    ν + 8νJ/(7χ h q)
       ≤ (1/2+24/7) νJ/(χ k q) < 4νJ/(χ k q).                (8)

Here χ k q/J≤1/2.

Now apply the [interpolation bound
of 442](../442-halfstep/PLAN.md#leave-gaps-around-those-centers).
For clarity, order the sites by
decreasing true length. Assign each
to the first earlier center within
J/(2k) steps if there is one and
otherwise make it a center. There
are at most 2k centers. Every
assigned site q steps from its
center has length at most H/q
with H=4νJ/(χ k), by (8).

These are exactly the hypotheses
used in (5)–(7) there. Remove each
center with its p nearest grid
sites on either side, where

    p=⌊min(J/[16(1+K)], J/(8k))⌋.

Linearly interpolate the remaining
true lengths on the ring. The
interpolant a obeys

    ‖a‖₂ ≥ 1−(2p+2)K/(πJ) > A/2,
    ‖a‖₂² ≤ 12 k H²/[J(p+1)]
           ≤ 3072 ν²(1+K)/χ² < A²/4.

The first uses the derivative
budget on the gaps. The second
uses the inverse squares from (8)
and ν≤U/128. This contradiction
proves (4) for each chosen pair.

### Work and readings

Form the block maxima by combining
successive blocks in pairs, carrying
over the last one if needed. The
number of blocks over all sizes is
at most 2J+log₂ J by the geometric
sum. The list takes fewer than
67J pair visits since log₂ J<J/33
for J≥400. Each visit uses only
indices and lengths. For each
distance save the best pair, then
take running maxima over distance
to handle all Q in linear work.

The other branch just finds the
longest run in linear work. Each
branch therefore uses O(J) work
and storage, counting elementary
real operations, comparisons and
integer parts at unit cost. We
also count a direction read as one
operation and a length read as one.
Since ⌈log₂ N⌉≥7, both branches
use at most 2⌈log₂ N⌉ directions.
If the apparatus already returns
every complex value, the saving
is in subsequent processing. The
claim on selective readout assumes
we may read lengths separately.

## Three lower bounds

Allow even arbitrary positions on
the circle and adaptive choices,
except where a fixed list is
specified. Use a common perturbed
arrow v(s) for all visits to a
position. A direction call gives
the individual direction there.
Count each position in a two-site
comparison if it has to be read.
These arguments allow exact
processing of each return and
concern certainty with a worst-case
cap on calls. They also cover
randomized procedures correct with
probability one on every input.
In each proof a **finite** family of
inputs suffices, so one can fix a
random seed working on the whole
family.

### Even a unit wave needs enough direction calls

Take K=0, any allowed δ, and fix
0<ν≤1/128 independent of J. This
is within (1). Take unit steady
waves at every even n through N,
all starting at angle zero. Use
the exact reading at count two.
For every larger count in this
family return the count-two arrow
wherever it is within ν of the
true one. Else return the true
arrow. All measured lengths are
one, so even the entire list of
lengths costs the decoder nothing
in this argument.

Choose an integer H>2π/ν. On
the path of count two suppose
there are q calls at positions
s₁,…,s_q. Form the vectors

    (d s₁,…,d s_q) modulo one,
    d=0,2,…,2⌊N/2⌋−2.

There are ⌊N/2⌋ shifts. The
last is N−2 for even N and N−3
for odd N. Partition each axis
into H equal half-open intervals.

If ⌊N/2⌋>H^q, two vectors share
a box. Take the positive difference
k of their shifts. The steady wave
at 2+k is less than 2π/H from
the count-two arrow at each queried
position. Our specified readings
therefore match exactly on that
path, forcing the same questions
and the same answer. But 2+k is
even and at least four. Thus

    H^q ≥ ⌊N/2⌋,

giving the claimed logarithmic
lower bound for fixed ν.

### How many sites have to be visited?

Take δ=0 and K=πJ/8. Then
A=3/4, B=0 and use ν=U/128>0.
Use [442's arch](../442-halfstep/PLAN.md#a-bright-arch-with-a-dark-gap)
with W=8/J and ε=ν/8, translated
to any center z,

    h_z=√(2/W) cos(πx/W)    if x≤W/2,     zero elsewhere,
    r_z=√(ε²+h_z²)/√(1+ε²),

where x is the circular distance
from z. These C¹ lengths have
unit power and admissible derivative
budget. Use each length with steady
angles 3s and 4s. For both waves
return the same positive real ε
whenever h_z≤ν/4 and the true
arrow elsewhere. On the former
set the error is at most
2ε+ν/4<ν.

Take a finite uniform grid of
centers fine enough that any center
can be replaced within ν/(4C),
where C=π√(2/W)/W bounds the
slope of the unsmoothed arch h_z.
Thus any collection of sites
outside one open arch can all
be given the common reading by a
single nearby grid choice of z.

If an adaptive rule visits at most
⌊J/8⌋ positions, follow answers
from the constant reading ε. At
every such prefix an open arc of
length 8/J can avoid all positions
so far, since the gaps total one.
Hence both counts can give that
prefix by the finite construction.
This includes the stopping answers.
Thus more than J/8 distinct sites
are necessary even if each visit
returns both components.

### What if direction positions are fixed first?

Give the rule every length at no
charge, but require that all its
direction positions be fixed before
the lengths are known. If there are
at most ⌊J/8⌋, place the arch by
the same gap argument. The waves
agree at every requested direction
and have identical measured lengths
everywhere, including inside the
arch. This defeats even the prime
question. The order of readout
matters when choosing positions.

## Finite checks before scoring

Use standard Python, no pilots or
external inputs. Keep the grids,
errors and tests fixed. Take
M=10,11,16,20 in order. These
include an odd N and both whole
and partial blocks at the last
level. At every M use these
seven cases for all N counts.

| b | Shape | K | χ | ν |
| ---: | --- | ---: | ---: | ---: |
| 0 | flat | 2π | 1/2 | 1/720 |
| 1 | broad | 2π | 1/J | 1/(512J) |
| 2 | narrow | J/2 | 1/2 | 1/(1024M) |
| 3 | sharp | 31J/20 | 1/2 | 1/(65536M) |
| 4 | broad | 4π/3 | 0 | 1/2048 |
| 5 | flat | 0 | 0 | 1/128 |
| 6 | sharp | 2J | 0 | 0 |

### Explicit shapes and measurements

Use ε=J⁻⁵. Set H(s)=1 for the
flat shape. For the others let x
be distance from the specified
center around the ring in laps.

    H(s)=(1−(x/R)²)₊²

| Shape | Center | R |
| --- | ---: | ---: |
| broad | 1/13 | 1/2 |
| narrow | 1−1/J | 4/J |
| sharp | 0 | 9/(8J) |

Use the true C¹ length

    r=(H+ε)/C,      C²=∫(H+ε)².

For the arches check the polynomial
integrals

    ∫H=16R/15,    ∫H²=256R/315,    ∫(H′)²=256/(105R).

Therefore ‖r′‖₂≤√3/R. Check
the K bound and C≥1/(3M).
Use φ=1/7 and

    f=δP,         P(s)=s−2s²   on [0,1/2],
                  P(s+1/2)=−P(s).

The pieces join with continuous
derivative and |P′|≤1.

When ν>0 give the measured arrow
at site j length H(j/J)/C and
add (−1)^j ν/(32M) turns to its
true direction. At H=0 report
zero with the prescribed fallback.
Thus the error per site is at most

    3M ε + 6πν/32 < ν.

At ν=0 take the exact true arrows.
Verify this allowance when positive,
and the rule choices by (1).
Use 3.14<π<22/7 as in
[442](../442-halfstep/PLAN.md#two-calculation-routes)
or by the first five alternating
terms of 16 atan(1/5)−4 atan(1/239)
with next term bounds. These rational
limits suffice throughout.

### Check the list

Use the pair branch for b=0,…,3.
Generate the full prescribed list.
Check the geometric argument in (7)
at all four grids, including every
starting index and integer distance
1 through J/4. Also compare the
chosen scores with a reference
using **all** unordered site pairs
at distance at most Q at each
stage. This extra check costs more
than the proposed rule.

Save 124 rows in `pairs.csv` by
increasing M,b and then decreasing W.
Use columns

    M J b W Q i j q all_i all_j all_q ratio12 visits

Save both chosen pairs using the
same orientation and tie rules,
with the unrestricted comparison
under all_i,all_j,all_q. Give
ratio12 for the floor of 10¹²
times the listed score divided by
the unrestricted one. Require a
ratio in (0,1]. For visits give
the number of pair visits including
repetitions **across all levels**,
the same total at every W. Require
the 67J bound and (4) at every
selected pair.

### Check every count

Save 28 rows of `bands.csv` by
increasing M,b, with columns

    M J b erased directions start steps first total worst n

Here erased counts sites with
v_j=0. Give directions for the
number of distinct directions on
the preselected list, including all
stages even if the decision would
have been possible earlier. Require
no erased site there and check both
branch-specific call bounds.

* For b≤3 give start=−1, steps=0.
  Over the N true counts, give
  first for the sum of the numbers
  of candidates still present after
  the first update, total for the
  sum of these sizes over all
  stages and all counts. Give worst
  for the largest number of stages
  needed to reach a singleton, n
  for the least true count needing
  that many. Check each update for
  a unique lift in the specified
  interval, survival of the true
  count and the new width bound.
* For b≥4 give start and steps
  for the longest run's first site
  and number of measured steps.
  Check (2), all angle errors on
  that run and every lift, including
  the return when steps=J. Give
  zero for first,total,worst,n.
  Recover the count by the stated
  summation and rounding.

Require the correct count on all
6,139 inputs. This implies the
label as well. These checks use
only fixed examples. The proof
covers arbitrary errors.

### Further forecasts

* At b=0, W=1 predict q=132,132,
  512,528 at the four grids. At
  M=20 predict first=2N−1, worst=2,
  n=1. At the smaller sizes predict
  worst=1.
* At b=1 expect the listed score
  strictly above 3/4 of the
  unrestricted score at every W
  but strictly below it at least
  once per grid.
* At b=2 predict q=2 on the first
  update and q=4 thereafter. At
  b=3 predict q=2 throughout.
  Predict ratio12=10¹² in both
  cases, directions=4 and 2
  respectively, and worst=1.
* At b=4 predict steps strictly
  between .87J and .89J. At
  b=5,6 predict steps=J and
  directions=⌈log₂ N⌉+4.

### Independent calculations

Use exact integers and fractions.
Compare lengths with their common
positive denominator C cleared.
Resolve square-root inequalities by
signs and squaring. Use the true
locations and speeds for verification
only. The decoding algorithm may
access only the specified measured
lengths and selected angles.

* The driver integrates the expanded
  polynomials directly. Form blocks
  by successive merges. For coverage
  check all the indicated pairs
  against the actual block positions
  and the geometric bounds for the
  extreme block endpoints. Take
  running maxima for both pair
  lists. Use all unordered pairs
  for the unrestricted scores.
  For (5) use the lift nearest the
  center of [at,bt] and compute
  the two integer boundaries by
  rounding with the radical term.
  For the long run use a circular
  scan and take each closest lift
  by integer rounding.
* The checker uses the recurrence
  for I_k=∫₀¹(1−x²)^k dx with
  I₀=1, I_k=2k I_{k−1}/(2k+1)
  by integration by parts. Use
  I₂−I₃ for the derivative
  integral before scaling. Regroup
  each block size directly and
  check coverage by assigning each
  site its block representative
  and comparing their actual
  cyclic distances on the test
  shapes. Independently scan the
  listed pairs at every W. For
  the unrestricted list group
  by distance using all starting
  positions and integer products
  after clearing denominators.
  For (5) test the candidate
  integers by direct modular
  distances and check that the
  survivors fill the interval.
  For the long run find gaps
  between discarded sites. Undo
  the integer wraps on each
  segment by enumerating possible
  turns and checking the prediction
  within half a turn. Check that
  the unwrapped values match the
  exact true changes plus signed
  endpoint errors.

Both routes independently check
the lifted changes against the
constructed waves. Use zero for
the direction of a missing arrow
throughout. Check both files,
headers, order, predictions and
controls by default. Give extra
reporting in the checker under
`--details`. Keep every forecast
miss, including ties on strict
claims. If a control fails or the
routes disagree leave dependent
claims unresolved. Aim for seconds
to a minute per pass on one CPU.
