# 237 · Short ring pairs that rule out every choice of readings

[233](../233-minimum/) gave the best tolerances at grid tick 2,100
for **all sufficiently long rings** of [148](../148-mixed/). But
its proof for nine readings gave a starting length larger than
15 billion. Does that reflect something in the wave, or can we
replace the large integer solutions by short explicit examples?

## Test before scoring

Keep exactly the setting of 233. The observer knows n and chooses
a fixed set of up to r of the 55 pairs (s,t) with 1≤t≤s≤10. The
normalized reading is Y(s,t)/(n s²t), with Y the sum of hᵢ(s)²hᵢ(t)
over endpoints i and hᵢ(s) the count of marks in s sites ending
at i. We inherit the winding rule at tick 2,100 from 148 and the
sufficient menus from 233. We test **only the necessity bounds**.

| Budget r | Per-reading error at which to exhibit ambiguity | Previous sufficient n |
| ---: | ---: | ---: |
| 6 | 0 | 87,647 |
| 7 | 1/(700n) | 94,760 |
| 8 | 1/(600n) | 5,459,202 |
| 9 | 1/(384n) | 15,714,460,997 |
| 10 to 55 | 1/(300n) | 73 |

* Predict that the exclusions for budgets six to nine can **all**
  start by 10,000 slots. Keep the weaker tests 50,000 and 100,000
  as well. Report lengths separately even on a miss.
* Recheck the ten-reading row by one pair invisible to all 55
  choices at equality. Try to reach n=69 here.
* Require literal finite ring pairs, direct measurements and a
  separate coverage check on all 55 readings. No new claim about
  adaptive queries, the smallest possible starting lengths or
  windings at other times.

### What was known before this test

The scores and the 1,995 signed differences from 233 were available.
Inspecting its longest construction (budget 9, witness 401), the
ten missed raw readings differ only by integers in [−3,0], while
some pattern counts differ by over a hundred million. That makes
unnecessarily large free-coordinate choices plausible. We have
not run a new shortening search.

## Why small substitutes suffice

Set μ equal to twice n times the error in the table above. A pair
with different windings is missed by a set of readings if

    |Y₁(s,t)−Y₂(s,t)| ≤ μ s² t

for every member. The data halfway between the two possible
readings are then admissible for either ring. For each pair
let D be the set of readings exceeding the bound, using
**strict** inequality to detect. A successful observer must
choose a set meeting every D.

A shorter pair that misses everything missed by an old pair
can replace it. Indeed its D is a subset of the former D.
This suggests a source of short pairs. Use the old differences
in 233's thirteen counts. For each missed set, form its
homogeneous integer equations using the rows of
[readings.csv](../233-minimum/readings.csv). Integer column
operations leave a collection of free directions preserving
all these readings. Try the following.

* Use a free direction itself if it changes W. Otherwise subtract
  multiples of these directions from the old solution. This
  keeps every required raw difference, often with smaller
  pattern counts. Ensure ΔW stays nonzero.
* In either case reduce the size of the directions by subtracting
  integer multiples of one another. Divide a candidate by any
  common positive integer factor. This can only shrink absolute
  reading differences. Try small changes in the other signed
  transitions that do not affect the thirteen counts or length.

This is a way to find examples. We can order, shorten, supplement
and discard pairs as useful. The verification will use **only**
the emitted literal pairs, the thresholds and the local winding
rule. Some original examples may have no short replacement of
this particular kind. Only the collective coverage matters.

### Literal construction and extension to every larger length

Code each ring as a cyclic list of signed spacings. A positive
entry +g gives a group with marks at offsets 0,2,6 followed by
spacing g to the next start. A negative entry −g gives offsets
0,4,6. Write the sign of that next entry as q and the present
sign as p. The contribution to W is (p+q)/2 except at spacings
12 and 13, which contribute zero. By 148 this gives the requested
winding after summing around the loop.

Make every emitted ring contain a positive entry. In both rings
of a pair insert a new +g immediately before any positive entry.
This adds the same (+,+) edge in both. It changes no other
signed gap because the preceding edge still ends on +. A window
of at most ten slots can meet marks from at most two groups.
Its raw contribution summed over all endpoints is additive over
these edges as in 233. Therefore every raw difference and ΔW
is preserved. A pair of length m now supplies all lengths

    m,  m+11,…,m+18,  and every length at least m+22.

Indeed [11j,18j] covers all integers from 22 on as j ranges
over integers at least two.

For the last budget try

    (+13,+11,−g,−11)  versus  (−13,−11,+g,+11)

for g=14,16,17. The two unlike edges agree as a multiset,
and the signs at the two like edges swap. This changes U₉
alone among the thirteen coordinates, so the same obstruction
as in 233 should hold. Their lengths are 49,51,52. Use +18
on the latter two to reach 69 and 70 and use the 49-slot pair
for the tail. Statements about sub-69 examples here are only
about counting and padding.

## Checks and outputs

* In `pairs.csv` retain literal signed gap lists with enough
  information to reproduce both n and W, as well as every raw
  measurement, for each pair used for exclusion. Each must
  respect the signs and spacings and change W at equal length.
* In `coverage.csv` retain the number of examples, largest
  length and sufficient start per budget. Require both codes
  to disprove every selection of at most r readings, including
  choices depending on n. Build one search by branching on a
  still undetected pair and another by splitting the set of
  available readings, or by an independent covering recursion.
  Use all 55 readings for the final checks. Record any unresolved
  or failed cover rather than claiming success at a cutoff.
* In `controls.csv` test each forecast and keep at least one
  check of padding in each budget. As a stronger control let
  μ decrease to 99% of the proposed value for each positive
  budget. The corresponding [winning menu](../233-minimum/search.csv)
  must now detect every stored pair of that budget.
* Compute one set of readings by summing contributions over
  consecutive signed groups. Independently expand each signed
  gap list into a circular binary word and count windows at
  literal sites. Compare **all 55** raw results on both sides.
  Verify the winding rule against c₆+c₈+c₉ using the triple
  differences of [193](../193-forecast/). Exercise the padding
  argument with actual extra loops as well. No floating-point
  tolerance is needed.

The positive guarantees remain those of 233 and depend on its
assumptions. If a new upper length fails, keep the previous
guarantee and distinguish a failed search from a counterexample
to that target. A failure of the direct ring checks or of the
exclusion logic withdraws the corresponding new claim.
