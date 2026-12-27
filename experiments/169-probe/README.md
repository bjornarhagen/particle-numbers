# 169 · Read an answer at tick two

**One modified launch can report how many turns another launch will
have at tick 2,100 on a specific family of rings.** At tick two the
test wave itself has zero turns. Its spatial average carries a count
of marked triples. That count tells us the later answer because of the
separate [winding proof](../148-mixed/).

This is an active measurement. We need shifted copies of the original
velocity, control over their signs and amplitudes, and a reference for
reading the imaginary part of the field. The original unmodified
trajectory never receives those extra inputs.

## Why look at tick two?

Start the [wave on the grid](../119-launch/) from a uniform field
u₀=1, with purely imaginary velocity i v. At tick one the field is
u₁=1+iDv for a known D. Put it into the original nonlinear force.

    (1−|u₁|²)u₁ = −D²v² − iD³v³.

Every spatial second difference sums to zero over the ring. Thus the
**mean** field at the next tick has real and imaginary parts

    R = 1−B ⟨v²⟩,            I = 2D ⟨v⟩/(1+g)−H ⟨v³⟩.

Here g is half the damping times the time step, and B and H are
positive constants fixed by the grid. The [plan](PLAN.md#why-tick-two)
gives their values. Brackets denote an average over grid sites.
Removing the nonlinear force eliminates both the square and cube.
The displacement through tick two keeps a positive real part at every
grid site and throughout the interpolation. No turn change can have
happened.

In a single ordinary launch, the velocity distribution depends only on
the number of marks. Shifting and adding copies before launch makes
the square depend on pair counts and the cube on triples. For example,
add copies sampled at slots i, i+2 and i+6. The cubic contains their
product in six orders. An overlap of three marks at those offsets
contributes six times to that product.

## Using the old turn rule

Each group in the [family](../148-mixed/) has marks at offsets 0,2,6
or 0,4,6. Group starts are from 11 to 18 slots apart. Let c_j count
triples at offsets 0,2,j minus those at 0,j−2,j over all starts. On
this family the original winding W at tick 2,100 is

    W = c₆+c₈+c₉.

Keep the spatial shape, gain G and background of each original copy.
A shifted velocity at offset j reads the original input j slots ahead.
All copies act together. We can arrange a comparison in several ways.

| Test launches | Weights and offsets | Readout |
|---:|---|---|
| 6 | Unit weights on 0,2,j and their reflected positions 0,j−2,j for each j=6,8,9 | Sum three differences of I to get −K W |
| 2 | Weights 1,1,½,½,¼ on 0,2,6,8,9 and a second launch with the weights reflected about the center of those ten slots | Difference of I gives −K W/4 |
| 1 | Odd filter below, with reflected weights opposite in sign | I gives K c W |

K=6HG³A₃/n is known from the setup. A₃ is the mean cube of one unit
pulse inside a slot and n counts slots. In each comparison reversing
the filter preserves the mean and squared velocity. The launches in
a pair use equal energy. They may differ in energy from the input
whose winding we want. The real part R gives no directional difference
in these comparisons.

### Why the golden ratio appears once

Use ten coefficients in order starting at slot zero.

    1, 1, c, 0, 1, −1, 0, −c, −1, −1.

Reversing this list negates it. That gives the second reading for
free because I changes sign too. The mean velocity vanishes. Most
triples of offsets have gaps the groups cannot realize. A direct
[expansion](PLAN.md#one-modified-launch) of the rest gives

    I/K = c W + (c²+c−1)c₇.

Set c=(√5−1)/2, the reciprocal golden ratio. This is the only positive
coefficient that cancels the extra term **in this design**. One forward
group repeating every eleven slots has W=1 and c₇=−1. Setting c=1
instead gives zero and loses the turn.

Now change the first five weights to

    1, 2, c, −c/2, (3c+2)/5

and complete the list with their reversed negatives. Cancellation now
requires 8c²−11c−2=0. The choice c=(11−√185)/16 works. Its sign is
negative, so forgetting the sign of the gain would reverse the answer.
Both designs use the same wave equation and the same original rings.
The golden ratio came from the restrictions we placed on the weights.
Scaling all ten by a common factor multiplies I by the cube of that
factor and leaves the cancellation intact.

### Break the family assumption

Put marks only at 0,4,9 on 27 slots. The six-launch comparison gives
zero and the golden filter gives I/K=1. In the restricted family,
the signed count for offsets 0,4,9 versus 0,5,9 is exactly −c₇. Both
terms come from a spacing of eleven between groups. Our outsider has
a triple at 0,4,9 and nothing to balance it. We infer no winding for
this ring.


## What the wave could distinguish

With no restriction on the binary mask we can choose any three shifts
0,p,q. Add the first shifted velocity to the other two with all four
choices of signs. Average the four values of I with the product of the
two signs as weights. Only the triple product survives. Parallel sums
of R with different signs give the three pair counts needed to remove
the effect of the background. A single calibration gives the total
number of marks. The [derivation](PLAN.md#recover-all-triples)
also covers coincident positions.

The [tests](readout.csv) recovered every ordered triple on all eight
rings. Each pair agreed on the calibration and every pair count.

| Slots | Different entries in the triple table | First different offsets (p,q) | Counts X and Y |
| ---: | ---: | --- | --- |
| 12 | 0 | — | — |
| 17 | 102 | 1,6 | 0 and 1 |
| 27 | 102 | 1,10 | 1 and 0 |
| 24 | 0 | — | — |

The 24-slot pair shows a strict limit. **No number of these shifted
velocity probes at tick two can separate that pair by the mean field.**
Every such mean depends only on the mark count, pairs and triples.
Those rings produced different later turns at other launch settings
in [142](../142-hidden/).

## The turn test and a correction to the plan

The first run stopped on a duplicate case label. The [plan](PLAN.md#tests-and-limits)
mistakenly listed all eight single-group rings as direct trials of
[139](../139-contact/trials.csv). That file has just four of them and
two other rings named A and B. [148](../148-mixed/trials.csv) uses
the same names for different rings. We kept the planned 18 inputs
and recorded the source alongside each label in [turns.csv](turns.csv).

* Four single groups with gaps 11 through 14 use their 139 trial
  records. All ten 148 cases use their own trial records, including
  the two 69-slot rings.
* Four single groups with gaps 15 through 18 use the [sector records](../139-contact/sectors.csv)
  and the proof of transfer in 139. The first three sectors have 44
  gains and 43 losses through tick 2,100. The last has 43 gains and
  42 losses. We label the four targets `139-transfer`. These are
  proved consequences of earlier runs. The archive has no separate
  one-group trial for these gaps.
* Both extra 39-slot rings from 139 are included as supplementary
  controls. Each has one turn. The outsider is separate.

All four methods agreed with all twenty targets. In particular the
two 69-slot inputs gave identical unshifted readings. Each modified
test correctly separated zero turns from two. The columns `gold_a`
and `gold_b` give I/K as a+b√5. The alternative uses a+b√185.

### How precise must a reading be?

In the golden design the spacing Kc between outputs for successive
turn counts is about 9.2118 × 10⁻⁸ on 69 slots. It scales as 1/n.
An error strictly below half that spacing guarantees the correct
count by rounding. The tests at 99% of that threshold passed on both
sides. At 101% the answer was off by one in the direction of the error.

| Decimal places retained in I | Planned cases correct, out of 18 | Extra cases correct, out of 2 |
| ---: | ---: | ---: |
| 6 | 11 | 0 |
| 7 | 18 | 2 |
| 8 | 18 | 2 |

Seven decimal places worked for these targets even though that rounding
can move I by more than half the 69-slot spacing. Eight places give
a guarantee across this tested length range. The columns I6 through
I8 are the rounded integers after multiplying I by the indicated power
of ten. W6 through W8 are the decoded turn counts.

[174](../174-integer/) gives a version needing only six signed copies
with unit weights across eleven slots.

To reproduce, run `python run.py 169` at the project root. Check with
`python -B experiments/169-probe/check.py`. The checker uses direct
counts and moment formulas. Verification of the late windings from
launch requires the linked checks for 139 and 148 and their inputs.
