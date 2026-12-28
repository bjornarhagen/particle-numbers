# 649 · One reader, two noise laws

**The reader can use the same
three lines of code in both
experiments.** At three examples
and nominal timing this matches
each law's best accuracy on the
exact averaged difference.

    k = floor(15 * score + .5)
    if k is odd: return 0
    return 1 if k > 0 else -1

The observer does not have to
discover which noise produced the
examples. We supplied the factor
15. Its success depends on the
two alphabets and independence.
Simply repeating a single draw
can make the rule suboptimal.

## What the integers reveal

Use the [647](../647-decoder/)
task with three examples. Choose
s=−1,0,1 uniformly and set
Xᵢ=Y−s+qᵢ. Use one alphabet
throughout each trial. Draw
independently and uniformly from
the old q=±1 or the new q=±.2,±1.4.
The ideal arithmetic observation is

    d=Y−mean(Xᵢ)=s−mean(qᵢ).

For either alphabet

    k=15d=15s−Σ5qᵢ.

Every 5qᵢ is odd. Three odd
summands give an odd sum, so k
is odd exactly for no change.
For even k we need to choose
which sign. Under the old law
the sign of d is right unless
d=0. That tie has one word for
each possible change, so the
best possible count is 23/24.

Under the new law an increase
can give a negative d only with
all qᵢ=1.4. It gives d=−.4.
Likewise a decrease can give
d=.4. Count every ordering.

| New d | Decrease | No change | Increase |
|---:|---:|---:|---:|
| −.4 | 3 | 0 | 1 |
| 0 | 3 | 0 | 3 |
| .4 | 1 | 0 | 3 |

Sign is still optimal. There
are five unavoidable misses for
an exact d reader, giving 187/192.

This proves the common rule.
The [independent count](controls.csv)
confirms the preliminary count of
11 shared values and no conflicts.
They are 0 and both signs of
1/3, 2/3, 1, 4/3 and 2. A best
single table could contain 45
entries, the union of observed
scores. For each observation it
selects the most frequent label,
using an equal prior on the laws.
This means eight times the old
counts plus the new ones. Every
shared value has a common maximizing
label, so changing this prior to
any positive odds gives the same
best counts for both tasks.
Choosing −1 at zero fixes a tie.

## Can a noisy reader still do it?

On exact d with additive errors
of radius less than 1/30,
rounding 15 times the observation
recovers the integer. At radius
1/30 the new-law scores 0 and
1/15 can both be reported as
1/30. At zero either change is
optimal. At 1/15 all nine words
mean unchanged. No choice preserves
both optima. Since the adversary
may alter just those cases, the
joint accuracy guarantee is sharp
even for an arbitrary decoder.
Here the adversary can choose the
error separately on every reading.

## Breaking universality

**Repeated noise.** Copy one new
draw into all three positions.
Now d=.4 comes only from a
decrease. Under independence the
best answer was increase. At
d=−.4 the conflict reverses.
The independent lookup earns
10/12 here, while a reader that
knows about repetition can get
12/12. The old repeated-law
optimum stays at 5/6.

**Coarse readings.** The following
counts give the best possible
independent results when told
the law, then those of the equal
prior lookup recomputed for that
observation. The final column
counts observations where no
choice attains both maxima.

| Observation | Separate old /24 | New /192 | Common old /24 | New /192 | Conflicts |
|---|---:|---:|---:|---:|---:|
| d | 23 | 187 | 23 | 187 | 0 |
| Nearest .1 | 23 | 157 | 23 | 157 | 0 |
| Nearest .2 | 23 | 160 | 20 | 160 | 3 |
| Nearest .5 | 17 | 134 | 14 | 134 | 3 |
| One Y−X₁ | 20 | 192 | 20 | 192 | 0 |
| All three differences | 23 | 192 | 23 | 192 | 0 |

For example at the .2 resolution
an observed 1 means unchanged
under old noise. With new noise,
its 21 words include 18 increases.
The common rule chooses increase.
The zero and −1 bins also conflict.
As in 647 the .1 and .2 grids
place their boundaries differently.

**Raw inputs.** One exact Y−X₁
reveals the law since the old
differences are integers and the
new ones are not. Under the new
law this pair already reveals s.
Under the old law the only complete
ambiguity is X₁=X₂=X₃=Y. All
three differences resolve the
other cases by their mean. This
requires access to the inputs.

## Physical holdout

The [plan](PLAN.md) fixes four
new Y values and the same schedules
for both laws. Run the [644](../644-examples/)
receiver at rest with rotating
source contacts lasting h/3,h/3,
h/3,h. Start examples one period
P=2π/√2 apart, except in the
timing challenge. Start Y half
a period after the last example
starts. Read D=−C′/(.02h) at
release. No reader sees the law,
label, Y or noise word.

| Schedule | Law | Cases | Cuts | 3D parity | 15D parity | Lookup | .1 lookup | Safe ±.02 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| h=1/32 | Old | 96 | 80 | 92 | 92 | 92 | 92 | 92 |
| h=1/32 | New | 768 | 608 | 432 | 748 | 748 | 628 | 748 |
| P+.10, h=1/32 | Old | 96 | 71 | 61 | 53 | 48 | 65 | 19 |
| P+.10, h=1/32 | New | 768 | 553 | 388 | 463 | 399 | 511 | 203 |
| h=1/8 | Old | 96 | 80 | 92 | 92 | 92 | 80 | 24 |
| h=1/8 | New | 768 | 608 | 432 | 748 | 748 | 505 | 221 |

Cuts use ±.5. Parity rounds
3D or 15D then uses the three
lines above. Missing lookup
entries count as misses. At
P+.10 every trial missed the
target integer, and the shared
lookup had no entry on 20 old
and 208 new trials. The longest
contacts still recovered all
integers at nominal timing, but
±.02 errors could move 72 and 547
respectively out of their cells.
Safe counts require the 15D
rule to be correct at every
allowed value. At ±.04 no
answer from this rule is safe,
since every interval reaches a
cell with the opposite parity.

### What about the whole receiver?

Also record Q=−√2(C−1)/(.02h).
At h=1/32 with nominal timing the
largest |D−d| was below .001759
and .001863 for the two laws.
Within groups of the same Y and d
the largest Q range, pooling laws,
was below .000145. The corresponding
ranges on mistimed and longer
trials were up to .25915 and
.00230, rounded upward.

With ±.02 independent error in
each coordinate on the short
nominal grid an adversary can
replace every D by d and Q by
the center of the group's range.
Even a reader given Y and both
coordinates can then do no better
than the best exact d counts.
The parity reader achieves them,
since .001863+.02<1/30. The
velocity allowance is .0000125
and the position allowance about
.00000884. This conclusion uses
numerical closeness on this grid,
without an interval proof for
the solver.

**After the runs**, we compared
all pairs of nominal new-law
rows with different labels. The
smallest max(|ΔD|,|ΔQ|) was about
3.40×10⁻⁶. The nearest pair used
Y=5.47, words 62 and 16, labels
+1 and −1 and d=0. This leaves
room for an extremely precise
trajectory lookup on this finite
set. It would require extra
precision and knowledge of the
trajectories. No generalization
test was made for such a reader.

## Verification

Run `python3 universal.py` then
`python3 check.py --details`
with standard Python and 632
alongside. The driver enumerates
complete histories. The checker
convolves the possible sums and
tests membership of input tuples.
All 350 exact cells matched.

The [physical table](tests.csv)
has 2,592 deterministic rows.
The complex RK4 solver at rates
256 and 512 and the intensity
Taylor solver at 8 and 16 gave
identical decisions including
rounding and robustness flags.
Maximum refinement was below
8.4×10⁻¹⁰ and cross-solver
differences below 6.2×10⁻¹¹.
Balance errors were below
2.3×10⁻¹⁴. A trial still needs
four prepared inputs and precise
timing over 2.5P+h at nominal
spacing. The reader knows the
number of examples, level scale,
contact width and an arithmetic
property shared by the two laws.
Its success does not require any
adaptation of the receiver.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-649)
