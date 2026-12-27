# 647 · The reader knows the noise law

**The odd/even rule reaches
the accuracy limit with the original
noise. Changing the noise while
keeping its mean and variance makes
that same rule worse than simple
averaging.** With the new noise,
just one original example and the
test signal give the answer exactly.
Averaging three examples can lose
some of that information.

## Fresh tests

Use the [644](../644-examples/) setup.
There are n examples Xᵢ=μ+qᵢ,
then a fresh Y=μ+s. Predict s,
one of −1, 0, 1. Levels are in
units of .01. The examples arrive
one period apart, each for h/n.
Y arrives half a period after the
last example starts, for h. Set
h=1/32. Only the receiver carries
state across contacts. All readers
get the same released velocity p,
scaled as D=−p/(.02h). The exact
arithmetic comparison is

    d = Y−mean(Xᵢ) = s−mean(qᵢ).

Each alphabet is uniform. The old
one has q=±1. The new one uses
q=−1.4,−.2,.2,1.4. Both have
mean zero and variance one since
(1.4²+.2²)/2=1. The [plan](PLAN.md)
specifies all noise words at
Y=5.31,6.31,7.31,8.31 and each
label. These are deterministic
counts, with a different n in each
wave test. The exact comparisons
below also hold n fixed.

| [Wave tests](tests.csv) | Cases | Ordinary cuts | Odd/even | Tuned | Best with all inputs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Old, n=7 | 1,536 | 1,408 | 1,532 | 1,532 | 1,532 |
| New, n=3 | 768 | 608 | 432 | 748 | 768 |

* **Ordinary cuts** use ±.5.
* **Odd/even** rounds nD to the
  nearest integer. Odd gives 0.
  Even gives its sign, choosing
  −1 at zero.
* **Tuned** rounds D to a multiple
  of 1/n for the old alphabet or
  1/(5n) for the new one. It returns
  the most common label at that
  exact d, choosing the smallest
  maximizing label at ties. The table
  comes from the known input law.
  It uses no measured trajectories.

The wave reproduced every ordinary
and odd/even arithmetic decision.
The maximum |D−d| was below .00279
and .00188 respectively. All
predictions in the local plan passed.

### A consequence for measurement error

The tuned reader recovers d even
after an additional ±.02 error
in D. Indeed the smaller of the two
rounding margins is 1/30, greater
than .00279+.02. In velocity units
the .02 allowance is 1.25 × 10⁻⁵.

There is also a converse, noticed
after the tests. An adversary allowed
to perturb each reading by up to
.02 can replace **every D with d**.
No reader of that one noisy score
can then guarantee more hits than
the best exact d reader. The tuned
reader reaches this bound for the
two numerical grids, even against
worst-case errors. This argument
uses the measured closeness of D
to d. We have no interval proof
of the ODE error. Finer measurements,
an additional coordinate or correlated
instrument errors change the question.

## Information before and after averaging

Group all equally weighted cases by
the observation available to a reader.
The largest number of correct answers
in any group equals its largest label
count. Summing these maxima gives
an exact upper bound and a decoder
that reaches it. Since Y is balanced
and all formulas use differences,
the [exact counts](controls.csv)
below use one fixed Y.

| Independent noise | n | Cases | Cuts | Odd/even | Best d | Best complete inputs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Old | 1 | 6 | 2 | 5 | 5 | 5 |
| Old | 3 | 24 | 20 | 23 | 23 | 23 |
| Old | 5 | 96 | 72 | 95 | 95 | 95 |
| Old | 7 | 384 | 352 | 383 | 383 | 383 |
| New | 1 | 12 | 8 | 5 | 12 | 12 |
| New | 3 | 192 | 152 | 108 | 187 | 192 |
| New | 5 | 3,072 | 2,408 | 1,825 | 3,050 | 3,072 |
| New | 7 | 49,152 | 43,324 | 29,385 | 49,031 | 49,152 |

With old noise and odd n, nd=ns−Σqᵢ
is odd exactly when s=0. Its sign
otherwise identifies s unless nd=0.
The identical observations Xᵢ=Y
then come from both changes, each
with one possible noise word. Even
all inputs cannot resolve that tie.
Hence one miss among 3·2ⁿ, as
predicted after 644.

With new noise, the possible values
of Y−X₁ are disjoint across labels.

| s | Values |
| ---: | --- |
| −1 | −2.4, −1.2, −.8, .4 |
| 0 | −1.4, −.2, .2, 1.4 |
| 1 | −.4, .8, 1.2, 2.4 |

Thus a lookup on just one **pair**
has perfect accuracy under exact
measurement. Across the four fresh Y
values, Y alone reaches 1/3. For
either law X₁ alone reaches 1/2
by a best edge-aware lookup. For
the new law its fractional part even
reveals q₁, since the Y values
have a common fractional part.
At each interior μ=6.31,7.31
all three labels have the same
example distribution.

For three new examples consider
q=(1.4,1.4,.2) with s=1. Reversing
all signs yields another history
with s=−1. Both give d=0 although
their individual levels differ.
Each side has three permutations.
That costs three misses. At d=.4
there are three increases and one
decrease. At d=−.4 the counts are
reversed. Those two misses complete
the gap of five in 192. The raw
signals distinguish every case.

## Attempts to break the explanation

**A common disturbance.** Repeat
one draw for every example. The old
law now caps accuracy at 5/6 for
every n. With the new law, d is
again a single exact difference,
so 12/12 are possible. Odd/even
gets 5, 6, 10 and 6 out of 12 as
n=1,3,5,7. It beats ordinary cuts
(8/12) only at 5. Nothing new
was learned from identical copies.
Changing n alone changed the rule.

**Coarser measurements.** Rounding
d can cost even the best reader hits.
At n=7 with old independent noise,
rounding to .1, .2 and .5 gives
383, 355 and 324 of 384. Even
the last two bounds fall close to
or below the ordinary cuts using
exact d. With new independent noise
at n=3 the counts are 157, 160 and
134 of 192. Why can .2 beat .1?
The nearest-value bins have different
boundaries. For example, d=7/15
and 8/15 both round to .5 on
the .1 grid. On the .2 grid they
separate into .4 and .6. Here the
first value means unchanged and
the other means increase. Other
pairs merge. If one partition really
refines the other, finer observations
can always reproduce the coarser
decision, so this reversal is
impossible.

**Continuous noise.** As a separate
arithmetic calculation take independent
standard normal qᵢ. Let dᵢ=Y−Xᵢ.
The negative log likelihood for
label s, apart from constants, is

    Σ(dᵢ−s)²/2 = Σ(dᵢ−d)²/2 + n(d−s)²/2.

The first term is common to all
labels. Thus d retains all evidence
for choosing among them. With equal
priors the best cuts are exactly
±.5. Since d has standard deviation
1/√n around s, the accuracy is

    [4Φ(√n/2)−1]/3,

where Φ is the standard normal
cumulative probability. Each outer
label contributes Φ(√n/2), and zero
contributes twice this minus one.
It increases with n. With a single
shared normal offset the accuracy
stays at the n=1 value. Normal
offsets are unbounded and could
give negative intensities. This
calculation concerns signed numbers
only, outside the launch protocol.

## Costs and verification

The tuned rule needs a supplied
distribution, n, sufficient precision
and a table or equivalent calculation.
The old parity rule needs arithmetic
on nD. The receiver learns neither
rule. It stores two real coordinates.
As in 644 the n+1 launches require
preparation and timing over
(2n−1)π/√2+h units. Complete-input
counting is a benchmark with extra
access. A decoder using the first
pair needs to preserve that example
until Y arrives. The exhaustive
construction visits 3·4ⁿ cases
per Y for the new independent law.
Convolution of the sum counts avoids
enumerating every history and yields
only O(n) possible sums here.

Run `python run.py 647` and
`python -B experiments/647-decoder/check.py --details`.
The [driver](decoder.py) groups
complete histories and scalar scores.
The [checker](check.py) uses exact
fractions and convolves the noise
counts. For complete inputs, each
label contributes at most one case
per observation. The optimum is
therefore the size of the union
of the three sets of observations.
Inclusion and exclusion counts
intersections by raising the number
of shared single-example values to
the number of independent draws.
All counts agreed.

The numerical runs use the two
632 methods, RK4 at 256 and 512
steps per time unit, Taylor at
8 and 16. Score refinement was
below 7.3 × 10⁻¹⁰ and fine replay
disagreement below 7.2 × 10⁻¹¹.
Balance errors stayed below
1.4 × 10⁻¹⁵. Every decision agreed
under refinement and replay. See
the [plan](PLAN.md) for the encoding.
