# 385 · Spend the same photons on one reading or many?

[383](../383-blur/) combines launch projections
and adds a uniform error to each answer. Now
take a fixed number of photons. Keep only a
count from each batch. Can more separate
readings improve the score even if this
leaves fewer photons per reading?

## What each photon tells the camera

Use the [lists and anchored grids of 380](../380-grids/PLAN.md#device-and-prediction).
Flip a fair coin for prime or screened composite.
Choose n uniformly in the resulting list in
[N,2N). The screen crosses out multiples of
primes through z=⌊√(10 log₂ N)⌋. Give both
lists to the observer. Put L=log N with natural
logs unless marked and y=n/N.

Use the [common Gaussian blur of 383](../383-blur/PLAN.md#instrument-and-prediction)
with standard deviation c√(log L)/N laps.
Write D=2π²c², c≥0 fixed, and B(y)=L^(−D y²).
The sites j/q, j=0,…,q−1, on a grid of size q
are nominal centers. Fix visibility 0<v≤1.

For one look choose positive integer t and
a finite convex mixture of grids with weights
w_q. Each of the t photons independently
chooses a grid with these probabilities and
a uniform site on that grid. Add a fresh
wrapped Gaussian shift with the stated width.
At the resulting position x let the photon
give a sign ±1 with mean v cos(2πnx). Keep
**only the total number of positive signs**.
Grid, site, displacement and individual signs
are hidden. No extra error enters the count.

By averaging and independence, the report
is binomial with t trials and probability

    p(n)=[1+v B(y) Σ w_q G_q(n)]/2,
    G_q(n)=1 if q divides n, else 0.

This is a specified sampling law. It assumes
unit calibration, no loss of photons, fixed
contrast and access to the same launch on
every look. The observer may use N, the two
lists, previous reports and an independent
seed. All rules are measurable. No further
position information is supplied.

## Predictions

Fix τ≥γ≥0. Allow at most L^τ photons in
total and L^γ reports. Allocation of photons
can depend on earlier answers. Consider also
separate caps K L^τ and K L^γ on the two
**expectations** under each label, for fixed
K≥1. At each look allow at most L^κ distinct
grids and L^β distinct nominal positions,
with fixed nonnegative exponents. Either
hardware cap may be absent. Repeated settings
are allowed. Charge positions once per look
even at sites shared by several grids.

Define

    M=min(κ+γ, β, (β+γ)/2),
    h(y)=min((τ+γ)/2−D y², τ−2D y², M),
    F(h)=1/2 if h≤1/2, else 1−1/(4h).

Omit absent terms from M and use M=∞ when
neither cap applies. Predict for both kinds
of budgets a limiting best balanced score

    ∫₁² F(h(y)) dy.                                         (1)

The first noise term controls when there are
many photons relative to the blur per look.
The second caps the total information from
weak signals, even if every photon gets a
separate reading.

At fixed total photon exponent τ the best
limit is nondecreasing in γ. The most looks
are possible at γ=τ, giving

    h(y)=min(τ−2D y², β)                                    (2)

with β omitted when absent. In fact even on
finite lists, allowing one look per photon
lets us simulate every combined count. Choose
the grid privately using the mixture weights,
request a single photon on that grid, and
repeat as needed before adding the answers.
This respects both per-look hardware caps
and uses the same total photons. One grid
per look therefore suffices at the maximum
look budget, with repeated choices allowed.
Such a simulation can cost more position uses
across all looks. We place no total cap on them.

Without blur or hardware caps, L photons in
one count predict 50%. Give each photon its
own answer and we predict 75%. At fixed
settings, splitting a binomial count into
separate counts adds no information about
n. Conditional on the sum, each placement
of the given number of positive signs among
all photons is equally likely. This includes
the deterministic endpoint when it occurs.
Using different settings or adapting them
can matter. For comparison, in 383 each new
reading gives a fresh uniform error of the
same width. Two repeats can help even with
identical settings there.

## Upper bound

Use the [block counts from 383](../383-blur/PLAN.md#account-for-the-slowly-changing-brightness)
with exponent E>τ+4. Give away the block
containing n. It has W∼N/L^E counts and
starts at relative position y₀. To compare
the two laws in the block take all primes
and the screened composites also passing
through

    Y=L^a,           a=max(0,h(y₀))+δ,

for fixed 0<δ<1. The composite fraction
retained is 2(1−F(a))+o(1). Each original
list gives this block probability
(1+o(1))W/N. These estimates are uniform
by the proof there, using A=τ for the
range of a. As there, under either comparison
law we have G_q=0 for 1<q≤Y and

    Pr(G_q=1) ≤ O(log L/q + L/W)         for q>Y.             (3)

Truncate at ⌈L^(τ+δ/3)⌉ photons and
⌈L^(γ+δ/3)⌉ reports. If a choice would exceed
either bound, stop and give an arbitrary
answer. With expected budgets this costs
o(1) in the total score by Markov's inequality,
applied before conditioning.

Freeze B(y) to B=B(y₀) within the block for
the comparison. Its derivative is O(log L)
on [1,2]. Coupling each photon via one uniform
random variable for the positive outcome
costs O(L^(τ+δ/3−E) log L)=o(1) in probability
of a change before truncation. This argument
allows the choices to depend on previous
answers by charging only the first difference.

### How much does one shifted binomial reveal?

On a fixed history use a reference process
with positive probability r=(1+v B w₁)/2
per photon, taking w₁=0 if absent. For
either comparison law the actual probability
after freezing is

    p=r+v B S/2,        S=Σ_{q>Y} w_q G_q(n).

The reference transcript including the seed
is independent of n within the block. Given
any fixed reference history let

    Q=log L/Y + L/W,        E_n S=O((1−w₁)Q)

by (3). Expectations here use either block
comparison law independent of that history.

For probabilities P and R on a finite set,
total variation is at most

    J(P,R) = (Σ(√P−√R)²)^(1/2),

by Cauchy–Schwarz applied to the half-sum of
absolute differences. For independent copies,
J² grows at most linearly in their number t,
since 1−J²/2=Σ√(P R) multiplies. Taking
only a count cannot increase total variation.
For one photon with w₁<1, rationalizing gives

    J² ≤ (p−r)²/(r(1−r)) ≤ B² S²/(1−w₁).

This uses r≥1/2 and 1−r≥(1−w₁)/2.
It holds even for p=1. If w₁=1 there is
no difference, including r=1. The mean
total variation for this look is therefore
O(√t B Q).

Couple the two processes until their first
difference as in 380. At matching histories
assign the lesser of the two probabilities
to each common answer and draw separately
from the remainders. The chance of a first
difference at a step is at most the average
conditional distance evaluated on the
reference path. This follows by dropping
the indicator of previous matches. We may
therefore average first over n as above.
On each truncated path Cauchy–Schwarz gives

    Σ √t ≤ O(L^((τ+γ)/2+δ/3)).

If (τ+γ)/2−D y₀² attains h(y₀), this proves
o(1) total distance. If M attains h(y₀)
we can instead bound the chance of any hit
above Y, since otherwise the reports agree.
For the κ term use O(L^κ Q) per look. For
the β term there are no grids above Y.
For (β+γ)/2 use

    O(L^β(log L)²/Y²+L^(β+1)/W)

per look by the [distinct position bound of
380](../380-grids/PLAN.md#charge-only-for-the-first-difference).
Each corresponding bound summed up to the
look cap again gives o(1).

### When even one grid has a weak signal

It remains to handle τ−2D y₀² strictly
below the first noise term. This implies
D>0, so for large N, B≤1/2 uniformly.
Even with v=1 both p and r lie in [1/2,3/4].
There is no deterministic outcome here.

Compare the reference law R with the
frozen signal law P at fixed n and seed.
For the analysis only, retain every sign
in the transcript. The observer still
uses only the specified counts. Define
relative entropy by

    K(R,P)=Σ R log(R/P).

All paths allowed by the settings have
positive probability under both laws.
Applying −log x≥1−x to x=√(P/R) gives
J²≤K(R,P). For one photon, applying
log x≤x−1 to the ratios defining K gives

    K ≤ (r−p)²/(p(1−p)) = O(B² S²).

For the transcript the log ratio is the
sum over photons because both processes
choose identical settings on any given
history. Take expectations under R. Each
step contributes its conditional entropy
averaged along the **reference** path.
One can pad after stopping by independent
fair signs under both laws. Now average
over n and the seed, using S²≤S. This
bounds the average entropy by

    O(L^(τ+δ/3) B² Q) = o(1).

The average total variation is o(1) by
Cauchy–Schwarz. This proves the comparison
in every case.

Consequently the two label laws restricted
as above are both within o(1) of the same
reference law, uniformly on the blocks.
Even allowing perfect answers on the other
composites the block score is at most
F(a)+o(1), as in 383. Weight by W/N and
send δ to zero to prove the upper bound.

## Attainment

For t independent signs of the same mean
the sample mean deviates on either specified
side by at least r>0 with probability at most
exp(−t r²/2). Indeed the log moment generating
function of one centered sign vanishes at
zero with its first derivative. Its second
derivative is the variance under exponential
weighting and is at most one. Thus the log
moment at s is at most s²/2. Multiply the
moment bounds and apply Markov's inequality
with s=±r. This covers constant signs too.

We will test groups of t photons taken with
identical settings by calling composite when
the mean sign exceeds

    r_t=√(2(τ+2) log L/t).

Recover the mean from the counts. Every grid
used below has prime size above z and below
N. Thus a prime gives mean zero. With at most
L^τ tests the chance of any false alarm is
at most L^(−2). A composite giving mean
above 2r_t in one test is missed there with
probability at most L^(−τ−2).

### One count

If γ=0, then h(y)=min(τ/2−D y²,M)
whenever h(y)>1/2. Use the [single dyadic
mixture of 383](../383-blur/PLAN.md#one-reading-without-the-block)
with u=min(τ/2,M) and ⌊L^τ⌋ photons.
If h(1)≤1/2 just guess. Otherwise every
prime grid of size q≤L^u above z has
weight at least a fixed positive constant
times 1/q. On a block starting at y₀ a
hit through L^(h(y₀)−δ) thus raises the
mean sign by at least a constant times
L^(−τ/2+δ−o(1)). This exceeds 2r_t for
large N. The block estimates give a score
at least F(h(y₀)−δ)−o(1). This uses the
same mixture on every block.

### Several counts

For γ>0 fix δ>0 and take the finite mesh
a=1/2+jδ for positive integers j with
a<min(τ,M). As in 383 spend equal shares
of the ⌊L^γ⌋ looks on each exponent and
take ⌊L^(τ−γ)⌋ photons per look. Use whole
shares rounded down and guess if the mesh
is empty. At exponent a use all prime grids
above z through L^a. Put

    b=max(0,a−γ).

Batch them in groups of ⌊L^b⌋ grids each,
allowing a smaller last group. Equal weights
within a batch cost at most L^b grids and
L^(a+b) positions per look. The first is
within any grid cap by a<κ+γ. If b=0
the position cap follows from a<β, and
if b>0 it follows from 2a<β+γ.

There are O(L^(a−b)/log L) groups by the
prime count bound in 380. So each can get
at least a positive constant times
L^(γ−a+b) looks, including when that power
is one. Repeat each batch that many times
and pool its counts for one mean-sign test.
This gives at least a constant times
L^(τ−a+b) photons per batch.

On the block starting at y₀ take the largest
mesh a≤h(y₀)−δ for analysis. Any hit among
these grids gives a mean of at least
v L^(−D y²−b) in its batch. The product
of the photon count and the squared mean
is bounded below by a constant times

    L^(τ−a−b−2D y²).

The exponent is at least δ−o(1). For b=0
use a≤τ−2D y₀²−δ. For b>0 use
2a≤τ+γ−2D y₀²−2δ. Thus the mean exceeds
2r_t uniformly. Rejecting the prime label
on any positive test gives block score at
least F(h(y₀)−2δ)−o(1). This includes blocks
with no eligible a since false alarms are
rare. Summing and sending δ down to zero
proves attainment in (1).

In both constructions settings are fixed
in advance. Each report of t photons takes
⌈log₂(t+1)⌉ bits to store. Rational centers
and weights each take O(log L) bits as in
383. Physical alignment can require much
higher accuracy. A center error of at most
ε laps alters a photon probability by at
most 2πNε. Thus ε=o(1/(N L^τ)) suffices for
the change in transcript law to vanish under
the hard photon budget. This assumes each
error is set before sampling that photon.

## Evidence and forecasts before scoring

Use standard Python integers and fractions.
No pilots, sampling or input tables. Compare
every field, order and row count. Keep every
miss including equality in a strict forecast.
Unresolved comparisons or disagreements
leave the affected result open. The upper
bound, attainment and treatment of visibility
one need proof review.

### A fixed photon budget in the limit

Take the following menus in order. A dash
omits a cap.

| Menu | τ | γ | κ | β |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0 | — | — |
| 2 | 1 | 1/2 | — | — |
| 3 | 1 | 1 | — | — |
| 4 | 2 | 0 | — | — |
| 5 | 2 | 1 | — | — |
| 6 | 2 | 2 | — | — |
| 7 | 2 | 2 | 0 | 3/2 |

Within each take D=0,1/16,1/8,1/4,1/2,1
in order. Since F(h(y)) is nonincreasing,
bound (1) with right and left sums on
8,192 equal subintervals. At each endpoint
round the value to trillionths, down for
the lower sum and up for the upper one.
Keep exact endpoints. In `limits.csv`
save 42 rows with menu number, D, the
exact h(1), h(2), then the two sums of
rounded integers. Divide by 8192·10¹²
to bound the score. The driver uses direct
fractions and the checker clears denominators
before comparing the terms.

Require ordered score bounds in [1/2,1]
of width below 1/10000. Check the unblurred
value and the one-photon formula (2) where
applicable. Require nonincrease with D and
nondecrease with γ within the first three
menus and within menus 4 to 6, comparing
corresponding rounded bounds. Predict at
D=1/8 a score above 3/5 for menu 3 and
below 3/5 for menu 2. Predict at D=1/4
menu 6 strictly beats menu 5. Require
strict inequalities between the relevant
outer endpoints to decide these forecasts.

### Small lists and exact decisions

Take the [lists and grid sizes of 380](../380-grids/PLAN.md#small-lists-with-fixed-noise)
at N=128,256,1024,8192,65536 in order.
Use D=0 and v=1/2. Both lists are known at
optimization. We measure the best decisions
on these same counts. For any given schedule
the prime law gives independent fair signs
at these grids. For each composite the
positive probability depends on which
grids it hits in each reading.

At a complete history let P and C be its
probabilities under the two labels. Compute
C by averaging the full likelihoods over
the composite list. The same count n stays
in place across looks. A best rule calls
prime if P≥C. Its score is Σ max(P,C)/2
over histories. Use the exact observation
probabilities, including the binomial
coefficient for each count. For adaptive
settings use those probabilities along
each path with its settings fixed.

Charge a single reading using a subset of
the grids 1+Σ(q−1) distinct sites, with
q ranging over the subset. Add charges
over looks. Take expectations with the
balanced label probabilities. Every look
has positive probability for every possible
reported count because v=1/2.

#### Predetermined batches of eight grids

Use the first eight prime grids above z.
For total photon counts T=8 and 16 and
within each for d=1,2,4,8 readings, divide
the ordered grids into d consecutive batches
of 8/d each. Take T/d photons per reading.
Use equal weights in its batch. Compare to
the control repeating the full mixture over
all eight for all d reports. Require its
best score to equal that at d=1 using the
same total T, by the conditional placement
argument above. Save the cost of the actual
batch schedule. The control costs d times
the single full grid collection.

Predict for every N and T that splitting into
two groups beats one combined count and
that eight separate readings beat two. At
each N predict the eight separate readings
with 16 photons strictly beat the score with
eight photons.

#### Optimize four photons over the first four grids

Here take T=4 and d=1,2,4 with T/d photons
per look. Allow any nonempty subset of the
first four prime grids with equal weights
in each look. Represent a subset by setting
bit i in a mask for grid i, starting at zero.

For each d first choose the best schedule
fixed in advance and then the best adaptive
schedule. Optimize over all settings within
this finite menu, allowing repeats. First
maximize the exact score, then minimize
expected site uses. For fixed schedules
break ties by the lexicographically smallest
sequence of masks. For adaptive schedules
apply both objectives after every history
and prefer the least mask still tied there.
Record the first choice in both cases.

At d=4 both searches may be restricted
to singleton grids. A one-photon mixture
can be simulated by a private random choice
of a single grid and ignoring which grid
was used when making later decisions. This
keeps the answer law and strictly saves
sites whenever a larger subset was used.
Fixing the private choices gives a mixture
of deterministic strategies. If that mixture
has maximal score every constituent of
positive probability must match it. A
constituent with at most the mean cost
therefore suffices. For fixed schedules
draw the whole sequence of private choices
beforehand. This also proves optimality at
d=4 over arbitrary real weights on those
four grids, including with feedback.

Require the adaptive score at least as
good as the fixed score and equality with
the same cost and first mask at d=1. Require
nondecreasing best scores with d in either
search by splitting counts and reusing the
same settings. Require singleton first masks
at d=4. Predict a strict gain from feedback
on at least one list at d=2 and separately
at d=4. At every N predict four adaptive
reports strictly beat one.

### Independent checks and costs

In `batches.csv` use one group per N. First
save the eight predetermined comparisons by
T then d, then the six optimized schedules
by d then fixed before adaptive. Require 70
rows. Give N,z, the prime and composite list
sizes, T,d, kind (0 for the eight-grid
comparison, 1 for fixed optimization, 2
for adaptive optimization), first mask,
score and expected site uses. Use reduced
fractions and integers. Require positive
list sizes, valid masks, scores in [1/2,1]
and costs between d and d times the number
of available sites per reading.

The driver crosses out multiples and builds
a histogram of composite hit patterns. For
the broader menus use direct binomial masses
with common probability denominator 32 per
photon, looping over possible vectors of
positive counts. For four photons use
denominator 48. Indeed if j of k chosen
grids hit, the probability is (2k+j)/(4k).
At each adaptive node keep unnormalized
integer masses for the prime class and
composite patterns. Update by each count's
likelihood. At a leaf keep the greater
label mass. At each parent add across
children and optimize as specified above.
For cost, multiply the current site charge
by the probability of reaching that node
and add the child contributions. Fixed
schedules may be enumerated in sorted mask
order since reordering preserves both
objectives.

The checker tests labels individually and
can build binomial masses by convolution
of one-photon probabilities. Compute scores
by subtracting the lesser masses as errors.
For four photons use all ordered fixed
schedules and compute adaptive values by
enumerating histories of masks and counts,
using their full likelihoods. It may reuse
results for permuted histories. Count sites
using sets of rational positions.

In both programs check the repeated full
mixture control. It suffices to convolve the
report laws into a total count and check it
against the single count, since the order
given the total is uninformative. There are
at most 6,561 count vectors for the broad
menus. With the singleton reduction the
adaptive searches have at most 8⁴ terminal
paths counting both actions and answers.
Aim for seconds to tens of seconds per
pass on one CPU. The finite checks cover
these menus alone.
