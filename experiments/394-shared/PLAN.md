# 394 · Can two blind readings give away the sign?

With an independent error spanning one full
turn, the centered instrument of [391](../391-jitter/)
gives a fair coin for every nonzero count.
Suppose the error stays the same just long
enough for a second look. Does the sign
come back? What happens when there is
also a small fresh error at each look?

## A shared angle and a fresh error

Keep the instrument, waves and price per
reading of [384](../384-rotate/). The center
and the reference phase are exact. A single
signed count m between −M and M, including
zero, stays fixed. All angles below are in
turns unless marked. Choose rotation x and
reference phase t at each step. The actual
rotation in batch j is

    x + U_j + E_i.

The shared errors U_j are independent and
uniform over one turn. Each lasts for B
consecutive readings, starting at reading
one for the first batch. The last or only
batch may be shorter. The individual errors
E_i have a common known law and are mutually
independent. Both error sources are hidden
and independent of each other, the wave and
the experimenter's random seed. Fresh binary
draws give answers X=±1 as in 391.

Write e(y)=exp(2πiy), c_m=E e(m E_i),
a_m=|c_m|. Conditional on the shared error,
the mean answer at the chosen settings is

    Re[c_m e(m U_j + m x − t)].

This follows by averaging out E_i. We
have a_(−m)=a_m and c₀=a₀=1. For m≠0
we can equally write the mean as

    a_m cos(φ_j + 2π(mx−t)),

with a fresh hidden uniform phase φ_j
in radians for each batch, since m is
a nonzero integer. For zero count the
mean is always cos(2πt).

Allow feedback within and between batches
and private randomness. Let T be the least
cap on the total number of readings for
error at most ε on **every** m. Unused
slots before a new batch count toward the
cap. We charge only for slots through the
last reading. Use integers B,M≥1 and
0<ε≤1/4. All logarithms are natural.

### Forecasts

If B=1 or any a_m=0 for 1≤m≤M, at least
one pair of signs will always produce fair
coins. This makes the task impossible.
Otherwise, sort a₁ through a_M from weakest
to strongest as a_(1),…,a_(M). Count ties
separately. Define

    g_B(a) = a² min(1, B a²),
    Q_B = max_{1≤k≤M} log(k/ε)/g_B(a_(k)).

We predict, including for a_(1)=1,

    Q_B/44 ≤ T ≤ ceil(2^20 Q_B).                         (1)

These loose constants set the order. We
also give the exact optimum at B=2 when
the two signs of one known nonzero count
are the only possibilities. Both results
extend to any unknown sequence of shared
errors fixed in advance if the procedure
must work uniformly over all such sequences.

## A single pair

Take m≠0. The first answer in a fresh
batch is fair. Even if the second setting
depends on that answer, the product X₁X₂
conditional on the first sign has mean

    (a_m²/2) cos(2π(m(x₂−x₁)−(t₂−t₁))).                 (2)

Indeed after X₁ the uniform phase law gets
multiplied by 1+X₁ a_m cos(φ+2π(mx₁−t₁)).
Average the second mean against that law.
The product of cosines averages to half
the cosine of their difference, and the
remaining cosine averages to zero.

Suppose m=+1 or −1 with no individual
errors. Start at x₁=t₁=0. Next set
x₂=t₂=1/4. Each answer alone is fair.
For +1 the mean product is +1/2, so the
answers agree three times out of four.
For −1 they disagree three times out of
four. **Guess +1 on agreement and −1
otherwise for 75% success on either sign.**

More generally let the only counts be ±m
with known m>0. At B=2 this experiment
costs exactly one fair draw and one sign
test as in [391](../391-jitter/PLAN.md#exact-answer-for-the-two-signs-of-one-count)
per completed pair. The contrast of the
test is a_m²/2. The two settings of that
test are the differences in (2).
Specifically, take

    x₂−x₁=1/(4m),       t₂−t₁=1/4.

This gives the two possible mean products
±a_m²/2. Any other pair of differences
can be simulated from this sign test by
391. Draw the first fair answer privately,
simulate the product at the chosen differences
and multiply by that first answer to recover
the second answer. Fresh pairs use independent
phases and a final unpaired answer is fair.
Thus for n readings the exact optimum
success on the worse sign is

    Pr(Z>p/2) + Pr(Z=p/2)/2,                             (3)

where p=⌊n/2⌋ and Z counts successes on p
independent trials of chance 1/2+a_m²/4.
Use majority with a fair tie. Even with
a_m=1 this never reaches one at finite n.

For fixed unknown offsets the uniform
case supplies a lower bound on worst
error by averaging. Attain (3) by choosing
x₁ afresh at random on a uniform grid of
more than 2M marks in each pair, with
t₁=0. Ignore the chosen origin when
decoding the product. The extra term from
multiplying cosines now averages to zero
over the grid since 0<2m≤2M. The products
are independent with the stated means for
every offset sequence.

## Many possibilities with feedback

We prove the lower bound in (1). Pad any
procedure to n readings by discarding
unused answers. Include its random seed in
the record. Work with one nonzero count at
a time and write a=a_m. Compare the true
law with the same procedure receiving
independent fair coins.

### A batch starts with no signal

Let D(P‖F) be the expectation under P of
the log probability ratio of P to F, using
densities for continuous variables. This
is nonnegative by convexity of y log y.
Ratios multiply along a record, so D is
the sum of the expected conditional values.
For one binary answer with mean μ against
a fair coin, D≤μ² by log(1+y)≤y as in 391.

Condition on an arbitrary seed and past
when starting a batch. Include its uniform
phase φ in both laws, independent of the
fair answers in the comparison law. After
j answers the joint D is at most j a²,
by the bound on the conditional means given
φ. Factor the same ratio in the opposite
order, first the answers and then the phase.
Thus the expected D of the updated phase
law from uniform is also at most j a².

For the next setting, let z be the average
of cos(φ+τ) under this updated law, with
τ chosen from the history. Its square is
at most twice the D from uniform. To see
this, for any variable W in [−1,1] the
log of E exp(t(W−E W)) is at most t²/2.
Its value and derivative vanish at zero
and the second derivative is the variance
under weighting by exp(tW), at most one.
For W=cos(φ+τ) under uniform φ the mean
is zero. Compare the updated law to the
uniform density reweighted by exp(tW) and
normalized. Nonnegativity of that divergence
gives D≥tz−t²/2, so take t=z.

The next binary mean given just the history
is a z. Its expected divergence from a fair
coin is therefore at most

    a² min(1, 2j a²).

Summing over a batch of d≤B readings gives

    D ≤ min(d a², d(d−1) a⁴) ≤ d g_d(a).                (4)

In particular this holds for a shortened
final batch. Summing over all batches gives
D≤n g_B(a) for the entire record.

As in [391](../391-jitter/PLAN.md#many-weak-counts-cost-more),
of the two signs of the k weakest counts
some label has probability at most 1/(2k)
of being returned under fair coins. Its
own law requires probability at least 3/4.
Grouping the record by that event gives
D≥(3/4) log(2k)−log 2≥log(k)/4 for k≥2.
By monotonicity, also allowing k=1,

    n g_B(a_(k)) ≥ log(k)/4.

### Accuracy for the two signs

At any common past and seed, consider the
conditional batch laws P and Q for ±m on
d readings. Write A(P,Q)=Σ√(P Q) for their
affinity. We claim

    A(P,Q) ≥ exp(−4d g_d(a)).                             (5)

* When d a²≤1/2, (4) bounds the divergence
  from fair F by d²a⁴ under each sign.
  Jensen gives A(P,F)≥exp(−D(P‖F)/2),
  hence ‖√P−√F‖²≤D(P‖F) in Euclidean norm.
  Use the triangle inequality through √F
  to get A(P,Q)≥1−2d²a⁴≥exp(−4d²a⁴).
  Here log(1−y)≥−2y for 0≤y≤1/2.
* When d a²≥1/2 and a²≤1/2, couple the
  two hidden phases to have the same value.
  With phase given, each next answer has
  mean in [−a,a] under either sign. The
  square roots of the probabilities at
  mean μ form a unit vector at angle
  arccos(μ)/2. Thus the least affinity
  is √(1−a²), at opposite endpoints.
  Multiply these bounds along the record
  by summing over the last answer first.
  Forgetting the phase only increases
  affinity by Cauchy–Schwarz. This gives
  (1−a²)^(d/2)≥exp(−d a²), sufficient
  since g_d(a)≥a²/2.
* For a²>1/2, fix a leaf so each phase
  shift τ along it is fixed. Write each
  conditional answer probability as

      (1+s a cos(φ+τ))/2 = |u+s v exp(i(φ+τ))|²,

  where s is that answer and u,v are
  the sum and difference of √(1+a) and
  √(1−a), respectively, divided by 2√2.
  The product is a squared polynomial
  magnitude in exp(iφ). Integrating over
  the uniform phase sums the squared
  coefficient magnitudes. Even the constant
  term gives u^(2d)≥4^(−d). Thus each
  leaf has at least this probability under
  both signs, giving A≥2^(−d) on summing
  over all leaves. Here g_d(a)≥1/4.

The common-past bounds in (5) multiply
across batches by summing backward, with
the same seed included under both signs.
By the [variation bound in 384](../384-rotate/PLAN.md#a-bound-even-if-the-next-setting-uses-the-answers),
success at error ε requires

    exp(−8n g_B(a)) ≤ A(total records)² ≤ 4ε(1−ε).

Thus n g_B(a)≥log(1/ε)/40 using
4ε^(4/5)(1−ε)≤1 for ε≤1/4. Apply this to
the weakest pair, use monotonicity and add
the two bounds on the logs to prove the
lower bound in (1).

## Recover every count with a finite menu

Use n=ceil(2^20 Q_B). Let

    b=min(B,n),        r=⌊n/b⌋,        s=⌊b/2⌋.

Thus b≥2. Use the first 2s readings of
each of r batches, discarding a last odd
slot in each and any additional tail.
When B>n this is one shortened batch.

Choose x uniformly on marks h/R from
h=0 to R−1, where R is the first power
of two above 2M. Choose t at 0 or 1/4
with equal chances. Use independent
choices throughout. For each candidate
ℓ from −M to M compute

    Y_i(ℓ) = X_i e(t_i−ℓ x_i).

Condition on **any** shared error sequence.
These variables at fixed ℓ have magnitude
one and are independent through time.
Their conditional means in batch j are

    z_j = c_m e(m U_j)/2     if ℓ=m,
          0                  otherwise.

Indeed the two references cancel the
conjugate term of the real part, and the
grid average of e((m−ℓ)x) vanishes for
every false count. This includes zero as
either the true or a competing count.

In batch j let A_j and D_j be the sums
of Y_i(ℓ) on the first and second halves
of s slots. Score the candidate by

    Σ_j Re(A_j conjugate(D_j)) − r s² a_ℓ²/8.

The expected score is r s² a_ℓ²/8 for
the true count and its negative for any
other candidate at that candidate's own
contrast. The shared angle has canceled.
Choose the largest score and the smallest
count on ties. No feedback is used. We
allow exact settings and comparisons,
log₂ R+1 random bits per reading and
order (2M+1)n terms of work.

### A bound on the chance of the wrong sign

Write H_j=A_j−s z_j and J_j=D_j−s z_j.
For each half, in any direction u, the
centered sum satisfies

    E exp(t Re(H_j conjugate(u))) ≤ exp(t² s |u|²/2).

Use the bounded variable estimate above
on each summand before centering and
multiply. Testing positive and negative
real and imaginary parts against √(v/2)
and optimizing t gives for v≥0

    Pr(|H_j|²>v) ≤ 4 exp(−v/(4s)).

First handle the quadratic fluctuation.
For |t|≤1/(2s), put λ=t² s/2≤1/(8s).
Condition on H_j and apply the directional
bound to J_j. Integration of the tail gives

    E exp(t Re(J_j conjugate(H_j)))
        ≤ E exp(λ |H_j|²)
        ≤ 1+4λ/(1/(4s)−λ)
        ≤ exp(16 s² t²).

Use either one-sided tail over all r
batches with threshold r s² a_ℓ²/16.
Apply the exponential bound at magnitude
min(a_ℓ²/512,1/(2s)). The probability is
at most the exponential of minus

    r min(s² a_ℓ⁴/16384, s a_ℓ²/64).

The remaining linear fluctuation vanishes
for false counts. At the true one it is

    s Σ_j Re((H_j+J_j) conjugate(z_j)).

Its exponential moment is bounded by
exp(t² r s³ a_m²/4) by the directional
bound. At the same threshold the one-sided
probability is at most exp(−r s a_m²/256).
Consequently the probability that a score
has the wrong sign, counting zero as a
failure, is bounded by

    2 exp(−r s g_s(a_ℓ)/16384).

For B≤n, rs≥n/6 and g_s(a)≥g_B(a)/3
since s≥B/3 and r≥n/(2B). For B>n,
s≥n/3 and n a_ℓ²≥2^20 log(1/ε) for
all ℓ including zero. Then g_s(a_ℓ)=a_ℓ².
Either way at rank k the bound is at most
2(ε/k)³ since 2^20/(18·16384)>3. Use
k=1 also for count zero. Summing over
all signed counts gives at most

    4 Σ_{k≥1} (ε/k)³ + 2 ε³ ≤ 8 ε³ ≤ ε

by an integral comparison from one.
This proves (1). It holds for every fixed
sequence of offsets too, since the lower
bound under random offsets applies to
a guarantee uniform over all sequences.

## What the batch length buys

* With no fresh errors, two readings per
  batch suffice to reduce the cost from
  infinite to order log(M/ε). No larger
  batch improves that order.
* At a particular contrast a, g_B(a)
  grows with B up to B=1/a². This is
  the change in our bounds. The exact
  optimal cost need not follow the same
  steps. If every a≥1/√B, Q_B equals
  the measure Q of 391 with purely
  independent errors.
* If the fresh error law itself loses
  all contrast on a pair, the shared
  angle cannot help. In particular a
  fresh uniform error of full width
  137° keeps ±360 hidden for every B.

For fresh uniform errors of golden full
width w=(3−√5)/2 turns, use Fibonacci
numbers starting at F₀=0, F₁=1. Whenever
F_j≤M<F_(j+1) with j≥6, the [exact steps
in 391](../391-jitter/PLAN.md#exact-steps-at-the-golden-angle)
show that the weakest contrast a occurs at
F_j and rank one sets Q. Since the extra
factor in Q_B,

    1/min(1,B a_(k)²),

also attains its maximum at rank one, we get

    H = a^(−2) = [π F_j w / sin(π φ^(−j))]²,
    Q_B = log(1/ε) H max(1,H/B),        φ=(1+√5)/2.        (6)

Thus the cost for B≥2 has order

    M⁴ max(1,M⁴/B) log(1/ε),

meaning upper and lower bounds up to
absolute positive factors. This follows
from H/F_j⁴ tending to 5w² as in 391.
With pairs the cost grows like M⁸ at
fixed accuracy. A batch length of order
M⁴ brings back the M⁴ law of 391.

For a general fresh uniform width w>0
with no zero through M, let d_m be the
distance of mw from the nearest integer,
δ=min d_m and η=min(d_m/m) over positive
counts through M. Write R₁=Mη/δ. By
[the two-distance test](../391-jitter/PLAN.md#two-distances-for-uniform-errors)
Q has order (w/η)² log(R₁/ε). Every
contrast is at least 2η/(πw), and at
least R₁/4 of them are at most 3η/w.
So Q_B has order

    (w/η)² max(1,(w/η)²/B) log(R₁/ε).

For the upper bound increase Q by the
largest extra factor. For the lower use
the same group of at least R₁/4 weak
counts as in 391, whose last rank k
gives log(k/ε)≥log(R₁/ε)/2.

## Finite challenges before scoring

Use standard Python alone, no input tables
or numerical pilots. Compare every field,
order and row count. Keep any misses including
equality on strict forecasts. A disagreement,
failed control or unresolved rounding leaves
the affected result open. The general claims
and constants require proof review.

### Can longer batches make feedback useful?

Use the known pair ±1 and a fresh individual
error equal to zero with probability 1/r₀,
otherwise uniform over one turn. Take
r₀=1,2,4 in order, so a=1/r₀. In each case
use b=1,…,8 readings in **one** batch with
a uniform shared error. Compare settings
fixed before any answers to settings allowed
to depend on earlier answers. Use the same
menu in both cases. Write

    x−t=j₊/4,         x+t=j₋/4,

where j₊ and j₋ independently range from
0 through 3. These equations can always
be solved. Conditional means for the two
signs are a cos(φ+j₊π/2) and a cos(φ+j₋π/2)
using the same uniform φ=2πU₁ by evenness.
There are sixteen settings. We leave the
full continuous menu open beyond b=2.

Maximize equal-prior success over settings
and final decisions. It suffices to test
deterministic policies since a random
strategy is an average. The same optimum
holds for the worse sign with private
randomness. Mix an optimal policy equally
with its version swapping j₊ and j₋ at
each node and swapping the final guess.

Save 24 rows in `pairs.csv` in the order
above. Give r₀,b and three exact success
probabilities as reduced fractions. Use
first the optimum (3) with a new shared
error every **two** looks. Next give the
one-batch optima with fixed settings and
then with feedback.

### Two exact optimizations

Along a history keep two histograms of
four entries, one per sign. On a positive
answer count the two phase indices as
chosen. For a negative answer add two to
each index modulo four before counting.
The probability of that path under each
sign depends only on its histogram. It is
the uniform integral over φ of the product
of (2r₀+2 cos(φ+jπ/2))/(4r₀) at all its
counted indices j. Use common denominator
(4r₀)^b for the two leaf masses.

For each leaf add the larger mass to the
success total, finally dividing by two.
For feedback, at each earlier state take
the largest sum of the two successor values
over all settings. A state records both
histograms. Continuation values depend
only on those histograms because they
specify both full likelihoods as functions
of φ. Cache the results. At depth d there
are at most binom(d+3,3)² such states.

* For the driver take the constant Laurent
  coefficient in the product with factors
  2r₀+i^j Z+i^(−j) Z^(−1). Keep real and
  imaginary parts as integers and require
  a real result. Normalize the first setting
  to (0,0) by separate rotations under the
  two hypotheses. Later take j₊=0 or 1,
  since adding two to both indices simply
  exchanges the two answers. For fixed
  settings test every multiset of b−1 more
  choices. Their order does not affect
  total success. Test all 2^b answer strings
  for each. At b=8 there are 3,432 multisets.
* For the checker expand the four different
  factors in powers of cos φ and sin φ.
  Odd moments in either variable vanish.
  The average of cos^(2j) φ sin^(2k) φ is

      (2j)! (2k)! / [4^(j+k) j! k! (j+k)!].

  Indeed average (u cos φ+v sin φ)^(2j+2k).
  Rotate to get (u²+v²)^(j+k) times the
  average of cos^(2j+2k) φ, the central
  binomial coefficient divided by 4^(j+k)
  by complex exponentials. Compare coefficients.
  Require integer masses in the stated units.
  Use all sixteen settings for feedback and
  minimize total error. For fixed settings
  test multisets of b choices among eight
  by answer reversal, with no restriction
  on the first beyond that reduction. Group
  outcomes by the number of plus answers
  on each repeated setting and weight by
  the binomial coefficients.

For (3) use a binomial sum in the driver
and direct enumeration of product strings
for the two signs in the checker. Require
all three columns between 1/2 and one,
strictly below one, nondecreasing with b,
with agreement at b=1,2 and in the order
listed from least to greatest allowing ties.
Indeed, in a single batch we may use the
two-look test repeatedly with independent
x₁ uniform on four marks at each pair.
All choices lie in the menu. Conditional
on the shared error and averaging over
these choices, the products remain independent
with the required laws. Hence some fixed
sequence does at least as well in the
equal-prior average.

For each r₀ forecast no gain from the third
answer over two, including with feedback.
Forecast strictly better feedback than fixed
at b=4 for r₀=1 and at some b≤8 for every
r₀. At b=8 forecast that fixed settings
with one shared error strictly outperform
four separate pairs for every r₀.

### How long must one error last?

With golden fresh error and ε=exp(−4),
set M=F_j for j=6,…,18. Let K=⌈H⌉
in (6). This is the first integer batch
length that brings Q_B down to Q=4H.
Use (6) from the proof. In `blocks.csv`
take j in order. Within each j use

    B=2^h for h=1,4,8,12,…,52,

then K−1 and K in that order even if
repeated. Save 208 rows with j,M,B,K,
⌈Q⌉,⌈Q_B⌉,⌈Q_B/44⌉ and ⌈2^20 Q_B⌉.
The final two are bounds for the full
range of signed counts. Require positive
ordered bounds. Check Q_B≥Q with equality
exactly when B≥K. Require K>2, strictly
increasing with j, and check Q_B is
nonincreasing through the powers of two.
Compare before rounding to storage.

Predict .729<K/M⁴<.730 from j=10 onward
and 6.85<K(j+1)/K(j)<6.86 from j=11.
At K−1 the increase in Q_B over Q is
strictly positive. Predict that rounding
both up hides this last increase on at
least one of the thirteen ranges. Test
this on the two rounded Q columns.

Use rational enclosures for all comparisons
with at least 160 fractional bits when
rounding intermediates. Refine if necessary.
For exact equality at B≥K use the same
expression. Check adjacent integers for
all ceilings.

* The driver uses an integer square root
  enclosure of √5, the power φ^(−j) from
  (6), and the sine series at π φ^(−j).
  Use π=16 arctan(1/5)−4 arctan(1/239).
* The checker bisects for √5 and uses the
  distance d of M w from its nearest integer.
  Enclose a directly as cos(π(1/2−d))/(π M w).
  Use π=4 arctan(1/2)+4 arctan(1/3).
  Evaluate g_B directly using the test
  B a²≥1. Recheck K−1 and K on either
  side of that test.

Use the [arithmetic rules of 391](../391-jitter/PLAN.md#independent-arithmetic)
for the arctangent identities and alternating
series remainders. Neither program imports
another study. Aim for seconds to a minute
on one CPU for each pass.
