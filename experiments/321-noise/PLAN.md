# 321 · Can one noisy angle still reveal the entire count?

At a known fraction x of a lap, a calibrated steady winding makes
nx turns. Add an independent random error and wrap the report around
the circle. Which uncertainties leave enough information to read
the hidden integer n ≥ 2?

[318](../318-screen/) found that even a clever observer loses the
advantage of a noisy reading in a particular balanced prime test as
the counts grow. Its errors were uniform on intervals. Here we
challenge three possible explanations.

* Perhaps the important thing is that **each individual error value
  has probability zero**. We predict a counterexample with just this
  property. A single exact noisy report will give the entire count
  with probability one.
* Perhaps that example needs an extremely accurate camera. We
  predict that rounding to any fixed finite number of angle bins,
  or adding even a tiny independent uniform jitter, restores the
  limiting result for that example. At finite counts we expect
  some of the rounded and jittered tests to stay perfect.
* Perhaps an occasional useful report helps only in proportion
  to its frequency. We predict different sharp bounds depending
  on whether we limit the maximum number of looks, the mean number
  or both. Sometimes waiting for one good report gives certainty
  with a bounded mean cost.

## Which experiments and errors count?

Use the same instrument at every count and scale. It may choose
positions from a private random seed and previous reports. The seed
law is independent of the count and the range. More generally allow
the **angular** reports of [305](../305-movies/PLAN.md#the-class-of-measurements)
with its measurability and continuity requirements. In particular,
each ideal unit arrow at a fixed history is uniformly approximable
in n by integrals of linear and quadratic phases as in
[318](../318-screen/PLAN.md#from-harmonic-averages-to-histories).
Only the noisy report reaches the observer. All errors use the
same law and are independent of one another, the private seed and
the input count. No sensor receives a signal identifying which
type of error occurred.

Take this law on the circle, measured in turns.

* With probability s the error is drawn from a distribution S
  concentrated on a Borel set A of zero length. Call this part
  singular. It may have point masses or have none.
* With probability 1−s the error has an ordinary nonnegative
  integrable density f of integral one with respect to length.
  This part assigns zero probability to every set of zero length.

Thus s is the largest probability the error can give to any set of
length zero. We include s=0 and s=1. The distinction matters even
when the error has no atoms, meaning that every individual value
has probability zero. We assume exact real reports and measurable
decisions for now. An exact decision on a set of zero length may
require unbounded precision and need not be a finite calculation.

Use two ways to score a prime or composite answer.

1. Use the worst success probability over all n ≥ 2, meaning the
   infimum, with private choices and measurement errors counted.
2. Use the screened balanced test of 318. With equal probabilities
   select a prime or a composite uniformly from its group in
   [N,2N). Exclude composites divisible by any prime through
   ⌊√(10 log₂ N)⌋. Take N to infinity. The final decision may know
   the two distributions for each N. The instrument including its
   stopping rule stays fixed.

## Sharp prediction for a budget of reports

Let m be a positive integer maximum and K ≥ 0 a finite upper bound
on the expected number of reports **for every input**. A rule may
make no readings. It can toss a fair coin when it has no answer.
Call a draw from S a hit. Put

    h = min(1−(1−s)^m, s K).

We predict the sharp success probability for either score is

    (1+h)/2.

For the second score we mean a limiting upper bound for each
fixed observer, attained by one fixed strategy. With only a maximum
use h=1−(1−s)^m. With only a finite mean budget use h=min(1,s K).
In particular any s>0 allows success one with mean cost 1/s if
there is no maximum. This counts camera reports only. Deciding
the label of a supplied count remains ordinary arithmetic.

### What a hit can tell us

For almost every fixed x, **one exact report identifies whether
there was a hit and, if so, the count**, with probability one
for each n. Form the countable family of sets kx+A for integers
k ≥ 2, taking positions modulo one. Report a hit with count k
if the reading belongs to exactly that one set.

The part with density misses the union with probability one.
On a hit at count n the reading belongs to nx+A. For each k ≠ n,
average the chance of also belonging to kx+A over uniform x.
For any fixed error u the point (n−k)x+u is uniform and hits
A with probability zero. Integration over S and interchange of
the two probability integrals gives zero. Remove the exceptional
positions for all countably many pairs. One position works for
every n. The sets involved are Borel. The detector need only work
almost surely for each input.

For s>0 start by waiting for a hit, stopping at m if necessary.
The chance of a hit is q=1−(1−s)^m and the mean length is
1+(1−s)+…+(1−s)^(m−1)=q/s. Without a maximum use q=1.
Enter this procedure with probability min(1,s K/q), or always
when only the maximum applies. Guess fairly if we skip it or
finish without a hit. This gives the claimed score at every n.
For s=0 simply guess, giving one half with either budget or both.

### Can failed attempts themselves carry information?

Let τ be the number of reports. Preassign the independent error
types. The event of taking report j is decided before its type
is drawn. For each input the expected number of hits equals

    Σ_{j≥1} s Pr(τ ≥ j) = s Eτ.

The probability of any hit is at most this and also at most
1−(1−s)^m when a maximum applies. The observer might learn from
the reports even if no hit occurred. We must account for this
without assuming that the stopping time and errors are independent.

Compare the two populations on stopped histories **with no hit**,
including the seed. These are measures of mass at most one.
Keep only histories stopping by L, taking L=m if there is a cap.
With only a mean bound the omitted mass is at most K/L in each
population. Run the same rule with density f alone up to L,
keeping the information about whether the rule stopped. On a
history stopping after j ≤ L readings multiply its probability
weight by (1−s)^j. Discard paths that did not stop. This gives
exactly the kept measures by independence. We require no bound
on how long the rule might run under f alone.

For each fixed L the full padded laws under f alone approach one
another in total variation. Here is the adaptation of
[318](../318-screen/PLAN.md#from-harmonic-averages-to-histories).
Approximate f in integral of absolute difference within δ by a
nonnegative continuous probability density on the circle. One
can first approximate by finite step functions on intervals,
take the positive part, smooth the edges and normalize. Replacing
the factors in the path density one at a time costs at most Lδ
in integral of absolute difference. Integrate later reports first.
Pad early stops with unused independent reports. At each fixed
seed and report vector the settings are fixed. The smoothed path
density is a product of continuous functions of the ideal arrows.
Uniform approximation and the harmonic comparison in 318 give
the same limiting average for the two populations. A bound by
the maximum density to the power L permits integration over seed
and report volume. Let δ decrease to zero.

Discarding and weighting paths by a fixed function between zero
and one preserves convergence of the absolute difference in
integral. Let L grow if needed. Thus the two measures of histories
without a hit become indistinguishable, even in their total masses.
If the mean hit probability across the two groups is p, correct
answers on paths with a hit contribute at most p to the balanced
score. Correct answers on the other paths contribute at most
(1−p)/2 plus a quantity tending to zero, by comparing the two
measures on the prime decision event. Since p ≤ h, this proves
the limiting upper bound. Any success guaranteed on every input
would also hold in every such balanced test. This gives the first
upper bound as well.

For the special choice f=1 on the circle the paths without hits
are identical in law across all counts, including their masses.
In this case the upper bound already holds for any finite balanced
pair of populations. Other densities can help on finite tests.

## An explicit position and an error with no atoms

Use independent fair digits ξⱼ equal to zero or one. Let S be
the law of

    T = Σ_{j≥1} ξⱼ 4^(−j).

Take A to be the set of all these sums. It lies in [0,1/3].
Each prefix of length b leaves an interval of width 4^(−b)/3.
The 2^b intervals are disjoint, have total length 2^(−b)/3 and
each has probability 2^(−b). Their nested intersections describe
a closed set of length zero with no point masses. Multiplying
by 4 and removing the integer part leaves a point of A again.
The difference of any two points of A therefore stays within
1/3 of an integer after multiplication by **any** power of four.

Set

    x = Σ_{r≥1} aᵣ 4^(−r²),   aᵣ = 2 for odd r, 1 for even r.

For a positive gap d write d=4^v h with h indivisible by four.
Choose arbitrarily large r of a parity making h aᵣ equal to 2
modulo four. If h is odd take r odd. Otherwise take r even.
Multiply dx by 4^(r²−1−v). The earlier terms become integers,
the term at r is a half turn modulo one and the remaining tail
tends to zero for this fixed h by the growing gaps between squares.
Eventually the result is farther than 1/3 from any integer. Thus
dx cannot be a difference of errors modulo one. **All translates
nx+A are disjoint.** For pure S this holds for every allowed digit
sequence. The rule can be stated simply as finding the unique
count whose predicted angle leaves an error in A. Membership is
an infinite condition. A bounded list of possible counts will
also let us test a finite version below.

## Two ways of losing the advantage

1. Give each report extra independent additive jitter whose
   wrapped value has density g on the circle. This includes
   uniform jitter on an arbitrarily short interval of fixed
   positive length. The combined error has density
   ∫ g(y−u) dν(u), where ν is the original error law. This follows
   by integrating over the first error and translating the second.
   The new singular fraction is zero. The limiting accuracy
   bound returns to one half.
2. Suppose ν has no atoms. Give the observer only a finite bin
   index for each report. At any fixed seed and earlier bin
   history partition the circle into finitely many arcs before
   receiving that report. Each index probability is a continuous
   function of the ideal direction. As the direction changes,
   only errors near translated endpoints can change bins, and
   the endpoints have zero probability. For any fixed seed the
   tree up to depth L is finite. Each path probability is a
   product of these continuous functions, so the comparison of
   318 applies on each path. Summing the absolute differences
   and integrating over the seed works by the bound two on this
   sum. Truncate by the same K/L argument if needed. Again the
   limiting accuracy bound is one half.

Both changes concern the measurement itself. Giving an exact
report to a detector and asking for its answer as one bit still
allows the zero-length test. Nor do the bounds concern precision
or a jitter width chosen anew for each N.

## Tests before scoring

No numerical pilot. Use standard Python, exact integers and
fractions. The predictions below follow from the calculations
except where marked as guesses. Include all results and report
every contradiction. Test the finite controls independently of
the limiting claims. No simulation can check an infinite digit
test or establish the limits.

### Waiting or stopping

Use f=1, s in {0,1/8,1/2,1}, m in {4,8} and K in {0,1/2,1,2,4}.
In `budgets.csv` save s, m, K, entry probability, expected reports,
hit probability, balanced accuracy and the accuracy with just
the cap. In `noise.py` enumerate every string of error types
through m with its exact probability. Stop at the first hit or
the cap, then choose the entry probability using the calculated
cost. Skip entirely at s=0. Require the formulas above in
`check.py`, including expected cost at most K. At s=1/8, m=8,
K=4 require accuracy 3/4. At s=1/2, m=4, K=2 require 31/32
with mean cost 15/8.

### How many digits must the camera keep?

Use N=64 and 256 with the two screened populations above. The
cutoffs are 7 and 8, so in both cases exclude composites divisible
by 2, 3, 5 or 7. Use every label in the range. Use S above and
the **first three terms** of our explicit position,

    B = 4⁹,    x₀ = 1/2 + 1/256 + 2/B,    a = B x₀.

This fixed rational camera repeats after B/2 counts. We chose
it for the finite controls. The infinite position x is used in
the proof for unbounded counts.

Record b base-four places by taking the integer part of 4^b
times the wrapped report. For b=0,…,9 form both class
distributions with noise S. The exact report in units of 1/B is

    (n a + R + T′) modulo B,

where R runs uniformly through the 512 integers with nine
base-four digits in {0,1} and T′ is independent with law S.
Since 0 ≤ T′ ≤ 1/3, every b here uses just the integer part
modulo B followed by dropping 9−b digits.

In `resolution.csv` save N, b, the two population sizes, the
number of bins used by both classes, the total variation TV of
the two distributions, best balanced accuracy and best balanced
accuracy with s=1/2 and f=1. For equal priors the best score
is (1+TV)/2 with TV half the sum of absolute probability
differences. Mixing in the same uniform distribution halves TV.

Predict TV=0 at b=0. Require TV<1 through b=7 and TV=1 at
b=8 and 9. TV cannot decrease with b. For the overlap at b=7
try the pairs 101 and 121, 269 and 289. Give the prime the
prefix R=20·1024+64 and the composite R=16. Their fine indices
differ by eight and fall in the same group of sixteen.

To test the disjointness claim, every gap d between two counts
in these populations is even and at most 254. Write d=4^v h
as above, so v≤3. Use distance on the circle.

* If h is odd then v≥1. Multiplying dx₀ by 4^(8−v) gives a
  half turn modulo one. Thus after adding any two errors the
  distance between the reports is at least
  1/(6·4^(8−v)) ≥ 8/(3B).
* If h is even multiply by 4^(3−v). The result modulo one is
  a half turn plus h/2048. The separation after errors is
  at least (1/6−254/2048)/4³ > 8/(3B).

These bounds use the difference property of A and the fact that
multiplication by k increases circle distances by at most k.
Consequently the integer indices n a + R for distinct counts
are separated by at least three fine bins. As every count here
is odd, these indices are all 2 or 3 modulo four. Each group
of four fine bins therefore contains indices from at most one
count. This proves the prediction at b=8.

### How much extra jitter causes the first mistake?

Keep the same two ranges and x₀. Use pure S and add a fresh
uniform error in [0,k/B] turns, for

    k = 1, 2, 3, 4, 16, 256, 4096, 65536, B.

Compare the b=9 report with the exact continuous angle. In
fine-bin units this jitter is D+U, D uniform on 0,…,k−1 and
U independent uniform on [0,1). For either population let q be
the distribution of (n a + R + D) modulo B. Then the angle in
these units adds the independent T′+U. The binned report adds
one to the index with probability E T′=1/6, and zero otherwise.
Thus its distribution is

    rᵢ = (5 qᵢ + qᵢ₋₁)/6

with indices wrapped. For any two laws a common random
postprocessing cannot increase TV, since each new event is
evaluated by a function between zero and one on the old reports.
In `jitter.csv` save N, k, TV between the two r distributions
and TV between the two q distributions. These give lower and
upper bounds respectively on the TV of the exact angle. The
lower one is the actual binned TV. Keep the two distinct.

Require both bounds one for k=1,2 and zero for k=B. At k=3
require a lower bound below one and an upper bound equal to one.
At k=4 require the upper bound below one. Check that both
bounds never increase when going from k to a listed multiple
of k. Such a change adds an independent uniform choice among
shifts by multiples of k. **Guesses.** At k=B/4 the shorter
range with its single surviving composite still gives lower
bound above .10. The wider range, spanning nearly a full turn
in the n/256 term on the odd counts, gives upper bound below .10.

For the exact first overlap try 109 and 121, 277 and 289.
Give the prime R=16·1024+21 and the composite R=4·1024.
Their integer indices differ by exactly three. Check these
witnesses directly. Allowing the tail T′ makes the smallest
distance 8/(3B), since zero and 1/3 belong to A and every
neighborhood of either has positive probability. The separation
bound above proves this is a minimum for both populations.
Uniform jitter of width up to this distance permits perfect
classification of the continuous reports. At equality any contact
is confined to endpoints of the finitely many enlarged intervals
from these prefixes and has probability zero. At any greater
width the two densities are positive together on an open interval
by the endpoint neighborhoods. Thus at k=3 the exact TV really
is below one even though the upper bound alone is inconclusive.

### Independent checks

The driver crosses off multiples to obtain the classroom labels,
builds prefix counts by adding one digit at a time, groups the
fine counts into coarser bins and uses circular running sums for
the jitter. The checker constructs composite labels from products,
enumerates digit strings directly and counts the coarse readings
from each count and prefix. For jitter use signed interval
endpoints for q and for the mixture of shifted intervals giving
r. Sum the positive parts over runs of constant height. Keep the
original population sizes when combining probabilities. Verify
the witnesses, all table rows, inequalities and decisions using
exact arithmetic. A disagreement between implementations leaves
the affected result unresolved. A failed guess stays a miss.
