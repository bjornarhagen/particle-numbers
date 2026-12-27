# 329 · What if the clock has to work at an unknown radius?

[327](../327-retune/) let us give one time that encodes
every answer on a finite list. We had to set the radius
very accurately. Can we choose a time that works across
many radii? Could several readings together let us learn
the radius as we go?

## The experiment

Use one hidden count n from [N,2N). With equal probability
take a uniform prime or a uniform screened composite. A
composite passes the screen of [318](../318-screen/) if
none of the primes through z=⌊√(10 log₂ N)⌋ divides it.
The score is balanced accuracy, including randomness of
the apparatus. For two laws let TV be the largest absolute
probability gap over events. With equal priors the best
accuracy is (1+TV)/2.

Draw the unknown radius R in [1,2] independently of the
count. **Use this same radius throughout**. One report
gives the angle in turns

    n x − t νₙ(R) + error    modulo one,
    νₙ(R) = 2R(√(R²+n²)−R).

Time t and position x are unrestricted. The observer
may use N, both populations, the radius law, its own
independent seed and all earlier reports to choose them,
to stop and to give an answer. All rules are measurable.
Use independent uniform errors on [−ε,ε] for fixed
0<ε≤1/2, independent of n,R and the seed. Keep a common
finite bound on the expected number of reports under
each population. No separate measurement of R is allowed.

## Predictions

* If R has any fixed density, predict best accuracy tends
  to **1/2**, even with the extra gift of the exact wave
  frequency before the first reading. This would rule
  out a common positive advantage across any interval
  of radii of fixed positive length.
* If R has a fixed probability s of coming from a set
  of length zero and the remaining part has a density,
  predict a limiting upper bound **(1+s)/2**. A new shot
  never redraws the radius. Guess that for some such
  laws with *no point masses*, one noisy shot without
  the extra gift attains this bound at ε=1/16.
* A second kind of uncertainty concerns the clock itself.
  Predict a common time offset can be canceled in two
  shots. If a fresh offset with a fixed density is drawn
  each time, predict only chance accuracy in the limit
  without the extra gift.

These alternatives challenge the idea that a few looks
at one instrument can always remove its calibration
uncertainty. They also test whether an uncountable set
of possible radii always rules out the coding scheme.

## Give away the exact frequency

Begin with R uniform on [a,a+σ] inside [1,2], σ>0.
Assume N≥16. Give away y=νₙ(R)/N before the first
report. Each time choice now adds a known angular offset
−tNy. Only the linear phase nx remains unknown.

Write v=n/N. Solve for R and differentiate in y.

    R = y / [2√(v²−y/N)],
    ∂R/∂y = (2v²−y/N) / [4(v²−y/N)^(3/2)].

Indeed squaring the frequency equation gives
n²=ν+ν²/(4R²). We have 0<y≤8 since ν≤4n.
For fixed y in this range the conditional density of
y given n is (∂R/∂y)/σ on **one interval** of v in
[1,2), zero elsewhere, because R decreases with v.
The displayed derivative is at most √2 by
v²−y/N≥v²/2. It decreases in v. Differentiating in
v² gives a numerator proportional to −v²−y/(2N).

Use the [prefix bound](../327-retune/PLAN.md#a-bound-for-all-polynomial-phases-at-once)
D₁ of 327. For every linear phase the two population
averages, restricted to any prefix using full population
denominators, differ by at most D₁≤C(log N)^(−c) for
some c>0. For any subinterval use 2D₁ by subtraction.
Multiplying inside by the conditional density at fixed y
therefore costs at most 2√2 D₁/σ for the difference of
averages. Indeed the nonnegative decreasing weights on
that interval are sums of prefix indicators times their
successive drops, with total drop at most √2/σ.

Fix a cap m≥1 and pad short paths. As in
[327](../327-retune/PLAN.md#how-the-observation-budget-enters)
convolve each angular error with two extra uniform boxes
of half-width ηε, 0<η≤1. At fixed seed, y and report
vector the smoothed product likelihood for the angular
reports is a sum of linear phases in n with absolute
coefficients totaling at most A^m for
A=C log(e/η)/ε. All settings at this path are fixed.
Use the conditional density bound for each term. Integrate
over y in [0,8], seed law and the m report circles. Restore
the original errors at L¹ cost at most mη per group.
The whole history including y and the seed satisfies

    TV ≤ mη + 8√2 D₁ A^m / σ.

In particular for fixed m and ε this tends to zero
by taking N large then η small. The same holds if
σ varies and D₁/σ tends to zero. For expected cost K,
discard histories continuing after m at probability
cost at most K/m per group, then let m increase.

For an arbitrary **fixed** density use finite mixtures
of uniform intervals approximating it in L¹. One can
first approximate by step functions, take positive parts
and normalize. TV is convex under mixing with the same
weights. An L¹ error h in the radius law costs at most
h/2 in TV in each population by averaging the conditional
probabilities of any event given the radius. Apply this
first to capped histories to avoid any change in cost
when approximating the density.

Now include a part of mass s supported on a set of length
zero. Call this part singular as in [321](../321-noise/).
Bound TV by one on that part. The limiting upper bound
for capped histories is therefore s. The original cost
bound still controls the probability of exceeding a cap
in the mixture. This proves the upper prediction. An
independent addition to R with any fixed density, however
narrow, produces a density by averaging its translates.
Here and below keep the resulting radius in [1,2].

## One fixed set that can hold any list of answers

Can all the singular mass contribute even with no exact
frequency and only one bit read from the noisy angle?
The following construction predicts yes for a specially
chosen law.

Take R* from 327, the transcendental number
1+Σ_{j≥1}10^(−j!). Consider finitely many radii c_i R*
with c_i>0 and c_i² rational. Use a finite list of positive
counts. Choose the scales so the numbers n²/c_i² are all
distinct across all pairs (n,i). Then **all** the frequencies
at these pairs are independent over the rationals together
with 1. Indeed

    νₙ(c_i R*) = 2c_i² R* (√(R*²+n²/c_i²)−R*).

Use the [sign product proof](../327-retune/PLAN.md#one-time-can-encode-an-entire-list)
of 327 with the distinct positive rationals n²/c_i² in
place of the squares. Each coefficient c_i² can be absorbed
in a rational relation. The same Vandermonde determinant
is nonzero. Clearing denominators of the product would
give a nonzero integer polynomial vanishing at R*.

List every binary pattern on 2,…,k for every k≥2, in
order of length then lexicographically. Use these patterns
as successive requests. Start with [1,2].

1. Inside each surviving interval choose two distinct
   centers of the form c_i R* with the property above
   for this request and all centers of the current stage.
   This is possible in the interior. There are densely
   many choices of c_i² and only finitely many forbidden
   values when each new scale is picked.
2. By the uniform distribution argument of 327 there is
   a common integer tick at which the arrow at x=0 lies
   strictly within 1/8 turn of the requested target for
   every count at every center. Use zero for P and half
   a turn for C.
3. By continuity keep two disjoint closed subintervals of
   positive length inside each parent, each containing
   its center with all those strict inequalities preserved.
   At stage j take lengths at most 4^(−j).

Intersect the successive unions. The resulting fixed
set has length zero because its stage-j cover has length
at most 2^(−j). Each infinite path chooses a unique point
and different paths give different points. Independent
fair choices between children give a probability law
with no atoms since every point has mass at most 2^(−j)
for every j. **Every** point satisfies every request
at its assigned tick.

For a screened block take the request giving the prime
labels through 2N−1. Reading just the nearer target
succeeds at every radius in this set with ε=1/16. Mix
the law with any fixed density, giving the singular law
mass s. On the density part this same rule scores
1/2+o(1) by the TV bound. This proves sharpness at
expected cost one. We assert no such lower bound for
all singular laws. The construction presupposes the
desired answers and times may be extremely long.

## Does the kind of clock error matter?

At a good radius, read at x=0 at scheduled times 0 and
the assigned tick. A common additive offset in time
cancels exactly on subtracting the angles. With ε≤1/32
the difference of reading errors is at most 1/16 turn,
so the same test succeeds.

Instead draw a fresh independent time offset each shot.
Keep these offsets independent of the count, radius,
seed and angular errors. For
an offset uniform on an interval of length l, multiplying
it by ν and wrapping gives a law within 1/(4lν) of
uniform in TV. Indeed the unwrapped interval has length
lν, so for r its fractional part the wrapped density
differs from one by (1−r)/(lν) on length r and by
−r/(lν) on the rest. TV is r(1−r)/(lν).
Translations and extra angular noise cannot increase
this distance.

For n≥4 we have ν≥n by √(R²+n²)−R≥n/2.
Thus for any fixed offset density the distance goes
to zero uniformly in R and the setting by approximation
with interval mixtures. Replacing the angles successively
by independent uniform reports costs a sum of these
distances as in 327, including with feedback. This gives
chance accuracy at fixed cap, hence for a fixed expected
budget by truncation. This claim uses only noisy angles.
It even applies to known R.

## Tests before scoring

Use standard Python in `radius.py` and independently in
`check.py`, with integers and fractions. No input tables
or pilot. Use the screen of 318 and check
2^(z²)≤N^10<2^((z+1)²). Build population labels by
crossing off multiples and independently by divisibility.

### A camera with the exact frequency

Use N=64,256,1024,4096,8192,32768. Take R uniform
on [1,1+σ] with σ=1 and 1/8. Give the true frequency
and allow at most one more angular reading. At t=0
choose x=1/q for q=2,…,31, with ε=1/64 as in 327.
This reveals the residue of n modulo q exactly. Given
the residue, the extra angular noise carries no more
information. Compare three TV scores

* frequency alone,
* frequency plus a residue, q chosen before learning
  the frequency,
* frequency plus a residue, q chosen after learning it.

For the last two optimize the setting as well as the
decision in the stated menu. The first test gives the
observer a real number with unlimited precision. All
three are stronger than a direct reading at x=0.

Compute rigorous bounds by replacing ν with 2Rn. For
each n the new law is uniform on an interval of length
2nσ. Since

    0≤2Rn−ν≤2R²≤8,
    0<∂ν/∂R = 2(√(R²+n²)−R)²/√(R²+n²) ≤ 2n,

the true density is at least the new one wherever these
intervals overlap. At most length 8 of the new interval
is lost, so the conditional TV cost is at most 4/(nσ).
This bounds the change for any fixed rule including
adaptive choice of q by the same amount per group.
Hence the optimum TV changes by at most 8/(Nσ).

Use four times the replacement frequency, giving [8n,16n]
or [8n,9n]. For a count from a group of size g on an
interval of length l round its density 1/(gl) down to
a multiple of 1/U with U=2^96. On each segment between
consecutive endpoints, accumulate the two rounded group
densities by residue. TV uses half the sum of absolute
differences integrated over the reported number. Use
q=1 for frequency alone. Maximize the integral over q
for a fixed setting and integrate the maximum over q
for an adaptive setting. An optimal rule picks a maximizing
q separately on every segment. Randomization cannot help.
These formulas for the rounded densities give estimates
of TV, since rounding need not preserve unit mass.

The total rounding error in any of these scores is at
most 8N²/U. Indeed take half the sum over both groups
of interval lengths divided by U. There are at most N
counts and each interval has length at most 16N. Thus
use the common error bound

    E = 8/(Nσ) + 8N²/U.

Clip the resulting intervals to [0,1]. Save N, z, σ,
both population sizes, the three exact rounded estimates,
the smallest maximizing fixed q for those estimates
and E in `frequency.csv`.

The driver updates signed masses by residue. The checker
uses the lesser mass in each cell and subtracts the
integrated overlap from half the total rounded mass of
both groups. Require agreement on all recorded values,
0≤alone≤fixed≤adaptive≤1, and all bounds to contain
the corresponding rounded estimate. For N=32768 and
both widths predict

* true adaptive TV below 1/4,
* true adaptive TV strictly above true fixed TV,
* true fixed TV strictly above TV with frequency alone.

Require disjoint certified intervals for strict comparisons.
Record a contradicted prediction as a miss and any overlap
with a decision boundary as unresolved.

### Make one time work at two radii

Use counts 101,121,149,169. Check that they pass the
screen for N=100. Use R* and √2 R*. The squared arguments
n² and n²/2 are all distinct, so the simultaneous coding
proof applies. Try all 256 pairs of patterns at these two
radii. Only the 16 pairs giving the same labels at both
are needed to answer without knowing the radius. In the
extreme control of two identical radii, any unequal pair
must be impossible.

At x=0 scan integer ticks 0≤t<2^17. In `joint.csv` save
the four-letter patterns in increasing count order at the
first and second radius, a flag for the two agreeing, a
flag for both giving the prime labels, the first success
(blank if none) and the total number of successes.
Use the open target arcs from 327. Require the all-P pair
first at zero. Predict the true prime pair is hit, at
least one of the 16 agreeing pairs misses, and at least
one pair with every label reversed between radii succeeds.
No statement about impossibility follows from the finite
window.

As in 327 the driver encloses R* by truncation through
j=4 plus [0,10^(−24)]. Work with u=R² and bound

    ν = 2(√(u(u+n²))−u)

at the two endpoints by integer square roots to at least
24 decimal places. Certify floor(8tν) modulo eight using
monotonicity. Independently take the truncation through
j=5 with extra 10^(−120), and dyadic bounds on R and
√(R²+n²) of accuracy at least 2^(−128) in forming
2R n²/(√(R²+n²)+R). Compare distances to the nearest
integer and half-integer. Require every comparison
resolved and all recorded values reproduced. Repeating
the first sequence of directions as the second must
exclude all disagreements.

Finally check that the guaranteed errors for two
readings with a shared time offset and ε=1/32 still
give the intended labels for each agreeing hit. For
independent uniform offsets on [0,1] and a balanced
choice of the prime and composite groups on these four
counts, require the proof above to bound accuracy by
.505 for any two angular shots. Each population costs
at most 2/(4·100) in TV against the same uniform path
experiment. This comparison excludes the extra frequency
measurement.

Report each miss separately. A disagreement or an
uncertified numerical comparison leaves its conclusion
open. The finite tests do not establish the limits for
densities or the infinite nested construction.
