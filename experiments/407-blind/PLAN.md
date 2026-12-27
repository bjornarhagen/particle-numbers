# 407 · When must a good test start learning the sign?

In [404](../404-four/) every optimal
four-reading test for +1 versus −1
left the sign completely unknown until
the last answer. Does that continue?

We predict the first break at **five
readings** and a strict loss at every
larger budget. There is a cost to using
only one answer for the decision. Even
if we spend the rest learning how to aim,
the small angle error that remains can
still spoil the last answer.

## Scope and predictions

Keep the [model of 404](../404-four/PLAN.md#model-and-prediction).
The sign h is +1 or −1 with equal prior.
The hidden phase vector V is uniform on
the unit circle, common to all n readings.
On each reading choose a unit direction
for each sign. Under h the answer is ±1
with mean V dotted into its direction.
Given V each reading uses fresh independent
randomness. Rotation and reference phase
give the two directions as in 404. Allow
feedback, exact settings, independent
private randomness and free processing.
We count only the readings. Use dummy
readings for an early decision.

Call a prefix **blind** if the joint law
of the answers so far and the private
seed is identical under both signs.
In particular the observer who knows
the seed has learned nothing about h.
We ask about a blind prefix of length
n−1. The answers in it may depend on
each other and be informative about V.

Let Eₙ be the minimum error, and Bₙ
the minimum with this blind prefix.
These equal-prior errors can also be
guaranteed on each sign by symmetrizing.
Toss a fair coin at the start to decide
whether to exchange the two direction
lists and exchange the final labels.
This preserves blindness when imposed.
The optima exist by compactness of the
finite trees of settings and continuity
of the path probabilities. Prefix equality
defines a closed constraint for fixed
seed and must hold for almost every seed
of any admissible randomized rule.

We predict

* For 1≤n≤4, Eₙ=Bₙ and every optimal
  rule has a blind prefix of length n−1.
* For every n≥5, Eₙ<Bₙ. We give explicit
  rules, without claiming optimality for
  their unrestricted scores.
* The sharp large-n blind error satisfies
  Bₙ ∼ 1/(4n). Unrestricted error is
  exponentially small, with
  2⁻ⁿ ≤ Eₙ ≤ O(exp(−c n)) for some
  c>0. We do not determine its best
  exponential rate.

The unrestricted guarantees also apply
to a fixed unknown offset chosen before
the private seed. Add a common random
rotation to all readings, independent of
anything else. Uniform rotation restores
the model exactly. Even n+1 equally spaced
choices reproduce its answer probabilities
by the harmonic argument of 404. The
uniform law supplies the reverse bound.
For the blind comparison we use the
uniform model throughout, including
conditioning on the observer's seed.

### The first four

The empty prefix at one reading and the
first answer at two are automatically
blind. The first answer is fair under
both signs. At three readings the
[calculation in 394](../394-shared/README.md#best-possible-with-three-looks)
requires, for each first answer and each
hypothesis, maximizing

    √(1+c)+√(1−c),

where c is the dot product of its first
two directions. Strict concavity forces
c=0. Thus the first two answers together
are uniform under both signs. At four
the corresponding conclusion for three
answers is the equality case of 404.

## What can the prefix tell us about the angle?

Fix the seed and write k=n−1. As in
404, for one hypothesis and an answer
path s₁,…,sₖ put

    W=∏ᵢ(1+sᵢ V·uᵢ),       A=E W,       b=E(VW)

with expectation over V, using the
directions uᵢ on that path. Its probability
is A/2ᵏ. Write E_f for averaging over
paths **as if** the answers were fair
independent signs.

By [404, equation (3)](../404-four/PLAN.md#work-backward-from-the-last-answer),
when the prefix masses A are equal the
best success after one more reading is

    1/2 + (1/4) E_f [‖b₊‖+‖b₋‖].                           (1)

Each E_f ‖b‖ is the best possible mean
dot product of V with a unit direction
estimated from that hypothesis's answers.
Indeed the conditional mean of V is b/A,
and the best direction points along b.
Use any direction when b=0. Conversely
use the same estimating scheme under
both hypotheses, then aim the last
comparison along its estimate for +1
and opposite it for −1. This satisfies
the prefix constraint. Thus the blind
problem reduces exactly to estimating
one direction with k readings.

### An upper bound with binomial coefficients

Write z=exp(iθ) for V and uᵢ as the
complex number exp(iαᵢ). For each path
introduce

    P(z)=∏ᵢ (1+sᵢ exp(−iαᵢ) z)=Σⱼ cⱼ zʲ.

Then W=2⁻ᵏ |P(z)|². Averaging around
the circle selects a single coefficient
in each of W and zW. This gives

    A=2⁻ᵏ Σⱼ |cⱼ|²,      ‖b‖=2⁻ᵏ |Σⱼ cⱼ conj(cⱼ₊₁)|.

Use zero coefficients outside the range.
Given any earlier path, averaging over
the next fair sign cancels the cross
term in the square of

    cⱼ + s exp(−iα) cⱼ₋₁.

Here α is allowed to depend on all
earlier answers. This is Pascal's
recurrence for the mean squares, hence
E_f |cⱼ|²=binom(k,j).

Apply the triangle inequality followed
by Cauchy–Schwarz over paths to get

    E_f ‖b‖ ≤ Hₖ=Σⱼ √(pⱼ pⱼ₋₁),
    pⱼ=2⁻ᵏ binom(k,j),
    Bₙ ≥ (1−Hₖ)/2 ≥ 1/(4n).                                (2)

For the last inequality the distributions
pⱼ and pⱼ₋₁ on the integers have means
one apart and variance k/4 each. Thus

    1 = Σⱼ (j−n/2)(pⱼ₋₁−pⱼ)
      ≤ √[2(1−Hₖ)] √[Σⱼ (j−n/2)² 2(pⱼ₋₁+pⱼ)]
      = √[2(1−Hₖ) n].

Factor the difference as a difference
of square roots times their sum, use
Cauchy–Schwarz, then bound the squared
sum by twice the sum of the squares.

Even unrestricted tests have Eₙ≥2⁻ⁿ.
Apply the formula for A to a full path
of length n. The two endpoint coefficients
have modulus one, giving each path
probability at least 2/4ⁿ under each
hypothesis. Sum the smaller probability
over 2ⁿ paths and halve.

### The blind bound is sharp to first order

For large k take m=⌈k^(3/4)⌉ readings
on each coordinate axis, using the
same directions for both signs. Let
R be the vector of the two sample means.
Uniformly in V we have

    Pr(‖R−V‖ > δ)=O(m⁻² δ⁻⁴)=o(1/k),      δ=k^(−1/16).

Indeed each centered sample mean has
fourth moment O(m⁻²). The expansion of
its fourth power has at most O(m²)
nonvanishing terms before division by
m⁴ since any index occurring just once
gives zero. Apply Markov's inequality.

Take e along R, arbitrary if R=0, and
d a quarter turn beyond it. Except on
the rare event above, ‖e−V‖≤2δ and
e·V>0. Estimate y=d·V with the average
of the remaining k−2m answers along d,
clipping the mean to [−2δ,2δ]. Rotate
e by the arcsine of that estimate to
get the final direction.

On the good event y lies in that interval,
and the true correction is arcsin y.
Clipping cannot increase the distance
to y. Given the first stage and V,
the mean squared angle error is at most

    1/[(1−4δ²)(k−2m)]

by the variance of the mean and the
derivative bound for arcsine. For angle
error θ the final sign error is
(1−cos θ)/2≤θ²/4. Charge the bad event
its entire probability. Together with
(2) this proves Bₙ ∼ 1/(4n).

## Five readings already beat it

Let x,y be perpendicular unit vectors.

1. Read along x for both signs.
2. Read along x for +1, along −x for
   −1. Call s₁s₂ the candidate sign.
3. Read along y for both signs. Set
   e=s₁x and d=s₃y.
4. Read along e for the candidate
   and −d for its rival. If the answer
   is positive, accept the candidate.
5. Otherwise read along g for the
   candidate and −d for its rival.
   Accept the candidate on + and its
   rival on −.

Take g=d in the simple version. For
the tilted version use

    g=(5e+12d)/13.

To see how it works, put X=e·V, Y=d·V
for a fixed three-answer prefix. The
two products W for the candidate and
rival are

    (1+X)²(1+Y),       (1−X²)(1+Y).

On multiplying by 1+X and 1−Y for a
positive fourth answer, their means are
5/2 and 1/8. For a negative fourth
answer the updated products are

    (1+X)Y²(1+Y),       Y²(1+Y)².

Their vector means b in these coordinates
are (1/8,3/8) and (0,3/4). Use the circle
moments E X²=1/2, E X⁴=3/8 and
E X²Y²=1/8, with all odd powers in either
coordinate vanishing.

Thus the success for this rule is

    1/2 + [5/2−1/8 + (e+3d)·g/8 + 3/4]/8.

Indeed on each prefix the gain over
chance is one fourth of the fair-path
average of the mass difference favoring
the chosen label. The two fourth answers
get weight 1/2 each. On rejection, the
last answer chooses the label, so
averaging its signed mass difference
leaves the two projected vector means.
Both true signs have the same success
by reversing the second answer and
exchanging labels.

This gives 15/16 for the simple version,
matching the quarter-turn menu optimum
in [394](../394-shared/pairs.csv), and
391/416 for the tilted version. Both beat

    1−B₅ ≤ (1+H₄)/2
         = 1/2 + (4+2√24)/32 < 15/16.

The candidate product already carries
sign information after two readings.

## From fifteen readings onward

Use the tilted five-reading version in
independent blocks. For each block add
its own independent uniform turn to all
its directions. This restores the same
error p=25/416 conditional on every
fixed underlying V and either sign.
The block decisions are independent
given these values. As above, six evenly
spaced shifts per block suffice.

Take the largest odd number r of blocks
that fits and decide by majority. Write
Jᵣ for its error. For 15≤n≤24 use

    J₃=3p²−2p³=748750/71991296 < 1/96 ≤ 1/(4n).

The small tilt matters for this bound.
The simple version gives error 46/4096
with three blocks, above 1/96.

For r=2l+1 use the integral

    Jᵣ = r!/(l!)² ∫₀ᵖ [t(1−t)]^l dt.

Differentiate the binomial tail in p.
The terms telescope to this integrand
times the prefactor, and both expressions
vanish at zero. Thus for r≥3

    Jᵣ₊₂ / Jᵣ ≤ (4+2/(l+1)) p(1−p) < 1/2.

The last budget served by r blocks
is 5r+9. Increasing r by two grows that
budget by a factor below two. Hence Jᵣ<1/(4n)
throughout n≥15 and Jᵣ decreases
exponentially with n.

## Cover six through fourteen

Here we use exact finite comparisons.
Spend k=n−3 readings estimating the
direction, followed by three readings
that can use the sign.

### Estimate a direction by turning left or right

Start with the same fixed direction x
for both signs. Set e=s₁x. Denote the
quarter turn counterclockwise from e
by d. On each reading j=2,…,k read
along d for both signs. Rotate the frame
e,d by sⱼ βⱼ with

    (cos β₂, sin β₂) = (20/29,21/29),
    (cos βⱼ, sin βⱼ) = ((m²−1)/(m²+1),2m/(m²+1)),
                        m=2(j−1),       j≥3.

These rational choices start close to
the diagonal of 404 and use decreasing
corrections. We make no optimality claim
for the choices.

In the current frame write

    X=V·e=cos θ,       Y=V·d=sin θ,
    Rₘ=E cos(mθ).

The expectation now includes all earlier
answers under their true probabilities.
After the first answer θ has density
1+cos θ relative to uniform, so R₀=1,
R₁=1/2 and higher Rₘ vanish. The law
remains even since replacing θ by −θ
reverses the next answer in distribution.
The update for m≥1 is

    Rₘ ← cos(mβⱼ) Rₘ
            + sin(mβⱼ) (Rₘ₋₁−Rₘ₊₁)/2.                     (3)

Expand cos(m(θ−sⱼ βⱼ)) and use the
conditional mean sin θ. Each step adds
at most one nonzero harmonic. For the
final frame we need only

    E X=R₁,     E X²=(1+R₂)/2,     E X³=(3R₁+R₃)/4.

Use Y²=1−X² and discard odd powers of Y.

### The three sign comparisons

Give directions by coordinates in that
final frame. Let

    a=(12,5)/13,       b=(4,−3)/5,       c=(24,7)/25.

1. Read along a for +1 and −a for −1.
   Call the answer the candidate.
2. Read along e for the candidate and
   −b for its rival. Accept the candidate
   on a positive answer.
3. Otherwise read along c for the candidate
   and −b for the rival. Accept the
   candidate on + and its rival on −.

As a control set a=b=c=e, which gives
a majority of three sign comparisons
on the estimated axis. Put P=a·V,
Q=b·V and R=c·V. The success under
either hypothesis given V and the frame
is

    [(1+P)(3+X+R−XR) + (1−P)(1+Q)²]/8.                     (4)

The first term covers a correct candidate.
The second covers an incorrect candidate,
which must be rejected twice. For the
control this simplifies to
1/2+(3X−X³)/4.

By (3) the mean of (4) is rational.
For each n from six through fourteen
we require at least one rule to beat
(1+Hₙ₋₁)/2 strictly. This would complete
the proof of the first break and the
strict loss for all larger budgets.

## Finite checks before scoring

Use standard Python integers and reduced
fractions, with denominator one written
as an integer. No input data, random
draws or fitted angles. All predictions
concern this model. No physical error
budget is assumed.

### Compare policies

Verify the exact probabilities for both
five-reading rules and each sign. In
`policies.csv` give nine rows for n=6,…,14
in order. Record n, k=n−3, then the
exact means of X, X² and X³, followed
by the mean successes of the control
and the tilted policy in (4). Require
the two signs to agree for each policy,
and require the control to agree with
the three-vote formula.

Predict

* The tilted policy wins strictly at
  six readings and exceeds 95% there.
* At fourteen the control wins strictly.
  There is exactly one switch in the
  winning policy over this range, with
  no ties.
* The control falls below the bound
  (1+H₅)/2 at six but exceeds the
  corresponding bound at each of the
  other eight budgets.

### Compare with all blind rules

Use S=10¹². For n=5,…,44 set l=n−1.
At j=1,…,l bound

    S √[binom(l,j) binom(l,j−1)]

by its floor and ceiling. Add the lower
and upper bounds separately, divide by
2ˡ, add S and halve. Round the lower
result down and the upper result up to
integers. These enclose S(1+Hₗ)/2.

In `thresholds.csv` give 40 rows by
increasing n. Record n, the lower and
upper integers above, then the rule
number, block count, exact success and
its floor in units of 1/S. Through
fourteen use the better of the simple
or control rule (0) and the tilted rule
(1), preferring 0 on a tie, and give
block count zero. From fifteen onward
use the majority of tilted five-reading
blocks (2) with the largest odd block
count allowed.

Require the stored success floor to
exceed the stored upper bound at every
n. Also require the exact block error
below 1/(4n) from fifteen onward, and
verify the comparison at n=24 with
three simple blocks. Check the integral
ratio bound at block counts 3 and 5.
Predict

* The smallest margin of success floor
  over the stored upper bound occurs
  in the three-block range.
* Three simple blocks beat the more
  precise binomial bound on blind success
  at n=22 but fall short of it at n=24.

### Independent calculations

The driver uses the displayed moments
for five readings. For n=6,…,14 it uses
the forward recurrence (3), generating
multiples of each angle by complex
multiplication on rational coordinates.
Expand (4) by multiplying polynomials
through total degree three for the two
candidate cases, checking the sign
symmetry. Generate binomial coefficients
by the standard library and round the
radicals by integer square roots. Use
binomial tails directly for majorities.

The checker enumerates every five-answer
path for each sign and every path of the
last three comparisons, using dummy
readings when appropriate. Work with the
answer probabilities as polynomials in
the coordinates of V. For the earlier
calibration readings pull each payoff
f(X,Y) backward one step at a time. At
a rotation with cosine u and sine v,
replace f by the sum over s=±1 of

    (1+sY) f(uX+s vY, uY−s vX)/2.

Use the first-frame density 1+X, then
integrate on the uniform circle. Odd
coordinate powers vanish. For X^(2a)
times Y^(2b) use

    (2a)! (2b)! / [4^(a+b) a! b! (a+b)!],

by integration by parts or expanding
the powers of cosine and sine. Repeat
for the three moment columns. Generate
the binomial row by additions and use
squared threshold tests with binary
search for the radical bounds. Integrate
the expanded polynomial for each majority
error. Check every header, field, order
and forecast independently.

The largest polynomial degree including
the first-frame density is fourteen.
There are only 120 monomials through
this degree in two variables. Aim for
seconds on one CPU. Keep all forecast
misses, including equality on strict
tests. If a required check or replay
fails, leave the affected conclusions
open. The analytic parts need proof
review separately.
