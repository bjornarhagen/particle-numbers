# 336 · Can two uneven waves still be put in order?

[332](../332-order/) compared two steady waves. When
one wave crowded two extra turns into a short interval,
both the camera and a directional sorter gave the wrong
answer. Can a bound on how fast the turns accumulate
restore the comparison?

## The test

Take continuous unit waves A,B on the circle, with
absolutely continuous phase lifts and square-integrable
derivatives. As in 332 we can form the product
R=A conjugate(B). The starting angles are unknown.
Use x in radians and averages over one circle. Write

    R=exp(iθ),     k=mean θ′,     mean (θ′)²=mean |R′|² ≤ E.

The integer k is the difference in turns. Given E≥2,
report its sign, including a tie at zero. No bound
on the individual counts is needed. E is a bound on
the mean squared angular rate **of the relative wave**.
It uses different units and assumptions from the
launch energy in [330](../330-energy/).

At any separation h we can use the correlation

    Z(h) = mean_x R(x+h) conjugate(R(x)),    C(h)=Im Z(h).

Neither unknown starting phases nor a common rotation
around the ring affect it. Two cost models follow.

1. A camera uses one real weighted sum of projections
   Re(exp(−iφ) Z(h)), with phases φ freely chosen for
   each term. As in 332 charge total absolute weight.
   Allow finite measures. Demand that every ideal
   score in a higher class exceed every score in the
   adjacent lower class by at least one.
2. One shot returns +1 or −1 with mean Re(exp(−iφ) Z(h)).
   This is a spatially averaged measurement. It can
   use the binary interference law in 332 with a
   **fresh uniform starting point** each time, hidden
   from the observer. There is no choice or report of
   that point. Given the input and settings, shots use
   fresh independent randomness. Allow arbitrary
   measurable choices of h,φ, stopping and decision
   using E, an independent seed and all previous shots.

### Predictions

* The least camera weight lies between E and
  (56 ζ(3)/π³ + o(1)) E as E grows. Here
  ζ(3)=Σ_{j≥1} j⁻³. A simple one-separation test
  already costs at most 8E/π. We predict an exact
  optimum for a specified way to bound errors at
  every frequency, leaving a gap for general cameras.
* For any fixed success probability strictly between
  1/2 and one required on every input, the necessary
  and sufficient shot counts grow like E², even for
  expected count. For error probability 0<δ≤1/4
  predict order E² log(1/δ) uniformly. Allowing the
  real part or tuning the detector so one output almost
  never fires might seem to change this cost. Test it
  on the same hard pair as for the weight bound.

No claim about shots answering at a known position,
repeated shots at one hidden position, measurements
of derivatives, or access to the complex field itself.
All comparisons concern the specified ideal models.
No pilot or imported data.

## Current gives the difference

For the Fourier coefficients d_l of R put p_l=|d_l|².
Orthogonality and mean square convergence for the
field and its derivative give

    Σ p_l=1,       Σ l² p_l≤E,       Z(h)=Σ p_l exp(i l h),
    k=Im mean R′ conjugate(R) = Σ l p_l.

The first moment converges absolutely by Cauchy–Schwarz.
For a unit wave the current is exactly the phase
derivative. Unequal lengths would weight that derivative
by local density as in [204](../204-current/).

For every real x, |x−sin x|≤x²/π. On [0,π] set
y=min(x,π−x) and use sin y≥y−y³/6≥y−y²/π.
For x≥π use sin x≥−(x−π) and 2x−π≤x²/π.
By oddness this suffices. Hence

    |C(h)/h−k| ≤ E h/π    for h>0.

Take h=π/(4E). The error is at most 1/4. Double
the score to get unit margin at cost 8E/π.

## A cheaper sum with a guarantee at every frequency

For an integer M≥2 use the following requirement on
a real response f at every pure frequency l,

    |f(l)−l| ≤ l²/M      for every integer l.                 (1)

These tests include large frequencies which cannot
individually meet the bound on E. They give an easy
guarantee on mixtures. The measured sum Σ p_l f(l)
differs from k by at most E/M.

For 1≤j≤⌊M/2⌋ put

    h_j=(2j−1)π/M,    v_j=h_j/2,
    a_j=cot(v_j)/(M² sin²(v_j)),      D_M=Σ a_j.

Take the score S=Σ a_j C(h_j), thus
f(l)=Σ a_j sin(l h_j). We claim

    f(l) = l(1−l/M) = g_l     for 0≤l≤M.

Indeed a_j=(2/M)Σ_{l=1}^{M−1} g_l sin(l h_j).
To see this, use g₀=g_M=0 and the second difference
g_{l+1}−2g_l+g_{l−1}=−2/M. In the sum move the
difference onto the sine. Its second difference is
−4 sin²(v_j) times itself, and the sine sum is
cot(v_j) by 332. This proves the weight identity.
Now use the grid orthogonality in 332 with N=M−1
and g_l=g_{M−l} to obtain the claimed response.

The response is odd and f(l+M)=−f(l). At l=M+t,
0≤t≤M, we have l−f(l)=M+2t−t²/M≤l²/M. For l≥2M
use |f(l)|≤M/4. This proves (1) on the whole line.

No smaller total weight can satisfy (1). Take the
odd part of any competing response, which still
satisfies (1). As in 332 it has the form
∫ sin(lx) dμ(x) with total variation no larger
than the original cost. The polynomial P of
[332](../332-order/PLAN.md#a-matching-lower-bound)
has |P|≤1, P(h_j)=1 and nonnegative sine coefficients
c_l in degrees 1 through M−1. Consequently

    weight ≥ ∫ P dμ ≥ Σ c_l g_l = Σ a_j P(h_j) = D_M.

Taking M=⌈4E⌉ and doubling S gives unit margin.
The asymptotic constant follows from

    cot(v)/sin²(v) = v⁻³ + O(v)   for 0<v≤π/2,

by Taylor expansion at zero and boundedness elsewhere.
Summing the errors costs O(1/M) in D_M. Extending
the sum of inverse cubes of the odd indices to infinity
costs another O(1/M) since the omitted sum is O(M⁻²).
As the odd part of ζ(3) is 7ζ(3)/8, we get

    D_M = [7ζ(3)/π³] M + O(1/M).

The lower bound for (1) applies to all integer
frequencies. A camera that only needs to classify
unit waves with the given rate budget might do better.

## Two waves that are hard to distinguish

Set q=(E−1)/(E+1), a=√q and use the relative waves

    R₊(x)=(exp(ix)−a)/(1−a exp(ix)),    R₋=conjugate(R₊).

These have unit magnitude. For R₊ the constant
coefficient is −a. At l≥1 the coefficients are
(1−q) a^(l−1) by the geometric series. All coefficients
at negative indices vanish. Summing the first two moments
of the powers by differentiation of that series
gives k=1 and mean squared rate (1+q)/(1−q)=E.
Conjugation gives k=−1 at the same cost. Both can
arise from two forward-turning waves. Multiply each
relative wave and its reference 1 by the same steady
wave with a positive rate larger than both peak rates.

The two correlations are c±is with

    c+is = q + (1−q)² exp(ih)/(1−q exp(ih)).
    u=E tan(h/2),    c=1−2u²/[E(1+u²)],    s=2u/[E(1+u²)].

Take limits at π. In particular max |s|=1/E, attained
at u=±1. At any detector phase the two mean readings
differ by at most 2/E. Their scores must differ by at
least two since the tie class is nonempty. This forces
total weight at least E.

### What if products can involve more positions?

A weaker order bound survives for any one weighted
sum of products of at most p arrows or conjugates
from the original inputs with unit references, as
in 332. For a different pair of examples insert one
extra full turn, forward or backward, at rate ±E
inside an arc covering 1/E of the ring. The relative
wave is constant one outside the arc. These inputs
have k=±1 and squared rate average E. Again multiply
both inputs by a common sufficiently fast steady wave.
Average the position of the arc uniformly, the same
in both cases. Each product can differ only when
one of its sample positions is in that arc, with
probability at most p/E. Its average difference is
at most 2p/E in magnitude. Hence weight at least E/p
is necessary. This argument concerns uniform margins
for weighted products. It gives no such shot bound
for a detector that can aim at known positions.

## What if one port almost never fires?

For the first pair the two +1 probabilities at phase
φ are

    p₊=(1+c cos φ+s sin φ)/2,      p₋=(1+c cos φ−s sin φ)/2.

Measure closeness by the affinity

    B = √(p₊ p₋) + √((1−p₊)(1−p₋)).

Here 1−B is the convention for squared Hellinger
distance. We claim B≥√(1−s²) at **every** phase.
Indeed 2B is the sum of

    √[(1±c cos φ)² − s² sin² φ].

Since t↦√(t²−b²) is concave on t≥|b|, this sum
decreases weakly with |c| at fixed s. Both terms are
defined up to |c|=√(1−s²) because the correlation
stays in the unit disk. At this extreme take c=cos β,
s=sin β. The two probability pairs consist of squared
cosines and sines of (φ∓β)/2. By the triangle inequality
their affinity is at least |cos β|. This proves

    B ≥ √(1−1/E²).

Equality occurs at u=1 and φ=π/2. The real part
alone cannot distinguish the pair. Combining it with
the imaginary part cannot increase the largest squared
Hellinger distance for one shot.

### A hard cap on shots

For a cap K pad early stops with identical dummy
observations. At any previous history and seed the
rule chooses the same setting for both hypotheses.
Summing square roots of the products of probabilities
over the last shot therefore gives a factor at least
√(1−1/E²). Repeating and averaging over the common
seed, the full history has affinity at least
(1−1/E²)^(K/2). For two densities p,q of affinity B,
total variation TV=(1/2)∫|p−q| is at most √(1−B²)
by Cauchy–Schwarz on (√p−√q)(√p+√q).
For error at most δ<1/2 on each input the probability
gap on returning positive is at least 1−2δ. Thus

    (1−1/E²)^K ≤ 4δ(1−δ).                                   (2)

### Can early stopping beat the order?

To keep the logarithmic dependence on a small error
probability, consider relative entropy, using natural
logs. For a shot from the positive case compared with
the negative one,

    D = Σ p log(p/q) ≤ Σ (p−q)²/q
      = 4s² sin² φ/[1−(c cos φ−s sin φ)²]
      ≤ 4/[E(E−1)].                                          (3)

Here p,q are the two laws on ±1 and the first bound
uses log t≤t−1. Use zero for the same deterministic
law on both sides. For h not a full turn we have
c²+s²<1 by the formulas. The case sin φ=0 is then
immediate. Otherwise divide the denominator by sin² φ
and minimize in cot φ. The resulting lower bound is

    (1−c²−s²)/(1−c²).

From the expressions in u, 1−c²−s²=2(1−c)(1−1/E).
So the inverse of the last bound is at most E/(E−1).
Together with |s|≤1/E this proves (3). It holds also
in the reverse direction by changing φ to −φ.

Assume finite expected cost under both hypotheses.
Truncate at K shots. The relative entropy of the histories,
including the common seed, is bounded by 4/[E(E−1)]
times the expected number actually taken under the
first law. Expand the log of the product of conditional
probability ratios as a sum and integrate one conditional
term at a time. After stopping, padding has zero cost.
These operations are valid even for continuous seeds.
Each negative part has bounded integral since t log t
is bounded below and the conditional positive integral
is then bounded by (3) plus this allowance.

Keeping only the event of a positive decision by K
can only reduce relative entropy. On each of the two
parts apply convexity of t log t to the density ratio
under the second law. Let K increase. The event
probabilities tend to values at least 1−δ and at most δ
respectively. The binary relative entropy at such values
is minimized at 1−δ,δ by differentiation. Taking the
limit, with the usual infinite value at a zero denominator
of a positive mass, gives the following lower bound on
expected shots under each input by exchanging roles.

    [E(E−1)/4](1−2δ) log((1−δ)/δ).                            (4)

This also rules out any gain in order from almost dark
ports for expected costs.

### Enough shots

Use M=⌈4E⌉. Independently choose each separation
h_j with probability a_j/D_M and read the imaginary
projection. The K resulting signs are independent
with mean S/D_M. Multiply their average by D_M.
Since |S−k|≤1/4, thresholding at ±1/2 misclassifies
only when this estimate differs from S by at least
1/4. Its failure probability is at most

    2 exp(−K/(32 D_M²)).                                     (5)

Indeed for one sign X the log moment generating function
of X−mean X and its derivative vanish at zero. Its
second derivative is a variance under exponential
reweighting by direct differentiation, hence ≤1.
Use independence and the exponential Markov inequality
at parameter ±1/(4D_M) for the two tails. This proves
(5) and the predicted orders with (4).

For example, in the uneven pair from 332 the relative
phase in lap coordinates has rate 2/r−1 on an arc of
fraction r and rate −1 elsewhere. Thus k=1 and E=4/r−3
suffices. At r=1/8 take E=29. The current score must
give the right order although the sign-of-frequency
power difference in 332 has the wrong sign.

## Checks before scoring

Use standard Python with integers and fractions in
`current.py` and independently in `check.py`. No input
tables. Use E=2,3,4,8,16,29,32,64,128. Round noninteger
costs and distances to nearest millionths, breaking
exact halfway cases upward. Check the constants in
the bounds including π²<12, exp(3)>20 and the
E=29 arc example by rational inequalities.

### Margin and accuracy

For each E set M=4E. In `margins.csv` save E,M,
the raw weight D_M, doubled weight, one-separation
cost 8E/π, the least integer K allowed by (2) for
δ=1/10 and the sufficient K=⌈96 D_M²⌉ from (5).
The exponential inequality above certifies that this
last count suffices. Require both integers to be
minimal for their specified comparisons and the
necessary one no larger than the sufficient one.

Compute all a_j from the cotangent formula and
test f(l)=g_l for l=0,…,M and the alternating
extension for l=M+1,…,2M. Compare to (1) by exact
arithmetic on the predicted responses. Independently
derive the weights by the sine sums. Check the
dual equality D_M=Σ c_l g_l using the coefficient
formula of 332, including its zero terms. Require
all identities through numerical allowances within
10⁻¹². Verify

    E ≤ 2D_M < 8E/π.

Predict 2D_M/E is strictly increasing in the tested
order and between 2.16 and 2.18 from E=16 onward.
Predict the necessary count equals E² at E=2,3,4
and exceeds it at all later entries. Also predict
the sufficient count stays below 114 E² in every
row. These are finite guesses about the bounds.

For trigonometric bounds use π from alternating
arctangent sums at 1/2,1/3 with at least 72 terms
and the next for the other bound. Use the same
[allowances as 332](../332-order/PLAN.md#numerical-allowances)
at scale 2¹⁰⁰. In the driver multiply powers of
exp(iπ/(2M)) with the induction bound there. In the
checker evaluate the angles directly after quadrant
reduction. Taylor degree 60 and remainder 2⁶¹/61!
suffice for the sine and cosine evaluations, adding
the angle error and all rounding. Require the full
weight enclosures to settle the comparisons and
roundings.

### Aim at a nearly dark port

Use the two hard waves and u=E tan(h/2) equal to
0,1/4,1/2,1,2,4. For the detector phase use
v=tan(φ/2) equal to

    0, 1/(4E), 1/3, 1, 3/2.

At each E,u,v save these three inputs, c,s, the
two positive-output probabilities, E²(1−B) and E²
times the squared-difference sum Σ(p−q)²/q in (3)
in `shots.csv`. Keep inputs, c,s, both probabilities
and the scaled squared-difference sum as exact fractions.
The case u=v=0 has identical deterministic outcomes.
Use the zero convention in (3).

The driver computes c,s from the half-angle formula.
The checker uses the geometric series in complex
rational arithmetic. Independently verify the first
and second moments, the phase formulas, B≥√(1−s²),
and the last inequality of (3) at every setting.
Compute the affinity with integer square root bounds.
Independently compare the sum of radicals with rational
thresholds by checking signs before squaring twice.
Use at least 128 bits for square roots, handling exact
boundaries algebraically. Check u=1 gives |s|=1/E
and v=1 there attains B=√(1−1/E²). For v=0 both
probabilities must always agree.

At u=1 compare three detector settings. Predict

* v=1 gives strictly greater 1−B than v=3/2,
  but the latter gives the larger squared-difference
  sum in (3),
* v=1/(4E) gives smaller 1−B than v=1 at each E
  and the ratio is below 1/20 from E=16 onward.

These comparisons test the difference between two
measures of separation and a possible dark-port
advantage. They do not search over all strategies.

Retain every miss separately. Unresolved intervals
or disagreement between implementations leave the
affected checks open. The general cost bounds require
the arguments above. In particular, no finite test
establishes a lower bound against feedback.
