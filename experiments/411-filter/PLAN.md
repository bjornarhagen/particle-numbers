# 411 · Can the lamp tolerate a full turn of speed error?

The [lamp of 409](../409-steady/) needs
increasingly steady turning as we extend
the range of counts. We predict that
separate frequency channels can tolerate
**one whole turn per lap** of speed
error, uniformly in the range.

The price is a different instrument.
We use many internal comparisons and a
nonlinear threshold in each channel.
One output light can combine the results.
We compare storing the chosen channels
directly with repeating the same wave
operation using the [four-square pattern](../406-shells/).

## The two instruments

Let M≥4 be an integer, N=M² and J=4N.
Keep the peak-speed model of 409,

    e(x)=exp(2πix),      u(x)=e(nx+φ+f(x)),
    1≤n≤N,     |f′(x)|≤δ,     n+f′(x)>0.

Here n is an integer, φ is unknown and
f is real, periodic of period one and C¹.
The ring is frozen. Speed means turns
per lap in space. The error bound is
absolute and holds everywhere, including
between samples. Count one is included
as a nonprime.

Use the integral over one lap or the
mean over j/J with j=0,…,J−1, denoted
by brackets. At every frequency k from
1 through N the channel amplitude for
an input v is

    U_k(v)=⟨v(x)e(−kx)⟩.

These are fixed settings. After filtering,
each channel with output amplitude A_k
contributes the positive part of
|A_k|²−T². Use one threshold 0≤T≤1.
Report prime when the sum is strictly
positive. These are brightness readings,
with no individual photon limit.

Use the [reference of 409](../409-steady/PLAN.md#what-we-keep)
at radius one. With K=⌊(N−1)/2⌋ put

    R(z)=(Σ_{m=−M}^M z^(m²))⁴ −16z(Σ_{j=0}^K z^(2j))²−24z²
        = Σ_{k=0}^J h_k z^k,
    C=(2M+1)^4+16(K+1)²+24,     r(x)=R(e(x))/C.

Its absolute coefficient sum is at most
one after normalization. For 1≤k≤N,
U_k(r)=h_k/C even with J samples since
only the two endpoints 0,J coincide.
By [406](../406-shells/PLAN.md#where-four-dimensions-enter)
using [Jacobi's theorem](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf#page=1),

    h₁=−8,    h_k=0 at primes,
    h_k≥24 at composites in this range.

### Store one bit per channel

Before seeing u, compute U_k(r). Set
a bit to one if its magnitude is below
4/C and zero otherwise. This tolerates
absolute errors strictly smaller than
4/C. Let A_k equal U_k(u) times the bit.
This design keeps exactly the primes.
It has effectively stored all N answers.

### Repeat one convolution

Define L by

    (Lv)(x)=⟨r(y) v(x−y)⟩_y,       F=I−L*L,

where L* is the adjoint, convolution
by conj(r(−y)). In the sampled case
use circular indexing on the J sites.
Choose a nonnegative integer p and take

    A_k = U_k(F^p u) = [1−(h_k/C)²]^p U_k(u).             (1)

Indeed swapping the averages and shifting
the input gives U_k(Lv)=U_k(r)U_k(v),
and the adjoint uses its conjugate.
The factors are real and nonnegative.
Prime channels pass unchanged. Every
nonprime in range has gain at most

    α_p=(1−64/C²)^p,

with equality at one. This repeated
operation uses no list of labels. It can
take very many passes. We charge them
all below.

Either design has to keep the individual
channels until after the threshold. We
assume exact operations except in the
explicit error budget below. No unknown
count is supplied to the designer.

## The sharp speed budget

Write

    W(d)=sin(πd/2)/(πd/2),       D(d)=d/(1+d),

with W(0)=1. Let d_* be the unique
solution of W(d)=D(d) in (1,6/5).
Indeed W decreases strictly on (0,2)
by differentiation, D increases and
the signs at 1 and 6/5 follow from
3.14<π<22/7.

With the integral we predict that either
design can be correct on **every** input
at any δ≤d_* and neither can do so at
any larger δ. At equality there is no
positive margin. With J samples choose
the best threshold and allow arbitrary
p in the second design. The supremum
d_J of δ guaranteeing correctness should
obey

    d_*−d_J ≍ J⁻².                                         (2)

Here the two sides are bounded by fixed
positive multiples of each other as M
grows. We give bounds for the finite
values. In particular, δ=1 works in both
scans even with the stated measurement
errors. Optimality concerns these two
threshold rules. Other decisions and
measurements may have different limits.

### How much remains in the original frequency?

Suppose first that the comparison uses
the integral and 0<δ<2. The total
variation of f is at most δ. Its range
has length l≤δ/2 because both arcs
between its extreme values cover that
range. Subtract its midpoint, absorbing
the constant into φ.

On [−l/2,l/2] the function

    g(y)=cos(2πy)−cos(πl)

is nonnegative. On each arc the integral
of g(f) is at least the integral of
g(f)|f′|/δ, hence at least the integral
of g over the range divided by δ. For
the latter bound apply the fundamental
theorem of calculus to a primitive of g
along the arc. Thus

    |U_n(u)| ≥ ∫ cos(2πf(x)) dx
      ≥ 2 sin(πl)/(πδ) + (1−2l/δ) cos(πl)
      ≥ W(δ).                                               (3)

The derivative of the middle expression
in l is −π(1−2l/δ) sin(πl). Its minimum
occurs at l=δ/2. The bound applies also
to continuous piecewise linear f by the
same integration. In the C¹ class the
last conclusion |U_n(u)|≥W(δ) is strict.
Indeed a nonconstant f has a point of
zero derivative at an extremum, so its
total variation is strictly below δ.
For constant f the magnitude is one.

At n=7 approach the bound with

    f(x)=δ [dist(x,ℤ)−1/4].

This triangular change goes up and down
with slopes ±δ, giving exactly W(δ)
in the integral. We use smooth versions
converging uniformly to it. For example
average over translations by a smooth
nonnegative periodic weight of integral
one supported in a shrinking neighborhood
of zero. This preserves the slope bounds
by difference quotients and gives smooth
functions by differentiating the weight.
Thus speed stays positive and the
integral and all sample values converge.
The same smoothing applies to the
piecewise linear construction below.

### How large can a wrong frequency look?

At distance l=|k−n|≥1 the magnitude
equals that of the average of e(g(x))
with g(x)=l x±f(x), by conjugation and
rotation. In the integral, the average
of e(g) g′ vanishes by periodicity of
e(g). Therefore

    |U_k(u)| = |∫ e(g)(1−g′/(l+δ)) dx|
             ≤ δ/(l+δ) ≤ D(δ).                            (4)

The weight inside the integral is
nonnegative with mean δ/(l+δ).

At count four examine channel five.
For 1≤δ≤6/5 take a continuous periodic f
starting at zero and rising with slope
one for a fraction δ/(1+δ) of the lap,
then falling with slope −δ for the rest.
This yields total speed at least 4−δ.
The difference f(x)−x is fixed on the
first part and turns back exactly once
at a steady rate over the second part.
Thus the magnitude at five is D(δ).
Smooth versions approach it as above.

### Why the crossing sets the limit

At δ=d_* choose T=D(d_*). Pass the
prime channels and make α_p≤1/2 if
using (1). At a prime the true channel
exceeds T by (3) and strictness for C¹
changes. At a nonprime no channel can
exceed T by (4) and the gain at nonprimes.
The same setting works at smaller δ.
For δ<d_* a fixed positive gap is
available on each side, by taking T
strictly between max(1/2,D(δ)) and W(δ).

Conversely, for d_*≤δ≤6/5 any successful
threshold must have T≥D(δ) by the
example at four. It also needs T≥α_p
in (1) by an undistorted one. Thus no
nonprime channel can ever trigger, since
each input amplitude has magnitude at
most one. At seven all other primes are
at least two frequencies away. Each of
their magnitudes is at most
δ/(2+δ)≤3/8 by (4). The triangular
changes at seven approach W(δ), below
D(δ) when δ>d_*. This defeats every
candidate threshold above the critical
speed. At equality the same example
precludes a positive margin. Larger
budgets include these counterexamples.

## What changes on a sampled ring?

Work on 1≤δ≤6/5. A pair of sufficient
bounds for the original channel and a
channel at distance l≥1 is

    |U_n(u)| ≥ W(δ)−π²δ²/(3J²),
    |U_k(u)| ≤ sin(πδ/J)/sin(π(l+δ)/J)
             ≤ S_J(δ)=sin(πδ/J)/sin(π(1+δ)/J).              (5)

For the first bound interpolate f linearly
between samples. This preserves the
slope bound and all sampled values.
On each interval of length 1/J the
interpolated exponential has second
derivative bounded by (2πδ)² up to
the two endpoints from within that
interval. The difference between its
integral and its trapezoid is at most
(2πδ)²/(12J³), by integrating the second
derivative against half the product of
the distances to the two ends. Summing
and using (3) gives the claim.

For the second bound write z_i=e(g(i/J))
as in (4), with z_J=z₀. Put b=1/J and
r=e((l+δ)b). Then

    |(r−1) Σ_i z_i| = |Σ_i (r z_i−z_{i+1})|
       ≤ 2 Σ_i sin(π(δb∓[f((i+1)b)−f(ib)]))
       ≤ 2J sin(πδb).

The sine arguments lie in [0,2πδb]
and have mean πδb, so concavity applies.
Divide by J|r−1|. Since l≤N−1 and
J=4N the denominator sine increases
with l. For l≥2 the bound is below
.38 by taking l=2, using sin y≤y
above and sin y≥y−y³/6 below, since
δ/(2+δ)≤3/8 and J≥64.

### Two obstructions that survive sampling

Take again n=7 and the triangular f,
placing both corners on the even grid
of J points. Its magnitude there is

    W(δ) x cot x,       x=πδ/J.                             (6)

Indeed the two half-laps give the
trapezoid sum of the rising half twice.
With q=e(δ/J) the resulting mean is
e(−δ/4)(1+q)(1−q^(J/2))/(J(1−q)).
This is (6), strictly below W(δ).

At n=4 the supremum at five is still
at least D(δ). Translate the piecewise
linear f of the construction through
one sample spacing. At each shift s
the mean for the shifted input differs
by a constant unit factor from the
sample mean of e(f(x)−x) at x=i/J+s.
Averaging the latter over s gives the
continuous mean. Some shift therefore
has magnitude at least that of the
integral. Smooth approximations again
give admissible inputs in both examples.

### A finite bracket

Let a_J and b_J be the roots on [1,d_*]
of the respective equations

    W(d) − π²d²/(3J²) = S_J(d),
    W(d) x cot x = D(d),       x=πd/J.                      (7)

The two left sides strictly decrease.
The two right sides strictly increase,
using the derivative of S_J proportional
to sin(π/J). At d=1 the first left
side exceeds .635 and the first right
side is below .501, since J≥64 and
S_J(1)=1/[2 cos(π/J)]. The second left
side is at least the first, by applying
the trapezoid estimate to (6). Also
S_J(d)>D(d) by strict decrease of the
sine divided by its argument here.
At d=d_* both differences are negative.
This proves existence, uniqueness and

    1<a_J ≤ d_J ≤ b_J<d_*.

Indeed up to any δ below a_J the
strict gap in (5) suffices for a common
threshold with α_p≤1/2. The guarantee
at one includes smaller δ. For δ above
b_J through 6/5, the example at four
forces T≥D(δ), and any remaining gain
at nonprimes must again be at most T.
The example at seven now contradicts
success, since its other prime channels
are below .38. Monotonicity extends
failure to larger δ.

Finally the two subtracted margins at
the roots, relative to W(d)−D(d), are
both of order J⁻². Uniformly for
1≤d≤6/5 Taylor expansion gives

    x cot x = 1−x²/3+O(J⁻⁴),
    S_J(d) = D(d) [1+π²(1+2d)/(6J²)+O(J⁻⁴)].

The slope of W−D is negative, bounded
and bounded away from zero there.
The mean value theorem therefore puts
both d_*−a_J and d_*−b_J between fixed
positive multiples of J⁻². This proves
(2), leaving the exact finite supremum
between the two bounds.

## What the filter has to supply

At δ=1 fix T=9/16 and require α_p≤1/2
when repeating. By (3)–(5), before
filtering the true frequency has
magnitude above .635 and every other
one is below .501 in either scan. Thus
in the prime case one output exceeds
.635. On a nonprime every output is
below .501. This tolerates absolute
error at most 1/32 in each final complex
amplitude and a further absolute error
of at most 1/64 in each channel power
before the threshold. Indeed

    (.635−1/32)²−1/64 > T² > (.501+1/32)²+1/64.             (8)

We assume exact threshold and combining
of the positive excesses.

### Number of repeats

Use the least p making α_p≤1/2,

    p=⌈log 2 / [−log(1−64/C²)]⌉ ∼ C² log 2 /64.             (9)

Since C∼20N² this is of order N⁴.
Even at the chosen T with no errors
we need α_p≤T, by the response to one.
Replacing log 2 by log(16/9) therefore
gives a necessary bound of this same
order for this rule. We do not claim
optimality of this repeated construction.

### What if the repeated operations have errors?

Use the root mean square norm of a
complex input with the same average
as the scan. The input u has norm one.
L has operator norm at most one since
|r|≤1 and translations preserve this
norm. F is a contraction in the weak
sense ‖Fv‖≤‖v‖. Indeed

    ‖Fv‖²=‖v‖²−2‖Lv‖²+‖L*Lv‖².

Suppose the stored normalized reference
has uniform absolute error ε≤1/(512p).
Write L′ for its convolution and
F′=I−(L′)*L′, requiring the same stored
reference in the adjoint. Then

    ‖L′−L‖≤ε,      ‖L′‖≤1+ε<√2,
    ‖F′‖≤1,        ‖F′−F‖≤(2+ε)ε.

The same norm identity proves the third
bound. The product difference gives
the fourth. Expanding the difference
of the two pth powers as a telescoping
sum costs at most 3pε≤3/512.

In addition allow

* initial position errors of at most
  1/[1024(N+1)] laps on u, contributing
  at most 1/128 in norm since its speed
  is at most N+1 and 2π<8,
* total additive error on the output
  of **each** pass at most 1/(128p)
  in norm, hence at most 1/128 over
  p passes by the contraction bound,
* absolute error 1/128 in each final
  frequency comparison in amplitude.

Every normalized channel has norm one
as a linear functional. The total
amplitude error is bounded by
3/512+3/128<1/32. This proves (8)
with these budgets. They concern
aggregate arithmetic errors per pass
and per channel. No per-component
precision, construction noise or leakage
outside the model is implicit.

For the stored-bit design use the same
input and final channel allowances, with
exact bits after calibration. The same
conclusion follows immediately.

### A direct cost ledger for J samples

Count a complex product, a complex
addition or subtraction and a real
scaling separately. Grant a table of
the J unit phases. Integer-frequency
phases at sample sites are read from
this table by modular indexing. Charge
the table and all channel operations.
For an explicit implementation use

* J unknown-ring samples,
* one reference table of J complex
  numbers. At each site sum the 2M+1
  signed terms and the K+1 terms for
  the subtraction by phase lookup.
  Use two squarings for the fourth
  power, one for the second power, one
  multiplication by the unit phase,
  two subtractions and the gains 16,
  24 and 1/C. This costs 4J products,
  J(2M+K+2) additions and 3J scalings,
* one complete frequency measurement
  over k=1,…,N costing JN products,
  N(J−1) additions and N scalings.
  Allow N power comparisons and the
  final sum of the N positive excesses.

For explicit selection, use another
complete frequency measurement on the
reference for calibration and store N
mask bits. This version may turn off
unused channels after calibration. We
quote the cost with the full bank.
For the repeated design use no mask
bits. Use three further complex arrays
of length J including the input, one
for that input to the pass, one for
the first convolution and one for its
adjoint applied to that result. Update
the input by subtraction. Each pass
costs 2J² products, 2J(J−1)+J additions
and 2J scalings by direct convolution.
We ignore address arithmetic, complex
conjugation and transport. Any use of
(1) to skip these operations in the
verification is a mathematical prediction
of their effect. It does not make the
physical repetitions free.

**A plain bank already identifies n.**
Without either filter, exactly one
channel passes the threshold in (8),
the one at n. It retains that property
under the stated input, comparison and
power errors. If the channel identity
may be read, one can just use that count
and do ordinary arithmetic. The filters
allow a single light without reporting
which channel passed. They add cost.
This model gives no advantage in speed
or accuracy over reading the count
when that is allowed.

## Finite checks before scoring

Use M=4,7,8,10 and all counts 1 through
N=M² for each. No input data or random
choices. Use standard Python integers
and exact fractions. Earlier reference
counts are known. There have been no
new pilots. The analytic arguments above
need separate review. Retain misses,
including equality on strict tests.
Leave affected conclusions open on any
failed control or replay disagreement.

### What do the filters cost?

In `costs.csv` give four rows by M.
Record M,N,J,C, number of selected
bins, p in (9), JN and 2pJ² complex
products, then three sufficient bit
budgets. Give each as the least integer
b with 2^(−b) at most the specified bound,
in order

* position error 1/[1024(N+1)] in laps,
* stored reference error 1/(512p),
* additive norm error per pass 1/(128p).

Check the reference against the classroom
labels through 100, including h₁=−8
and every composite coefficient at least
24. Require each gain in [0,1] before
repetition. Check the adjacent powers
giving p and all three bit budgets, the
amplitude and power allowances in (8),
and the constants in (5) at δ=1 and
for l≥2 on the stated interval.

Predict

* At every size the filter uses more
  than a million times as many convolution
  products as the JN products at readout.
* At M=10 the repetitions exceed half
  a billion with over 10¹⁴ convolution
  products. Both the reference and
  per-pass budgets require at least
  35 bits under the given definitions.
* At M=10 more than one in five of
  the N possible bins are selected.

### A ring with one turn reshaped

Add three fields to each cost row.
Use the smooth [distortion of 409](../409-steady/PLAN.md#a-small-change-that-spoils-exact-darkness)
with a=1/3, at the full peak budget one.
Using J samples, measure for each n
the largest magnitude among the outputs.
Report the smallest such value over prime
inputs for the explicit filter, then
the largest over nonprimes for the
explicit and repeated filters respectively.
Take floors after multiplying by 10⁹.

Use X=e(x). At frequency k the exact
sampled input coefficient for
u=X^(n−1)(X−a)/(1−aX) equals

    −a 1_{k=n−1} + (1−a²) a^j /(1−a^J),    j=(k−n) mod J,

by summing the series of 409 over each
residue. The largest magnitude at every
n occurs at k=n, with value
E=(1−a²)/(1−a^J). At every other k
it is at most 1/3. The two filters thus
agree on prime inputs at their maxima.
On nonprimes the repeated filter has
largest magnitude over the whole list
equal to α_p E, attained at one, since

    α_p > (1−64/C²)/2 > .49.

All off-center outputs are bounded by
1/3 even without filtering. This permits
testing the exact extremum without
evaluating every channel power p times.

Require the plain bank to isolate n and
both filters to give the correct answer
for all inputs with all the allowances
in (8). Predict that at every size the
minimum over primes exceeds .88 and the
maximum over nonprimes is below .34 with
the explicit mask but strictly between
.43 and .45 with repetition. Compare
using the stored floors in units of 10⁻⁹.

### What does a finite grid lose?

In `limits.csv` give four rows by M.
Record M,J then adjacent integers
bracketing each root, in the order
d_*, a_J, b_J. Use units of 10⁻¹¹
and require strictly opposite signs at
each pair of consecutive grid points.
Require the brackets to prove the
strict order 1<a_J<b_J<d_*<6/5.

Predict on the full intervals

* 1.10<d_*<1.18,
* 1<J²(d_*−b_J)<4 and
  6<J²(d_*−a_J)<12 at each size,
* a_J and b_J both strictly increase
  as J increases.

### Independent calculations

The driver counts signed points and
ordered pairs as in 406. The checker
squares integer polynomials twice and
uses the triangular counts of pairs.
Use the fixed list of classroom primes
through 100 in the driver and the
multiplication table with both entries
at least two in the checker.

For (9) use the first 144 terms of

    −log(1−v)=Σ_{j≥1} v^j/j

at v=1/2 and 64/C² in the driver. The
tail is at most v^145/[145(1−v)]. Compute
α_p by repeated squaring with outward
rounding to multiples of 2⁻¹⁶⁰. Use
the displayed formula for the distorted
input coefficient, checking every n,k
in the measured range. The checker tests
the stored p by enclosing α_p and
α_{p−1} with the alternating binomial
expansions through degrees 48 and 49.
Require p·64/C²<1 so terms decrease.
Reconstruct the full sampled spectrum
by the recurrence for its coefficients

    U_k − a U_{k−1} = 1_{k≡n} − a 1_{k≡n−1}

modulo J from multiplication by 1−aX.
Solve the cyclic equation by an affine
pass. Check all maxima and adjacent
floor inequalities. The extremum argument
above and gain bounds for all channels
justify both checks of the repeated filter.

For π/4 use 4 atan(1/5)−atan(1/239)
in the driver and atan(1/2)+atan(1/3)
in the checker. The identities follow
by angle addition in the first quadrant.
Use alternating series through the first
128 terms and bound by the next term.
One may first enclose π outward on a
grid of spacing 2⁻¹⁵⁰.

The driver finds all root brackets by
bisection, evaluating sine and cosine
by Taylor polynomials through degree 48
at rational midpoint arguments. Add the
absolute remainder bound |x|⁴⁹/49! and
the half-width for the argument variation.
The checker instead uses
sin(πd/2)=cos(π(d−1)/2). At the resulting
small positive arguments use monotonicity,
enclosing sine and cosine at the respective
endpoints by the first 16 and 17 terms
of their alternating series. Cross multiply
positive denominators in (7). Check the
signs at both stored endpoints. Use
outward arithmetic throughout. A failed
sign or undecided rounding leaves that
comparison unresolved.

Compare all fields, orders and headers.
The largest explicit frequency comparison
uses 400 samples and 100 bins. Arithmetic
on bounds and transfer factors replaces
the very long hardware runs. Aim for
seconds to a minute per program on one CPU.
