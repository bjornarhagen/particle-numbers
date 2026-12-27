# 418 · How many times must the lamp filter the wave?

At 100 possible counts the [filter in
411](../411-filter/) takes 595,593,159
passes. We predict fewer than **100**
single convolutions will suffice with
a changed reference and a recurrence.
A stronger gain should bring that below
30. Neither version will remove the
cost of comparing all 100 frequencies
at the end.

## What the lamp must do

Keep the sampled [instrument of 411](../411-filter/PLAN.md#the-two-instruments).
For integer M≥4 put N=M², J=4N.
Look at J equally spaced sites x=j/J,
j=0,…,J−1. The frozen input is

    u(x)=e(nx+φ+f(x)),      e(x)=exp(2πix).

The unknown integer n is between 1 and
N. The initial phase φ is unknown. The
real function f is C¹ and periodic of
period one with |f′|≤1 and n+f′>0.
The speed tolerance is one turn per
lap. The goal is certainty on every
such input. Count one is a nonprime.

A channel k projects a complex array
onto e(kx) using the mean inner product.
Call this coefficient U_k. Measure all
k=1,…,N separately at the end of the
filter. Sum the positive excesses of
the channel powers above (9/16)².
Report prime if the sum is positive.
Assume exact comparison and combining
after the stated power errors.

By [411, (5) and (8)](../411-filter/PLAN.md#what-the-filter-has-to-supply)
the input amplitude at n exceeds .635
and all the other measured amplitudes
are below .501. It therefore suffices to
pass every prime channel with gain one
and have absolute gain at most 1/2
on nonprimes in range. This tolerates
absolute error 1/32 on each final
complex amplitude and a further 1/64
on each power.

If reading the count is allowed, the
raw channels with the same errors
already identify n. One can use ordinary
arithmetic on that count. We ask how
much it costs to keep the one-light
answer, without storing the prime
decisions explicitly.

## Change the reference before repeating it

Put L=⌈N/2⌉. Use

    S(z) = (Σ_{m=−M}^M z^(m²))⁴
         − 8 Σ_{j=0}^{L−1} (2j+2) z^(2j+1)
         − 24 z² + 32 z.

This keeps the signed four-square sum
in [406](../406-shells/). Write h_k
for the coefficients after folding
exponents modulo J. All are **nonnegative**.
Indeed for 1≤k≤N the subtraction agrees
with 411, except for the extra 32 at
one. For larger k there is no subtraction.
The only fold adds 16 at exponent J to
one at zero, giving h₀=17.

By [Jacobi's theorem in Hirschhorn,
equation (1.1)](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf#page=1)
the number of signed ordered quadruples
on the unrestricted shell k≥1 is

    r(k)=8 Σ_{d|k, 4∤d} d.

Through N all those quadruples are
present. Hence h₁=24, h_k=0 at primes
and h_k≥24 at composites as in 406.
The last bound follows at even k>2
from the divisors 1 and 2. At odd
composites a divisor of at least three
remains after subtracting the two
endpoint contributions. At 2 the
coefficient was 24 before subtraction.

Use circular convolution by S(e(x))/H
with the mean over sites, and call this
operator A. Its frequency gains are
h_k/H by the finite geometric sum.
On all J channels it is self-adjoint
since the coefficients are real. Its
operator norm for root mean square
input and output amplitudes is
max h_k/H by orthogonality.

We give two choices of H. Neither
requires the prime labels.

### Keep the reference amplitude at most one

First use

    H=P=S(1)=(2M+1)⁴−8L(L+1)+8.

The maximum amplitude of S(e(x))/H
is P/H by the triangle inequality
and the site x=0. This choice thus
uses the smallest normalization with
a peak limit of one. Its order is N².

### Permit a larger peak

Set

    t=⌈log₂ J⌉,
    G=8J min(2+⌈t/2⌉, 6+16⌈log₂ t⌉).

Use H=G. We prove

    max h_k ≤ G,        max h_k ≍ G ≍ N log log N.            (1)

The comparisons in order are for
growing N. Thus A is still a contraction.
The required peak is P/G, of order
N/(log log N). We charge that increase.

For 1≤k<J an upper bound is

    r(k) ≤ 8k Σ_{d|k} 1/d.

For h₁ use its separate value 24. The
sum for d≤√k is at most 1+log √k by
integration. There are at most √k
larger divisors by pairing, contributing
at most one together. This proves the
first bound in the minimum, with natural
logs used except where marked.

For a second bound choose a divisor d
with weights proportional to 1/d. Then

    E log d ≤ Σ_{p|k} (log p)/(p−1) ≤ 4 log t + 1

over prime divisors p. Indeed each
exponent of p in d has geometric weights
p^(−i) truncated at its exponent in k.
Its mean is at most the untruncated
1/(p−1). For p≤t use 1/(p−1)≤2/p,
⌊t/p⌋≥t/(2p) and

    Σ_{p≤t} ⌊t/p⌋ log p ≤ log(t!) ≤ t log t.

The larger primes contribute at most
(log k)/t≤1. Thus at least half the
weight lies on d≤exp(8 log t+2).
The harmonic sum up to this cutoff
is at most 3+8 log t. Doubling gives
the desired upper bound.

For the matching order, take the product
of **all odd numbers** up through
√(log N). This product is N^o(1) by
bounding each factor by the cutoff.
Take its largest odd multiple k≤N.
Then k/N→1 since consecutive odd
multiples differ by twice the product.
Every positive odd integer through the
cutoff divides k. Since k is odd,

    h_k=8k Σ_{d|k} 1/d −8(k+1)

for large N. Already those small odd
integers give a harmonic sum of order
log log N. This proves (1).

## A single convolution per step

Fix either normalization. Require the
output to be a polynomial of degree
at most m in A applied to u, with
scalar multipliers. For a channel with
gain h/H for A, write the final gain
as p(h/H). Require

    p(0)=1,     |p(s)|≤1/2 for every a≤s≤1,
    a=24/H.                                                  (2)

The interval condition is stronger than
testing only the actual shell coefficients.
It asks for uniform suppression above
the guaranteed gap. This is our restriction
for the lower bound. We do not assert
a lower bound for other filter designs
or for decisions that use the arithmetic
of the particular list of coefficients.

Starting from u, allow any linear
combinations of states already computed,
with scalars independent of u, and one
application of A per convolution. After
m applications every such state has
the polynomial form, by induction.
Each multiplication by A can increase
degree by at most one. Our construction
will attain the smallest possible degree
using exactly that many convolutions.

Specifically (2) must hold for the
polynomial produced by the steps when
A is treated as a scalar variable.
Matching the same final operator only
on the finite spectrum would be a
different requirement.

### The best polynomial

Use the Chebyshev polynomials

    T₀(x)=1,    T₁(x)=x,
    T_{i+1}(x)=2x T_i(x)−T_{i−1}(x).

Addition formulas give
T_i(cos t)=cos(it) and
T_i(cosh t)=cosh(it), where i is an
integer index. Put

    w=(1+a)/(1−a),     X=wI−(w+1)A.

The map s↦w−(w+1)s sends [a,1]
onto [−1,1] in reverse order and zero
to w>1. Use

    p(s)=T_m(w−(w+1)s)/T_m(w).                             (3)

This is optimal. At degree m≥1
interpolate any polynomial f of degree
at most m at x_i=cos(iπ/m), 0≤i≤m.
At w the interpolation weights are

    l_i=∏_{j≠i} (w−x_j)/(x_i−x_j).

Indeed the same products with variable
w give the correct values at all nodes,
so the identity is exact by the number
of roots. The sign of l_i is (−1)^i
since x_j decreases, and T_m(x_i) is
that sign. Consequently

    |f(w)| ≤ max_i |f(x_i)| Σ_i |l_i|
            = max_i |f(x_i)| T_m(w).

Apply this to f(x)=p((w−x)/(w+1)),
including complex p. Condition (2)
forces T_m(w)≥2. A constant cannot
satisfy (2). Conversely (3) works
as soon as T_m(w)≥2.

Thus our predicted minimum is

    m=⌈acosh(2)/acosh(w)⌉,
    m ∼ acosh(2) √H /(2√24).                                (4)

Indeed acosh(w) is
log((1+√a)/(1−√a))∼2√a. This gives
order N with H=P and order √(N log log N)
with H=G. Even using the actual largest
coefficient for H instead of G cannot
improve the order under (2), by (1).
The old repetition count of 411 has
order N⁴, with two convolutions per
pass. We changed both the subtraction
and the allowed operations.

## Will the recurrence amplify errors?

Use the unscaled states

    Y₀=u,       Y₁=Xu,
    Y_{i+1}=2X Y_i−Y_{i−1},    i=1,…,m−1.

Scale the final state by 1/T_m(w).
The exact gains of the unscaled states
are T_i(x) with −1≤x≤w. They are
bounded in magnitude by T_m(w).
In fact

    2 ≤ T_m(w) < 5/2.                                       (5)

To see this, H≥2560 for either choice.
For P use P≥16N²−2(N+1)(N+3)+8≥13N².
For G use t≥6. Thus w<1.02 and
√(w²−1)<1/5 using H≥2560 directly.
With θ=acosh(w), minimality of m gives
mθ<acosh(2)+θ. Use the cosh addition
formula to bound T_m(w) by
2w+√3 √(w²−1)<5/2.

### Additive errors alone

Let U₀(x)=1, U₁(x)=2x with the same
two-step recurrence as T. These U_i
are polynomials, separate from the
channel measurements. An error vector
inserted just after computing Y_l,
1≤l≤m, adds U_{m−l}(X) times that error
to the unscaled final state by induction.
For |x|≤1, writing x=cos t gives

    U_j(x)=Σ_{i=0}^j exp(√(−1)(j−2i)t).

For x≥1 use x=cosh t and omit √(−1).
Both identities follow by the recurrence.
In the second sum pair the opposite
exponents. The sum is increasing in
t≥0 for j≥1. Thus on [−1,w],

    |U_j(x)|≤U_j(w),     j+1 ≤ U_j(w) ≤ (j+1) T_j(w).        (6)

Use the root mean square norm ‖·‖ of
the J complex entries. With the exact
reference and input, allow additive
error at most ε in this norm at each
of the m updates, before the final
scaling. The sharp worst final error
in norm or in one specified prime
channel is ε times

    K_m = Σ_{j=0}^{m−1} U_j(w) / T_m(w).

Indeed (6) proves the upper bound by
orthogonality and the triangle inequality.
For equality take all errors equal to ε
times the unit wave in that prime
channel. Its X eigenvalue is w. With
D=m(m+1)/2, (5)–(6) give

    2D/5 < K_m ≤ D.

### Errors in the stored reference as well

Now let the stored normalized complex
reference have uniform absolute error
at most ε too, using the same array
every time. Write X′ for the implemented
operator, d=(w+1)ε and w′=w+d.
Then ‖X′−X‖≤d in operator norm since
each translation in the mean convolution
preserves the vector norm. We allow
arbitrary complex errors.

For any k≥1 write Δ=X′−X. Applying
the forced recurrence as above gives

    T_k(X′)−T_k(X) = U_{k−1}(X)Δ
              + 2 Σ_{l=1}^{k−1} U_{k−1−l}(X)Δ T_l(X′).

The same identity holds for U_k with
the first term doubled and U_l(X′)
inside the sum. Compare with the
scalar pair w′,w. Induction from
(5)–(6) and these formulas gives

    ‖T_k(X′)−T_k(X)‖ ≤ T_k(w′)−T_k(w),
    ‖T_k(X′)‖ ≤ T_k(w′),       ‖U_k(X′)‖ ≤ U_k(w′)

for 0≤k≤m. For example each term
in the difference is bounded by
replacing X,X′,Δ by w,w′,d. All terms
in the resulting scalar sum are
nonnegative. Add back the unperturbed
bound. This avoids assumptions on the
signs of the perturbed Fourier gains.

For unit norm input the worst final
error, with these two budgets together,
is exactly

    E(ε) = [T_m(w′)−T_m(w)+ε Σ_{j=0}^{m−1} U_j(w′)]
                      / T_m(w).                             (7)

This includes storage error in the
reference and total additive error on
each unscaled update. Take the final
scalar factor as exact. There is no
additional error on the input or the
measurements in (7).

For the upper bound use the difference
estimate and propagate each additive
error with U_j(X′). For equality take
the steady wave u=e(2x), add −ε e(2x)
to the stored reference and add ε e(2x)
at each update. The new eigenvalue on
this channel is exactly w′. Therefore
(7) is attained in norm and in a single
amplitude on an allowed input.

Take the accuracy target E(ε)≤1/128.
Among ε=2^(−b), b a nonnegative
integer, choose the least b meeting it.
Formula (7) is strictly increasing for
ε≥0 by the hyperbolic sums, so this
number is well defined. We claim

    b = 2 log₂ m + O(1).                                     (8)

Necessity in order follows from additive
errors alone. For sufficiency take
ε≤1/(4096D). While each perturbed state
has norm at most three, the total added
error per step relative to the nominal
recurrence on those states is at most
ε+6d≤19ε. Use (6) on each prefix to
bound the resulting difference by
19εD T_m(w). Thus the norm is below
three at the next step by (5), closing
the induction from unit norm input.
After final scaling the error is at
most 19/4096<1/128, proving (8).

The norm also stays below three for
**every** ε passing (7). Indeed the
upper bound at step k before scaling is

    T_k(w′)+ε Σ_{j=0}^{k−1} U_j(w′).

This is increasing with k, reaching
T_m(w)[1+E(ε)]<3. Consequently the
largest site amplitude of these states
is below 3√J. A partial sum in a direct
convolution before dividing by J has
magnitude at most 3J(P/H+ε) by
Cauchy–Schwarz. Thus the higher peak
of the reference has a cost even at
fixed input norm.

A failure of the precision target means
a final **amplitude** can be off by more
than 1/128. It need not change the
reported label. The equality example
at two actually brightens its own
prime channel.

### Returning to the lamp

With (7) at most 1/128, allow position
errors at most 1/[1024(N+1)] laps
on the unknown input, as in 411.
These preserve unit norm. They change
the input by less than 1/128 in norm
since its speed is at most N+1. The
nominal final polynomial is a contraction
on **all** J channels by (3) and (5).
Thus the same input error allowance
suffices at its output. Apply (7) to
the perturbed input itself. Allow another
1/128 of amplitude error at each final
channel and 1/64 in each power. The
total complex amplitude error is below
3/128<1/32 as required. We use the same
allowances on all counts.

These are aggregate bounds on the
prepared reference, entire updates and
final readings. The scalars, including
the normalization at the very end,
are taken exact. No guarantee about
word length of individual operations
or fabrication accuracy follows.

## What work have we counted?

Use the direct product convention of
411. Take the table of J unit phases,
complex conjugation and indexing as
given. Use J samples of the input,
one length-J normalized reference
and three length-J arrays for the two
consecutive states and the next result.
One can reuse the array for the older
state once its entries have been read.

* Per reference site, sum 2M+1 phases,
  square twice and add L+2 weighted
  phases including the two special
  terms. Apply the scaling by 1/H.
  Charge 2 products, 2M+L+2 additions
  and L+3 real scalings per site.
* Each of m convolutions costs J²
  complex products, J(J−1) additions
  and J real scalings for the mean.
  Combine the result with the current
  state using another 2J scalings and
  J additions. For every update after
  the first, subtract the previous
  state at J more additions. Charge J
  scalings for the final division by
  T_m(w). Constant preparation can use
  the scalar recurrence for T starting
  at one and w, with m−1 products by
  2w and m−1 subtractions.
* The final channel bank costs JN
  complex products, N(J−1) additions
  and N real scalings before the N
  power comparisons and the final
  summation.

For comparison the [stored mask of
411](../411-filter/PLAN.md#a-direct-cost-ledger-for-j-samples)
costs another channel bank on its own
reference and N stored bits. The old
repeated filter uses two convolutions
per pass. All three designs need the
final bank under this accounting. The
plain count baseline uses only that
bank and ordinary arithmetic. We do
not claim a general speed advantage
or a lower bound on different designs.

## Finite checks before scoring

Use standard Python and exact rational
arithmetic. There are no new pilots.
Use M=4,7,8,10 in order, within each
first H=P then H=G, called modes 0 and
1. Use all n from 1 through N=M² in
each case. No random choices or input
files. Use these previously verified
[411 controls](../411-filter/costs.csv)
in the same order for old passes,
reference bits and per-pass bits.

| M | Passes | Reference bits | Pass bits |
| ---: | ---: | ---: | ---: |
| 4 | 627,048 | 29 | 27 |
| 7 | 39,837,564 | 35 | 33 |
| 8 | 108,150,510 | 36 | 34 |
| 10 | 595,593,159 | 39 | 37 |

Each old pass is two convolutions.
The old bit allowances were sufficient
for that design under its own budgets.
They were not claimed sharp. The error
comparisons below concern the stated
aggregate allowances only.

### Passes and peak signals

Give eight rows in `passes.csv`. Record
M, mode, N, J, P, H, peak P/H as a
reduced fraction, the largest folded
coefficient and its least index in
0,…,J−1. Then give m, mJ² products
for filtering, JN for readout and the
old number of convolutions.

Add three amplitude fields. Save the
largest absolute final gain on measured
nonprime channels. Use the [smooth
distortion of 411](../411-filter/PLAN.md#a-ring-with-one-turn-reshaped)
at its full speed error, namely

    u=X^(n−1)(X−b)/(1−bX),     X=e(x),     b=1/3.

For each input n take the largest
output amplitude in channels 1 through
N. Give the minimum of these maxima
over prime inputs and then the maximum
over nonprimes. Store all three amplitude
fields rounded down in billionths.
Write fractions with denominator one
as integers throughout.

Require the peak and coefficient
bounds, all signs and the stated
spectral gap, T_{m−1}(w)<2≤T_m(w)<5/2,
and all J final gains within one in
magnitude. Require (2) on all relevant
coefficients and absolute gain one
with positive sign on every prime.
Check the largest nonprime gain is
attained at count one with value
1/T_m(w), since h₁=24. Require the
raw and filtered reports to be correct
for every distorted input with 1/32
amplitude and 1/64 power error. The
prime maximum must agree with the
raw peak. The largest nonprime output
over the list must be the raw peak
divided by T_m(w), attained at one.
Indeed all other input frequencies are
at most 1/3 in amplitude by 411, below
(8/9)/(5/2).

Predict

* At each M, even mode 0 saves a factor
  exceeding 100,000 in convolutions
  over 411. Mode 1 takes fewer than
  mode 0, saving a further factor over
  two for M≥7. Even mode 1 spends over
  twenty times the readout products
  on filtering.
* At M=10 use fewer than 100 convolutions
  in mode 0, fewer than 30 in mode 1.
  The peak in mode 1 exceeds seven.
* At all four sizes the largest
  nonprime output is above .35 and
  below .445 in both modes. The smallest
  prime maximum exceeds .88. Use the
  stored floors for these comparisons.

### How much precision?

Give eight rows of `errors.csv` with M
and mode, then T_m(w) and K_m. Record
the least nonnegative integers b₀,b₁
giving respectively

    2^(−b₀) K_m ≤ 1/128,     E(2^(−b₁)) ≤ 1/128.

Record E(ε) at ε=2^(−b₁) and at 2ε,
then the largest unscaled state bound
T_m(w)[1+E(ε)]. This bound is attained
on the error example at two. Save all fields
other than M, mode and the two bit
budgets as floors in billionths.

Check adjacent powers of two for
both budgets, (5), both bounds on K_m,
the error example in (7) and the state
bound below three. Require the same
at ε=1/(4096D) for (7) and stability.
Check the combined allowances in the
return to the lamp.

Predict at all sizes

* Joint errors cost two or three more
  bits than additive errors alone.
* The joint requirement uses at least
  ten fewer bits than either old
  sufficient allowance. Mode 1 needs
  fewer bits than mode 0 for the
  joint requirement.

### Two calculations

Use no logarithm or trigonometric
rounding in either program. For integer
arguments get ceilings of log₂ from
adjacent powers of two. Compare all
headers, orders, fields and forecasts.

* The driver counts signed ordered
  quadruples and uses the formula
  for S directly. Compare to the fixed
  list of classroom primes through 100.
  Use scalar polynomial recurrences
  in increasing degree to choose m,
  find gains and sum the U terms.
  Check the sharp error example by
  running the scalar recurrence with
  multiplier w′ and adding ε in each
  update. Use this at the two adjacent
  joint powers and at 1/(4096D).
  For each measured k the distorted
  input coefficient from 411 is

      −b 1_{k=n−1} + (1−b²)b^r/(1−b^J),
      r=(k−n) modulo J.

  Use it for every n,k in the measured
  range.
* The checker squares the signed square
  polynomial twice, using both signs of
  each nonzero mode and zero once.
  Form the subtraction by counting
  ordered pairs i,j≥0 with i+j<L,
  contributing −16 at 2(i+j)+1. Apply
  the two special terms and fold.
  Get prime labels by removing products
  with both entries at least two from
  2 through 100.

  Use binary matrix powers at rational
  x. For

      Q = [ 2x  −1 ]
          [  1   0 ],

  half the trace of Q^m is T_m(x).
  Its first column is U_m(x),U_{m−1}(x).
  These identities follow from the
  recurrence since Q²=2xQ−I. Use

      Σ_{j=0}^{m−1} U_j(x)
          = [U_m(x)−U_{m−1}(x)−1]/[2(x−1)]

  at x>1 by summing the recurrence.
  Test the sharp example separately by
  raising the augmented three by three
  matrix for (v,y,1)↦(2w′v−y+ε,v,1)
  to power m−1 starting with (w′+ε,1,1).
  Test the stored degrees, bit budgets
  and floors at both adjacent values.

  Reconstruct the distorted spectrum
  by solving the cyclic recurrence

      V_k−b V_{k−1}=1_{k=n}−b 1_{k=n−1}

  modulo J as in 411. One solved
  spectrum and its cyclic shifts are
  sufficient. Check every measured
  amplitude against the gains.

These tests replace each convolution
by its exact action on frequencies.
We still count all of the products
for the stated direct implementation.
Aim for seconds to a minute on one CPU
per program.
