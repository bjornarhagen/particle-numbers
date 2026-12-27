# 425 · Can the lamp prepare its filter only once?

[421](../421-power/) takes 21 filtering
sweeps and one more sweep to read the
answer for 100 possible counts, using
its brighter reference. We predict
that **six convolutions in all** can
give the answer, and only two per
later input. A convolution here means
a sweep averaging products of two
arrays at every circular shift.

We give a sharp minimum under an
explicit polynomial requirement. The
formula must work on an **entire
interval of filter gains**. The lower
bound concerns building that formula
using scalar combinations and circular
convolutions. It does not cover
exploiting particular frequencies of
a fixed ring or arbitrary rules that
give the prime label.

There is a price even with the shorter
recipe. We predict the prepared waves
need peak amplitude of order the
number of sample sites in our design.
And the raw frequency comparisons
still give the count for fewer products.

## What we require of the answer

Keep [421's sampled wave](../421-power/PLAN.md#the-task)
with integer M≥4, N=M² and J=4N sites.
Use x=j/J for 0≤j<J and

    u(x)=exp(2πi(nx+φ+f(x))).

Here n is an unknown integer in 1,…,N.
The starting phase φ is unknown, f
is real and C¹ of period one, |f′|≤1
and n+f′>0. We need a correct prime
answer in every case, counting one
as a nonprime. We assume the same
classical wave operations and use the
root mean square norm ‖·‖ as in 421.

Let A denote the [normalized reference
of 418](../418-polynomial/PLAN.md#change-the-reference-before-repeating-it).
Its two normalization choices are H=P
and H=G. We use the same letter for
an array and for convolution by it.
The array representing the identity
I has value J at site zero, zero at
every other site. Write

    a=24/H,        w=(1+a)/(1−a),        X=wI−(w+1)A.

For each frequency k modulo J, A has
a multiplier s_k=h_k/H in [0,1].
For 1≤k≤N the multiplier vanishes
on primes and is in [a,1] otherwise.
At four it equals a.

### Two possible specifications

Start with I,A,u. Take arbitrary linear
combinations with complex scalars fixed
by the design. Also allow convolution
of **any** two arrays already formed,
including two copies of the same array.
Count each convolution. We include
all preparation after supplying I,A,
and charge making A separately below.
No projections, pointwise operations
on the samples or measurements enter
the circuit before producing its output.

To impose the polynomial requirement
replace I,A,u by 1,s,z respectively
and convolution by multiplication.
We ask for one of the following formal
outputs as a polynomial identity
in s,z.

1. A filtered wave with coefficient

       p(s) z,   p(0)=1,   |p|≤1 on [0,1],   |p|≤1/2 on [a,1].

   Use its self-convolution for a lamp.
   The output for that lamp is p(s)² z².
2. Directly produce a wave y with
   coefficient

       r(s) z²,  r(0)=1,   |r|≤1 on [0,1],   |r|≤1/4 on [a,1].   (1)

   Here r need not be a square.

The formal conditions imply these
formulas hold at each s_k with z the
input Fourier coefficient there. In
both cases take the squared norm of
the final wave y and report prime
exactly when the result exceeds .154.

Indeed, writing c for the magnitude
of the input coefficient at n, (1)
gives power at least c⁴ for a prime.
For a nonprime the term from n is
at most c⁴/16. Every other term is
at most the square of the corresponding
input power. The [four endpoint bounds
in 421](../421-power/PLAN.md#a-uniform-margin-at-q)
therefore still give

    ‖y‖² > .1625 at primes,     ‖y‖² < .146 otherwise.           (2)

They require no sign condition on r.
For the nonprime bound recall that
the side powers sum to 1−c²≤1−.635²
and each is at most .501². The largest
sum of their squares at a given total
fills as many slots as possible to
the cap. Adding the central bound
leaves a convex expression on each
of three pieces, so the four endpoint
checks suffice.

## Exactly how many convolutions?

Use the Chebyshev polynomials T₀=1,
T₁(x)=x, T_{i+1}(x)=2xT_i(x)−T_{i−1}(x).
For t=2 or 4 put

    m_t = least i with T_i(w)≥t,
    j_t = ⌈log₂ m_t⌉.

The [interpolation argument of 418](../418-polynomial/PLAN.md#the-best-polynomial)
with bound 1/t gives the exact minimum
degrees m₂ for p and m₄ for r. Briefly,
move [a,1] onto [−1,1] by s↦w−(w+1)s.
The sum of absolute interpolation weights
at w for the extrema of T_i is T_i(w),
since their signs alternate. Thus at
degree i the bound 1/t forces T_i(w)≥t
to give unit value at s=0. Conversely

    T_i(w−(w+1)s)/T_i(w)

works whenever T_i(w)≥t. On [0,a]
the numerator is between 1 and T_i(w)
by T_i(cosh x)=cosh(ix), with i here
an integer index.

We predict these smallest total counts,

| Required formal output | Convolutions after supplying I,A |
| --- | ---: |
| p(s) z | 1+j₂ |
| p(s)² z² | 2+j₂ |
| r(s) z² | 1+j₄ |

All hold for each H separately.
The second row permits any circuit
producing the square, even without
an intermediate linear output.

### A degree bound for arbitrary intermediate products

After i multiplications take the span
of every formal polynomial available.
All have degree at most 2^i, using
total degree in s and z. In this span
let b₀,b₁,b₂ be the largest degrees
for which the highest homogeneous
part is a nonzero multiple of the
corresponding monomial

    s^b₀,        s^(b₁−1) z,        s^(b₂−2) z².

Use zero for b₂ if the last type
is absent. We claim

    b₀+b₁ ≤ 2^i+1,       b₀+b₂ ≤ 2^i+2.                       (3)

At i=0 these numbers are 1,1,0.
Take the ith product for i≥1 and put
D=2^(i−1). If the product has degree
at most D, (3) follows immediately.
Otherwise its top part cannot cancel
in any linear combination involving
it with nonzero coefficient. Thus at
most one of the three maxima can rise.

The leading part of a product is the
product of the leading parts. To get
a monomial, both factors must lead
with monomials. For instance the
least and greatest z powers in each
leading part add separately, so a
difference between them cannot disappear.

Write B₀,B₁,B₂ for the old maxima.
If b₀ increases we have b₀≤2B₀, and
(3) follows by adding B₀≤D to the
previous bounds. If b₁ increases it
is at most B₀+B₁≤D+1. If b₂ increases
it is at most the larger of B₀+B₂ and
2B₁. The former is at most D+2.
The latter is also at most D+2 since
the same argument for b₁ gives
B₁≤2^(i−2)+1 for i≥2. For i=1 use
B₁=1. This proves (3) by induction,
and also

    b₁ ≤ 2^(i−1)+1,         b₂ ≤ 2^(i−1)+2       for i≥1.

For a prescribed top z power one or
two, the accompanying degree in s
is consequently at most 2^(i−1).
Apply this to m₂, 2m₂ and m₄ to
obtain all three lower bounds.

## Doubling a prepared reference

Write multiplication of arrays here
for normalized circular convolution.
Build a kernel K_i from I,A alone
with multiplier

    T_{2^i}(w−(w+1)s)/t_i,            t_i=T_{2^i}(w).

Use

    t₀=w,       t_{i+1}=2t_i²−1,
    K₀=I−[(w+1)/w] A,
    K_{i+1}=(1+c_i) K_i²−c_i I,       c_i=1/t_{i+1}.           (4)

These identities follow by doubling
the angle in cosine, hence as polynomial
identities. Each step uses one
convolution. All the kernels have
operator norm at most one, since the
multipliers are bounded in magnitude
by one on [0,1].

### Filter first, then square

Use h=j₂ doublings. Apply K_h to u
with one convolution to get v. This
gives the first row. Use one more
convolution to square v for the
second row.

### Shift in opposite directions before the last product

For the third row choose h=j₄−1.
This is nonnegative since w<1.02
by 418. Prepare K_h and form v=K_h u.
Take the last convolution in the form

    y = (v+λu)(v−λu)/(1−λ²),
    λ=1/(√2 t_h).

Indeed the two cross terms cancel.
The output multiplier on z² is

    [T_{2^h}(w−(w+1)s)²−1/2]/[t_h²−1/2]
      = T_{2^(h+1)}(w−(w+1)s)/t_{h+1}.

This meets (1), and costs just h+2
convolutions overall. We have

    1/(1−λ²)=1+1/t_{h+1} ≤ 5/4.                                (5)

Since T_{2i}(w)≥7 when T_i(w)≥2,
we have j₂≤j₄≤j₂+1. Thus the last
recipe can tie the second or save
one further convolution.

### Control without Chebyshev polynomials

For comparison simply set K₀=I−A
and K_{i+1}=K_i². Choose

    m₀=least k with (1−a)^k≤1/2,    h=⌈log₂ m₀⌉.

Use v=K_h u then square v. This gives
(1) since the multiplier on z² is
(1−s)^(2^(h+1)). It uses h+2
convolutions with degree requirement m₀
of order H. The Chebyshev degrees m₂
and m₄ grow like √H. Indeed −log(1−a) is asymptotic
to 24/H and acosh(w) is asymptotic
to 2√(24/H) by [418](../418-polynomial/PLAN.md#the-best-polynomial).
Thus the new control takes log₂ H+O(1)
convolutions and either Chebyshev
recipe takes (log₂ H)/2+O(1).

### Reusing a kernel

Retain the final K_h for any number
of later waves with the same design.
Its coefficients depend only on the
reference. After preparation every
recipe here needs two convolutions per
additional wave for the lamp. For a
linear filtered wave alone one suffices.

These later counts are also minimal
for the formal specifications with
any number of stored polynomials in s.
Without a new product the coefficient
of z can only be a constant. With
one new product, its two factors are
affine in z with constant z coefficients,
so the coefficient of z² can only
be constant too. Neither constant can
give both unit and suppressed gain.
This argument treats one new input
at a time. It does not analyze joint
processing of a batch.

## What error survives doubling?

Put ε=2⁻¹⁰. Let c=(w+1)/w in (4).
For the control use c=1 and c_i=0.
We permit all these errors together,

* uniform absolute error γ in the
  stored normalized reference A
  before forming K₀=I−cA,
* additive error of norm γ at most
  after each full kernel update,
  including its scalar combinations,
* additive error of norm γ at most
  on applying K_h to the input.

Use exact scalar constants. In
particular we take K₀ from the
stored reference without an additional
error. These are aggregate allowances.
They give no word length for individual
products or fabrication tolerance
for the constants.

### A sharp budget through the filtered wave

Define

    E₀=cγ,
    E_{i+1}=(1+c_i)(2E_i+E_i²)+γ,
    V(γ)=E_h+γ.                                              (6)

The largest possible error of K_i
as an operator is E_i. Indeed every
Fourier coefficient error from an
additive perturbation is at most its
norm, and a pointwise bound also
bounds that norm. The exact gains
have magnitude at most one. Expanding
the square in (4) bounds the error
on each gain by (6). The maximum of
these errors bounds the operator
error, by orthogonality. Thus on an
input of norm one the total error in
v is at most V(γ).

All inequalities can be equalities
on the same input. At the steady wave
u=exp(2πi·2x) all the exact kernels
pass the wave with gain one. Add −γu
to the stored reference, then +γu at
each update and application. The
gain error follows (6) with positive
sign. Hence V is sharp even for
one prime channel on a permitted input.

Use the least nonnegative integer b
with V(2⁻ᵇ)≤ε/2. The polynomial V
is strictly increasing for γ≥0. If
the next larger error breaks this
bound there is an example missing
the amplitude target. This need
not flip any label. The particular
example above brightens its own
prime channel.

### Scaling of the required precision

Use σ=4 in (4), σ=2 in the control.
We claim

    V(γ)≥σ^h γ/7,     V(γ)≤ε/2 if γ≤ε/(10σ^h).                (7)

For the lower bound ignore the
errors after preparing K₀. Its
change in the equality example is
+cγ in one gain. The control simply
raises this perturbed gain to power
2^h. For (4) the resulting gain is

    T_d(w(1+cγ))/T_d(w),         d=2^h.

Here t_h=T_d(w)<7. In the first
Chebyshev recipe the preceding
value was below two. In the second
t_h itself is below four. At γ=0
the derivative is

    wc d sinh(dθ)/[t_h sinh θ] ≥ d²/7,     θ=acosh(w),

using the derivative of cosh and
convexity of sinh on the positive
axis. The error has nonnegative
coefficients by (6), even if the
additions of γ after preparation
are left out. This proves necessity.

For sufficiency, E₀≤2γ and

    E_{i+1}≤σE_i+σE_i²/2+γ.

Prove E_j≤4σ^jγ through j=h by
induction. Use this bound for i<j,
divide by σ^{i+1} in the last display
and sum. This gives

    E_j/σ^j ≤ 3γ+8γ² Σ_{i<j} σ^i ≤ 3γ+8γ²σ^j ≤ 4γ

under the stated restriction.
Then V≤5σ^hγ suffices. Since σ^h
has order H for each recipe, we get

    b=log₂ H+O(1).

The number of convolutions falls
sharply from 421. There is no
corresponding change of order in
this precision budget.

### Error in the final answer

Also allow position errors in u of
at most ε/[16(N+1)] laps, additive
error of norm ε on y after the final
scaling and another absolute error
ε in reading its power. Use an exact
comparison.

The perturbed input u′ has norm one
and ‖u′−u‖≤ε/2 using speed ≤N+1
and 2π<8. In the exact computation
y=r(A)u² using convolution for
the square. The operator r(A) is a
contraction and the norm of a product
is at most the product of the norms,
by Cauchy–Schwarz on each shift.
Thus changing u to u′ changes y by
at most ε in norm.

On u′ the sharp budget gives at most
ε/2 further error in v. In the last
convolution use identical copies of
this perturbed v and of u′ on both
sides. Even with shifts, the cross
terms cancel, giving at most

    (5/4)(ε+ε²/4)

further error in y by (5) and the
unit bound for the nominal v on u′.
This also covers unshifted products.
Thus the total wave error and the
total absolute power error are bounded
respectively by

    R=2ε+(5/4)(ε+ε²/4),       ε+2R+R² < .008.                 (8)

Here ‖y‖≤1 for the exact computation.
The answer survives by (2).

### Peak amplitudes

The earlier input reference has peak
P/H. From [418](../418-polynomial/PLAN.md#change-the-reference-before-repeating-it)
we have P≤(2M+1)⁴≤26N²=13J²/8
and G≥40J. Both choices give
P/H≤13J/320. The initial prepared
kernel therefore has exact peak

    J−cP/H > .9J

at zero, since all other sites have
magnitude at most cP/H and c≤2.
The supplied identity itself has
peak J.

Every intermediate stored kernel,
even with admitted errors, has
Fourier gains of magnitude ≤1+ε/2
since E_i≤V. Thus its norm is at
most √J(1+ε/2) and its peak at most
J(1+ε/2). A partial sum before dividing
by J in a kernel product is bounded
by J²(1+ε/2)² using Cauchy–Schwarz.
The temporary result after scaling
the mean by 1+c_i can reach at most
2J(1+ε/2)² in magnitude.

Applying a kernel to a unit input
instead bounds the partial sum by
J√J(1+ε/2). Each factor in the last
convolution has norm ≤1+ε/2+1/√5
by (5) and the bound on V. Thus its
partial sum is bounded by
J(1+ε/2+1/√5)². These bounds address
the stated implementation. They
do not lower bound peaks in all
circuits, especially if extra rescaling
is allowed.

## Counting the work

Use J sites, the given table of J unit
phases and the [direct implementation
of 418](../418-polynomial/PLAN.md#what-work-have-we-counted).
Four working arrays of J complex entries
suffice in addition to the phase table.
Construct I on demand. During preparation
keep the old kernel and the new one.
Afterwards keep the last kernel, u and
v. For shifted products form the two
shifted arrays in place after the last
use of their original entries. Save y
in the remaining work array. Allow
indexing and copying at no charge.

* Take L=⌈N/2⌉. Building A takes
  2J complex products, J(2M+L+2)
  additions and J(L+3) real scalings.
* Charge J² complex products, J(J−1)
  additions and J real scalings for
  each convolution. Charge another
  J scalings and J subtractions to
  form K₀ and up to 2J scalings and
  J subtractions for each doubling.
  The control omits the scale on A
  and all extra work per doubling.
* Each shifted finish adds J scalings
  for λu, 2J additions and J scalings
  by (5). Each job, shifted or otherwise,
  adds J squared magnitudes, J−1 real
  additions, one scaling and one comparison.
* Set the constants once. Allow the
  ratios defining w and c, then per
  Chebyshev doubling one scalar square,
  doubling and subtraction for t_{i+1},
  one reciprocal and one addition.
  The shifted case uses one more such
  step and a square root and reciprocal
  for λ from 2t_h². Lengths can be
  chosen by comparing the t_i with
  two or four. The control only needs
  successive scalar squares of 1−a
  until reaching at most 1/2.

For B≥1 separate jobs the complex
product total is

    2J+(h+2B)J²,     against 2J+(m₂+1)BJ² in 421.

Thus the new count strictly wins once
B>h/(m₂−1), including the first job
if this fraction is below one. This
comparison uses the original sequential
implementation of 421. If storing
another design's finished kernel is
also allowed one can likewise charge
its preparation only once.

The raw bank costs JN products per
input and still identifies the count
by [411](../411-filter/PLAN.md#what-the-filter-has-to-supply).
The label can then be found by ordinary
arithmetic. Even on later jobs we
spend **eight times** those products
here. Our figure of merit concerns
getting one power answer without
frequency readouts. It is no general
speed advantage.

## Checks before scoring

Use standard Python, integers and
rational bounds. No pilots, random
choices or input files. Take M=4,7,8,10
in order. At each M take modes 0 and 1
in order, meaning H=P then H=G.
Within each mode use three recipes
in this order,

| Recipe | Construction | Degree target | Doublings h |
| ---: | --- | ---: | ---: |
| 0 | Control | m₀ | ⌈log₂ m₀⌉ |
| 1 | Filter then square | m₂ | j₂ |
| 2 | Shift then multiply | m₄ | j₄−1 |

Carry these known comparisons from
[421](../421-power/margins.csv)
as literal controls in mode order.
The old bits refer to the unscaled
updates there, with the same targets
ε/2 on v and ε/[16(N+1)] on positions.
Here the updates are normalized.

| M | m₂ | Old bits |
| ---: | --- | --- |
| 4 | 11, 7 | 19, 18 |
| 7 | 29, 14 | 22, 20 |
| 8 | 37, 15 | 23, 20 |
| 10 | 57, 21 | 24, 21 |

### How much is saved?

In `kernels.csv` give 24 rows. Record
M, mode, recipe, N, J, H, degree target,
h, degree 2^(h+1) of the multiplier r,
and h+2 total convolutions on a first
wave. Record the exact peak of K₀ as
a reduced fraction (write integers
without a denominator). Give the largest
absolute value of r on counts in 1,…,N
that are nonprime, rounded down in
billionths. Then give the product
counts for a first wave, one more wave,
the first wave in 421 and the raw
bank on one wave. Finish with the
first positive number of jobs that
gives a strict product saving over 421.

Check all the following.

* Retest the degree controls and
  adjacent degrees at m₀,m₂,m₄.
  Check the powers of two used to
  select h, the relation between j₂
  and j₄ and the counts of the three
  formal outputs for the two Chebyshev
  recipes. Check t_h<7 when used
  in (7) and (5) in the shifted case.
* Verify the folded reference bounds
  on every channel, h₀=17, h₁=h₄=24,
  h_k zero at primes and at least 24
  at nonprimes in range. Check P, the
  peak bounds and the gains of every
  prepared kernel and final multiplier
  on all J channels. Require final
  gain one on primes, absolute gain
  ≤1/4 on nonprimes in range and the
  largest of the latter attained at
  one. This last claim follows because
  s₁=a, giving Chebyshev argument
  one and also maximizing (1−s)^d
  on [a,1] at any positive degree d.
* Check the cost identities and the
  strict saving test at the chosen
  job count and its predecessor if
  positive. Require the factor eight
  for later jobs against the raw bank.

Predict

* At each M and mode even the control
  strictly beats 421 on **two** jobs in
  total, while both Chebyshev recipes
  strictly win already on the first.
  The control always costs at least
  three more convolutions to start
  than recipe 1.
* In each mode shifting saves one
  convolution at some sizes and none
  at others. At M=10 in mode 1 expect
  six convolutions when shifting,
  seven when squaring. Expect fewer
  than one million complex products
  to start when shifting there.
* For each M and recipe mode 1 saves
  at least one convolution over mode 0
  on the first wave.

### What precision is needed?

In `errors.csv` give 24 rows. Record
M, mode, recipe, b from (6), old bits,
E_h and V at γ=2⁻ᵇ and V at twice
that γ. Finally give the smallest
prime power reading and the largest
nonprime one on the following pulse
from [421](../421-power/PLAN.md#what-will-the-light-show).
Use all n in 1,…,N and

    u=Z^(n−1)(Z−β)/(1−βZ),       Z=exp(2πix),      β=1/3.

This is a smooth wave of phase speed
between n−1/2 and n+1. Use the nominal
power Q=‖y‖². Store both error fields
at γ, the one at twice γ and the
two power fields as floors in billionths.

Check both adjacent γ for b, (7) there
for the lower bound, and V≤ε/2 also
at γ=ε/(10σ^h). Check the peak error
allowance E_i≤ε/2 at every step
for the two passing budgets. Check
(8) and [the four endpoint inequalities
of 421](../421-power/PLAN.md#a-uniform-margin-at-q).
Require input power one, center amplitude
above .635 and all others below .501 on
the pulse. Require (2) and a correct label
with the full budget (8) on the pulse
and on steady waves at every count.

Predict

* At each size in each mode all three
  b are within two bits of 421 and
  the control takes at least as many
  bits as recipe 2. At every size
  and recipe mode 1 takes fewer bits
  than mode 0.
* In every row the minimum prime power
  exceeds .60 and the maximum nonprime
  power is below .09 on the pulse.
  Use the stored floors.

### Independent replay

Use both constructions of the reference
in [418](../418-polynomial/PLAN.md#two-calculations).
The driver enumerates ordered signed
quadruples, subtracts the terms directly
and uses a fixed list of classroom primes
through 100. The checker squares a
polynomial twice, subtracts by counting
ordered pairs, and removes products
of two integers at least two from the
list 2,…,100 to obtain the prime labels.

Use exact powers for the adjacent
degree decisions in the control. Get
all integer log₂ ceilings from powers
of two. For the Chebyshev targets
use the scalar recurrence in the
driver. In the checker use binary
matrix powers as in 418. Half the
trace of the dth power of

    [ 2x  −1 ]
    [  1   0 ]

is T_d(x). Compute all kernel and
output gains from (4) and the two
finishes in the driver. In the checker
use the degree formulas directly
including the last Chebyshev value
of degree 2^(h+1). For the control
use repeated squaring of 1−s in the
driver and direct powers in the checker.
One can verify exact gain bounds from
the position of each argument and its
denominator T_d(w), or by direct
rational comparison.

For (6) use the error recurrence in
the driver. In the checker use the
perturbed prime directly,

    z₀=1+cγ,        z_{i+1}=(1+c_i)z_i²−c_i+γ.

Then E_i=z_i−1. To avoid excessively
large trial errors screen candidates
by (7) or start with a sufficient b
and decrease to failure.

Use both [pulse calculations of 421](../421-power/PLAN.md#independent-replay).
Relative to index n the driver uses

    B_l=(1−β²)β^l/(1−β^J)−β 1_{l=J−1}

for l=0,…,J−1. The checker solves

    B_l−β B_{l−1}=1_{l=0}−β 1_{l=J−1}

cyclically. For each n take the sum

    Q=Σ_k |r(s_k)|² |B_{k−n}|⁴

with indices modulo J. Both programs
may round intervals outward, to spacing
2⁻¹⁶⁰ in the driver and 10⁻⁴² in the
checker. Use integer product sums for
the powers. Require both endpoints
to determine the same floor for every
recorded floor. Compare headers, order,
fields, controls and forecasts. Keep
all misses, counting a tie as a miss
on a strict prediction. A disagreement,
failed control or undecided interval
leaves the affected check unresolved.

Use the action on frequencies to
predict the outputs, still charging
all products in the direct design.
The largest spectrum has 400 entries.
Aim for seconds to a minute per
program on one CPU.
