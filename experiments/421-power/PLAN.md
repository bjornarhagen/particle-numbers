# 421 · One lamp with no frequency channels

[418](../418-polynomial/) filtered out
much of the signal from nonprimes.
At the end it still used one comparison
per possible count. Can one light do
the job without that bank of comparisons?

We predict **one more convolution**
will suffice. This time use the filtered
wave itself as the reference. Measure
the mean brightness of the result.

There is a reason to pay for this
extra operation. At every range here
containing both 4 and 23, we predict
that their filtered waves can have
**exactly the same mean brightness**
before that step. This rules out even
an arbitrary decision from the first
brightness alone.

## The task

Keep the sampled ring and the two
[filters of 418](../418-polynomial/PLAN.md).
Use integer M≥4, N=M² and J=4N equally
spaced sites x=j/J, 0≤j<J. Write
e(x)=exp(2πix). The frozen input is

    u(x)=e(nx+φ+f(x)),      1≤n≤N.

Here n is an integer, the starting phase
φ is unknown and f is real, periodic
of period one and C¹. The speed n+f′
is strictly positive and |f′|≤1. Use
the same sites, unknown input and exact
operations for the brightness comparison
below. We give a separate explicit error
budget. We want certainty for all these
waves. Count one is a nonprime.

Use the root mean square norm ‖·‖ on
the J samples. Keep all J entries,
indexed circularly. A convolution is

    (v*w)(x) = J⁻¹ Σ_y v(y) w(x−y),

summing over the sample points. We
can copy, shift, add and multiply these
classical complex amplitudes. There
is no measurement of an individual
arrow, photon budget or claim about
a lossless implementation.

## What we keep from the old filter

For clarity write down the whole design.
Use the same four-square reference, with
L=⌈N/2⌉,

    S(z) = (Σ_{i=−M}^M z^(i²))⁴
         − 8 Σ_{j=0}^{L−1} (2j+2) z^(2j+1)
         − 24 z² + 32 z.

Use one of the two choices for H,

    P = (2M+1)⁴−8L(L+1)+8,
    G = 8J min(2+⌈t/2⌉,6+16⌈log₂ t⌉),   t=⌈log₂ J⌉.

Let A be convolution by S(e(x))/H.
Write h_k for the coefficients of S
folded modulo J, and use the index
range 0,…,J−1 throughout. By [418](../418-polynomial/PLAN.md#change-the-reference-before-repeating-it)
these coefficients lie in [0,H].
For 1≤k≤N they vanish at primes and
are at least 24 at nonprimes, with
h₁=h₄=24.

Use the Chebyshev recurrence
T₀(x)=1, T₁(x)=x and
T_{j+1}(x)=2x T_j(x)−T_{j−1}(x).
Set

    w=(H+24)/(H−24),     X=wI−(w+1)A,
    m=least j with T_j(w)≥2.

Form the filtered wave v=T_m(X)u/T_m(w).
The unscaled recurrence costs exactly
m convolutions in the stated design.
For any array y use

    ŷ_k=J⁻¹ Σ_x y(x)e(−kx).

By finite geometric sums and a shift
of indices, these coefficients preserve
squared norm in the form Σ_k |ŷ_k|²=‖y‖²
and multiply under convolution. Thus

    v̂_k = p_k û_k,
    p_k = T_m(w−(w+1)h_k/H)/T_m(w).

By [418, (2)–(5)](../418-polynomial/PLAN.md#the-best-polynomial)
we have 2≤T_m(w)<5/2. Every |p_k|≤1.
In our input range p_k=1 on primes
and |p_k|≤1/2 on nonprimes, with
p₄=1/T_m(w)>2/5. The contraction
on **all** J indices will matter.
There need be no further suppression
outside the input range.

## One more convolution

Use two copies of v and measure

    Q = ‖v*v‖² = Σ_k |v̂_k|⁴.

Report prime exactly when Q>.154.
Compare with the simpler reading

    W = ‖v‖² = Σ_k |v̂_k|².

The starting phase has no effect on
either reading. We will use these
identities to predict the final light.
The instrument uses shifted products
of the waves and one mean power,
with no separate measurements of
the Fourier coefficients.

### A uniform margin at Q

Write c=|û_n|. By [411, (5)](../411-filter/PLAN.md#what-changes-on-a-sampled-ring)
at speed tolerance one,

    c ≥ 2/π−π²/(3J²) > .635.

The other bound there extends to
**all** remaining indices by using
the shortest distance l modulo J
from k to n. For 1≤l≤J/2 the desired
amplitude is the magnitude of the
mean of z_i=e(li/J±f(i/J)) for one
choice of sign. Put r=e((l+1)/J).
Then

    |(r−1) Σ_i z_i| ≤ Σ_i |r z_i−z_{i+1}|
                      ≤ 2J sin(π/J).

Indeed each summand is twice the
sine of an angle in [0,2π/J], with
mean angle π/J, so concavity applies.
Since 2≤l+1≤J/2+1≤J−2,

    |û_k| ≤ sin(π/J)/sin(π(l+1)/J)
          ≤ 1/[2 cos(π/J)] < .501.

The numerical bounds follow from J≥64,
π<22/7 and cos x≥1−x²/2.

At a prime, Q≥c⁴>.1625. At a nonprime
the central term contributes at most
c⁴/16. The other input powers sum to
s=1−c² and each is at most a=.501².
For a fixed sum, the sum of their
squares is maximized by filling as
many entries to the cap as possible.
Indeed with two entries strictly
between zero and a, transferring
from the smaller to the larger up
to a boundary can only raise the sum
of squares. Repeat until at most one
entry is between the bounds. Since
|p_k|≤1 on every side term, we have

    Q ≤ (1−s)²/16 + j a² + (s−ja)²,   j=⌊s/a⌋.

This is convex on each piece and
continuous at the joins. Its maximum
on 0≤s≤1−.635² occurs at one of

    0, a, 2a, 1−.635².

At all four the bound is below .146
by substitution. These inequalities
leave a margin above .008 for both
answers.

### Why W alone can fail

Use either filter at any allowed size
with N≥23, hence N≥25. Take counts
4 and 23 with a common change of speed.
First take the limiting triangular shape

    f(x)=dist(x,ℤ)−1/4.

Write B_l for the sampled coefficient
of e(f(x)) at index l. Then |û_k| is
|B_{k−n}|. Splitting at J/2 gives

    J B_l = −i Σ_{0≤j<J/2} e((1−l)j/J)
            −i Σ_{J/2≤j<J} e(−(1+l)j/J).

For odd l this is zero except at ±1
modulo J, where B_l=−i/2. For even l,
put x=π/J. Geometric sums give

    J B_l = cot((1−l)x)+cot((1+l)x)
          = sin(2x)/[sin((1−l)x) sin((1+l)x)].

Indeed 1/[1−e(y)]=(1+i cot(πy))/2.
In particular

    |B_{±2}| = 2 cos x/[J sin(3x)] > .21,

using J≥100, sin(3x)≤3x and the
same bounds on π and cosine.
The center |B₀| exceeds .635 by
the argument in 411, which includes
piecewise linear shapes.

At four, the two neighbors 3 and 5
pass unchanged. At 23, the four
neighbors 21,22,24,25 all have
absolute gain at most 1/2. Thus

    W₄ ≥ 1/2 + (.635·.4)² > .564,
    W₂₃ ≤ 1−(3/4)(1/2+2·.21²) < .559.                      (1)

A reversed order might merely suggest
changing the decision from W. In fact
there is an exact collision. Average
the common shape over tiny translations
using a smooth periodic weight, nonnegative
with integral one and supported near
zero. This gives smooth approximations
converging uniformly. Their slopes stay
within [−1,1] by the same bound on
difference quotients, so both counts
still turn strictly forward. The strict
inequalities persist by continuity of
the finite sums. Now multiply this same
smooth shape by a number between zero
and one. At zero, W₄≤1/4 and W₂₃=1.
At one the ordering reverses. Hence
at some allowed common shape the two
powers are identical. This prevents
any certain rule based on W alone.

This is an obstruction for the two
specified filters with their respective
settings. It gives no lower bound
for other filters or linear measurements.
The example needs both counts in range.

## Precision at each stage

Use ε=2⁻¹⁰. First allow an error of
at most ε in the norm of the difference
between v and the implemented wave v′.
Use the same v′ on both sides of the
extra convolution. Allow a further
additive error in its result with norm
at most ε. Finally allow ε absolute
error in the mean power and an exact
threshold.

By Cauchy–Schwarz each entry of `y*z`
has magnitude at most ‖y‖‖z‖. Since
‖v‖≤1, expanding `v′*v′` about `v*v`
bounds the final wave error, including
the new additive error. This gives

    norm of wave error ≤ R=3ε+ε²,
    absolute error in Q ≤ ε+2R+R² < .008.                   (2)

For the second bound use ‖`v*v`‖≤1.
The decision is preserved even with
all these errors at once.

To achieve the first allowance on v′,
permit position errors on u up to

    ε/[16(N+1)] laps.

This changes u by at most ε/2 in norm
since the speed is at most N+1 and
2π<8. The nominal filter is a contraction.
At the same time, the perturbed input
still has norm one. Apply the [joint
error calculation in 418](../418-polynomial/PLAN.md#errors-in-the-stored-reference-as-well)
on that input with

* uniform absolute error γ in the stored
  normalized reference reused each time,
* additive error of norm at most γ at
  every unscaled recurrence update.

Use exact final scaling. With U₀(x)=1,
U₁(x)=2x and the same recurrence as T,
the worst error on unit norm inputs
from these two sources is

    w′ = w+(w+1)γ,
    E(γ) = [T_m(w′)−T_m(w)+γ Σ_{i=0}^{m−1} U_i(w′)]/T_m(w).

Choose the smallest nonnegative b
giving E(2⁻ᵇ)≤ε/2. This error increases
strictly with γ. The old comparison
used the larger target 1/128.
By 418, with D=m(m+1)/2 we have
E(γ)≤19Dγ for γ≤1/(4096D).
Thus γ≤ε/(38D) suffices. The number
of bits b is still 2 log₂ m+O(1),
using E(γ)≥2Dγ/5 from the additive
errors alone.

The bit budgets describe aggregate
errors, with no per-operation guarantee.
Even a failure of the tighter amplitude
target may leave the answer correct.
The unscaled state norms stay below
three by 418. A partial sum at any site
of the final convolution before division
by J has magnitude at most J(1+ε)² by
Cauchy–Schwarz.

## How much work?

Take the [direct implementation of
418](../418-polynomial/PLAN.md#what-work-have-we-counted).
Use J input sites, a J-entry unit phase
table, a J-entry reference with peak P/H
and three J-entry work arrays including
the input. Charge the same operations
for preparing the reference and recurrence
constants and filtering, including 2J
complex products for preparation and
mJ² for filtering.

Reuse the arrays for the new final step.
For each of J shifts average J products
of amplitudes. Count J² ordered products,
J(J−1) additions and J real scalings.
Take J squared magnitudes, J−1 real
additions and one real scaling for the
power, followed by one comparison.
Indexing and movement are uncharged.
The complex product total is

    2J + (m+1)J².

The old final bank cost JN products
and N power comparisons. Our new final
step alone costs **four times** those
products. We eliminate the separate
frequency channels at a price. The
direct bank on the raw wave still gives
the count on its own under [411's
allowances](../411-filter/PLAN.md#what-the-filter-has-to-supply).
Ordinary arithmetic can then give the
label. We assume the filtered design
can copy classical waves and perform
amplitude products. We make no claim
of an advantage in physical cost.

## Checks before scoring

Use standard Python, integers and exact
rational bounds. Use no pilots, input
files or random choices. Take M=4,7,8,10
in order, each first with H=P (mode 0)
then H=G (mode 1). Earlier controls are
known. Use the [degrees](../418-polynomial/passes.csv)
and [joint bit costs](../418-polynomial/errors.csv)
of 418 as literal checks, in mode order.

| M | Degrees | Old bits |
| ---: | --- | --- |
| 4 | 11, 7 | 15, 14 |
| 7 | 29, 14 | 18, 16 |
| 8 | 37, 15 | 19, 16 |
| 10 | 57, 21 | 20, 17 |

### What will the light show?

For each design try two shapes, in
order, for all n=1,…,N. Set φ=0.

* Shape 0 uses the [smooth wave of
  411](../411-filter/PLAN.md#a-ring-with-one-turn-reshaped)

      u=Z^(n−1)(Z−a)/(1−aZ),    Z=e(x),   a=1/3.

  Its phase speed ranges from n−1/2
  to n+1. Here a denotes the parameter
  of this wave.
* Shape 1 uses the limiting triangle
  above. These are limiting readings.
  The triangle has corners and at one
  the speed can reach zero. Smooth
  as above, also scaling the distortion
  by a factor just below one if needed.
  All strict inequalities at the limit
  persist for sufficiently close
  allowed shapes on the finite list.

Save 16 rows in `lamps.csv`. Record M,
mode and shape, then for each of W and Q
the minimum over primes followed by the
maximum over nonprimes. Add the number
of pairs (nonprime, prime) with strictly
larger W for the nonprime. Compare the
floors in billionths for this last test.
Each such pair for shape 1 gives a
collision by the argument after (1).
The count gives only a lower bound
on pairs admitting some collision.
Finally give W at 4 and 23, then Q at
19 and 49, using −1 for a missing count.
Store all powers as floors in billionths.

Check on all J channels the coefficient
bounds and gains, including h₀=17, the
signs and gap on 1,…,N and the special
values at 1 and 4. Require the undistorted
powers W=Q=1 on primes and W≤1/4,
Q≤1/16 on nonprimes. Require for both
shapes that input power sums to one,
the center exceeds .635 and the others
are below .501. Test every Q against
the .1625 and .146 bounds and require
the correct report with the full error
in (2). Require both inequalities of (1)
for shape 1 where N≥23.

Predict at every M in both modes,
using the stored floors,

* on shape 0, minimum prime W above .75
  and maximum nonprime W below .45,
  with zero reversed pairs. Minimum
  prime Q exceeds .60 and maximum
  nonprime Q stays below .09,
* on shape 1, at least one reversed
  pair even at M=4. Minimum prime Q
  is below .18, and maximum nonprime Q
  lies strictly between .13 and .14.

### What precision and cost?

Save eight rows in `margins.csv`.
Record M, mode, N, J, H and m.
Give the position bits, b, the old
joint bits, then E at γ=2⁻ᵇ and at
twice that value, both errors floored
in billionths. Position bits mean the
smallest nonnegative j giving 2⁻ʲ laps
within our limit. Finally record mJ²,
J², JN and the total 2J+(m+1)J²
complex products of the new instrument.

Check the old controls and adjacent
powers for every bit cost, the adjacent
degrees bracketing two, T_m(w)<5/2,
the sufficient bound E(ε/(38D))≤ε/2,
the four endpoint bounds before (1),
.635⁴>.1625 and (2). Require the
product counts and the factor four
at readout.

Predict

* the new joint requirement adds
  exactly four bits at each design.
  Mode 1 needs fewer bits than mode 0,
* at every size the extra convolution
  uses less than a fifth of the products
  spent on the m filter updates. Even
  in mode 1 the new total through 100
  exceeds eighty times the direct cost
  JN of the raw bank.

### Independent replay

Use both routes of [418](../418-polynomial/PLAN.md#two-calculations)
for the common calculations. The
driver enumerates ordered signed
quadruples, applies the subtraction
directly and uses the fixed list of
classroom primes through 100. Use
scalar recurrences for the gains
and E. The checker squares the square
polynomial twice, forms the odd
subtraction by counting ordered pairs
and removes products of two integers
at least two to get the prime labels.
Use binary powers of the two by two
matrix in 418, its trace and first
column, and the U sum identity there.
Check degrees, bits and costs afresh.

For each J and shape find one spectrum
of the wave divided by e(nx). Cyclic
shifts give all inputs. For shape 0 the
driver uses the exact coefficient

    B_l=−a 1_{l=J−1}+(1−a²)a^l/(1−a^J),   0≤l<J.

The checker solves the cyclic equations
B_l−a B_{l−1}=1_{l=0}−a 1_{l=J−1}
by an affine pass. For shape 1 use the
odd values and the even sine quotient
above in the driver. In the checker sum
the J terms for each l directly, with
a table of unit phases, using

    B_l = J⁻¹ Σ_j e((min(j,J−j)−J/4−lj)/J).

Reduce angles by symmetry. As in
[411](../411-filter/PLAN.md#independent-calculations)
bound π/4 by 4 atan(1/5)−atan(1/239)
in the driver and atan(1/2)+atan(1/3)
in the checker, using 128 terms and
the next term. One may round π outward
to spacing 2⁻¹⁵⁰. In the driver use
the Taylor polynomial for sine through
degree 48 at the midpoint of each
argument interval. Enlarge by the
half-width and by |x|⁴⁹/49! at that
midpoint x. In the checker, for the
first quadrant use monotonicity of
sine and the first 24 and 25 terms
at the corresponding endpoints. Use
exact values at zero and π/2. Cosines
can use a shift.

Round only outward in enclosures.
One may put trigonometric values,
input powers and squared gains on the
grid of spacing 2⁻¹²⁰ in the driver
and 10⁻³⁰ in the checker. Require
that computed input power intervals
contain one after summation. Use
integer sums of products for W and
squares of those products for Q.
Require both endpoints to give the
same floor at every n. Compare every
field, header, order and prediction.
Retain misses and mark any comparison
affected by an undecided bound,
failed control or disagreement as
unresolved.

The largest explicit spectrum has
400 entries. The computations use
the action on frequencies to predict
each measurement. We still charge
all the products in the direct design.
Aim for seconds to a minute per
program on one CPU.
