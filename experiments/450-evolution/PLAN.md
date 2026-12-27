# 450 · Can a pulse make the four-square pattern?

[406](../406-shells/) supplied a row of
square frequencies and a second pattern to
subtract. Try preparing just **one spatial
pulse** instead. We predict that its return
to the launch site supplies the squares
naturally in one evolution law. We also
predict failure in two close alternatives,
including the actual unit-radius clock.

## One pulse, two comparisons

Use [27's linear model](../27-revivals/).
Write e(x)=exp(2πix), x in laps and t
in scaled cycles. Start with

    ψ(x,0)=Σ e(kx),     k=−10,…,10.

On the 21 equally spaced sites starting
at zero this is 21 at zero and zero at
all other sites, by a geometric sum.
Between them there are side lobes. We
use exactly this band and the branch
rotating clockwise. A position profile
alone would not set the initial velocity
of a second-order equation.

At the origin the return signal is

    p(t)=ψ(0,t)=Σ e(−νₖt).

The quadratic limit has νₖ=k². For
finite radius R use the actual frequencies
of the linear model, after removing the
common rotation as in 27,

    νₖ=2R(√(R²+k²)−R).

At R=1 this gives the [345 clock](../345-unitclock/).
Neither model includes nonlinear evolution
of the wave or a moving core.

Measure the complex field and its time
derivative. Form

    s=p⁴,       b=i s′/(2π)=4p³ Σ νₖ e(−νₖt).

This is a chosen nonlinear observation.
Taking only the brightness loses the phase
we use here.

Take one hidden steady ring u(x)=e(nx+φ)
with 1≤n≤100. Use J=400 ticks, t=j/J
for j=0,…,J−1. Scan the frozen ring
once in the positive direction while the
separate pulse evolves. Form the complex
averages

    A=mean u(t)s(t),         B=mean u(t)b(t).              (1)

Keep the plus sign in the ring phase.
Call the count prime precisely if

    |A|≥4     and     | |A|²−8|A+B| | ≤ 4|A|.              (2)

Use the same rule at every radius and
for every count. The common phase e(φ)
cancels in both tests, so score at φ=0.
The gate at four rejects an absent signal.

## Why this could work

Each term in s comes from four signed
modes, including zeros. In the quadratic
limit their total frequency d runs from
0 to 400. In (1) each contributes zero
unless d=n modulo J. For this range that
requires d=n exactly. In b, the derivative
weights the same term by d. Thus

    A=e(φ) r₄(n),     B=n A,

where r₄ counts all ordered signed ways
to write n as a sum of four squares. No
point of such a shell through 100 needs
an omitted mode. The two readings already
give the count by division. Even a
successful answer here need not be an
efficient way to read the prime label.

[Jacobi's formula as used in 406](../406-shells/PLAN.md#where-four-dimensions-enter)
gives r₄(n)=8 times the sum of the divisors
of n that are not multiples of four.
So |A|≥8. Dividing (2) through by |A|
compares |r₄(n)−8(n+1)| to four. The
difference is a multiple of eight, so
we need equality. At one the difference
is eight. At every higher odd count,
equality holds precisely for primes.

**We can even drop the separate rule for
even counts in this range.** For n=2ᵃm
with m odd and a≥1 we need

    3σ(m)=2ᵃm+1,                                      (3)

with σ the sum of all positive divisors.

* If a=1 only m=1 works. At higher m
  the left side is at least 3(m+1).
* If a=2 then σ(m) must be odd. All
  divisors of m are odd and they pair
  off except at a square. But 4m+1
  cannot be a multiple of three when
  m is a square.
* For a≥3 we have m≤12. Divide σ(m)
  by m and pair each divisor with
  its complement. The sum of reciprocals
  is bounded by 1+1/3+1/5+1/7+1/9+1/11,
  less than 8/3.

Thus (2) should work on the entire menu.
We make no claim here about (3) beyond
the menu. Also the first correlation
alone can mislead. Counts 15 and 23
both give |A|=192.

## Let the hidden ring evolve too

Instead of scanning, hold both probes
at their origins. Replace u(t) in (1)
by the conjugate of the hidden moving
arrow, e(νₙt−φ). Keep the same radius
in both waves. The opposite sign of the
unknown phase again has no effect.

In the quadratic model and for 1≤n≤10
the matching shell is now n². By the
same calculation, B=n²A. One and all
the other squares on this menu must
fail (2). This is a control with an
exact failure mechanism. Also test
the moving arrow at R=1 through 100,
where the resonance calculation no
longer applies.

## Does a large finite radius suffice?

Write L=21⁴ and Δ=10⁴/R². A mode k
loses at most k⁴/(4R²) in frequency
by the identity k²=νₖ+νₖ²/(4R²).
Each sum of four loses at most Δ.
For (1) on the frozen ring, comparing
each term with its quadratic counterpart
and using t<1 gives

    |A−A∞|≤a=7LΔ,      |B−B∞|≤b=(1+400·7)LΔ.

These are absolute errors, before
any cancellation. If a<4 then |A|>4
and

    | |A|−8|A+B|/|A| − (r₄(n)−8(n+1)) |
        ≤ a + 8(b+100a)/(8−a).                         (4)

Indeed |B−nA|≤b+100a. At R=2²¹
the right side of (4) is below two.
For all R at least this large the
quadratic answer survives. A smaller
R could also work. In original time
one full cycle costs 4πR², so this
sufficient bound is expensive.

## Tests and predictions

Use these cases in order. In the
files write R=0 for the quadratic
limit and moving=1 for two fixed
probes with both waves evolving.

* moving=0, R=0,1,64,256,1024,2048,
  4096,8192,16384,65536,131072,2097152.
  Test n=1,…,100 at each setting.
* moving=1, R=0, n=1,…,10, then
  R=1, n=1,…,100.

Save one row per input to `tests.csv`
in this order, with header

    moving,R,n,realA,imagA,realB,imagB,prime,call

Save the four components in units
of 2⁻¹⁶ rounded to nearest, ties
toward +∞. These are display numbers.
Use full precision for (2). Write one
for prime and zero otherwise in both
the truth and the reported answer.
Use −1 for an unresolved call.

Save one row per setting to `controls.csv`
in the same order with header

    moving,R,inputs,missed_primes,wrong_primes,open

Count wrong answers separately by
whether we missed or wrongly reported
a prime. Exclude unresolved calls
from both error counts.

Before calculating, predict

1. All 100 frozen calls right in the
   quadratic model and the 15,23 tie
   in |A|. For all these counts check
   the full A and B against the divisor
   formula. Also check the square-shell
   formulas on all ten moving inputs
   in the quadratic model. Predict all
   ten moving inputs called nonprime.
2. At R=1 predict both probes miss
   at least half of the primes in
   their respective 100-count menus,
   including 97 in each case.
3. For the frozen ring predict at
   least one error at each tested
   positive radius below 8192, and
   none at any tested radius starting
   at 8192. At 4096 specifically
   predict a missed two.
4. For the frozen count two predict
   |B−2A| at R=65536 is between
   3.99 and 4.01 times its value at
   R=131072. Doubling R approximately
   quarters each frequency shift.
   Cancellation could break the ratio.
5. Predict every call is resolved with
   the rounding guards below. Keep
   all misses. No search or adjustment
   of (2) or the radii after scoring.

## Two routes

Use standard Python integers, scaling
complex components by W=2⁴⁴⁸. Floor
each component on multiplication
and division, with error below 2/W
in complex length. Use νₖ rounded
down within 1/W by integer square
root in the driver and the quadratic
identity above in the checker. Compute
π within 1/W by Machin's formula in
the driver and 4(atan(1/2)+atan(1/3))
in the checker. Verify the rational
alternating bounds.

**Driver.** Build p and its weighted
sum at each tick by successive rotations,
then s and b by multiplication. Make
one scan for each input. For elementary
rotations reduce turns modulo one and
use the exponential Taylor polynomial
through degree 224, verifying
7²²⁵/225!<1/W. Truncating each term
in the recurrence costs less than
2 exp(7)/W per starting error over
all later terms. Even 225 such errors
plus the argument and tail cost less
than 2⁻⁴²⁰. Including the frequency
rounding leaves each rotation within
2⁻⁴¹⁸. Four hundred steps from one
then cost below 2⁻⁴⁰⁰ by telescoping
and bounding each intermediate length
by two. In each expanded product
at most five rotations occur. Even
using length two on all factors, 400
as a frequency weight, and 21⁴ terms,
including the fixed point floors leaves
both averages within 2⁻³⁰⁰.

**Checker.** Group the four mode
magnitudes in increasing order and
count their permutations and signs.
For each tuple of total frequency d
use weight one for A and d for B.
With h=n or h=νₙ according to the
input, evaluate the mean of a geometric
progression. Write z=e((h−d)/400).
For z≠1 the mean is

    Q=(1−z⁴⁰⁰)/(400(1−z)).

Compute z and z⁴⁰⁰ independently
by multiplying precomputed phases.
For each elementary phase with
angle x of magnitude below seven,
start at 1+ix/2¹⁹² and square 192
times. The initial error from the
exact small rotation is at most
25·2⁻³⁸⁴ plus 8/W including the
floors and π error. A squaring
with error E costs at most
(2+E)E+2/W. As long as E≤1/256,
192 successive steps amplify by
less than 2¹⁹³ in total, including
the bound on the geometric sum of
rounding errors. Hence the condition
holds by induction and each phase
has error below 2⁻¹⁸⁴. Even after
five factors and frequency roundings,
each of z and z⁴⁰⁰ costs below 2⁻¹⁷⁰.

If the computed |1−z|≤2⁻⁸⁰, replace
the mean by one. Since |1−zʲ|≤j|1−z|,
the error is below 2⁻⁷⁰. Otherwise
use integer division with the exact
computed numerator and denominator.
Since the true |Q|≤1, the errors
in these two terms give a quotient
error below
(1+1/400)2⁻¹⁷⁰·2⁸⁰+2/W, even
smaller. Summing L contributions
with weights up to 400 leaves each
average within 2⁻⁴², including
coefficient errors and final floors.

Both routes widen component bounds
to 2⁻⁴⁰ and use integer square roots
with outward errors for lengths and
tests. Independently verify the truth
by a sieve and small menu comparisons.
Check the inequality at 2²¹ by rational
arithmetic. If a rounding cell cannot
be certified, or the routes disagree,
flag the calculation for review and
retain the failure. By default check
all tables and predictions. Use
`--details` for extra reporting.
