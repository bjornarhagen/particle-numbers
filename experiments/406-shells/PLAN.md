# 406 · Can four squares make a prime go dark?

Take a frozen ring of arrows turning at
a steady rate. Scan once around the ring.
At each point compare the arrow with a
known pattern. Add the comparisons before
asking whether a lamp lights up.

We predict a dark lamp on every prime
and a lit lamp on every other positive
count through a preset limit. We will
use the same reference at every count
in range. It comes from four copies of
a row of square frequencies. It uses
no list of prime labels.

The cost matters. A single brightness
reading requires a whole scan, a prepared
reference, accurate cancellation and
enough precision to see a weak light.
This is a mathematical experiment on
small classroom examples.

## What is fixed before seeing a wave?

Measure position x in laps. Write
e(x)=exp(2πix). Let M≥4 be an integer
and N=M². Use one snapshot

    u(x)=e(nx+φ),       1≤n≤N.

The count n and constant phase φ are
unknown. The input has unit length and
winds at a steady rate. A scanner moves
once around it, x=t for 0≤t<1. Nothing
changes on the ring during the scan.
This assumes access to each arrow's
direction. A photograph of its length
alone would be constant.

The reference uses z=r e(t) for fixed
0<r≤1. Set K=⌊(N−1)/2⌋ and prepare

    Θ(z)=Σ_{m=−M}^M z^(m²),
    D(z)=Σ_{k=0}^K z^(2k),
    R(z)=Θ(z)^4 − 16z D(z)² − 24z²,
    C=(2M+1)^4 + 16(K+1)² + 24.                            (1)

All coefficients are real. The arrow
R(z)/C can point in any direction but
has length at most one by the triangle
inequality. Compare with the unknown
arrow by turning back through its angle.
The result of one scan is

    A=∫₀¹ conj(u(t)) R(r e(t))/C dt,
    brightness I=|A|².

The instrument reports just one bit,
dark or lit. In the ideal rule dark
requires I=0. A second rule uses one
positive threshold for each fixed M,r.
This reads the brightness itself. A
single photon detection would be a
different measurement.

## Where four dimensions enter

Each term in the fourth power of Θ
chooses four signed integers. Its
frequency equals the sum of their
squares. Thus the coefficient of zⁿ
counts points (a,b,c,d) on the shell

    a²+b²+c²+d²=n

in the four-dimensional integer grid.
For n≤N the box [−M,M]⁴ includes that
whole shell. Count all orders and all
signs. Each zero coordinate has only
one choice of sign.

By [Jacobi's four-square theorem,
equation (1.1) in Hirschhorn](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf#page=1)
the count for n>0 is

    r₄(n)=8 Σ_{d|n, 4∤d} d.                                 (2)

This identity explains what to expect.
The finite tests will count actual
points and separately expand the reference.

At odd n=2j+1≤N, the j+1 ways to
write j as a sum of two nonnegative
integers all occur in D². Thus the
reference subtracts 16(j+1)=8(n+1)
on odd counts. At n=2 it subtracts
24. All higher even counts keep their
entire shell. Write h_n for the signed
coefficient of R. Equation (2) gives

| n | h_n | Reason |
| --- | ---: | --- |
| 1 | −8 | Eight points, subtract sixteen |
| 2 | 0 | Twenty-four points, subtract twenty-four |
| Odd prime | 0 | Only 1 and n contribute in (2) |
| Odd composite | ≥24 | At least one more term, of size at least three in the sum |
| Even, at least four | ≥24 | Both 1 and 2 contribute |

In particular one is lit even though
its contribution is negative. For the
scan, all frequencies except n average
to zero. The answer is exactly

    A=e(−φ) rⁿ h_n/C.                                       (3)

Thus any constant starting phase gives
the same brightness. This calculation
uses uniform turning. Uneven turning at
the same winding can change the answer.

### Another way to exclude even composites

With 0<r<1 we could instead use the
infinite series

    [Σ_{m∈ℤ} z^(m²)]⁴ − 8/(1−z)² + i z⁴/(1−z²).

Absolute convergence permits averaging
term by term. The second term subtracts
8(n+1) everywhere. The real coefficients
through n=2 are therefore −8 and 0 at
the two positive counts, as above. For
even n≥4 the last term adds an imaginary
part of one to the coefficient, forcing
the lamp to light. No imaginary correction
occurs at odd n. This explains the option
of a second reference direction. We score
only the finite reference (1), which
also allows r=1. The infinite series
does not have a finite preparation budget
in this model.

## What one lamp costs

The first sum in (1) uses 2M+1 signed
terms at M+1 distinct frequencies. Each
positive and negative pair contributes
twice the same arrow. The second sum
uses K+1 terms. We assume the ability
to make both sums, multiply complex
arrows, apply the known scalar gains,
and keep a common phase through the
scan. A direct expansion uses (2M+1)^4
ordered choices for the shell, (K+1)²
ordered pairs for the subtraction and
one further term. These are counts of
terms. Reusing an already prepared sum
can avoid making that many separate
oscillators. The highest frequency still
makes 4N turns.

### How many locations?

Also use the J equally spaced locations
t=j/J for j=0,…,J−1, with the normalized
arithmetic mean replacing the integral.
A term at frequency k survives exactly
when k−n is a multiple of J, by the
finite geometric sum. Since 0≤k≤4N
and 1≤n≤N, J=4N works on the entire
range. All references and sample grids
depend only on the preset parameters.

Remove just two sample locations by
resampling the whole lap uniformly with
J=4N−2. The only possible extra matches
are n=1 with k=4N−1 and n=2 with k=4N.
There is no term at 4N−1. Dropping a
coordinate magnitude from M to M−1
costs 2M−1 in squared length, and the
two subtractions stay below 2N. At 4N
all four coordinates are ±M. These
**sixteen corners** now contribute to
prime 2, with amplitude of magnitude

    16 r^(4N)/C.                                            (4)

This is a genuine loss of an exact zero.
A weak signal may still count as dark
with a positive threshold.

### One precision budget for the whole range

Use J=4N. Every lit lamp has amplitude
at least σ=8r^N/C by (3). Use

    dark if I_read ≤ σ²/4,      lit otherwise.              (5)

Keep C fixed even at r<1. To specify
sufficient precision, choose the least
nonnegative integers p,b such that

    2^(−p) ≤ σ/(160N),      2^(−b) ≤ σ²/16.                (6)

Allow each sample position of the ring
and each position used for the reference
to shift by at most 2^(−p) laps. They
may shift independently. Allow final
absolute brightness error at most 2^(−b).
Use exact preparation, multiplication
and averaging otherwise.

The ring has derivative bounded by 2πN.
The normalized reference has derivative
bounded by 2π·4N since its absolute
coefficient sum is at most one and the
largest frequency is 4N. Each normalized
factor has magnitude at most one. Thus
the error in each product and in their
average is at most

    2π·5N·2^(−p) < σ/4.

On a prime even the reported brightness
is at most σ²/8. On every other count
it is at least σ²/2. This proves (5)
for that error budget. These bits describe
absolute tolerances in the stated units.
They need not be the fewest bits possible.
Changing r from one to a half raises the
two sufficient budgets by exactly N and
2N bits respectively. Even with r=1
the normalization grows like N², so
the guarantee must allow brightness of
order N⁻⁴ at one.

## Which ingredients can we remove?

Keep the same subtractions, normalization
and full sampling grid. Change only the
first sum in (1).

* Omit m=0. Only points with four
  nonzero coordinates remain. At n=7
  modulo eight no point had a zero
  coordinate since three squares from
  the residues 0,1,4 cannot sum to 7
  modulo eight. Those shells survive
  intact. At n=8 every point has some
  zero coordinate. A representation
  by four positive squares would need
  four ones with increments of three,
  which cannot reach eight. This even
  composite will go dark.
* Omit the negative m. Each nonzero
  coordinate now has only one sign. This
  loses even points differing just by
  reflection.
* Stop at |m|≤M−1. Only the last shell
  among the tested counts changes. Its
  eight axis points disappear. Since
  M² is composite, (2) leaves at least
  sixteen after this loss. The answers
  for the ideal lamp all survive.
* Stop at |m|≤⌊M/2⌋. More shells can
  now change. Test both kinds of error.

## Finite challenges before scoring

Use M=4,7,8,10 in order. Test every n
from 1 to M². Then at each M take r
in order 1, 7/8, 1/2. Use no inputs
or random choices. The prime labels for
scoring these classroom examples are
separate from making (1). Use standard
Python integers and reduced fractions,
with integers for denominator one.

### Count the points

In `lamps.csv` give 229 rows by M then n.
Record M,n, the prime label (1 for prime,
0 otherwise), full shell count, positive
amount subtracted (zero if absent), h_n,
then the four signed residuals after
the removals above in order, then the
extra coefficient picked up at J=4N−2
when r=1. All coefficients here precede
division by C.

Require the full lamp to be dark just
on primes. Check the signed bounds above,
including one and two separately. Require
the same answers with cutoff M−1, all
shells at n≡7 modulo eight unchanged
when dropping zero, and darkness at eight
in that last test. Require the extra
coefficient to be 16 at two and zero
elsewhere.

Predict the following.

* At every tested M that includes 19,
  predict 160 points there, 64 without
  zero and 16 without negative signs.
  At every M that includes 49 predict
  456 points there, 256 without zero
  and 44 without negative signs.
* At each M predict the primes staying
  dark after removing zero are precisely
  those equal to 7 modulo eight.
* With negative signs removed predict no
  dark counts anywhere in each range.
* With cutoff ⌊M/2⌋ predict at least one
  lit prime and at least one dark composite
  at each M. Use n>1 for this composite
  test.

These comparisons concern exact darkness
with no errors. Since rⁿ is positive,
the first four removals use the same
zero test at every r.

### See the weakest lamp

In `budgets.csv` give twelve rows by M
then r. Record M,r,J=4N,C,σ, threshold
σ²/4, p,b, the smallest exact brightness
among positive brightnesses, the first
n giving that minimum and how many n
give it, then prime 2's brightness at
J=4N−2 and its lit flag by (5). Use
the original reference (1) with no
position or brightness errors to form
these values.

Require the exact J=4N means to agree
with (3) everywhere, and the shorter
grid to give (4) at two and no other
change. Require the smallest positive
brightness at least σ². Check both bits
in (6) for sufficiency and minimality
in those inequalities. Require the stated
bit increases at r=1/2 over r=1.
Check every count with the full error
allowance by comparing the extremes to
(5), using 8 for 2π if needed. Require
dark reports to stay strictly below the
threshold even after errors, and lit
reports strictly above.

Predict the following.

* On the shorter grid at each M the
  error-free report with (5) changes at
  two for r=1 and stays dark there for
  both smaller r.
* The dimmest lit count on the full
  grid is uniquely one at r=1. At r=1/2
  predict the last count N is among
  the dimmest for each M.
* At M=10,r=7/8 predict the first
  dimmest lit count exceeds 80.
* At M=10,r=1 predict fewer than 30
  position bits and fewer than 35
  brightness bits in (6).

### Independent calculations

The driver visits all signed ordered
points of [−M,M]⁴, counting by squared
length and applying each removal as a
condition on the point. Count ordered
pairs in D² separately. For each n sum
all terms with frequency congruent to
n modulo J or J−2, including their own
r powers. Use the fixed list of primes
through 100 as scoring labels only.
Find the two budgets by halving the
error units until each test passes.

The checker expands one polynomial per
mode choice, including both signs with
their multiplicity when present. Square
twice by integer polynomial multiplication.
Use the count of pairs summing to a
given index for D². Form the weighted
reference, then reduce modulo z^J−1
or z^(J−2)−1 to give the sampled
coefficients at all counts together.
Here z stands for the unit phase after
applying r. Obtain the labels independently
by marking the ordinary multiplication
table of numbers 2 through 100 and
excluding one. Rebuild p,b by integer
bit lengths and test adjacent powers.

Compare all headers, row orders and
fields. Keep every forecast miss,
including ties on strict tests. Mark a
failed control or disagreement unresolved
for affected claims. The analytic proof
needs independent review. At the largest
size there are 21⁴=194,481 points and
at most 401 frequency coefficients.
Aim for seconds on one CPU.
