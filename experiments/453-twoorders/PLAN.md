# 453 · Can the same pulse replace the derivative?

[450](../450-evolution/) needed a
time derivative. Try the fourth and
eighth powers of one complex return
signal. We predict an exact rule for
any preset range in the quadratic
model. We also predict a sharp limit
on the precision of both averages.

## Use one record twice

Write e(t)=exp(2πit). Set M≥2 an
integer, N=M² and C=2M+1. Keep
[450's launch](../450-evolution/PLAN.md#one-pulse-two-comparisons)
with modes −M,…,M, using only the
quadratic limit. Take one record
of the pulse at its launch site

    p(t)=Σ e(−k²t)/C,      k=−M,…,M.

At the same ticks t=j/J, j=0,…,J−1,
scan a **separate frozen ring**
u(t)=e(nt+φ) with 1≤n≤N, φ unknown.
First take J=8N. Use the two averages

    A=mean u(t)p(t)⁴,      B=−mean u(t)p(t+1/2)⁸.

The half-cycle delay just reorders
the saved ticks. We choose it to
encode parity. The two powers and
the subtraction sign are chosen too.
Each average has length at most one.
Form both before taking any lengths.

For exact reports write

    X=C⁴A/8=e(φ)x,      Y=C⁸B/16=e(φ)y.

Both x and y are real, x positive.
To see this, expand either power.
Only frequencies matching n modulo
J survive. They run from zero to
at most J, so only n matches. All
coordinates of a shell at n fit in
the band. Hence

    x=r₄(n)/8,          y=(−1)ⁿ⁺¹ r₈(n)/16.

Here rⱼ counts ordered signed ways
to sum j squares to n. Use the
[four-square identity in 406](../406-shells/PLAN.md#where-four-dimensions-enter)
and [Jacobi's eight-square formula, Lu p. 33](https://math.mit.edu/research/undergraduate/urop-plus/documents/2024/Lu.pdf#page=33),

    r₈(n)/16 = Σ (−1)ⁿ⁺ᵈ d³   over positive d dividing n.

## Why a cube recognizes primes

At odd n, x sums the divisors and y
sums their cubes. Subtract one from
each. Cubing the remaining sum agrees
with summing the remaining cubes
precisely when at most one term remains.
Exclude n=1 separately. At every odd
composite the gap

    1+(x−1)³−y

is at least 3·3·9·(3+9)=972 by taking
the count itself and one other divisor
above one. All other cross terms are
positive.

For n=2ᵃm with a≥1 and m odd,

    x=3σ(m),      y=−(8+8²+…+8ᵃ−1)σ₃(m),

where σ and σ₃ sum the divisors and
their cubes. This gives x=3 just at
powers of two. At two we get y=−7.
At four we get −71, then more negative
values. The only x=4 is at three. At
x≥5, odd n must be at least five and
y≥126. In the even case m≥3 since
x>3, so |y|≥196.

## What precision suffices?

Allow arbitrary additive complex errors
on A and B, each of length at most ε.
All other processing is exact. Convert
the measured reports to X′ and Y′
using the same gains. Our prediction is

    ε < 512/C⁸                                          (1)

is necessary and sufficient to be
certain of every prime answer from
these two reports alone.

Round |X′| to the nearest integer x.
At (1) this cannot be wrong. The
rescaled error is below 64/C⁴≤64/625.
The error on Y′ is below 32. Report
prime in just these cases.

* x=3 and |Y′|<39.
* x=4.
* x≥5, Re(conj(X′)Y′)>0 and
  the distance from |Y′| to
  1+(x−1)³ is less than 32.

In the third case the relative errors
are below 1/8 and 1/3. Expanding the
product bounds the relative change by
1/8+1/3+1/24<1, so its real part
keeps the sign of y for every phase.
The cubic gap and the small cases
above give sufficiency.

At equality use two and four with
the same phase. Their X agree and
their Y differ by 64 in length. The
midpoint report is legal for both,
proving necessity. This argument
concerns the two averages. Keeping
the original arrows gives other
options.

## Remove two ticks

Take J=8N−2. Only the eight-coordinate
corners can now change any answer.
They give 256 contributions at 8N,
matching n=2. Every other term loses
at least 2M−1≥3 in frequency. Thus
only y at two changes, from −7 to −23.
The noiseless calls above all survive.
Moving the threshold 39 to 47 makes
the sharp bound **384/C⁸** by the
same argument. Indeed |Y′−Y|<24 now
suffices, with the same collision at
equality. Keep the width 32 in the
cube comparison. Leaving 39 unchanged
would already fail at 256/C⁸.

Write b for the least integer ≥0
such that an error bound 2⁻ᵇ on each
normalized complex report guarantees
the correct answer. This measures
absolute precision. It does not count
the bits used to store a complex pair
or to form a power accurately.

## Frozen comparisons

Use M=2,3,5,10,16,32. For each take
J=8N then 8N−2. Save one row per n
from one through N, in this order,
to `tests.csv` with fields

    M,J,n,x,y,prime,rule,no_sign

Use one for yes, zero for no. Use the
matching threshold above for rule.
Check all the following predictions.

* Every rule call passes. So does
  the unchanged threshold 39 at zero
  error. Check the small cases,
  relative-error bounds, cubic gaps,
  sharp collisions and b on each
  menu. Predict b=27 for both scans
  at M=10.
* In no_sign drop the product sign
  comparison completely. This would
  allow using just the two lengths
  without the half-cycle shift.
  Predict **no errors on these finite
  menus** at zero error. Keep any
  false positives.
* As another control throw out X.
  Find the smallest difference g
  of |y| between any prime and any
  nonprime. Alone the second normalized
  report permits errors strictly below
  8g/C⁸ if g>0. Different phases
  can align any two reports, so larger
  errors or equality give a collision.
  A nearest-label lookup achieves the
  bound but needs a stored table. For
  g=0 record −1 for its bit cost.
  Predict g=6 for the full scan and
  g=22 for the shorter one throughout.
  In particular two fewer ticks could
  **help** this weaker instrument.

Save `controls.csv` with fields

    M,J,t,b,g,p,q,solo_bits,no_sign_errors

Give t=512 or 384 from the sharp bound
and the first minimizing prime p and
nonprime q in lexicographic order.
Record all misses. In both programs
check the entire menu by default,
with extra reporting under `--details`
in the checker.

The driver will combine modes by
successive exact circular convolutions
of the two tick sequences in frequency
coordinates. Its prime labels come
from a sieve. Check nearest pairs by
sorting. Independently calculate
the signed reports by the two divisor
identities and the corner correction.
The checker uses the small truth
menu directly and scans every opposite
pair. Use integers or rational bounds.
No inputs from saved studies.
