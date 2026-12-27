# 441 · What changes when a step can make a full turn?

At the largest speed in [438](../438-bandwidth/),
a tiny forward step can look almost
like a whole turn. Even an extremely
small positive measurement error
can make a prime and a nonprime
indistinguishable. Here we ask what
happens with **exact** averages.

We predict a small saving for the
prime question. Its exact size
depends on how far the last prime
is from the end of the count range.

## Instrument and claim

Keep the unit wave of [432](../432-harmonics/PLAN.md#the-instrument)
at the endpoint c=3/4. Take an
integer M≥4, N=M², J=4N and
n=1,…,N. The starting direction
is unknown. The continuous forward
speed n+f′ has f real and C¹ of
period one, n+f′>0 and |f′|≤3J/4.

Use **laps** for the step angles
x_j on J equal cells. Write
E(x)=exp(2πi x). We have

    0<x_j≤1−(N−n)/J,        Σ x_j=n.                         (1)

Any list strictly inside the bounds
and of the correct sum can be used,
by [428's interpolation](../428-neighbors/PLAN.md#which-step-lists-are-possible).
Only the upper estimates below need
to consider steps attaining the limit.

Give the decoder just the first d
harmonics R_l=J⁻¹ Σ E(l x_j) for
1≤l≤d, all exact. Require certainty
on every permitted wave. Take p as
the largest prime below N and put
G=N−p. We predict the exact least
d is

    J/2                  to recover n,
    ⌈(J−G)/2⌉            for its prime label.                   (2)

As usual one is a nonprime. For
M=10 we have N=100, p=97, G=3,
so the two costs are 200 and 199.
At M=5 the last prime is 23 below
25 and the costs are 50 and 49.
The latter saving needs special
care even in the proof.

By [Bertrand's postulate, Galvin
Theorem 1.1](https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/bertrand.pdf#page=1)
or [Erdős, §5](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=4)
at ⌊N/2⌋ there is a prime above
N/2 and at most N. Both N and
N−1=(M−1)(M+1) are composite,
so

    2≤G<N/2=J/8.

The label saving in (2) is ⌊G/2⌋
reports. By [438's prime interval](../438-bandwidth/PLAN.md#place-the-two-counts-on-the-allowed-arc),
G≤N^(3/4) for all sufficiently
large N, so it is a vanishing
fraction of the count cost.

### Why the last prime?

Only count N can use angles
arbitrarily near a full lap.
Let G tiny steps of p become G
nearly full steps of N. Their
directions hardly change, but the
total jumps by almost G turns.
The J−G remaining steps can match
one sum and the real and imaginary
parts of d means when 2d+1≤J−G.
This gives the proposed lower bound.

Could a different pair be cheaper
to confuse? Any two counts with
opposite labels include at least
one count ≤p. A large difference
between them uses up many steps.
If both counts are below N and
close together, both lack a whole
interval of step angles near a
full turn. We use that empty interval
to rule out the other pairs.

## An exact collision across the end of the lap

Use g=1 for the count question or
g=G for the prime question. Put

    A=N−g,    K=J−g,    d=⌈K/2⌉−1,    m=2d+1≤K.

Our two counts will be A and N.
Give A exactly g steps of ε laps
and give N exactly g steps of 1−ε.
We choose ε>0 below. Start the K
remaining steps of both lists at

    t_i=A/K + [i−(K−1)/2]/(4K) − g ε/K,      0≤i<K.

This makes the sum correct for A.
Change just the first m interior
steps on the N list to t_i+u_i.
Their corrections must sum to 2gε.

Use rows l=−d,…,d. The equations
for matching the sums and the
reported harmonics are

    F_l(u)=b_l,
    F_l(u)= Σ_{i<m} ∫₀^{u_i} E(l(t_i+s)) ds,
    b_l=g ∫_{−ε}^ε E(ls) ds.                                  (3)

At l=0 this is the sum constraint.
For the other rows multiply by
2πi l and use E(l(1−ε))=E(−lε).
Negative rows are conjugates,
making m real equations.

### A displacement small enough to work

All vector norms in this construction
are maximum absolute value. Let
V be the derivative of F at zero,

    V_{li}=E(t_i)^l,       ‖V⁻¹‖∞ ≤ C=(2K)^(2d)/(d!)².         (4)

Indeed multiply column i by E(t_i)^d
to obtain ordinary powers from 0
through 2d. The inverse rows are the
coefficients of the Lagrange polynomials.
Each numerator has absolute coefficient
sum at most 2^(2d). Each denominator
has magnitude at least

    ∏_{j≠i, j<m}|i−j|/K = i!(2d−i)!/K^(2d) ≥ (d!)²/K^(2d).

This uses the chord length
2 sin(π|i−j|/(4K))≥|i−j|/K.
The column multipliers have unit
magnitude, proving (4). The inverse
takes conjugate-symmetric data to
real vectors by uniqueness.

Set

    r=1/[16 m(d+1) K C],       0<ε≤r/(4g C).

On the real cube ‖u‖∞≤r, the
derivative of F−Vu has norm at most
2π d m r, by differentiating (3)
and summing absolute differences
in each row. Thus the map

    u ↦ V⁻¹[b−(F(u)−Vu)]

has Lipschitz constant at most
2π d m r C<1/2. Its value at zero
has norm at most 2gε C≤r/2.
It contracts the cube into itself.
The fixed point realizes (3).

The interior steps before either
adjustment exceed 1/(8K), since
A>J/8. They are below 2/7+1/8
since K>7J/8 and A≤J/4. The
total adjustment per step is at
most r+gε/K<1/(8K) since C≥1.
Thus all interior steps stay
positive and below 1−g/J>7/8.
The g steps at the seam are strictly
inside their respective allowed
intervals too. Both waves exist
by (1). Hence d reports can miss
the count at g=1, or the prime
label at g=G. Fewer reports cannot
help.

## Why enough reports force the label

The count upper bound J/2 already
follows from [438](../438-bandwidth/PLAN.md#precision-work-and-endpoints).
We give an argument for the sharper
label bound. Set

    d=⌈(J−G)/2⌉,      m=d+1>7J/16,      r=J−2m+1<G.

In this section g,m,r have new
meanings. Suppose two lists with
counts A<B and opposite prime
labels have identical first d
means. Put

    Δ=B−A,    g=N−B,     Δ+g=N−A≥G.                           (5)

### A signed difference of step counts

For 0≤x<1 let Y(x) be

    number of A steps ≤x − number of B steps ≤x − Δ.

Extend it periodically, allowing
jumps at the seam. Its mean is
zero. Each step z contributes 1−z
to the corresponding integrated
count, even at z=1. Integration
against E(lx) for 1≤|l|≤d likewise
gives zero, using the matched sums.
Y takes integer values, is −Δ just
to the right of zero and must also
be positive somewhere. Its total
variation around the circle is at
most 2J. At each location the
jump equals the difference of the
multiplicities, using z=1 for the
jump across the seam.

Ignore intervals where Y vanishes
and count its sign changes cyclically.
There are at least 2m. Otherwise
there are 2h with h≤d. Place a
point z_i at each change, in the
zero interval if present. The
product

    ∏_{i=1}^{2h} sin(π(x−z_i))

has period one and frequencies
between −h and h. Up to an overall
sign its sign agrees with Y wherever
Y is nonzero, except possibly at
endpoints. Its integral against Y
cannot vanish. This contradicts
the zero moments.

Let P be the maximum positive
value. Taking just one extreme
point per successive sign region
already costs variation at least

    4m + 2(Δ−1) + 2(P−1) ≤ 2J.

Indeed each magnitude is at least
one, one negative magnitude is
at least Δ and one positive is P.
The cyclic sum of successive absolute
differences counts each magnitude
twice. Thus

    1≤P≤r+1−Δ≤g.                                             (6)

This excludes g=0. In particular
the last prime and N cannot agree.

### An interval with no steps

If g≥1 both lists have no angles
in (1−g/J,1], so Y=−Δ throughout
this interval. Use the nonnegative
Fejér kernel of integral one,

    K_m(x)=|Σ_{j=0}^{m−1} E(jx)|²/m
          =sin²(πmx)/(m sin²(πx)).

Center it on that interval, with
the removable value m at the center.
Let γ be the fraction of its integral
in the interval. Its frequencies
are of magnitude at most d. By
(6) and zero integral against Y,

    0≤−Δ γ + g (1−γ),       γ≤g/(g+Δ).                       (7)

Here are explicit lower bounds
contradicting (7) except for
g=Δ=1. Write a=g/(2J), u=ma.

* For g=1 or 2, take v=7g/32<u.
  On the central interval |x|≤v/m
  use |sin(πx)|≤π|x|. Since v≤7/16
  and sin y/y≥1−y²/6≥0 on |y|≤πv,
  the fraction is at least

      γ≥2v−2π²v³/9.

  This follows by integrating
  1−π²s²/3 from −v to v in
  s=mx. It exceeds 1/3 at g=1,
  enough if Δ≥2, and 2/3 at g=2,
  enough for every Δ≥1.
* For g≥3, write the tail as

      1−γ= (1/m) ∫_a^{1/2} [1−cos(2πmx)] csc²(πx) dx.

  Integrate the oscillating part
  by parts. The endpoint at 1/2
  vanishes since m is integral.
  The other endpoint costs at most
  csc²(πa)/(2πm²). The integral
  involving the derivative costs
  at most as much by monotonicity.
  Thus

      1−γ ≤ cot(πa)/(πm)+csc²(πa)/(πm²)
           ≤ 1/(π²u)+1/(π³u²)+1/(πm²)
           < .464/g + .78/g² < 1/(g+1).

  Use cot x≤1/x on (0,π/2),
  u>7g/32 and m>7g/4 since g≤J/4.
  For the final comparison multiply
  through by g+1 and use the worst
  case g=3. This too contradicts
  (7).

## The last case, a gap of two

Suppose g=Δ=1. Then G=2 by (5),
and d=J/2−1. Put q=J/2. The two
counts would have to be N−2 and
N−1. All their steps lie strictly
above zero and at or below 1−1/J.

For either list form

    P(z)=∏_j (1−E(x_j)z).

The polynomial is monic with
constant term one, since J is
even and Σ x_j is integral.
Coefficient J−i is the conjugate
of coefficient i by complementary
subsets. Logarithmic differentiation
as in [432](../432-harmonics/PLAN.md#when-even-the-original-sampled-arrows-can-coincide)
determines the first d coefficients
from the measured powers. Therefore
the two polynomials can differ
only in their **real middle term**
at degree q. They do differ, since
the same multiset of directions in
(0,1] would give equal counts.

Each function E(qx)P(E(−x)) is
real on the circle. Its zeros with
multiplicity are precisely the
original step angles, since E(−x)
has nonvanishing derivative. These
functions differ by a real nonzero
constant. By shifting and rescaling
one of them, form a real trigonometric
polynomial H of degree q whose
levels −1 and 1 give the two lists.
Each level has exactly 2q roots
counted with multiplicity.

### Every transition between the levels is short

All trigonometric polynomials below
are analytic. A nonzero one of
degree q has at most 2q roots around
one lap, counted with multiplicity,
by multiplication by E(qx). Apply
this to H′. At either level the
roots of multiplicity j contribute
j−1 roots of H′ at the same places.
Each open interval between distinct
consecutive roots at that level
gives at least one more by Rolle,
including the interval around the
seam. With only one distinct root
use its copies one lap apart.
These contributions already use
the full count 2q. Thus in each
open interval there is exactly one
critical point and it is simple.

Every critical point lies off at
least one of the two levels, so
**all** critical points are simple.
They give 2q monotone arcs between
alternating extrema. Each closed
arc has exactly one point of each
level. Indeed each has at most one,
and a shared endpoint counts twice,
agreeing with the multiplicity two
at a tangency. This accounts for
all 2q roots. In particular the
minima are at most −1 and the
maxima at least 1.

At a point x where |H(x)|<1 we claim

    |H′(x)| ≥ 2πq √(1−H(x)²).                                (8)

Take a sinusoid of frequency q
and amplitude t strictly between
|H(x)| and 1. Match its value
and derivative **sign** to H at x.
The difference H minus the sinusoid
has strictly alternating signs
at the extrema of H. If H′(x)
were smaller in magnitude than
the sinusoid's derivative, the zero
of the difference at x would cross
in the wrong direction. Two more
zeros on that arc and one on every
other arc exceed the degree bound.
Send t up to 1 to obtain (8).

Integrate (8) using arcsin H on
each arc between the two levels,
taking limits at the ends. Their
separation along that arc is at
most π/(2πq)=1/J lap.

### The missing piece at the end of the circle

As the level runs from −1 to 1,
follow one root continuously on
each monotone arc. The product
of their directions stays one.
Indeed changing the level alters
only the middle coefficient of
the monic polynomial in E(−x),
leaving its constant term one.
There are 2q roots at every level,
counting the shared endpoints.

If no root crosses the seam,
the sum of their angles in (0,1)
is a continuous integer, hence
constant. Yet the counts differ.
An arc crossing the seam would
have to cover more than 1/J lap,
since each endpoint is positive
and at most 1−1/J. This contradicts
the length bound and rules out
the last case. Together with the
collisions this proves (2).

## Costs even with exact readings

Keep [432's accounting](../432-harmonics/PLAN.md#counting-the-measurements).
Use J sites, J conjugations, dJ
complex products, d(J−1) additions,
d scalings and d complex readings.
At 400 sites this means 79,600
products for the label or 80,000
for the count. If the individual
step directions were available,
one could just read their angles
in (0,1] and sum. That uses J
products and J individual readings.

Here is one finite decision rule
even for the smaller set of means.
Grant exact real constants and
exact arithmetic and comparisons.
Test feasibility separately for
each candidate n. Look for J unit
directions z_j satisfying (1)
and the measured power sums.
Use real and imaginary coordinates.

* Order angles first as fractions
  of a lap in [0,1). Use the sign
  of the imaginary part and the
  real axis endpoints to split at
  1/2. Within each half the real
  coordinate orders the angles,
  decreasing then increasing. When
  n<N require each z_j to have
  angle positive and no larger
  than that of E(1−(N−n)/J). At
  n=N allow the whole circle.
* Require successive products
  w₀=1, w_{j+1}=w_j z_j and w_J=1.
  Count a wrap whenever the next
  angle in [0,1) is at most the
  preceding one. Equality counts
  the full step of one lap. Using
  binary variables require the
  number of wraps to be n. Indeed
  each lifted step is the difference
  of the two angles plus this wrap
  indicator.

These are sign conditions on O(J)
polynomials of degree O(J) with
O(J) real variables in one existential
block. Treat the known reports
and angle bounds as coefficients.
[Real quantifier elimination,
Basu Theorem 2.27](https://arxiv.org/pdf/1409.1534#page=16)
gives a coarse J^O(J) cost in
arithmetic and sign tests, including
all N candidates. This is only
a finite upper bound. The feasibility
test may admit extra lists at
saturated steps. The proof of
separation covers those too, and
the true count always passes.

Use the common label of all feasible
counts, paying separately for
arithmetic or a stored list of
labels. There is **no** positive
common tolerance on any finite
set of reports here. At c=3/4
[432](../432-harmonics/PLAN.md#when-even-the-original-sampled-arrows-can-coincide)
gives arbitrarily close readings
at 2 and N.

## Other labels

In fact all we used about the
prime label was how far from N
we could find its **last** opposite
label. For any nonconstant labeling
let G be the smallest positive gap
where N−G has a different label
from N. When 2≤G<J/8 the same
proof gives ⌈(J−G)/2⌉. At G=1
the count proof with g=1 gives
that formula directly. Thus asking
only for parity, or only whether
the count is a square, saves no
reports since N and N−1 differ
on each question.

## Finite controls before scoring

Use two standalone standard Python
programs, one CPU, exact integers
and fractions. No pilots or inputs
from other experiments.

### How much does the label save?

In `costs.csv` use one row each for
M=4,…,80 in that order. Use integer
fields

    M N J p G count label saving products pairs jump small tail last

Here count and label are the two
orders from (2), saving their
difference and products=J·saving
the number of complex products
saved. Test both costs by checking
that 2d+1 exceeds J−g for the first
time at the claimed d, with g=1,G
respectively. Check the inequalities
on G and the definitions of m,r in
the upper proof, including r<G
and m>7J/16.

Count all opposite-label pairs
A<B in the range. Require (5)
and the following partition of
their total, pairs.

* jump counts Δ>r, excluded by
  P≥1 and P≤r+1−Δ in (6).
* The remainder Δ≤r requires g≥1.
  Put g=1 or 2 into small, except
  g=Δ=1 which goes into last.
  Put g≥3 into tail. For every
  remaining pair require
  r+1−Δ≤g, and in small require
  Δ≥2 for g=1. Check last equals
  1 when G=2 and zero otherwise.

Test the rational estimates after
(7). Use [428's two π bounds](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 arctangent terms and the
first omitted term to verify
3.1415<π<22/7. Check both small
lower bounds, the coefficients
32/(7π²)<.464 and
1024/(49π³)+16/(49π)<.78,
and the last comparison at g=3.

Check the label costs at M=5,6,10
are 49,70,199. At M=10,20,40,80
require p=N−3 as in [438](../438-bandwidth/PLAN.md#finite-comparisons-before-scoring).
Across the full menu predict

* last is used on at least 10 and
  at most 24 rows,
* there are examples of all four
  ways of excluding pairs,
* the largest saving is at least
  seven reports.

### How small a shift works?

In `shifts.csv` use M=4,5,6,7,10,20,
40,80 in order and g=1 then G for
each, giving 16 rows. Use fields

    M J g A K d m unused c b

for the two lower constructions.
Use d one less than the sufficient
order, unused=K−m, and set

    c = least integer with 2^c ≥ C,
    b = least integer with 2^(−b) ≤ r/(4g C).

Use exact C and r from (4) and
its sequel. Take ε=2^(−b).
Check the comparisons at both
the saved and preceding integers.
Require c,b positive and C≥1.
Check the upper bounds for the
contraction constant and value
at zero are respectively <1/2
and ≤r/2.

Test unused∈{0,1}, the two extreme
unadjusted interior steps, the strict
interior margin r+gε/K<1/(8K)
and both seam steps. Check the sum
of all initial steps by the arithmetic
progression, including the −gε/K
shift, and the final sum with the
2gε correction. The contraction
proof establishes the existence
of the actual corrections. We do
not solve for or round them.

Predict 6J<b<7J in every row and
strictly smaller b for g=G than
for g=1 at every size. This tests
one sufficient construction. It
gives no lower bound on the precision
needed to build a collision.

### Independent checks

* The driver uses [432's classroom
  list](../432-harmonics/PLAN.md#independent-calculations),
  striking every second and later
  multiple of each integer from
  two through M. Count pairs with
  Δ≤r by increasing B, then A in
  range. Count those with Δ>r
  using cumulative label counts
  to the left. Use direct powers
  and factorials for C. Use the
  sizes in bits of the integers
  just below the relevant ceilings
  for c and b.
* The checker crosses off every
  product in range of two integers
  at least two. Take the total
  number of pairs by multiplying
  the two label counts and enumerate
  the smaller differences by fixed
  Δ first. Use J/2−⌊G/2⌋ for the
  label cost. Form C from the
  square of the ratio of products
  of 2K and of j over 1≤j≤d,
  by balanced multiplication.
  Check adjacent powers of two
  by cross multiplication. Test
  the interior bounds in centered
  coordinates and both sums by
  cancellation of the offsets.

Verify both headers, all rows
and fields by default. Provide
`--details` in the checker for
extra reporting. Score forecasts
separately from the proved controls.
Keep misses and leave any result
depending on a failed control or
a disagreement open. Check analytic
implications by proof review. Aim
for seconds to minutes on one CPU.
