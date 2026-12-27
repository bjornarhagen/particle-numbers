# 347 · What does it cost to write the answers into the waves?

In [311](../311-sorter/) a sorter can route selected
waves to a light. In [345](../345-unitclock/) a single
clock can encode a whole list. Here we put one unknown
count through shifted movies like those in
[344](../344-carriers/). Can we set their clocks by
reading the list once? What feature of the list makes
the settings costly?

We assume the desired answers are supplied before
setting up. This study concerns the cost of **writing
them**. It does not supply a new way to compute them.

## Model and bets

Take m≥3 consecutive positive counts starting at a
known n₀. Write i=n−n₀, so 0≤i<m. For any binary
list y₀,…,y_{m−1}, aim at angle y_i/2 in turns.
At radius one allow the phase

    L(i) + G(i),     L(i)=r+s i,     G(i)=Σ_j c_j g(i−j),
    g(x)=√(1+x²)−1.

Prepare a lane by adding the known carrier of count
−(n₀+j) before propagation. The movie then has speed
2g(i−j). Compare at the origin to the initial arrow
in that lane after |c_j|/2 scaled cycles, conjugating
as needed for the sign. Multiply the comparison arrows.
The affine phase L uses one position on the starting
wave relative to the origin and a known rotation.
Indeed s n+(r−s n₀)=L(i). Reduce the position and
rotation modulo one. Only one final direction is read.

Assume the rotating branch, coherent ideal preparations,
exact position and reference, and integer shifts with
arbitrary real times fixed by the list. A lane pays
for the full coefficient even if implemented using
repetitions. We allow any finite number of lanes and
either sign. Define

    W=Σ |c_j|,     D=#{i in 1,…,m−2 with y_{i−1}≠y_{i+1}}.

W/2 is total lane time counting concurrent lanes
separately. The loading of a list, the number and
size of carriers, clock precision and the final
angular error are separate resources.

* Predict **at most three shifts per disagreement**
  can put every angle strictly within 1/10 turn of
  its target. Each |c_j|≤29/20 and W≤29D/20.
* For any fixed tolerance 0<δ<1/8, predict optimal
  W of order D and, with bounded individual times,
  an optimal lane count of order D. The constants
  can depend on δ and the time cap. At zero tolerance
  predict optimal W still of order D. At 1/8 the
  distinction between open and closed arcs matters.
* For prime labels on an initial range predict a
  cost of order the number of primes at any fixed
  tolerance below 1/4. A dense alternating list
  costs zero. Also test lists of square counts and
  lists with a single change of parity rule.
* Predict sharp orders for timing errors under two
  conventions below. More lanes might let us wait
  less. Can they also protect against independent
  errors?

All claims are about the indicated settings and
targets. No input tables or pilots.

## A lower bound that survives wrapping

Put Δ²f(i)=f(i+1)+f(i−1)−2f(i). For g let h=Δ²g/2
on the integers. From [344](../344-carriers/PLAN.md#can-the-coefficients-blow-up)
h is positive and even, with sum one and first
absolute moment one. Each lane thus contributes at
most 2|c_j| in total absolute second difference.
The affine phase contributes nothing.

At each of the D sites, Δ²(y/2) is a half-integer.
Changing lifts adds integers. If every target error
is at most δ, the second difference of the errors
has magnitude at most 4δ. Therefore

    W ≥ (1/4−2δ)D.                                            (1)

Repeated lanes still pay this cost. If |c_j|≤C
per lane, at least W/C lanes are needed. The same
phase can be split among many copies of a lane to
meet any fixed positive cap. This can shorten the
run in parallel without reducing W. A bound on W
alone gives no bound on the number of physical
lanes used. Without a time cap even the minimum
lane count can be tiny. For instance on n=2,…,m+1
at tolerance 1/10 a single lane with no added turns
can use the long waits of 345. That result also
explains what has to go into choosing the wait.

At D=0 the list is constant on each parity class.
An affine phase alone gives the two values exactly.
Conversely (1) forbids this for D>0 at δ<1/8.
For S selected sites, D≤2 min(S,m−S). No lower
bound proportional to S works on all lists.

### Can the tolerance be weakened?

Repeat the word 0011 from i=0. Then D=m−2, yet
L(i)=i/4−1/8 fits within exactly 1/8 turn at every
site with W=0. This works with closed arcs at 1/8
and open arcs at any larger width. With open arcs
at 1/8 and D>0, some positive W is necessary by
strictness in (1). Even here the example has
infimum zero. Interpolate between L and the exact
construction below for the lifts nearest L. The
nonaffine cost scales with the interpolation
fraction, which can be arbitrarily small.

### Why the prime list still costs time at wider tolerances

On n=2,…,m+1 each prime p>5 with both p±2 in
range has at least one of those neighbors composite.
One is divisible by three. Each such prime gives a
distinct disagreement because only one endpoint
there is prime. Thus S−O(1)≤D≤2S.

For every fixed δ<1/4 the same order of cost holds
for this list, even when (1) loses its force. Put
δ′=(δ+1/4)/2. Choose a fixed integer K≥6 so large
that 4δ′/⌊K/3⌋ < 1/2−2δ′. Center a window of radius
K at each prime p where p−K>3 and the window lies
in the list. If the sum of |Δ²G| at the interior
sites were at most (δ′−δ)/K, the entire phase would
be within δ′ of its targets there using just an
affine function. Indeed extend the slope of one of
the two central steps in both directions from p.
The slope variation is at most that sum and there
are at most K steps either way.

Let α denote this affine slope. All multiples of
q=2 and of q=3 in the window have label zero. Their
affine values lifted into [−δ′,δ′] have identical
successive differences for each q. Each difference
lies strictly between −1/2 and 1/2 and represents
qα modulo one. There are at least ⌊K/3⌋ steps for
each q. Thus, with ‖·‖ denoting distance to an
integer,

    ‖α‖ ≤ ‖2α‖+‖3α‖ ≤ 4δ′/⌊K/3⌋.

But going from p−1 to p needs distance at least
1/2−2δ′. This contradiction forces a fixed positive
cost per window. Each site occurs in at most 2K+1
windows and at most 2K+O(1) primes were omitted.
Since the total absolute curvature is at most 2W,
this proves the claimed lower order. The same
argument works with arbitrary selected sites above
three that avoid both progressions.

## Three shifts per disagreement

Choose lifts Y_i of y_i/2 starting with Y₀=y₀/2.
At each step add 1/2 if the label changes and
zero otherwise. These slopes change at exactly the
D sites above. Write σ_j=2Δ²Y_j on the interior,
zero elsewhere. The nonzero values are ±1 and
alternate in order. Thus

    Y_i = P(i) + (1/4) Σ_j σ_j |i−j|                         (2)

for an affine P. The second differences on both
sides agree since Δ²|x| is twice the unit mass at
zero on the integers. Fit P at the first two sites.
We can use the same formula to extend Y beyond
both ends.

In each absolute value replace |x| by

    1 + [17g(x)−6g(x−1)−6g(x+1)]/5.

Add the constant contributions to P, giving L.
Collecting shifts gives

    c_j=(17σ_j−6σ_{j−1}−6σ_{j+1})/20.                       (3)

Only indices 0,…,m−1 can appear. Each |c_j|≤29/20
and W≤29D/20. More precisely, let U,V count successive
nonzero σ's separated by one and by two sites
respectively. Then the number of nonzero shifts
and the cost are

    3D−2U−2V,       20W=29D−12V.

At each active center any adjacent active center
reinforces its sign. At an inactive site exactly
between two active ones the two contributions cancel.
These account for the lost lanes and weight.

### The worst possible angular error

For k≥0 define e(k)=√(1+k²)−k and extend it evenly.
The replacement error is the even sequence
r=e−(12/5)h. It tends to zero. Reading out the
first five terms gives

    r₁<0<r₀<r₂<r₃,           0<r₄<r₃,
    r₀−2r₁+2r₃ < 2/5.

These follow by substitution, or bounding each
square root to within 10⁻⁶. To prove strict decrease
from k=4 on, put d(k)=e(k)−e(k+1)>0. For real t>0
the function t²|e′(t)| increases because it equals

    1/[√(1+t⁻²)(√(1+t⁻²)+1)].

Integrate on successive unit intervals. Then
d(k−1)/d(k)≤(k/(k−1))²≤16/9 for k≥4. Also d
decreases by convexity of e on the positive side.
Hence

    5[r(k)−r(k+1)] = 17d(k)−6d(k−1)−6d(k+1)>0.

For any fixed i the error is Σ_j σ_j r(i−j)/4.
Partial sums of the alternating signs take only
two values one apart if D>0. Subtract their midpoint
and sum by parts, with zero boundary terms at
infinity. The error is bounded in absolute value
by one eighth of the total variation of r, namely

    (r₀−2r₁+2r₃)/4 < 1/10.

For D=0 the error vanishes. The bound is sharp for
(3). At m=9 take changes of slope at j=1,3,4,5,7,
with signs +,−,+,−,+. Begin with a zero slope.
Starting with any bit, a slope of 1/2 flips the
bit and zero keeps it. This gives a valid word
and realizes the bound at i=4. The strict bound
allows a further angular reading error of 3/20
turn before the nearest target can change.

## Can we set the angles exactly?

Use any finite consecutive index set I with matrix
H_{ij}=h_{i−j}. As in [344](../344-carriers/PLAN.md#can-the-coefficients-blow-up)
its eigenvalues lie between 1/20 and 1. The absolute
column sums of its inverse are bounded uniformly in
the size of I. To see this, take an inverse column
z centered on j and let X be diagonal with entries
i−j. We have ‖z‖₂≤20 and

    H Xz = (H X−X H)z.

The matrix on the right has operator norm at most
one. Extend by zero and sum shifted copies of the
vector weighted by k h_k, using the absolute first
moment. Hence ‖Xz‖₂≤400. Cauchy–Schwarz gives

    ‖z‖₁² ≤ (20²+400²) Σ_{k∈ℤ} 1/(1+k²) < 900²,

since the sum is at most five by integral comparison.
Symmetry gives the same absolute row bound.

Given **any** real lifts Y, solve on I=1,…,m−2

    H c = Δ²Y/2.

Then G has the same second differences as Y and
the remaining affine phase L fits the first two
values. For (2) the right side is σ/4. Thus W≤225D
and each |c_j|≤225. The solution may use every
interior shift. A different exact design useful
for clock errors will appear below.

### Few lanes at any fixed positive tolerance

Write * for integer convolution and u for unit mass
at zero. On I=−K,…,K take z the inverse column at
zero, extended by zero. Then ‖h*z−u‖₁ tends to zero.
Only indices outside I can contribute. For |j|≤K/2
the omitted tail of the convolution with h costs
at most (2/K)‖z‖₁ by the first moment of h. For
|j|>K/2 its cost is at most the sum of |z_j| there,
bounded by 400 times the square root of the tail
sum of 1/j² by the bound on ‖Xz‖₂.

Truncate e to |k|≤R, giving e_R, zero elsewhere.
In (2) replace each absolute value by

    1 + g − h*z*e_R.

This uses only finitely many shifted g's since
h=Δ²g/2 and z and e_R have finite support. The
residual is e−e_R + (u−h*z)*e_R. Total variation
is at most

    4e(R+1) + 2 ‖u−h*z‖₁.

Indeed the two omitted tails rise and fall once
each, and e_R itself has variation two. Move a
first difference onto e_R in the convolution and
sum absolute values. Choose R and K so this bound
is below 8δ. Summation by parts as before gives
error strictly below δ. Each center requires only
a fixed number of lanes and bounded time depending
on δ. This completes the lane and weight claims.

## What if the clocks are off?

Let d_i be the nominal angle error in absolute value
modulo one. Require d_i≤1/10 and ask for all angles
to stay **strictly within 1/8** under clock errors.
Every coefficient becomes c_j(1+η_j), with |η_j|≤ρ<1.
Keep L exact. Consider

    A_i = Σ |c_j| g(i−j),        B_i = |G(i)|.

With independently chosen clock errors every extra
angle in [−ρ A_i,ρ A_i] is attainable at input i.
With a single common fractional error replace A_i
by B_i. The precise condition for the independent
case is

    ρ max_i A_i/(1/8−d_i) < 1,                                (4)

where the maximum applies to the whole ratio. The
same holds with B_i in the common case. A continuous
interval of attainable errors cannot skip over a
rejected boundary by wrapping. Splitting a lane
among copies of the same sign preserves both tests.

### Independent errors

For m≥4,

    2 max A_i ≥ A₀ + A_{m−1} ≥ (m−3) W,

by g(x)≥|x|−1 and the triangle inequality. Together
with (1) this forces permissible ρ of order at most
1/(mD) for D>0. The explicit construction (3)
has max A_i≤(m−1)W and attains this order. For
example ρ=1/(100mD) works. Arbitrary extra lanes
and very distant shifts cannot improve the order.

### One shared clock error

For (3) the signed sum satisfies max B_i≤m/4+1/10.
Indeed for fixed i, write |i−j| as the number of
edges separating the indices. At any one edge the
contributing j's form a prefix or suffix, so their
alternating signs sum to at most one in magnitude.
The sum for all edges is bounded by m−1. Removing
the constants in the replacement costs at most
another one before division by four. Add the
residual bound. Consequently ρ=1/(20m) works
even for dense lists.

Can this always be improved at W of order D? For
even m consider a list with a constant first half,
then alternating labels starting with a change at
i=m/2. This has D=1. For any free slope s, one
of its distances modulo one from 0 and 1/2 is at
least 1/4. Therefore throughout one of the two
stretches, all consecutive differences of G have
magnitude at least 1/4−2/10=1/20. In a run with
the same sign, at most 40 max B_i such steps fit.
Each sign change uses at least 1/10 of absolute
second difference. Thus there are at most 1+20W
runs in that stretch, giving

    m/2−1 ≤ 40 (max B_i)(1+20W).

At bounded W this forces common tolerance of order
at most 1/m, attained in order by (3).

We can pay more to avoid this. Solve H z=y/2
on I=0,…,m−1, extend z by zero and use coefficients
c=Δ²z/2, including the two exterior sites. Then
G=h*z=y/2 on I, with L=0. The price is at most
m+2 lanes and W≤2‖z‖₁≤900S, with |c_j|≤900.
The exact condition for the shared clock whenever
S>0 is now ρ<1/4. For the prime list this also
has the optimal order of W. For a single switch
of parity rule, keeping a fixed positive common
tolerance costs order m, even with unlimited lanes.

These tolerances assume exact affine settings.
Independent position error ε in laps can introduce
up to (n₀+m−1)ε turns on top of a rotation error
in the reference. If either is allowed, include
it in the remaining angular margin. A time error
on one clock need not behave like an error on the
final angle.

## Checks before scoring

Use standard Python, no input files. In `wiring.py`
and independently in `check.py` use integer square
roots and rational bounds, treating perfect squares
exactly. Use binary grids with at least 144 fractional
bits for root estimates. Save noninteger quantities
rounded down in billionths unless indicated otherwise.
Check every field and row count. Leave any unresolved
rounding or comparison open. Report missed guesses
separately from failed checks.

### All short lists

In `labels.csv` take every word of lengths 3 through
9, written in increasing index order, including
leading zeros. Save m, word, D, number of nonzero
lanes in (3), 20W, maximum absolute angle error and
max A_i. Check the two count formulas using gaps.
Verify the residual inequalities for r₀ through r₄,
the universal strict 1/10 bound, (1) at δ=1/10,
the 29/20 coefficient cap, max B_i≤m/4+1/10 and
both guaranteed timing budgets above for D>0.
Check D=0 exactly when affine alone works at width
1/10 by fitting the two parity values or displaying
a disagreement. Also check all lengths of the 0011
example above against its specified affine phase.

The driver builds lifts and their affine contribution
at the first two indices and sums the shifted phases
from (3) directly. The checker uses neighboring
label changes, absolute-value terms in (2), and
the error formula with r. Require the explicit
m=9 witness to give (r₀−2r₁+2r₃)/4 by its signed
terms at the central site, and the two programs to
agree on the largest saved error at each length.
At each length require at least one word with
D=m−2 attaining the maximum W, as follows by
setting every site active.

For each increasing length after three, predict the
largest saved error strictly increases. At length
nine predict exactly four words attain the largest
saved value. These are finite guesses about the
rounded table.

### Stress the timing margins

Use m=16,32,64,128,256,512 and n₀=2. For each m
take the following four lists.

* `prime` selects prime counts.
* `square` selects perfect square counts.
* `switch` starts with m/2 zeros and then alternates
  starting with one.
* `blocks` repeats 0011.

Use a sieve and a list of squares for the first two
in the driver. Independently mark ordinary composite
counts by the product grid and use square root tests
in the checker. Keep just binary labels. In
`stress.csv` save m, list name, S, D, number of
nonzero lanes, 20W, greatest angle error, mD times
the independent threshold from (4) and m times the
common threshold. Take reciprocals of the maximum
ratios before imposing the outside cap ρ<1.

Use (3) and repeat the same controls as for the
short lists. For the prime lists require S−4≤D≤2S.
For every prime window in range verify the local
curvature lower bound above at δ=1/10 with K=18.
For the switch require D=1 and check the inequality
for runs against max B_i. Require positive finite
thresholds and the common threshold at least the
independent one. Check directly in each row whether
the independent budget 1/(8mD) and common budget
1/(2m) work. At each input use the two extreme
patterns of independent error signs and both common
signs. Require agreement with the threshold tests.

For each row predict success at 1/(8mD) for the
switch and square lists and failure for the other
two. Predict success at 1/(2m) for all lists except
prime. These bets challenge the constants, including
where cancellations disappear.

### Two ways to fit exactly

For m=8,16,32,64 use the same four lists, adding
`parity` with y_i=i modulo two. In `exact.csv`
save m, name, D, 20W of (3), then W, max |c_j|
and max B_i for the exact fit to the lifts (2),
then W and max |c_j| for the exact fit G=y/2.

For each interior or full matrix the driver may
iterate the residual update x↦x+v−Hx for right
side v, and the checker must use elimination with
nonzero pivots. Rounding trial vectors on a binary
grid is allowed. Bound the largest residual component
in absolute value for the true matrix by root
intervals. Multiply by 20 times the dimension and
pad each trial component by that much as in 344.
Require this pad below 10⁻²⁰ and use the resulting
enclosures for all coefficient and phase checks.
Use the exact zero vector for a zero right side.

Check both W and peak bounds above, max B_i for
the first solution, and (1) at zero tolerance.
Check every intended real lift is enclosed with
interval width below 10⁻¹² after adding the fitted
affine phase for the first solution. For the second
verify G=y/2 with this same enclosure requirement.
Use the exact identity G=y/2 to check an error of
1/5 is safe and equality at 1/4 can reach a rejected
boundary for a selected input.

For each D>0 predict fitting the lifted list exactly
costs more W than (3). For the blocks list predict
the second exact method is cheaper than the first
at each size. For the switch predict it is dearer.
For parity require W=0 in the first method and
positive W in the second. These comparisons concern
the specified solutions, with no claim of finite
optimality among all exact methods.
