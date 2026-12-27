# 349 · Can small wave cells track the sharp launches of 171?

[171](../171-split/) found different final turn counts
when each marked block contained one pulse or two.
The best grid answers were 0 and −1. They left open
whether the waves in continuous space really behave
that way, or keep either answer for good.

Here we test a possible route to a proof. Divide
space and time along the paths of the traveling
waves, so each change in the pulse formula stays
on an edge. Fit one polynomial per cell. Can we
make the error in the equation small enough, including
the terms between the fitted points?

**This is a stress test.** We stop at time π/2.
We measure defects using finite precision. No
decision about either final turn, no bound on the
true solution and no assumed future agreement enter
the score. No new pilot. Use only the mask of 160.
All calculations below use the wave units of 171.

## Data and settings

Use the length L=8π ring with

    u_tt−u_xx + u_t/2 = (1−|u|²)u,     u(0,x)=1,
    u_t(0,x) = i v(x),                v=27(b φ−1/9).

Take the 72 forward bits b of case 156 in
[160](../160-binary/masks.csv). Divide each block
into m equal pulses, m=1 or 2. For the fractional
position z in one pulse use

    a=1−|2z−1|,     φ=a³(10−15a+6a²).

Both choices give the same velocity distribution
over the ring. Every change of polynomial occurs
on the grid with spacing h=L/288=π/36.

Try these degrees for each launch.

| Setting | Unmarked | Marked |
| --- | ---: | ---: |
| A | 12 | 24 |
| B | 16 | 32 |
| C | 24 | 48 |

For layers n=0,…,36, cell j=0,…,287, use 0≤s,r≤1
and coordinates

    x+t = h(j+s),             t−x = h(n−j−1+r).

All interval indices wrap modulo 288. The s degree
p uses the bit of interval j and the r degree q
uses that of interval j−n. Four intervals per block.
Time t=(n−1+s+r)h/2. On layer zero solve on the
full square including the extension to t<0, and
use only the upper half in the proposed comparison.
At layer n the diagonal s+r=1 runs across the entire
ring over all cells at time nh/2.

Let W be the polynomial interpolating the computed
complex samples at the grid of points

    s_i=(1−cos(πi/p))/2,       r_j=(1−cos(πj/q))/2.

These are Chebyshev–Lobatto nodes. The endpoints
on each edge are included. To enter cell j of the
next layer, copy the r=1 trace of cell j to r=0 and
the s=1 trace of cell j−1 to s=0. The degrees and
nodes on each shared edge match. Require exact
agreement at every shared node, including the
corner. Thus the polynomial traces coincide on
the whole edge. The normal derivatives can jump.

This choice matters for a later proof. Across a
vertical s edge the tangential derivative W_r
agrees, so differentiating it in s introduces no
point mass on the edge. The corresponding statement
on an r edge uses W_s. Equivalently the boundary
terms from the mixed derivative cancel against
smooth test functions. An ordinary time cut would
also require matching the time derivative.

## How to get trial polynomials

Write d=h/8, c=h²/4. The equation becomes

    (∂s+d)(∂r+d)W = Q(W),     Q(W)=c(17/16−|W|²)W.

The formulas here describe ideal operations. All
subsequent defects are evaluated on the actual
stored samples. Let J denote integration of the
one-dimensional interpolating polynomial from zero
to the node in question. Use K with entries

    K_ij = exp(d(s_j−s_i)) J_ij,

and likewise in r. If the traces are A(r) at s=0
and B(s) at r=0, set

    H(s,r) = exp(−ds)A(r)+exp(−dr)B(s)−exp(−d(s+r))A(0).

Start with H and repeatedly replace the samples by

    H + K_s Q(W) K_rᵀ.

Hold the input edges fixed. This solves the damped
integral equation approximately by integrating the
interpolant of the exponentially weighted source.

### Start on the diagonal

For n=0 use V=exp(d(s+r−1))W, so that V_sr equals
exp(d(s+r−1))Q(W). Let P be the double integral
from zero in each direction of the interpolant of
this last source. Put

    Z(s)=∫₀ˢ P_s(x,1−x) dx,
    V₀(s,r)=1+d(s+r−1) + i h/2 ∫_{1−r}^s v(h(j+x)) dx,
    V=V₀ + P(s,r)−P(1−r,r) − Z(s)+Z(1−r).

Indeed the last four terms have the desired mixed
derivative and vanish with both first derivatives
on the diagonal. The free term has W=1 there and
gives W_t=i v after undoing the exponential.
Integrate v by the polynomial on its interval.
For Z integrate the full diagonal polynomial,
whose degree before integration can be p+q+1.
Use V₀ first, then iterate, converting back to W
each time and setting the launch nodes exactly to one.

At every cell compare successive W samples by
maximum component difference. Stop on a change
at most 2⁻¹⁰² or after 20 updates. Save the
largest last change and number of updates in
each layer. A failure to meet the tolerance is
recorded. We still measure the actual defects.

## How the diagnostics estimate unseen errors

These inequalities hold for exact real arithmetic
on the sampled polynomial. Measuring their terms
here is a feasibility test. Rounding the calculations
themselves will require allowances in any proof.
Write |z|₁ for |Re z|+|Im z|. Expand

    W = Σ w_ij T_i(2s−1) T_j(2r−1),    T_k(cos θ)=cos(kθ).

### Residual at and between nodes

At every node measure

    R = W_sr + d(W_s+W_r) − c(1−|W|²)W.

W_s, W_r and W_sr come from polynomial differentiation,
independent of the integral equation used above.
Put L=2 max(p,q) for this paragraph only, and

    E = L max_nodes |R|₁.

Then E bounds the interpolant of R. To verify the
factor, normalize the node weights by p and give
the endpoints half weight. The sum of cos(kπi/p)
with these weights vanishes unless 2p divides k
by reflecting the terms into the complete geometric
sum. Thus the squared norms of the orthogonal
Chebyshev columns are 1 at degrees 0,p and 1/2
otherwise. The same holds in r. Cauchy–Schwarz
with the inverse squared norms gives an evaluation
factor at most √(2p)√(2q) for tensor interpolation
from maximum absolute nodal values. Apply this to
the complex Euclidean norm, bounded by |·|₁ at nodes.

The nonlinear term |W|²W has degrees up to 3p,3q.
It can agree with a lower polynomial at every
node and differ between nodes. To bound this,
form nonnegative lists

    a_i=Σ_j |w_ij|₁,     b_j=Σ_i |w_ij|₁,
    T = 2 [Σ_{i>p} (a*a*a)_i + Σ_{j>q} (b*b*b)_j],

where * means ordinary convolution. The product of
two Chebyshev modes has coefficients 1/2 at the
sum and the absolute difference of indices, with
coincident terms added. Thus three factors cannot
produce an index above the sum of their indices.
The two convolutions bound all mass outside the
degree rectangle, allowing an overcount at corners.
Each high mode interpolates to a single in-range
mode at these nodes by cosine periodicity and
reflection, up to a sign. Subtracting that mode
costs at most twice its coefficient.

Only the cubic term needs this correction.
Consequently the equation defect in original
units is bounded by E/c+T. Use separate layer
maxima of E and T. The upper estimate between
successive layer times uses the larger bound on
the two layers, since one contributes the lower
triangles and one the upper triangles.

### Radius and initial data

Save the largest squared nodal magnitude U and
the largest value of

    H = Σ_ij |w_ij|₁ [(i/p)²+(j/q)²]

in each layer, maximizing separately. Then
√U + (π²/8)H bounds the radius. Indeed in the
angular coordinates the mesh widths are π/p
and π/q. The deviation from linear interpolation
in one coordinate is at most the supremum of
the second derivative times the squared width
divided by eight. Apply this to scalar projections
and sum the two interpolation errors. The cosine
expansion gives the stated derivative bounds.

On the initial diagonal form these three traces

    W−1,             W_s+W_r − i h v,         W_s−W_r.

Save the maxima B₀,B₁,B₂ of the sums of |·|₁ of
their one-dimensional Chebyshev coefficients.
Use the full diagonal expansion including terms
through p+q. On r=1−s, a mode i,j contributes
(−1)^j/2 at each of i+j and |i−j|. Thus the
initial field, velocity and spatial derivative
errors are bounded respectively by B₀, B₁/h and
B₂/h.

## A scale for a later proof

We use the [error norm of 156](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping)
with mass μ, averaging squared norms over space.

    e=u−W,     Y²=‖e_t+e/4‖²+‖e_x‖²+μ²‖e‖².

On each interval between layer times take the larger
of its two estimated radii and call it R. Require
R≤6 to use the proposed estimate. For μ≥3/2 and
Y<1/4096 the pointwise error is below 5/4096 as
in 156, so the squared radius anywhere on the
segment between the two fields is at most R²+1/64.
Take the smallest μ≥3/2 in quarter steps satisfying

    2(17/16+μ²) ≥ 3(R²+1/64).

Then replace these masses by their running maxima
from the end backwards. The mass never goes up
going forward in time, so changing it can only
decrease Y. This avoids paying for the worst early
radius throughout the interval.

As in 156 the force derivative after adding the
mass and damping corrections has eigenvalues
17/16+μ² minus either one or three times the
squared radius. Their absolute values are at most
17/16+μ² by the choice of mass. The resulting
growth rate of Y is at most

    λ = (17/16+μ²)/(2μ) − 1/4.

Use these diagnostic updates, with Δ=h/2 and F
the larger of the two layer values E/c+T,

    Y₀ = (B₁+B₂)/h + (μ₀+1/4)B₀,
    Y_{n+1} = exp(λΔ) (Y_n+ΔF).

They model the estimate through π/2. Also ask
what would happen **if** the later growth rate
were at most one, the mass never increased and
the same maximum defect F_* over all layers
sufficed to time 24. Use

    Y_* = exp(24−π/2) [Y₃₆+(24−π/2) F_*].

Use the formula even if the early estimates already
failed, as a measure of the gap. If any R exceeds six
the corresponding attempt fails the proposed test.
Neither the continuation nor the precision of the
diagnostics is taken for granted.

## Tables and independence

Use `diamonds.py` to prepare matrices and input
polynomials and `solver.hpp` to integrate on one
CPU thread. Use `stress.cpp` for the diagnostics
and output. Compile with C++17 and signed 128-bit
integers. Use a named scratch executable in the
calling build directory, refuse an existing path
and remove only that executable on exit. Keep just
CSV tables. Use the standard Python library, no
third-party packages.

Use at least 85 decimal digits for setup, then
dyadic samples and matrices with denominator
S=2¹¹⁶. Use split products with 58-bit limbs,
rounding down at the last shift in a product.
For example if A=a 2⁵⁸+b and B=c 2⁵⁸+d with
0≤b,d<2⁵⁸, then

    floor(AB/S) = ac + floor((ad+bc+floor(bd/2⁵⁸))/2⁵⁸).

Guard operand sizes and overflows. Normalize the
differentiation matrices by 2p² or 2q², restoring
these factors after applying them. Use integer
multipliers for the unscaled indices. Compute
the tails by row and column sums and positive
one-dimensional products. Rescaling the sums by
a small power of two to prevent overflow is allowed.
Record all changes, E,T,U,H,B₀,B₁,B₂ in units
of 1/S. These are diagnostic integer results,
without directed allowances on the combined
expressions.

In `layers.csv` save m, the lower degree, n, number
of tensor nodes including repeats between cells,
largest update count and last change, the seven
defect and radius numbers above (the three launch
ones zero off layer zero), and the indices of cells
giving the largest E and T, taking the smallest
index at a tie. There are 222 layer rows. Include
also floor(log₂ Y_n), floor(log₂ Y_*) and the
mass for the next interval in quarters, zero on
the last layer. Use the initial estimates as saved.
If a quantity is exactly zero use −999 for its
logarithm.

In `probes.csv` save every complex node, as two
signed integers with the experiment and node indices,
in each of these cells for every launch and setting.

* Layer 0 at j=11,12,13. The first is a gap, the
  next two start the first marked block.
* Layer 1 at j=12,13. These test both incoming
  traces against saved data, including unequal
  degrees.
* Layer 36 at the indices giving the largest E
  and T. Save once if the indices coincide.

In `check.py` use only standard Python for the
default audit, also with `--details`. Rebuild
the degrees from the mask, check every row index,
number of nodes, exact saved joins, score and
growth calculation. For the growth use independently
computed π and interval factors at high precision.
For each probe recompute E,T,U,H and all applicable
launch quantities independently. Use at least
150 fractional binary bits or 60 decimal digits,
with the angular grid and transformation built
independently of the C++ tables. The driver
uses nodal differentiation. The checker must
differentiate by Chebyshev recurrence or a separate
interpolation identity. Agree with or lie below
the recorded layer maxima with these absolute
allowances, requiring two-sided agreement on
the two selected maxima of layer 36.

    E                   2⁻⁷⁶
    T,H,B₀,B₁,B₂        2⁻⁷⁶
    U                   2⁻⁹⁶

For example 2⁻⁷⁶ leaves 40 bits of headroom
for the two derivative factors, the node count
and interpolation amplification. These are
comparison tolerances without a roundoff proof.
Independent replay of the entire solution
is outside this first study. With `--replay` also
rebuild the C++ solver and compare every saved
field with the rerun streamed from it. Default
audit of global maxima and sweep counts is
conditional on the saved summaries.

### Controls that must pass

* For every distinct degree test differentiation
  on the complex polynomial 2+sr+i(s−r). Include
  the mixed derivative. Compare at every node,
  allowing 2⁻⁷⁶. Test integration from zero of
  the powers 0,1,2,5 to 2⁻⁹⁶.
* On each square degree set W=T_p(2s−1)/2.
  The nodal samples of W³ and W/4 coincide.
  Where T_p=1/2 their gap is 3/64. Require the
  tail correction T to be within 2⁻⁷⁶ of 1/4,
  so it catches this deliberately invisible term.
* Verify the sampled launch diagonal equals one
  exactly. Check that changing one stored interior
  value on either incoming edge of the mixed
  cell by one unit in the last bit fails the
  corresponding exact join test. Work in memory.
* Require finite arithmetic with assertions on,
  no overflows, both files complete, no branch
  omitted. Any failed check or unresolved
  comparison leaves affected scores open.

## Predictions before running

Score separately at each launch and setting
unless specified otherwise.

1. All cells reach the stopping tolerance within
   20 updates. Every estimated radius is below 4.
2. The maximum physical estimate F_* decreases
   strictly from A to B and from B to C. Test both
   comparisons at each launch. At A and B predict
   that at least one layer has T greater than E/c
   at each launch. At C predict E/c is greater
   than T on the last layer at each launch.
3. Predict Y_* <1/4096 only at C for two pulses,
   and at B and C for one. At C predict both
   Y_* estimates fall below 1/40000.
4. At equal degree settings predict the two-pulse
   launch gives a larger F_* than one pulse, and
   requires more updates in its slowest cell.

A wrong forecast is a separate result from a failed
check. This test measures the practical cost and
the size of error terms on early cells. Even if
every comparison succeeds, a full proof still needs
all later cells, explicit roundoff bounds throughout,
and verified winding and energy at a common time.
