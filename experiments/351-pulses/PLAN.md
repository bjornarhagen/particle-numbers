# 351 · Do 72 blocks give different permanent turns?

[171](../171-split/) and [187](../187-transfer/) found
different turns on the grid at time 24 when we changed
the shape **inside** the marked blocks. The two starts
have the same average in every block, the same overall
velocity distribution and the same energy. Does the
difference persist in continuous space and forever?

## Predictions and limit of the claim

Keep both original launches. At T=7π, predict separately
for each that we can prove all of the following.

| Pulses per mark | Turn at T | Energy at T | Error norm at T |
| ---: | ---: | ---: | ---: |
| 1 | 0 | below .939 | below 1/40000 |
| 2 | −1 | below .939 | below 1/40000 |

The turn and energy tests together would imply the
same reading for **all times from 7π on**, including
24. The smaller error target is a separate prediction.
To challenge the numerical margins also predict
energy upper bounds below .1 and .8 respectively,
and Y below 10⁻⁸ for both. Score these separately.
All predictions about bounds concern the specified
procedure. An inadequate bound leaves the corresponding
physical result unresolved.

Use one fixed computation selected after [349](../349-diamonds/).
That study measured defects through π/2. It did not
bound all errors or test the later layers. We will use
no defect data from it. The answer must stand even
if the program proposing the polynomials is wrong.

## Exact launches and the barrier

Take u=1, u_t=i v at time zero on the ring of length
8π. Use the wave equation

    u_tt + u_t/2 = u_xx + (1−|u|²)u.

Use the 72-bit forward mask of case 156 in 160,
also checking the literal string in groups of eight,

    00010010 01010010 10010010 01000100 00100010
    00010000 10000000 00000000 10000001

with 16 occupied blocks. Use m=1 and m=2 on every
mark b=1. For z the fractional position in one of
the m equal slots per block put

    a=2 min(z,1−z),     v=27 b a³(10−15a+6a²)−3.

This velocity is C² at the joins and periodic. It
has the same distribution on any given block for
both m by change of variables on each slot.
The existence and regularity argument of [138](../138-refine/)
applies. The energy

    ∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx

is nonincreasing by the equation and integration by
parts. Any field through zero on this ring costs
more than .939 by [156](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring).
Thus one simultaneous test of energy and winding
suffices. We make no prediction of the number of
earlier zeros, nor of a limiting shape.

## A polynomial supplied as samples

Use h=π/36 and layers n=0,…,504, cells j=0,…,287.
Use [the traveling cells of 349](../349-diamonds/PLAN.md#data-and-settings)

    x+t = h(j+s),       t−x = h(n−j−1+r),       0≤s,r≤1.

Their horizontal diagonals s+r=1 have t=nh/2 and
x=h(j−n/2+s). In particular increasing s goes
forward along the ring. At n=0 only the upper half
of each square is needed, at n=504 the lower half.
Bound each whole square.

Set p to 48 on marked intervals j, 24 otherwise.
Set q by the same rule for interval j−n. Reduce each
interval modulo 288 into 0,…,287 **before** dividing
by four to get the block. At nodes

    s_i=(1−cos(πi/p))/2,    r_l=(1−cos(πl/q))/2,

the reference W has complex dyadic values with
denominator S=2¹¹⁶. The polynomial in each cell
is their exact tensor interpolant of degrees p,q.
All of the following bounds concern this well-defined
continuous-space reference.

Check the launch diagonal values are exactly one at
its nodes. On every later cell require the full
s=0 trace to equal the s=1 output of j−1 on layer
n−1, and the r=0 trace to equal the r=1 output of j
there, including all corners and the seam. Matching
samples imply matching polynomials since the degrees
and nodes agree.

### Why normal jumps are allowed

Within each cell define the residual

    f(W)=(1−|W|²)W,     c=h²/4,     d=h/8,
    R=W_sr+d(W_s+W_r)−c f(W),      defect=R/c.

Along a shared edge W and its tangential derivative
agree. Thus the mixed derivative has no singular
part. On s edges use ∂s of W_r and on r edges
∂r of W_s. Equivalently handle the jumps directly
in the error energy.

For e=u−W, z=e_t+e/4 take the mean over space,

    Y²=mean( |z|²+|e_x|²+μ²|e|² ),     μ≥3/2.

Along an interface x'=σ with σ=±1 the combination
z+σe_x is continuous by the matching traces.
In differentiating Y²/2 over moving pieces, the
jump of

    z·e_x + σ(|z|²+|e_x|²+μ²|e|²)/2
      = σ( |z+σe_x|²+μ²|e|² )/2

therefore vanishes. Here the dot is the real inner
product. The first term comes from spatial integration
by parts, the second from moving the cut. At vertex
times Y is continuous for fixed μ by bounded
piecewise derivatives and convergence almost
everywhere in x. The interior inequalities thus
integrate across all layers.

## What the verifier must bound

Use the real Chebyshev polynomials T_i(cos x)=cos(ix)
and write

    W=Σ w_ij T_i(2s−1) T_j(2r−1).

Below |z|₁ is the sum of the absolute real and
imaginary parts. Use these quantities as in
[349](../349-diamonds/PLAN.md#how-the-diagnostics-estimate-unseen-errors).

* E = 2 max(p,q) max_nodes |R|₁. This bounds the
  interpolant of R by weighted discrete cosine
  orthogonality and Cauchy–Schwarz. The norm of a
  point evaluation is at most √(2p)√(2q).
* For a_i=Σ_j |w_ij|₁ and b_j=Σ_i |w_ij|₁ set
  T_cub = 2 times the sum of the tail of a*a*a
  above p and that of b*b*b above q, with ordinary
  convolution. The coefficient mass at degrees
  outside the rectangle of the cubic is at most half
  this number. A product of three modes has absolute
  coefficient sum at most one and cannot exceed
  the sum of their degrees in either coordinate.
  At the nodes each omitted mode equals an in-range
  mode by reflection and periodicity, so the actual
  difference from its interpolant costs at most
  twice that mass. Thus **E/c + T_cub** bounds the
  original defect everywhere, including the tails.
* U=max_nodes |W|². Put H=Σ |w_ij|₁[(i/p)²+(j/q)²].
  In the two cosine angles, linear interpolation
  between successive nodes costs at most the
  second derivative supremum times the squared
  spacing over eight. Interpolate in each direction
  successively. Thus √U + π²H/8 bounds |W|.
* On s+r=1 store or bound the one-dimensional
  Chebyshev expansions of W, W_s and W_r in 2s−1.
  Each mode i,j contributes (−1)^j/2 at each
  of i+j and |i−j|. Include both contributions
  even if equal. On layer zero B₀,B₁,B₂ are the
  sums of |·|₁ of the coefficients of W−1,
  W_s+W_r−i h v and W_s−W_r respectively.
  These bound the initial field error, h times
  the velocity error and h times the gradient error.

Take maxima separately over cells on each layer.
Between successive diagonal times use the larger
of the two layer bounds for defect and the larger
of the two radii. The time slice meets only those
two layers apart from their boundary points.

### Enclose all constants used for the bounds

The verifier uses its own data. It needs d,c, the
coefficient map C, the normalized nodal derivative
D/(2p²) for each degree p, and the Chebyshev
coefficients of h v on each launch interval.
For each require the exact value within 1/S of
the dyadic input. Use rational enclosures, with
outward rounding when limiting denominators.
Require both methods below to fix the same
nearest integer after multiplying by S.

On the p axis put ω_i=1 except for 1/2 at the
endpoints. The maps are

    V_ik=cos(k(p−i)π/p),       C_ki=(2/p)ω_k ω_i V_ik,
    D_ij=(−1)^(i+j) ω_j/[ω_i(s_i−s_j)]      for i≠j,
    D_ii=−Σ_{j≠i} D_ij.

The C formula is discrete orthogonality. For D,
the derivative of the nodal product polynomial
at node j is proportional to (−1)^j/ω_j.
Indeed in x=2s−1 use (x²−1)T_p'(x), with simple
zeros at the nodes. Its derivative there follows
by differentiating T_p(cos θ), taking limits at the
endpoints. Differentiating the Lagrange basis gives
the off-diagonal formula. Constants differentiate
to zero. Check absolute row sums at most two
for the exact C and normalized D. For C this
already follows by |V_ik|≤1.

* In `pulses.py` enclose π/4 by 4 atan(1/5)−atan(1/239)
  with 100 and 101 terms each. Get the cosines from
  cos(π/3)=1/2 by repeated positive square roots
  using cos(x/2)=√((1+cos x)/2), then by cosine
  recurrence. Use integer square roots for bounds.
  Use the displayed D formula. On each initial
  interval transform the exact polynomial values
  of h v at nodes by C.
* In `check.py` use atan(1/2)+atan(1/3) with 160
  and 161 terms. Bound cos at multiples of π/p by
  the alternating series through indices 55 and 56
  from zero, on [0,π]. The omitted terms decrease.
  Argument error can be added directly by the
  derivative bound one. Obtain D by differentiating
  the Chebyshev expansion. At interior nodes the
  derivative of T_k(2s−1) is 2k sin(kθ)/sin θ
  with θ=(p−i)π/p. At θ=0 use 2k² and at θ=π
  use (−1)^(k−1)2k² for k>0. The derivative of
  the constant is zero. Compute h v coefficients
  alternatively by multiplying out its polynomial
  on each subinterval using the Chebyshev product
  formula.

Both arctangent identities follow by tangent addition
as in [348](../348-golden/PLAN.md#two-ways-to-check-the-arrows).
Use successive partial sums of the alternating series.
Exact trigonometric symmetry may fix special entries.
The radius and scalar error calculations can use
3 < π < 22/7 as well.

## Rounding allowances for the verifier

All numbers in this section use denominator S.
A **unit** means 1/S in the physical quantities of
the displayed formulas. Intermediate products of two
dyadics use floor after scaling. Integer sums are
exact. For division by a positive integer, truncation
toward zero is also allowed, costing less than one
unit. Require all vector and matrix dimensions as
specified. Guard the ranges before arithmetic and
fail on overflow. The guards are part of the proof
and must hold at every cell.

### Integer products

Every scaled multiplication first requires both
numerators of magnitude at most 16S=2¹²⁰. For
absolute numerators A,B write A=a 2⁶⁴+b and
B=c₀ 2⁶⁴+d₀ with low parts less than 2⁶⁴. The
unsigned quotient by S is

    M=a d₀ + b c₀ + floor(b d₀/2⁶⁴),
    floor(AB/S) = a c₀ 2¹² + floor(M/2⁵²).

The remainder is nonzero precisely if b d₀ has
nonzero low 64 bits or M has nonzero low 52 bits.
For a negative product negate the quotient and
subtract one when this remainder is nonzero.
The low product fits unsigned 128 bits, M<2¹²²,
and the quotient has magnitude at most 2¹²⁴.

For the complete replay instead use signed high
parts and nonnegative low parts at 58 bits, as in
[349](../349-diamonds/PLAN.md#tables-and-independence).
The high parts have magnitude at most 2⁶²,
their product at most 2¹²⁴, and the sum of the
cross products and shifted low product has magnitude
below 2¹²². Use floor for the final shift, verifying
arithmetic right shifts when used. Reverse the order
of summation within matrix rows as well.

### Linear maps and traces

Bound component errors first, in units. In a real
matrix application with at most 49 entries per row,
a maximum input error b gives output error at most

    2b + 49·17.

Indeed the exact row norm is at most two. The
coefficient error multiplies a computed input of
magnitude at most 16, and the product floor adds
one. Each derivative map restores an integer factor
at most 2·48²=4608. Thus W_s,W_r at nodes have
component error below 2²² and W_sr below 2³⁶.
Compute the mixed derivative by applying one
derivative to the other. Require each first derivative
component at most 8 in magnitude **in field units**
before using it further.

The two successive coefficient maps from W have
component error below 2¹². Starting with a first
derivative gives less than 2²⁵. Summing over two
components and at most 49² modes gives total error
below 2²⁵ units for W and 2³⁸ units for either
derivative, even after folding onto the diagonal.
Indeed exact folding does not increase the sum
and truncating the two contributions costs at most
4·49² more units. Use these same bounds for the
full traces in sup norm, since all modes have
absolute value at most one. Allow 2²⁶ units in
B₀ and 2⁴⁰ each in B₁,B₂, including at most 49
extra units for the prescribed h v coefficients.

### Nonlinear terms

Require each component of W at nodes bounded by six.
Compute |W|² by two squares, with total error at
most two units, and require the computed value
at most 64. Add two units to U. Evaluate c(1−|W|²)
by multiplying 8 times the approximation to c by
the computed (1−|W|²) divided by eight. The error
is below 70 units. Indeed the first factor has
error at most eight units and multiplies a computed
factor of magnitude at most eight. The second error
is at most 1+2/8 units and multiplies an exact
factor below one. The floor adds at most one.
Multiplying by W costs less than 430 units of total
error per component. The d(W_s+W_r) term costs
at most 2¹⁸ per component, since d<1/80, the
computed sum is bounded by 16 per component and
its component error is at most 2²³. With the mixed
derivative allowance, both components together and
the factor 2 max(p,q)≤96, add **2⁴⁵ units to E**.

For H evaluate the two squared-index terms separately,
dividing |w_ij|₁ by p² or q² before multiplying by
the squared index. The total loss from these divisions
is at most 2·49²·48² units. Together with at most
twice the coefficient error sum, allow 2²⁷ units.

For T_cub require the computed total coefficient
mass of W at most 16. Sum by rows and columns and
divide each list by four before convolution.
Put the factor 64 back at the end. In either list
the error sum after undoing this rescaling is below
2²⁵+4·49 units. The exact and scaled-back lists
have mass at most 17. Taking cubic products thus
multiplies the error sum by at most 3·17² by
telescoping. Use the tail formula for a scaled list l,

    Σ_{i,j} l_i l_j Σ_{k>p−i−j} l_k

and similarly in q. Every scaled list has mass at
most four, so its first product has magnitude at
most 16. At most five units per pair are lost from
the two floors, since the suffix sum costs at most
four as a multiplier. Restoring all factors, allow
**2³⁹ units** since

    4 [3·17² (2²⁵+4·49) + 64·49²·5] < 2³⁹.

Taking maxima does not increase these allowances.
Use the total E/c + T_cub only **after** applying
the separate pads, including the division by c
for the E allowance.

## Propagate the certified defect

Use the procedure of [349](../349-diamonds/PLAN.md#a-scale-for-a-later-proof)
through all 504 time intervals with the following
explicit rational conventions. Use h₋=lower bound
on π divided by 36, h₊ the upper counterpart, both
from a common enclosure of π by consecutive multiples
of 2⁻¹²⁰ certified by both methods above. Use h₋ to
divide, h₊ to multiply lengths. Round square roots
up to multiples of 2⁻¹²⁸ by integer tests.

For each layer take the padded E times 4/h₋² plus
the padded T_cub, and the square root of padded U
plus (22/7)²/8 times padded H. Round each resulting
bound up to multiples of 2⁻¹²⁸. On each interval
use the larger defect F and larger radius R of
its adjacent layers. Require R≤6. Choose the
smallest quarter-step μ≥3/2 with

    2(17/16+μ²) ≥ 3(R²+1/64),

then replace the masses by their running maxima
from the last interval backwards.

While Y<1/4096, the one-dimensional estimate of
[156](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping)
gives |e|≤5Y everywhere. Thus the segment between
W and u has squared radius ≤R²+1/64. The derivative
of f plus the linear correction (1/16+μ²)I has
eigenvalues 17/16+μ² minus one or three times the
squared radius, of absolute value ≤17/16+μ².
The same energy calculation as in 156, with the
interface justification above, gives

    Y' ≤ λY + F,      λ=(17/16+μ²)/(2μ)−1/4.

Use the padded launch bounds and update by

    Y₀=(B₁+B₂)/h₋ + (μ₀+1/4)B₀,
    Y_{n+1}= [(1+x)/(1−x)]⁴ (Y_n+h₊ F/2),    x=λ h₊/16.

Round up each Y to multiples of 2⁻¹²⁸. Require
0≤x<1. The factor dominates exp(λ h₊/2) since
(1+x)/(1−x)≥exp(2x). Each bound therefore controls
every intermediate time on that interval as well.
The mass never increases at a cut. Requiring every
Y strictly below 1/4096 closes the continuity
argument. The stricter budgets in the predictions
do not enter this bootstrap.

## The common cut at time 7π

Let P,A,B denote the computed diagonal traces of
W,W_s,W_r in each cell there. Take the mean over
all 288 cells, using the integral in s from zero
to one on each, and form

    J = mean[ 2(|A|²+|B|²)/h₋² + (1−|P|²)²/2 ].

In fact W_t=(W_s+W_r)/h and W_x=(W_s−W_r)/h.
Keep all terms up to degree 4(p+q). Evaluate using
integer or rational arithmetic. The driver uses
T_i T_j=(T_{i+j}+T_{|i−j|})/2 and the mean of
T_k(2s−1), zero at odd k and 1/(1−k²) at even
k by cosine substitution. The checker must instead
expand by the recurrence for ordinary polynomial
powers and integrate each power.

Put d₀=2²⁵/S, d₁=2³⁸/S. Require the coefficient
sum in |·|₁ of P at most six. Then a bound on
the physical energy is

    4 (22/7) [ √J + 2d₁/h₋ + 9d₀ + 6 Y₅₀₄ ]².

Use the rounded-up square root here too. Indeed
the joint velocity and gradient norm differs from
that of the exact reference by at most 2d₁/h₋
when using the true h. For the potential component
(1−|W|²)/√2 the difference is at most 12d₀/√2.
Replacing h by h₋ in the trace norm only increases
it. Passing from W to u in this joint norm costs
at most 6Y by [156](../156-persist/PLAN.md#terminal-energy-and-winding)
since μ≥3/2, |W|≤6 and |e|<5/4096.

For each cell use its exact dyadic left and right
vertices W(0,1), W(1,0). Check exact agreement
between neighboring vertices around the whole
ring. If P has coefficients p_i put

    r = Σ_{i>0} |p_i|₁ + d₀.

Require both vertices in the closed disk of radius
r about p₀. Require |p₀|>r+5/4096 by squaring.
The reference arc and straight chord are in this
disk by construction. The actual arc is in the
disk enlarged by 5/4096. The straight deformation
from the true curve to the polygon thus avoids
zero. For the polygon count upward crossings of
the positive real ray minus downward crossings.
For consecutive vertices v,w count +1 when
v_y≤0<w_y and det(v,w)>0, −1 when w_y≤0<v_y
and det(v,w)<0, and zero otherwise. This half-open
rule includes vertices consistently by moving the
ray level slightly up if needed, since no chord
contains zero. Check independently with a quarter
turn applied to the polygon.

## Evidence and adversarial checks

One driver, `pulses.py`, uses standard Python and
a C++17 compiler with signed and unsigned 128-bit
integers. Use the named executable paths
`particle-numbers-351-pulses-trial` and
`particle-numbers-351-pulses-certify` only in the
calling scratch build, refusing existing paths and
removing created binaries in a finally block.

* `trial.cpp` uses the unmodified `solver.hpp`
  and setup of `diamonds.py` from 349 at degrees
  24 and 48. Supply the original mask from 160.
  Keep only adjacent layers as needed. Stream
  the dyadic field samples, with cell indices and
  dimensions, through a pipe. Save no raw stream.
* `certify.cpp` is a **separate** program. It must
  use no trial code, no differentiation data from
  the trial and no trial error estimates. Give it
  its own enclosed constants and mask independently.
  It must parse all 2·505·288 cells in order, require
  exact indices, shapes, complete input and end
  of stream, verify the joins and all guards, and
  compute every bound used from the samples.
  Require successful exits of both programs.
* In `layers.csv` retain m,n, number of nodes,
  raw layer maxima E,T_cub,U,H,B₀,B₁,B₂ in units
  of 1/S with launch entries zero off layer zero,
  then the rounded radius, defect and Y in units
  of 2⁻¹²⁸ and next mass in quarters, zero at
  the last layer. Save 1,010 rows.
* In `endpoint.csv` retain m, cell and mode index,
  P,A,B as signed integer pairs in units of 1/S
  for every coefficient. Include exact left and
  right vertices in mode-zero rows, using zeros
  in those columns for the others.
* In `decisions.csv` save m, the rounded square
  root of J, the energy upper bound rounded up to
  2⁻¹²⁸, the final Y and the polygon winding, with
  the three positive quantities in units of 2⁻¹²⁸.
  Derive pass flags with these rounded bounds.

In `check.py` make a **conditional audit** with
standard Python only. Recompute both pulse layouts,
map enclosures, propagation, endpoint tests, scores
and every derived field from the retained data.
Require every index, mode and row count. This trusts
the recorded raw maxima, joins and diagonal traces
from the streaming verifier. The complete check
with `--replay` must additionally rerun the stream
with the checker's map setup, the alternative
verifier arithmetic above, and compare **every**
saved field. The reference generator may be shared.
Any other generator passing the same verifier and
final bounds would also suffice for the proof.

### Rejection tests before accepting a certificate

1. Check the integer products against Python's
   exact floor with positive and negative signs,
   including every ordered pair with magnitudes
   zero, one, and each of 2⁵⁸, 2⁶⁴, S and 16S
   and their immediate neighbors in range.
   Include a rejected out-of-range operand.
2. Exercise the same checking routines on artificial
   cells. Verify derivatives of 2+sr+i(s−r) at all
   nodes for all four degree pairs, including the
   mixed derivative, within the above bounds plus
   an allowance for sampling the artificial field.
   One convenient choice is to take dyadic s_i
   and r_j within one unit, floor their product,
   and compare the results to the expected first
   and mixed derivatives. Allow 2⁴² units here.
   Repeat the invisible cubic of 349 at each
   degree. Its T_cub is 1/4. Require agreement
   within the stated allowance.
3. Accept matching artificial faces including
   the seam. Reject a one-unit change on each
   incoming edge in turn, a wrong corner, a
   corrupted launch diagonal, wrong degree or
   cell index, an out-of-range sample, truncated
   input and an unexpected trailing byte. Test
   that all degree choices repeat after 288
   layers, including negative interval indices
   below −288. Include the actual mixed cells.
4. On the Python side require rejection of a
   changed terminal vertex, a disk covering zero,
   a manufactured excessive residual in the
   first interval and a failed energy comparison.
   Check exact winding with a square in both
   orientations, a path through the origin that
   must be rejected, and a loop missing the
   origin. Include vertices on the counting ray.

A failed control, unresolved rounding, overflow or
mismatch leaves the affected result open. If the
numeric bounds fail despite successful verification
of the raw diagnostics, report the failed bounds
and keep the measurements separate from them.
There is no fallback change of degree or time
in this study. All physical conclusions are for
the two specified periodic launches.
