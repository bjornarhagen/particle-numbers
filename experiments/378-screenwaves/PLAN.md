# 378 · Can two short movies hide a turn in just 72 blocks?

[358](../358-pairs/) proves that two movies
can have identical laws even when one wave
keeps a turn and the other loses it. The
sufficient number of blocks there exceeds
10³⁶. Here we will search for a candidate
at **72 blocks**. We also predict exact best
scores for three local observations, including
adaptive settings.

The observation results below concern the
continuous wave. The search for a different
turn count is numerical, at one finite time.
Even agreement of every grid leaves permanence
and the actual continuous winding open. A
candidate could later be tested by the full
[diamond calculation of 351](../351-pulses/).
No pilot calculations or input tables.

## The 48 paired launches

Use the same damped equation on the ring
of length 8π,

    u_tt+u_t/2=u_xx+(1−|u|²)u,      u(0)=1,    u_t(0)=i w.

Divide the ring into 72 blocks of width
H=π/9. In a marked block put one pulse
across its central half. For local coordinate
y running from 0 to 1 in this half, use

    z=2 min(y,1−y),    φ=z³(10−15z+6z²).

Use zero outside it and in unmarked blocks.
Call the resulting function Φ. Take

    w=a(8Φ−1),         a=6,5,4,3.

Each mask has 36 marks. The pulse has integral
1/2 in y. The mean velocity before multiplying
by i is a on a mark and −a elsewhere, with
mean zero on the ring. Both inputs of each
pair have the same distribution of velocities,
including the mass at −a. By integrating the
square as in 358, each has launch energy

    4π a² [16(181/462)−1].

All joins have two continuous derivatives.
The rising and falling halves of each pulse
each occupy one quarter of a block. Thus
their edges fit the 288 intervals of 351.

### Round one density and send the same bits both ways

Use N=24 in [358's construction](../358-pairs/PLAN.md#choose-the-shifts-before-rounding-to-bits).
For the unique root t in (1/2,1) of
16t³=3(3−t²)² put

    β=2 atan t,       U_j=2+exp(i jβ),
    A₁=−2i/conj(U₁),      A₂=1/conj(U₂),
    p(x)=1/2+Re[A₁exp(ix/4)+A₂exp(ix/2)]/4.

Divide the ring into 24 cells of width 3H.
For j=0,…,24 let P_j be the integral of p
through j cells divided by the cell width.
Equivalently with Z=exp(iπ/12) we have

    P_j=j/2 + (3/π) Im[A₁(Z^j−1)+A₂(Z^(2j)−1)/2].

For l=0,1,2,3 in order use the bits

    b_j=⌊P_{j+1}+l/4⌋−⌊P_j+l/4⌋,          0≤j<24.

The endpoints P₀=0 and P₂₄=12 are exact.
By 358, 0<p<1, so each word has 12 ones.
For each l take d=17,14,20 in that order
and form the following sets modulo 72,

    A={0,1,d},      B={3j : b_j=1},
    C=A+B,          D=(−A)+B.

Each sum is disjoint across the three shifts
by their different residues modulo three.
Order the 12 mask pairs by l then d as given,
and the 48 cases by pair then a as given.
Number both lists from one.

Case one is the unmodified 358 prescription
with M=1. Indeed t>9/10 by substitution, so
π/2−2/19<β<π/2 by the angle subtraction
formula and atan x<x for x>0. This gives
2+3⌊24β/(2π)−1/6⌋=17. The other cases vary
the rounding, the third shift by one cell,
or the strength of the push.

## Exactly what three short movies can show

Choose C or D by a fair coin and hide the
origin uniformly on the ring as in 358.
The observer knows the pair, strength and
orientations. Allow a movie of the full
field and velocity with all its incoming
signals from one launch interval of width
H/2=π/18. For example watch an interval
of width π/36 through time π/72 or one
point through time π/36. Also allow exact
velocity on a launch interval of width H/2.
An observation is positioned relative to
the common origin. Each setting may depend
measurably on all preceding movies and on
an independent random seed.

For either word, a launch interval of this
width centered in block j can meet active
support only in j. Finite propagation speed
as in [358](../358-pairs/PLAN.md#why-any-two-movies-agree-in-law)
therefore makes each movie a function of
one bit and the position within the block.
The two words have identical ordered pair
counts at every spacing. Indeed the counts
of differences of marks are the convolution
of those of A and B, unchanged by reversing A.
Totals of ones determine the other three
counts. By the same argument as 358 every
one- or two-movie rule has score 1/2. Both
waves also have identical initial frequency
powers, since the Fourier powers of a word
are determined by these difference counts
and the pulse shape is common.

### A sharp adaptive bound

For integer offsets 0,i,j let Δ(i,j) be
the number of origins among 72 block indices
giving the three bits 111 under C minus the
same number under D. Write

    J=max |Δ(i,j)|,          0≤i,j<72.

At these offsets the differences for all eight
bit triples are Δ up to sign. Indeed summing
over any one bit gives zero by the ordered
pair counts. Flipping one bit therefore
negates the difference. This also handles
repeated offsets.

Give the observer the sub-block position at
the first center and fix any independent seed.
The first block index is still uniform. Allow
the observer to ask for the actual bit at
each of the three centers. This supplies all
three movies since all later positions within
a block are known once the offsets are chosen.
The decision tree has at most eight leaves,
padding with ignored bits if necessary.
At each leaf the centers are fixed, hence so
are the two integer block offsets and the
requested three bits. Its probability difference
in absolute value is at most J/72.

For two laws with equal prior weight the best
score on the leaves is 1/2 plus one quarter
of the sum of absolute probability differences,
by choosing the likelier law at each leaf.
We have proved an upper bound 1/2+J/36, even
with the extra information. It is attained
without that information. Use the maximizing
fixed offsets in whole blocks. On a launch
interval of width H/2 report a mark when any
velocity component along i exceeds −a. This
identifies the center bit except at block
boundaries of probability zero. Choose the
likelier law for each triple. All eight
differences have the maximal magnitude.

With **three point readings of velocity at
launch** the sharp score is 1/2+J/72. Indeed
the first point falls outside all possible
pulses with probability 1/2. Even given its
position within the block only two bits can
then be learned, giving score 1/2. On the
other half apply the preceding bound. The
same fixed offsets attain the result since
the common inactive half gives the same
all-unmarked report in both laws, halving
every probability difference.

### Exact mask checks

In `masks.csv` save 12 rows in order giving
pair index, l,d, the 24 original bits, C,D as
72-bit strings, flags for equality under a
cyclic shift and under a reflected shift,
then i,j,Δ at the lexicographically first
maximizing pair, and the two best scores
as reduced fractions. Use increasing block
indices from zero and flags 0,1. Compare
every ordered pair count and every triple
offset. Predict all 12 pairs avoid both
symmetries, and every best three-movie score
strictly exceeds 55%.

Use integer and rational intervals with at
least 128 fractional bits for mask choices.
Round any bounded-precision endpoints outwards
and tighten uncertain comparisons. Solve for
t by bisection with exact signs. Express
exp(iβ) as (1−t²+2it)/(1+t²). For the driver
use Z with real and imaginary parts
(√6±√2)/4, integer square roots and
π/4=4 atan(1/5)−atan(1/239). In the checker
use half angles from cos(π/6)=√3/2,
bisection for roots, and
π/4=atan(1/2)+atan(1/3). Use the alternating
series with the next omitted term for atan.
After handling the two exact endpoints require
strict enclosure within each floor interval.
The driver uses the cumulative formula above.
The checker integrates successive cells before
adding. Compare triples by bit intersections
for 111 in the driver and full eight-bin counts
in the checker. Check the energy expression
using the first two pulse integrals.

## Search at the same physical time on every grid

Use q spatial intervals per block, spacing
h=H/q, step δ=h/2 and time T=7π. The checkpoint
is exactly tick 126q. Take the nodes x_j=jh
on the ring at even ticks. Use periodic indexing
and write F(u)=(1−|u|²)u. The two methods use
the transported part from [171](../171-split/PLAN.md#replacing-the-fast-transport),

    Z(t,x) = i exp(−t/4) [P(x+t)−P(x−t)]/2,

where P is a periodic primitive of w. For
the rising half of a pulse in local slot
coordinate y, its integral from zero is

    (5z⁴/2−3z⁵+z⁶)/2,      z=2y.

For the falling half subtract the corresponding
integral from the other end from 1/2. Scale
by the slot width and include the baseline.
Only points on the half mesh are needed.

**D, characteristic.** Shift the spatial grid
to the right by h/2 on odd ticks. Start at
one and set the first odd layer to 1+Z(δ,x).
Use ρ=exp(−δ/4). Given m, the average of
the two neighboring values at the preceding
tick, and v at the same spatial point two
ticks back, take

    u_new=(1+ρ²)m−ρ²v+δ²ρ F(m).

This is the [diamond update of 171](../171-split/PLAN.md#characteristic-update).
The initial pulse is integrated along the
incoming interval. The reaction is approximated.

**Z, centered remainder.** Keep the unshifted
nodes at every tick. Write u=1+Z+Y. In the
equation for Y the reaction is F(u)+Z/16.
Start with Y=0 at ticks −1 and 0. Use

    (1+g)Y_new=2Y−(1−g)Y_old
              +(Y_left−2Y+Y_right)/4+δ²[F(u)+Z/16],
    g=δ/4.

Evaluate Z directly at the current tick.
Both starts are consistent with zero initial
displacement and velocity in the remainder.
The two methods have different errors in
propagating the nonlinear response.

### Checkpoint diagnostics

For the full polygon at T record its winding,
minimum distance of a chord to zero and
the following **approximate** energy,

    h Σ_j [ (|v_j|²+|d_j|²)/2 + (1−|u_j|²)²/4 ],
    d_j=(u_{j+1}−u_j)/h,       v_j=[u_j(T+h)−u_j(T−h)]/(2h).

Use two extra ticks beyond T. The time difference
can miss fast energy. The barrier .939 of 351
applies to the actual continuous energy. A
smaller number here can only suggest where
to attempt that proof.

For a control use the two exact inputs from
[351](../351-pulses/PLAN.md#exact-launches-and-the-barrier).
Their common 72-bit mask in groups of eight is

    00010010 01010010 10010010 01000100 00100010
    00010000 10000000 00000000 10000001

Use one then two equal slots per **whole**
marked block with w=27Φ−3, the same pulse
shape within each slot and zero Φ elsewhere.
This separate pair is case zero, with labels
C and D in that order. Here the two exact
continuum counts are known to be 0 and −1.
These controls are independent of the movie
claims about the 48 cases.

### Decide what to refine before scoring

Run D at q=8,16 on cases 1 through 48. A
target pair of windings has absolute values
0 and 1 in either order. Call a measured wave
clear if its chord distance is above .80
and its energy estimate below .90. Use the
following tiers, taking the first that applies.

1. A target pair at both resolutions with
   the same signed winding for each label and
   all four measurements clear.
2. A target pair at q=16 with both measurements
   clear.
3. Any target pair at q=16.
4. Different signed counts at q=16.
5. All remaining cases.

If the two masks are related by a shift or
reflected shift use a separate tier 6 regardless
of the counts. Order by increasing tier,
breaking ties by increasing case number. Keep
the first four cases. This ranking uses only
the coarse calculation. Always retain the
control as well.

For case zero then the four selected cases
in rank order, compute both methods at q=32
and 64. Compare each terminal field to D
at q=64 on all nodes of the field being
compared, without rotations. Record the
maximum absolute difference. A candidate for
later continuum verification must be outside
tier 6, give the same signed target pair on
**all four refined runs**, have every refined
measurement clear, and have both Z fields at
q=64 within .05 of D at that resolution.
If several pass, prefer the first in rank order.
No later change to the menu or refinement
rule enters this study.

### Evidence and forecasts

* In `screen.csv` nest case 1,…,48, then
  q=8,16, then label 0,1 for C,D. Save case,
  mask pair number, a,q,label, winding, chord
  distance, energy, tier and rank among all
  48, starting at one. Require 192 rows.
* In `refine.csv` use rank 0,…,4 with rank
  zero for the control. Within each rank
  nest method D,Z, then q=32,64, then label
  0,1. Save rank, case, method, q, label,
  winding, chord distance, energy, maximum
  field difference and a 0 or 1 for the
  candidate test of that pair. Use zero for
  the control flag. Require 40 rows.

Require the known counts in every refined
control run. Predict all eight refined control
measurements clear. Predict the following
for the new launches.

* At q=16 the original 358 case gives 0 and
  −1 in that order. At least four cases are
  in tier 1.
* At least one selected case passes the
  candidate test. Predict every tier 1 case
  among the selected four keeps both of its
  signed counts on all refined runs.
* For each selected label, predict the
  discrepancy between Z and the reference D
  decreases strictly from q=32 to 64.

### Independent numerical checks

Use standard Python and C++17 for the driver.
Compile `waves.cpp` using `CXX` or `c++` with
`-std=c++17 -O3 -pipe` and no fast math.
Reserve the local executable name
`particle-numbers-378-screenwaves-solve`
exclusively and remove it on exit. Use
double precision and compute primitive values
by prefix sums at block boundaries plus
within-block integrals. Count winding by
signed ray crossings and project the origin
onto each closed chord for its distance.

In the checker use NumPy double precision.
Sum the exact half-mesh interval contributions
to the primitive with cumulative sums. Rebuild
the two time updates independently. Count by
summing principal angle increments and rounding
the turns to the nearest integer, requiring an
error below 10⁻⁶ turn from that integer. For
chords test whether the perpendicular foot
is inside and use the triangle area formula
there. Else use the nearer endpoint.

Store floating diagnostics with at least 15
significant digits. Require finite values,
positive chord distances above 10⁻⁶ and
nonnegative energies and differences. Compare
every field in order, exactly for all discrete
fields and to absolute error at most 10⁻⁶
for floating diagnostics. Compare the tier,
rank, selection, candidate flags and forecast
results from the independent computations.
Keep every miss, including equality on a
strict forecast. Any unresolved comparison
or disagreement leaves the affected result
open. Each pass costs about 1.2 billion
point updates. No full trajectories need
to be saved.
