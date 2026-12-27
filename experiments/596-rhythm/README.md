# 596 · When can three synchronized waves keep time?

**Three identical waves can oscillate
together forever. The longer the ring,
the smaller the amplitude needed for
a spatial perturbation to grow.** The
threshold is exact for the linearized
equations. Even below it a small change
of amplitude changes the clock rate.
One can also protect the signs of all
three waves while a perturbation grows.

## A positive rhythm

Use the [590 triangle](../590-echo/)
with **constant** coupling k=1/4 on
all three edges and ring length L.
Write U_i=1−y_i² for three real
fields and take

    V = Σ U_i²/4 − k Σ_{i<j} U_i U_j/2,
    y_i,tt − y_i,ss = y_i (U_i − k Σ_{j≠i} U_j).

The integral of V plus the kinetic
and gradient energies is conserved.
There is no switched source. For
spatially constant y_i=q all three
equations become

    q″ = λ q(1−q²),    λ=1−2k=1/2.

For 0<m<1 define

    A² = 2/(2−m),    B² = λ/(2−m),
    q(t) = A dn(Bt|m),     r = m/(2−m).

Here m is the elliptic parameter.
The [Jacobi equation](https://dlmf.nist.gov/22.13)
for dn is d″=(2−m)d−2d³, giving
the required orbit from q=A at rest.
Equivalently introduce angle θ by

    q² = 1+r cos(2θ),   θ′ = q/2,   θ(0)=0.

Then q′=−r sin(2θ)/2. Differentiation
directly checks the equation without
elliptic functions. The motion stays
between √(1−r) and √(1+r). Its period
is

    T(r) = 2 ∫₀^π [1+r cos(2θ)]^(−1/2) dθ.

T(0)=2π is the limiting small-amplitude
period. T′(0)=0 and T″(r)>0 by
differentiating under the integral.
Thus periods increase strictly.
T diverges as r approaches 1 because
the limiting integrand behaves like
1/|θ−π/2| near its middle.

This phase can tell time modulo T.
The same state recurs after every
cycle, so no function of that state
alone can count completed cycles.
With no damping the family does not
select a unique rate. An arbitrarily
close orbit with slightly different
period eventually slips out of phase.

## Perturbations

For spatial mode j≥0 write κ=2πj/L.
At the synchronized state the force
Jacobian has diagonal λ−(λ+2)q²
and off-diagonal 2kq². For an
amplitude z of this spatial mode
the variational equation splits into

    z″ + (κ²−λ+c q²) z = 0.

| Field direction | c | Lamé order n |
| --- | ---: | ---: |
| All equal, longitudinal | 3/2 | 2 |
| Sum zero, transverse | 3 | 3 |

The transverse equation acts twice.
For j>0 the spatial sine and cosine
also have the same equation. A growing
longitudinal wave can spoil a uniform
rhythm while the three fields still
agree locally. A growing transverse
wave can split the field values.

With u=Bt the equation becomes

    −z_uu + n(n+1)m sn²(u|m) z = H z,
    H = n(n+1) − (2−m) + 2(2−m)κ².

Indeed dn²=1−m sn² and c A²/B²
equals 6 or 12. The coefficient is
periodic with the same period as q
when expressed in physical time.

### Which intervals can grow?

Use the [Lamé eigenvalue ordering](https://dlmf.nist.gov/29.3)
and [stability theorem](https://dlmf.nist.gov/29.9)
for integer order. Write aᵢ,bᵢ for
the two lists at the given n. Above
the last upper edge aₙ all solutions
are bounded. The last interval where
some solution is unbounded is
[bₙ,aₙ]. Earlier gaps are below bₙ.
We need only these two last edges.

Here is a direct computation using
the [polynomial types](https://dlmf.nist.gov/29.12).
See also [Maier on Lamé bands](https://arxiv.org/abs/math-ph/0309005).
Write x=sn(u|m), c=cn(u|m) in the
following display. Restrict the left
side operator to the indicated bases.
The columns give its action on the
successive basis elements.

| n | Basis | Matrix rows | Upper eigenvalue |
| --- | --- | --- | --- |
| 2 | 1, x² | (0,−2), (6m,4+4m) | a₂=2+2m+2√(1−m+m²) |
| 3 | c, cx² | (1,−2), (10m,9+4m) | b₃=5+2m+2√(4−m+m²) |
| 3 | x, x³ | (1+m,−6), (10m,9+9m) | a₃=5+5m+2√(4−7m+4m²) |

These follow from x′²=(1−x²)(1−mx²),
x″=−(1+m)x+2mx³ and c″=(2mx²−1)c.
For n=2 the remaining edge b₂=4+m
has eigenfunction xc, proportional
to the time derivative of q.

Over a period the mode matrix has
determinant one by the Wronskian.
By [Floquet theory](https://dlmf.nist.gov/28.29)
the interior of the last gap gives
exponential growth in one direction.
Indeed |trace|<2 would make all
solutions bounded, and |trace|=2
would require a periodic or antiperiodic
eigenvalue inside the gap. There is
none by interlacing. At each gap edge
there is such an eigenvalue and also
an unbounded solution, forcing a size
two Jordan block and linear growth.
This distinction matters for clocks.

### Exact thresholds

For n=2, H=4+m+2(2−m)κ²≥b₂. The
uniform mode stays at b₂. Its phase
shift solution is q′. Differentiating
the family with respect to r gives
another solution satisfying

    q_r(t+NT) = q_r(t) − N T′(r) q′(t).

This explains the linear drift.
For j>0, H<a₂ exactly when

    3m² > 4(2−m)² κ²(1+κ²).

For n=3, H≥10+m>b₃ since
√(4−m+m²)≤2 and m<1. Comparing H
to a₃ gives exponential growth when

    12m−9 > 4(2−m)(5−4m)κ² + 4(2−m)²κ⁴.

Both comparisons square positive
quantities, so neither introduces
extra roots. Equality gives the upper
edge in each case. The two left minus
right differences increase strictly
in m. At m=1 both limits equal
3−4κ²−4κ⁴. Therefore modes with
κ≥1/√2 never grow exponentially.
Below that cutoff there is one onset
for each branch except n=2,j=0.
For each positive j the longitudinal
inequality becomes true first. Its
left minus right side exceeds the
transverse counterpart by

    3(1−m)(3−m) + 12(2−m)(1−m)κ².

Thus spatial growth first appears
at j=1 if L>2π√2. On any ring
homogeneous transverse growth starts
strictly above m=3/4. At m=3/4 this
mode has linear growth only.

## What energy can protect

The above classification concerns
**individual linearized modes**. It
does not determine stability of every
nonlinear solution. In particular,
a growing variation need not change
the sign of any component.

For the full nonlinear fields write E
for the total energy. The quadratic
form in U has smallest eigenvalue
1/2 before the factor 1/4. For any
one component y this gives

    E ≥ ∫ [y_s²/2 + (1−y²)²/8] ds.

Suppose y has a zero. If |y|≤1/2
everywhere, E≥9L/128. Otherwise
follow both directions around the
ring from that zero until |y| first
reaches 1/2 in each. On those arcs
the integrand is at least
|y_s|(1−y²)/2. The two contributions
sum to at least ∫₀^{1/2}(1−z²) dz
=11/24. Hence for L≥8, E<11/24
prevents any zero. The energy also
controls the gradients and fourth
powers, so the usual [one-dimensional
continuation argument](../569-certificate/README.md#the-continuous-model)
gives smooth solutions at every finite
time for smooth initial data.

On the synchronized orbit E=3Lr²/8.
For L=192 and m=.10 this is 72/361,
below 11/24, while j=1 grows in the
longitudinal variation. At L=96,
m=.20 the energy is 4/9, again below
the barrier with a growing mode.
Small perturbations that keep the
energy below the barrier preserve
all initial signs. Flipping any fixed
subset of signs is a symmetry of
the model, so a readout of squares
alone cannot use these as visible bits.

## Measurements and checks

The [thresholds](controls.csv) bracket
the onset in m in units of 10⁻¹²,
using −1 for no exponential interval.
The first spatial thresholds are

| L | Longitudinal j=1 | Transverse j=1 |
| ---: | ---: | ---: |
| 8 | none | none |
| 96 | .140808940009–.140808940010 | .753543888183–.753543888184 |
| 192 | .072860732276–.072860732277 | .750890805499–.750890805500 |

The [driver](rhythm.py) bisects the
two inequalities using exact fractions
and π=16 atan(1/5)−4 atan(1/239).
The [checker](check.py) uses
π=4[atan(1/2)+atan(1/3)], brackets
the radicals by integer squares and
compares H directly to the edges.
Both identities follow by tangent
addition in the first quadrant.
The alternating series for each
arctangent are bounded by the first
omitted term. The checker also confirms
that the last tested spatial indices
are past the cutoff.

For [tests.csv](tests.csv) m100=100m.
The last three entries use 10⁻⁹ units.
The 560 rows give 404 bounded modes
(kind 0), 132 growing exponentially
(kind 1) and 24 at secular edges
(kind 2), before spatial or transverse
multiplicities. At m=.05 there is
no exponential mode on any of the
three rings. At .10 the only one
is longitudinal j=1 on L=192.
All [predictions](PLAN.md) passed.

For each mode integrate two independent
initial vectors over one period. The
driver uses RK4 with 4096 steps for
the background q and the perturbation
in physical time, with the [arithmetic–
geometric mean formula](https://dlmf.nist.gov/19.8#E5)
for the period. The checker instead
uses θ from 0 to π, multiplying the
first order system by dt/dθ=2/q.
It takes 3072 [fourth-order Magnus
steps](https://arxiv.org/pdf/0810.5488#page=96)
with two Gauss points per step. It
also integrates the period by the
same quadrature.

Maximum discrepancies in period,
trace and determinant were below
4.38·10⁻¹⁰, 5.16·10⁻¹⁰ and
8.86·10⁻¹⁴ respectively. Every edge
had |trace| within 2·10⁻⁷ of two
and a nonzero off-diagonal entry
larger than 10⁻⁶ in modulus in the
checker. Among the remaining rows,
none lay within 2·10⁻⁷ of that
trace boundary. The closest bounded
and exponential cases were both
L=192,n=2,j=1. The absolute trace
was about 6.114·10⁻⁶ below two at
m=.05 and 1.0646·10⁻⁵ above at .10.
These numerical comparisons challenge
the reduction. The inequalities and
threshold brackets decide the modes.

    python run.py 596
    python -B experiments/596-rhythm/check.py --details
