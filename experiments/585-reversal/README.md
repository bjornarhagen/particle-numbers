# 585 · Can flight reverse the energy record?

**Yes. At a common launch and release
where three incoming integrals agree,
there is a delay at which the receiver
energies agree exactly too.** This is a
computer-assisted existence result under
the arithmetic assumptions of [569](../569-certificate/)
and [575](../575-enclosure/). It concerns
a short, switched interaction and a
particular launch family. It does not
identify the two wave profiles.

The two inputs differ in one sign.
In [575](../575-enclosure/) they can
give exactly the same carrier energy,
momentum and charge at the same release
time. [582](../582-quartic/) proves
that a fresh receiver can still record
which sign went in. It covers short
delays before contact. The numerical
[581](../581-output/) comparison
suggested that waiting much longer
could reverse the order of the two
receiver energies.

The [plan](PLAN.md) is to enclose a
set of free carriers that contains
such an exact collision. Observe them
at common times T. For each T we can
start a new interaction at T itself
and compare what that receiver keeps.
Every T describes a separate experiment
starting from the same launch.

Write s for position. At contact use
X(T)=∫|v(s,T)|⁴ ds. For the new
[receiver and switch protocol](../582-quartic/README.md#the-experiment)
put C=1 at rest and couple it over
the whole ring in place of the earlier
signal. After duration h disconnect
the interaction. At that instant set

    E_C = ∫ [(C_t²+C_s²)/2+(1−C²)²/4] ds,
    W = ∫ (1−C²)|v|² ds.

The first is the receiver's isolated
energy and the second the work done
by switching off its interaction.

## An incoming collision in a smaller rectangle

Use the [launch, equations and observables
of 575](../575-enclosure/README.md#what-must-be-equal).
On a ring of length 96, signal u and
carrier v interact until release q. Take
σ=+1 and ρ=±1 with b=11/96, zero shift,
β=.66. Write

    q = 919/64 + θ/16384,   226≤θ≤234,
    α = .7336 + .002x,      −80≤512x≤48.

Here θ counts ticks and the local
polynomial time in 575 is θ/256.
This rectangle contains the numerical
estimate of [574](../574-coincidence/).
We test it directly. We do not assume
that the larger rectangle in 575 had
a unique zero.

As before set R=(E,P)/|Q| for carrier
energy, momentum and charge. The
charge is independent of the signs
and both settings. All three integrals
stay constant in free flight. To test
for an exact collision, form the loop
of R₊−R₋ around the new rectangle in
coordinates (q,x). The [perimeter
table](tests.csv) follows integer θ
and 512x in counterclockwise order.
Round each component of each R to
10⁻¹⁰ before differencing.

Apply [575's residual and readout
argument](../575-enclosure/README.md#from-a-field-bound-to-a-boundary-loop)
to the same coupled time slab. The
code checks energy norm error below
4·10⁻⁸ throughout, giving Euclidean
vector error below 2·10⁻⁶ per sign.
The fixed-q edges use the same
candidate amplitude derivative bound
on this slab with 1/512 spacing,
checked to give chord error below
1.2·10⁻⁷. Along the fixed-x edges,
the true R has second derivative norm
at most 250. Indeed each observed A
is below 2.49 and |A′|≤9A keeps A
below 2.5 throughout. The resulting
chord error is at most
250/(8·16384²)<1.2·10⁻⁷. The total
boundary error for both signs is thus
below **.0000043**, including two
additional last-place units per
coordinate for replay comparisons.

The [driver](reversal.py) and
[checker](check.py) use exact integer
or rational geometry on this polygon.
One counts horizontal-ray crossings,
the other vertical-ray crossings.
Both include perpendicular projections
inside segments when testing clearance.
By the [winding argument of 566](../566-invariants/README.md#why-a-turn-around-zero-implies-a-collision),
nonzero winding with clearance exceeding
the above error forces a zero inside.

The computed winding was **+1** with
clearance above **.00000673**, passing
the test. Thus some common preparation
and release with equal E,P,Q lies in

    .7332875 < α < .7337875,
    14.3731689453125 < q < 14.3736572265625.

## The set of possible free waves

For each product cover the parameter
rectangle with 16 cells. Each has
width 2 in θ and 32 in 512x. Represent
the cell by **its latest q and middle x**.
Denote the representative by (b₀,x₀).
At time b₀, all the true waves represented
by that cell have been released. The
following estimates bound their distance
to one numerical state at that instant.

For a position and velocity error (e,p)
use the fixed norm

    Rλ² = ‖p‖₂² + ‖e_s‖₂² + λ²‖e‖₂²,
    λ=9/8.

As in [569](../569-certificate/README.md#how-the-residual-bounds-the-true-wave),
the periodic variation inequality gives
sup |e|≤Rλ. For the free equation

    v_tt − v_ss = f(v) = −v−16|v|²v,

the eigenvalues of −Df are 1+16|v|²
and 1+48|v|² on the two real components.
If both waves have modulus bounded by
V the segment between them does too.
When one wave has an extra forcing or
residual of L² norm at most B,

    Rλ′ ≤ g Rλ + B,
    g = max(λ²−1, 1+48V²−λ²)/(2λ).

This follows by differentiating Rλ²,
integrating the spatial term by parts
and bounding the symmetric matrix
Df+λ²I along the line segment.

### Time spread costs only the missing interaction

Compare the true wave released at q
with another wave at the **same x**
still coupled through b₀. They agree
at q. For their difference up to b₀
use the free equation plus the extra
force on the still coupled trajectory

    F = 2(1−|u|²)v.

This compares the carriers at equal
absolute times. Charging the full motion
of the carrier would also charge the
motion that the two trajectories share.

The coupled |v| is below .2 by 575.
For the released wave E<.2. By
[582's estimate for the free stage](../582-quartic/README.md#keeping-both-fields-bounded),
|v| stays below .25 for at least 1/512,
longer than the 1/8192 needed here.
Thus g<2 and exp(g/8192)<1.001.
The energy norm difference at b₀
is at most 1.001 B_F/8192 for any
uniform bound B_F on ‖F‖₂.

To obtain B_F the driver uses the
[575 coefficient bounds](../575-enclosure/README.md#bounding-the-coefficients)
on the coupled polynomial over the whole
slab. At x=−.2 take the starting |u|
extrema and extend them by the time
coefficient maxima and spatial chord
allowances. Subtract half the maximum
adjacent difference for the lower
bound. Extend both limits by 1.2 times
the sum of the positive degree amplitude
coefficient bounds on u, since
|xᵏ−(−.2)ᵏ|≤1.2 throughout [−1,1].
For v use the corresponding sum of
spatial L² norms instead of maxima.
Add 10⁻⁶ slack for the coupled field
error, low parts and arithmetic. With
the resulting m≤|u|≤M, ‖v‖₂≤S, use

    B_F = 2S [max(M²−1,1−m²)+10⁻⁹].

### Amplitude spread at the common time

For the still coupled carrier compare
the 575 interpolant at x and x₀.
Write pₖ for its computed xᵏ coefficient
and eₖ for the T-norm error of that
coefficient as in 575. Here T(a) is
the sum of spatial L² norms of the
time coefficients of a. In this section
use z for the normalized slab time
θ/256. With d=96/3073 and D the first
backward difference divided by two,

    ‖a_s‖₂ ≤ (π/d) ‖Da‖₂ < 101 ‖Da‖₂

for nonconstant spatial interpolants,
since |ξ|≤π|sin(ξ/2)| on [−π,π].
Both norms vanish on constants. Bound
the amplitude derivative in Rλ by

    Sₓ = Σₖ₌₁⁵ k √(Lₖ²+Gₖ²+Jₖ²),
    Lₖ = λ(T(pₖ)+eₖ),
    Gₖ = 101(T(Dpₖ)+eₖ),
    Jₖ = 64 T(∂z pₖ)+768 eₖ.

The velocity weight on any one time
coefficient is at most 64·12. The
first difference contracts existing
errors. Its rounding is covered by
the positive reduction guard, and
we add 10⁻¹² to the final slope.
The maximum change in x from the
representative is 1/32.

At x₀ start the free candidate from
the computed detector and velocity
at b₀. The energy norm cost of forming
this pair is below 10⁻⁸ by the Horner
and Lagrange bounds of 575, including
the omitted low array. The position
error costs a factor below 102 for
the spatial derivative and mass.
Converting the 575 energy norm bound
to Rλ costs at most λ, since its mass
was at least one. Altogether use

    r_start = λ·4·10⁻⁸ + 10⁻⁸ + Sₓ/32 + 1.001 B_F/8192.

## Checking free evolution

Run one approximate trajectory per
cell and sign. Keep 569's trigonometric
interpolants and split high and low
arrays for the two real components
of v. Each candidate starts at b₀
and uses full steps of length 1/64.
The observation times are

    T = k/64,    k=920,…,1152.

If the latest release in the cell
has tick j, these times have normalized
phase 1−j/256 in successive free steps.
Each trajectory thus uses the original
full-step jump formula. Only its
evaluation at T occurs partway through
a step.

### Residual and growth

For each step write y=Σ aᵢ zⁱ for
the time polynomial of degree 12,
0≤z≤1. Take a₀ from the split initial
value and a₁ from the velocity divided
by 64. For the next coefficients use
the computed Laplacian and the time
coefficients of

    (−1−16 |y|²)y

to approximate 4096(i+1)(i+2)aᵢ₊₂
for i≤10. The proof concerns the
actual stored polynomial, including
its low part in a₀. Here are the
defect terms in free_slab. The driver
uses [569's binary64 assumptions](../569-certificate/README.md#what-the-computation-assumes)
and its guards on positive sums.

1. Sum the [569 spatial error](../569-certificate/README.md#the-laplacian)
   for every coefficient, including
   roundoff of the normalized differences,
   the eleven weighting terms and the
   series tail. The code calls the
   original spatial routine on the
   two components. Summing computed
   Laplacian norms with these errors
   also bounds T(y_ss).
2. The same routine gives H₄,H₈ bounding
   the norm of modes above N/4,N/8
   respectively, summed over coefficients.
   We check H₄<10⁻⁸, 6H₈<10⁻⁴.
   Apply [569's folding argument](../569-certificate/README.md#cubic-aliasing)
   with the upper bound
   1.733(12H₄+128·6H₈²).
   The free cubic has trilinear norm
   16. Its Jacobian norm on the fields
   with these small tails removed stays
   below 12 by the .2 check below.
3. Charge the computed Laplacian at
   degrees 11 and 12, and the positive
   majorant of the nodal force at
   degrees 11 through 36. In 569's
   envelope routine the argument for
   u−1 is zero. This includes the
   required absolute majorant for
   v+16|v|²v and an extra nonnegative
   2|v|² contribution. The majorant
   uses the high part only.
4. As in [569](../569-certificate/README.md#driver-defect)
   allow 4ε times the sum of computed
   force and Laplacian norms for each
   coefficient formed by the recurrence.
   For force arithmetic take S the sum
   of the coefficient norms and U the
   sum of their nodal maxima, both
   without the low part. The absolute
   products cost at most (1+16U²)S in
   summed norms. Charge 56ε times this
   amount for two convolutions of up
   to 13 terms per coefficient. Also
   add 12 times the omitted low norm
   to cover its effect on the force
   at every z. Here ε=1.12·10⁻¹⁶.

For candidate y, assume an energy
error tube Rλ≤.001 up to first exit.
The driver bounds the true and candidate
moduli and norms by

    V = U + 6d² T(y_ss)/8 + .001 + 10⁻⁸,
    L = S + .001 + 10⁻⁸.

The spatial term is the chord estimate
of 575. Each low part has norm below
10⁻¹² and hence supremum below 6·10⁻¹².
The tube and slack cover this part,
arithmetic and also the separate
comparisons to the truncated candidate
used below. We require V<.2 and L<.35.
In particular the supremum check
needed for a later contact is made
again on every free slab.

Let B be the sum of the four defect
allowances and g the free growth bound
above, including 10⁻¹⁰ slack in the
numerator. With w=g/64, we propagate

    r_next = (r_start + B/64) [1+w+w²/(2(1−w/3))].

The factor bounds exp(w) for 0≤w<1
by the series majorant in 569. Positive
arithmetic uses a relative 10⁻⁷ guard.
The result bounds the entire step.
Before continuing add the original
[split-array jump estimate](../569-certificate/README.md#jumps)
with its mass allowance 3≥λ. No mass
change is needed. Staying strictly
inside the tube on every step rules
out a first exit for any cell member.

### Fourth moment and finite contact

At each T evaluate the high polynomial
by Horner's rule at the stated phase
and compute its grid fourth moment.
We use

    |X_true−X_grid| ≤ 4V²L r_next/λ + 5·10⁻⁹.

The first term is the L² Lipschitz
bound of [582](../582-quartic/README.md#spatial-quadrature)
on the true-to-candidate segment.
For quadrature remove frequencies above
N/4 from the candidate. The retained
quartic has degree below N and therefore
integrates exactly on the grid. Charge
4V²L·2·10⁻⁸ for removal in both norms.
This use of V,L is valid since the
candidate changes by at most 6·10⁻⁸
pointwise, inside the .001 enlargement.
Omitting the low array and evaluating
by Horner's rule cost less than
10⁻¹²+30εS in L². The positive sum
of 3073 quartics costs below 10⁻⁹
in absolute error even allowing 10,000
roundings per term and final interval
rounding to units of 10⁻¹², including
the two last-place units permitted in
replays of the controls. All these
terms fit within the 5·10⁻⁹ allowance.

Merge the intervals over the 16 cells
for each product separately. For the
fresh receiver use h=2⁻¹⁶ and start
contact at T. With this time as the
origin, [582's short-interaction proof](../582-quartic/README.md#a-finite-contact-estimate)
applies with its additional delay set
to zero. The carrier still has E<.2,
and the new check gives |v(T)|<.2.
For η=.6h+h² the normalized receiver
energy and external switch-off work
both differ from X(T) by at most

    2√X(T) η + η² + h²/4.

We round the square root upward as in
582. The allowance increases with h,
so the same intervals hold for every
fixed shorter positive duration with
its own normalization.

## What the bounds imply

The [controls](controls.csv) give
signed separations. A positive value
is a guaranteed lower bound on the
matching result minus the opposite
one. A negative value bounds that
difference from above. Zero indicates
unresolved order. The last column
applies both to E_C/(2h²) and to
W/(2h²). All entries below are in
units of 10⁻⁶ except time.

| Contact time T | X gap | Normalized energy gap |
| ---: | ---: | ---: |
| 14.375 | +12.402588 | +11.899749 |
| 15.218750 | +.645483 | +.167551 |
| 15.234375 | unresolved | unresolved |
| 15.250000 | unresolved | unresolved |
| 15.265625 | −.576881 | −.099716 |
| 18 | −6.682124 | −6.227123 |

The reversal holds over the entire
small rectangle, including an exact
collision. The pre-contact flight
matters. A receiver that reports
matching for higher energy at the
first T would have the wrong orientation
at the last T. At h=2⁻¹⁶ the last
absolute energy separation is only
guaranteed above 2.89·10⁻¹⁵. Applying
the same short coupling at a chosen T
requires timing and energy resolution.
Once separated, the receiver energy
stays constant in free evolution.

### Exact ties by continuity

Fix one of the common (q,α) pairs
from the winding proof. E,P,Q of
the carrier stay matched until it
contacts the fresh receiver. The
carrier state varies continuously
with T in the energy norm. Hence X
is continuous by the quartic estimate.
The same holds for the energy of the
receiver at the end of any fixed short
contact. Indeed for two nearby start
times, initialize C identically and
compare the two coupled solutions in
their own elapsed times. On bounded
fields the cubic forces are Lipschitz.
The [coupled energy inequality](../569-certificate/README.md#how-the-residual-bounds-the-true-wave)
with zero defect bounds the final state
difference by a finite multiple of the
initial difference. The energy and
switch-work integrals are continuous
in that state.

By the intermediate value theorem the
open interval **15.21875<T<15.265625**
contains

* a T with equal fourth moments X,
* for every fixed 0<h≤2⁻¹⁶, a T
  giving equal E_C after separation,
* for each such h, a T giving equal
  switch-off work W.

These times may differ. Each uses the
same release and the same schedule for
both signs. In particular the second
tie means the three incoming integrals
and the final receiver energy together
cannot always decide the product. The
switch can still do different work, and
other observables may distinguish the
inputs. As in [582](../582-quartic/README.md#work-and-the-fourth-moment),
the external switch supplies the leading
receiver energy. No coincidence of
the whole fields or all these observables
at once has been proved. The two
unresolved rows also give no count
of roots between sampled times.

## Checking the computation

The checker replays the shared energy
certificate using 16 cells and 233
free steps per sign. It also checks
the boundary winding independently,
recomputes the signed gaps and verifies
the rounding of the receiver bounds
with rational arithmetic.

The main estimates below are rounded
up. The final three columns are maxima
over all free steps and cells. Growth
g stayed below .119 per unit time.

| Product | Sₓ | B_F | Starting radius | Defect | Radius | X allowance per cell |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| +1 | .000318 | .17432 | .00003127 | 3.81·10⁻¹³ | .00004806 | 2.55·10⁻⁷ |
| −1 | .000435 | .17403 | .00003490 | 3.76·10⁻¹³ | .00005364 | 3.07·10⁻⁷ |

A separate finite difference run uses
the central release θ=230, 512x=−16.
It uses [566's scaled equation](../566-invariants/check.py)
at 24 sites per unit and 512 steps
per time unit up to the beginning of
the release slab. It then uses physical
fields with [582's RK4 step](../582-quartic/check.py),
including partial steps at release,
and a new short interaction on a copy
at each T. The numerical X, E_C/(2h²)
and W/(2h²) provide challenges to the
enclosures. All three readings stayed
inside with distance to the nearer
interval endpoint above 2.13·10⁻⁷
for matching and 2.37·10⁻⁷ for opposite
signs. That central parameter pair need
not itself be an exact collision.

    python run.py 585
    python -B experiments/585-reversal/check.py --details
