# 575 · A collision at one common release

**Two opposite products give exactly
equal detector energy, momentum and
charge at a common release.** This is a
computer-assisted existence result under
the arithmetic assumptions below. A
local intensity still distinguishes the
two inputs. A short interaction with a
third wave can pass this distinction on.

[574](../574-coincidence/) found a
numerical near match. Both inputs use
the same launch amplitudes, pulse positions,
release time and final observation time.
Only the sign of one pulse changes.
[569](../569-certificate/) allowed the
two release times to differ.

This study uses the rectangle selected
from the earlier estimates, as specified
in the [plan](PLAN.md). We also test
whether a single local reading can still
recover the sign product. Existence of
a collision and indistinguishability of
the whole waves are separate questions.

## What must be equal?

Let s denote position on the ring of
length 96 and x an amplitude parameter.
Use the [565](../565-release/) launch
with pulses centered at −9 and +9,
σ=1, ρ=±1 and

    b=11/96,  α=.7336+.002x,  β=.66,
    −1≤x≤1,   919/64≤q≤921/64.

The left pulse phase has amplitude α
and the right phase ρβ. Their sign
product is ρ. Until release at q the
two complex fields obey

    u_tt − u_ss = (1−|u|²−2|v|²)u,
    v_tt − v_ss = (1−2|u|²−16|v|²)v.

Let w=v_t. Read the detector at release
or at time 16 under its subsequent
uncoupled equation. The [conserved
quantities](../566-invariants/) after
release are

    E = ∫[(|w|²+|v_s|²+|v|²)/2 + 4|v|⁴] ds,
    P = −∫ Re(conj(w) v_s) ds,
    Q = ∫ Im(conj(v) w) ds = −√5 b² J₁₆.

Charge Q stays identical through the
coupling. Put R=(A,B)=(E,P)/|Q|, so
|Q|>.065. Look for a zero of

    G(q,x) = R₊(q,x) − R₋(q,x).

From the [566 energy estimate](../566-invariants/README.md#how-much-can-the-curves-bend),
the total coupled energy at launch is

    H = (α²+β²)I + b²(.9I+5J₁₆) + 4b⁴J₃₂ < .87

using α<.736, I<.714, J₃₂≤J₁₆<2.24.
This permits the existence and continuation
argument in [569](../569-certificate/).
The solution is continuous in x as well
as time. Indeed the same energy inequality
used below applies to any two exact
solutions with zero defect. Their fields
are uniformly bounded by the energy
bound, and the launch depends continuously
on x in that norm.

## Six approximate waves per sign

Use the actual [569 driver](../569-certificate/certificate.py)
to generate the time polynomials, estimate
their defects and compute step jumps.
Its [arithmetic assumptions and bounds](../569-certificate/README.md#what-the-computation-assumes)
apply throughout. The driver here uses
the split initial value on each step.
There are 3,073 equally spaced spatial
samples starting at −4, interpreted as
one continuous trigonometric polynomial.
Write d=96/3073. Each step of length
1/64 has normalized time 0≤θ≤1 and a
polynomial of degree 12 in θ.

For each sign generate six such trajectories
at xᵢ=−1,−.6,−.2,.2,.6,1. Interpolate
their *fields* in x. This yields explicit
approximate solutions y(s,θ,x) at every
amplitude, of degree five in x. Denote
the interpolation operator by L. With
ℓᵢ the Lagrange basis and p(x)=∏ᵢ(x−xᵢ),
we use

    Σᵢ |ℓᵢ(x)| < 3.2,     |p(x)| < .08.

The [checker](check.py) proves both
bounds by partitioning [−1,1] into 4096
equal intervals. On each it replaces
every factor |x−xᵢ| by its larger endpoint
value and uses rational arithmetic. It
also checks the interpolation matrix by
exact evaluation at all six nodes.

### Launch error

The [spatial launch proof](../569-certificate/README.md#interpolating-the-launch)
still works with the new amplitudes.
On a disk of radius two the bump modulus
is below 3.5. Hence |u−1| is below
1+exp(.736·3.5)<15 and |v| below
3.5 b exp(4)<23. For the displacement
the factor √(32·15²+16·23²) is below
126. Use u_t=±u_s on each pulse and
v_t=(2v_s−iv)/√5 to include velocity.
Thus 200·15!/2¹⁵ still bounds the
spatial derivative norms of orders
15 for displacement and 14 for velocity.
The 569 sampling and roundoff bound
of 10⁻¹⁵ per node applies with the
same decimal expansion and split values.

Interpolating the exact launches adds
one error. Only the left phase depends
on x. If F is its real bump, the sixth
x derivative has modulus .002⁶ F⁶.
For its spatial derivative and for
the velocity the bound is
.002⁶(6+.736)|F′|. In the energy
norm below, ‖F⁶‖≤4, ‖F′‖<1, λ≤3.
The Lagrange remainder costs at most

    .08 · .002⁶ (3·4 + 2·7)/6! < 10⁻¹⁸.

Project onto a unit vector in the
direction of the error to apply the
scalar remainder formula in this norm.
Start at 4·10⁻¹⁵ to include both this
term and 3.2 times the nodal allowance.

### The new part of the defect

Write f for the coupled force. Spatial
and time derivatives commute with L.
The defect of y is therefore the
interpolated nodal defect **plus**

    L f(y) − f(y).

All terms through degree five in x
cancel. For x⁶ and x⁷ the errors are
bounded by .08 since the remainders
are p(x) and xp(x). The latter identity
uses the symmetry of the nodes. For
degrees 8 through 15 use 1+3.2=4.2.

Write ηₖ for the degree k coefficient
of y in x. Use the physical u,v for
the constant coefficient. Let Sₖ bound
the supremum of |ηₖ| over space and
the current step, and Mₖ its spatial
L² norm uniformly in time. We use S₀=2
as justified below. The cubic part has
trilinear norm at most 16 by the
[569 argument](../569-certificate/README.md#cubic-aliasing).
For each ordered triple of indices
from 0 through 5 with sum n≥6, sort
the indices a≤b≤h only to assign the
norms. Add to the defect bound

    16 Sₐ S_b Mₕ · (.08 if n≤7 else 4.2).

This needs no bound on high derivatives
of the true solution in x after launch.
Instead it checks the equation satisfied
by the proposed interpolant everywhere.

### Bounding the coefficients

Write T(z) for the sum of spatial L²
norms of the time coefficients of z.
The L² norm of each spatial interpolant
equals its grid norm. Its supremum is
at most √(3073/96)<6 times this norm.
For k≥1 the exact coefficients have
the form

    ηₖ = Σᵢ Cₖᵢ (yᵢ − y₂),   Cₖᵢ = [xᵏ] ℓᵢ(x),

where y₂ is the trajectory at −.2.
The difference removes the common
background. The [code](enclosure.py)
subtracts the high arrays and adds the
difference of their low parts. For Δᵢ
the computed difference, allow in T

    eₖ = 30ε Σᵢ |Cₖᵢ| (T(Δᵢ)+10⁻¹¹),
    ε = 1.12·10⁻¹⁶.

Indeed each low array has norm below
10⁻¹². The first high subtraction
rounding is relative to its difference,
whose norm is bounded by the computed
final difference plus the two lows and
rounding. The three operations together
cost at most 4ε(T(Δᵢ)+10⁻¹¹).
Rounding the rational weights and
forming six products and their sum
introduces fewer than ten further
roundings along any term. The factor
30 leaves room for expressing the
bounds in computed quantities.

For the computed coefficient z use
Mₖ=T(z)+eₖ. Bound its supremum separately
on the u and v channels and add the
two bounds for Sₖ. On each channel sum
the maxima at the grid sites of each
time coefficient, add 6eₖ, and bound
the spatial error between sites by

    (6·10/8) [T(Dz)+4ε T(z)].

Here D is the normalized centered
second difference (2I−S−S⁻¹)/4 for
grid shift S. Its Fourier symbol is
sin²(ξ/2), so ‖z_ss‖≤10‖Dz‖/d² from
the squared arcsine series in 569.
Use the chord bound d²/8 and the
factor 6 to pass to supremum. The
first differences in the computed Dz
are contractions, so 4ε T(z) covers
both operations.

### One energy bound for all amplitudes

Let Y be the exact wave, e=Y−y and

    r²=‖e_t‖²+‖e_s‖²+λ²‖e‖².

For each step choose a common λ≥1 for
the entire amplitude interval. Assume
r≤.00005 up to first exit. Then
sup |e|≤r by the variation inequality
of 566. To bound the Jacobian use the
same method as [569](../569-certificate/README.md#enclosing-the-jacobian).
Bound the fields of the trajectory at
−.2 over the entire step. For the
initial minimum of |u| subtract half
the largest adjacent difference in u
in addition to the chord allowance.
Extend each channel's upper and lower
bounds by 1.2 times its summed positive
degree coefficient bounds, since
|xᵏ−(−.2)ᵏ|≤1.2. Include the tube and
10⁻⁸ absolute slack for rounding and
the low part omitted on the reference
trajectory. We check |u|<1.8, |v|<.2
on this tube, so the physical field
at x=0 has magnitude below 2.

With [l,H₁] enclosing the eigenvalues
of −Df here, set

    g=max(H₁−λ², λ²−l)/(2λ).

The driver uses 10⁻⁹ slack on the
eigenvalue bounds. For the interpolated
defect bound B take 3.2 times the sum
of the maxima over the six trajectories
of each of the five [569 costs](../569-certificate/README.md#driver-defect),
then add the cubic mismatch above.
For each step, and throughout the step,

    r ≤ exp(g/64) (r_start + B/64).

This follows by differentiating r² and
integrating the gradient term by parts
as in [569](../569-certificate/README.md#how-the-residual-bounds-the-true-wave).
At the next step add 3.2 times the
largest nodal jump bound, then multiply
by max(1,λ_new/λ_old). The [jump
estimate](../569-certificate/README.md#jumps)
uses λ≤3. We enforce this even when
the common λ differs from those at the
individual nodes. Staying strictly
inside the tube closes the first exit
argument.

As in 569 we assume nearest binary64
operations and ordinary sums of products,
with no overflow. For positive norm
and propagated bounds the relative
guard 10⁻⁷ more than covers the
arithmetic of each step. Each norm
combines fewer than 13,000 squares
before summing at most 13 coefficients.
Fewer than 10⁶ roundings per path
cost below 10⁻⁹ relatively on positive
terms. The small guards added to norms
cover underflow. In the amplitude
calculation sums that can cancel have
the absolute allowances above. All
weight generation up to conversion
to binary64 uses rational arithmetic.

## From a field bound to a boundary loop

Take steps 1/4096 in q along the two
sides with fixed x, and 1/512 in x
on the sides with fixed q. At each
vertex both signs use the same q,x.

### Error in one detector vector

Measure the detector triple (v,v_s,w)
in the combined spatial L² norm. The
candidate and true triples differ by
at most r. The [driver](enclosure.py)
checks the computed triple norm below
.6. We use .7 along the segment and
allow |v|≤.21, including the arithmetic
errors below. The energy and momentum
have Lipschitz constants .7(1+16·.21²)
and .7 by differentiating their integrals.
Combining in quadrature and dividing
by |Q| gives less than 25.

For the computed vector, allow

    25r + 10⁻⁶

including the following numerical costs.

1. At the six nodes the sum of the
   coefficient norms of the displacement
   is below 30. Evaluate by Horner's
   rule in θ and combine with the six
   Lagrange weights. The dyadic θ
   arguments are exact. Allow 50ε times
   3.2·30 in v and 768 times that error
   in w. This covers the 12 multiply-add
   stages, velocity weights, rational
   conversion and six-term sums even
   with separate multiplies and adds.
   Omission of the low part adds at
   most 3.2·10⁻¹² in v. Differentiating
   the position error in space costs
   at most 101 times its L² norm.
2. Use the centered first derivative
   with the 11 weights of [569](../569-certificate/README.md#from-the-tube-to-energy-and-momentum).
   At each computed v check the norm
   of D¹¹v below 10⁻¹¹. Add 10⁻¹³ for
   difference roundoff at each power,
   since ‖v‖<.6 and at most 22 first
   differences are applied. The tail
   thus costs at most π(10⁻¹¹+10⁻¹³)/d.
   Weighting and summing the computed
   powers costs under 60ε·11·.6/d
   plus 11·10⁻¹³/d. These and step 1
   together cost below 10⁻⁸ in the
   triple. The supremum error in v
   from step 1 is bounded by 6 times
   its L² value.
3. On the grid the quadratic integrals
   are exact for the trigonometric
   interpolants before rounding. The
   v modes above 3073/4 turns in
   absolute count have norm below
   10⁻⁹ by the D-power test of 569.
   Removing these modes makes the
   quartic exact too. The supremum
   stays below .21 and the two removal
   errors together cost at most
   2·16·.21³√96·10⁻⁹ in E. Arithmetic
   in both integrals costs below
   10⁻¹⁰ before normalization by
   bounding absolute sums by one with
   fewer than 20,000 roundings per
   term. Charge is computed from its
   fixed formula. The final components
   are rounded to 10⁻¹⁰.

### Time edges

Along edges of constant x, interpolate
the true R. By 566, |A′|≤9A and the
second derivative of R has norm ≤100A.
Computed A is below 2.49. The vector
error bound with r≤.00005 and the
factor exp(9/4096) keep A below 2.5
throughout. This gives the per-sign
chord allowance

    250/(8·4096²).

### Amplitude edges

At each of the two endpoint times
interpolate the **candidate** R. The
uniform field estimate bounds the
true-to-candidate vector difference
by 25r at every x. The same readout
arithmetic allowance of 10⁻⁶ applies
to the candidate at the vertices.

For the detector part of ηₖ let pₖ
be its computed coefficient polynomial.
Use

    Dₖ = 102 T(pₖ) + 64 T(∂θpₖ) + 900 eₖ,
    X₁ = Σ k Dₖ,   X₂ = Σ k(k−1)Dₖ.

Here 102 bounds the combined position
and spatial derivative factor. The
velocity multiplier is at most 768,
so 900 suffices on coefficient errors.
X₁,X₂ thus bound the first and second
x derivatives of the detector triple.
We check X₁/512<.09. With the nodal
bound .6 this keeps the candidate
triple norm below .7 at all x along
these edges.

For the energy the Hessian norm is
at most 1+48·.2², using |v|<.2 in
the second derivative of 4|v|⁴.
For momentum the bound is one. The
first derivatives have the earlier
Lipschitz bounds. By the chain rule
the vector curvature is at most

    (4 X₁² + 2 X₂)/.065.

Divide by 8·512² to bound the chord
error. Along any one edge charge the
readout error and the relevant chord
allowance for **each sign**. Linear
interpolation preserves the nodal
error bounds.

## One local intensity

At each of the nine sites s=−4+96j/3073
in the plan, the approximate detector
is polynomial in x,θ on each of the
last two time steps. Its intensity is

    I(x,θ) = Σᵢⱼ aᵢⱼ xⁱ θʲ,   i≤10, j≤24.

Evaluate it on 129×129 uniform grids
including both endpoints in each
variable. To cover a whole cell add
to the range on both sides

    Σ |aᵢⱼ| (i/128 + j/256) + .41r + 10⁻⁸.

The sum uses first derivative bounds
times half the respective spacings.
The candidate and true v differ in
supremum by at most r, and both have
magnitude below .2. This accounts for
the second term.

For the last term the omitted low
array costs at most 6·3.2·10⁻¹² in
v at a site. At each amplitude node
the absolute sum of detector entries
over both components and time powers
is below one. Every monomial weight
row has absolute sum below 500, so
with six rows and fewer than ten
roundings per term forming all the
coefficients costs below 10⁻¹¹ in
absolute sum. The measured absolute
sum after interpolation is below one.
Thus coefficient errors change the
squared polynomial by below 3·10⁻¹¹
in absolute sum. Forming the products,
evaluating powers and summing at
the grid nodes cost below 10⁻¹¹
even with 10,000 roundings per term
at these degrees. The derivative
padding weights are below one. These
errors fit inside 10⁻⁸ with room
for rounding the two endpoints of
the range. Use the union over both
steps, enclosed by one interval.

## The collision

The [2,304 rows](tests.csv) follow the
rectangle counterclockwise, q horizontal
and x vertical. Each component is rounded
to 10⁻¹⁰ before subtracting the two
signs. The [diagnostics](controls.csv)
give the following upper bounds in
units of 10⁻¹².

| Product | Energy norm error r | Vector | Time chords | Amplitude chords |
| ---: | ---: | ---: | ---: | ---: |
| +1 | 28,844 | 1,721,099 | 1,862,646 | 6,322 |
| −1 | 33,712 | 1,842,799 | 1,862,646 | 10,042 |

The larger chord term per sign suffices.
Both signs together cost less than
.00000730, including an additional
2·10⁻¹⁰ per sign for the checker's
last-digit tolerances. The winding and
minimum squared distance of the rounded
polygon use exact arithmetic, including
interior projections onto each segment.
The driver counts crossings of the
positive horizontal ray and the checker
uses the positive vertical ray. Both
give **+1**, with clearance above
**.00005382**.

By the [topological argument of 566](../566-invariants/README.md#why-a-turn-around-zero-implies-a-collision),
moving the polygon straight to the true
boundary avoids zero and preserves
winding. Without a zero of G inside,
we could contract this loop to a point
through the images of smaller rectangles.
Nonzero winding excludes this. There is
a common q and a common α in the interior
at which the two signs give identical
E,P,Q. Even knowing those settings
cannot make these three readings
sufficient. The argument neither proves
uniqueness nor locates a root to the
decimal places suggested by 574.

The margin also tolerates a continuous
perturbation of G of norm below .000046
on the boundary, provided the new map
is continuous on the rectangle. A zero
must still exist somewhere inside. Its
coordinates may move.

Verification replays the shared residual
code and independently tests the rational
interpolation estimates and polygon.
The [566 finite difference method](../566-invariants/check.py)
checks x=−1,0,1 at both q endpoints,
including an amplitude *between* the
six nodes. It uses 24 sites per spatial
unit, 512 steps per time unit and local
degree-12 spatial interpolation to
compare all nine detector sites. All
those intensities lie inside the reported
ranges. The largest Euclidean vector
discrepancies were below 6.37·10⁻¹¹
for +1 and 4.23·10⁻¹¹ for −1. These
comparisons are numerical challenges.
The proof depends on the wave bound,
arithmetic assumptions and polygon.

## What a fresh receiver can retain

The [intervals](controls.csv) are disjoint
at **all nine** sites. In particular at
s₀=−4 the intensity I₀ at release is in

| Product | Lower | Upper |
| ---: | ---: | ---: |
| +1 | .007980730006 | .008076745515 |
| −1 | .009039703141 | .009065329322 |

The single threshold .0085 distinguishes
the products throughout this rectangle,
including any collision. Lower intensity
means +1. Absolute intensity error .00042
is tolerable at the specified site. The
following analytical consequence goes
beyond the planned acceleration test.

### A short switch protocol

Measure time from q. Sever the link
to u. Let v propagate alone for τ.
Couple v to a new field C initially
equal to 1 with velocity zero. Use the
same equations as before with C in
place of u. After a duration h turn
this interaction off. Read only C
after another delay d₀. Take

    h = 1/65536,    τ,d₀≥0,    τ+d₀≤h.

All switching times and the decision
rule can be common to both inputs.
The switches change coefficients in
the force without impulsive terms.
Keep the fields and velocities continuous.
In particular w has the release value
immediately after the first switch. The
wave integral gives continuous velocity
across each switch even though the
acceleration can jump.

At q the isolated detector energy obeys
E≤4H/3. In fact with z=1−|u|² the joint
potential beyond the |v|²/2 term is
(z/2−|v|²)²+3|v|⁴. E is conserved during
τ. Turning on the coupling to the
vacuum C costs zero interaction energy
initially. Thus the new coupled energy
starts at E. When C is released the
term ∫(|C|²−1)|v|² ds is removed. These
are externally imposed switches. Equality
of the isolated detector integrals holds
up to the new coupling, with no claim
that they stay equal during it. Reading
at 16 with no new interaction is a
separate protocol.

The C equation is real on real initial
data, so C stays real. Either of

    −C_t / (2h),      (1−C) / (h²+2hd₀)

at the final time estimates I₀ within
.00020 at s₀. Even at any site within
1/32768 of s₀ the total error stays
below .00030. Thus a one-bit decision
from **C alone after separation** works
with the same threshold. The normalized
margin exceeds .00012. The corresponding
absolute margins in velocity and position
are only guaranteed above 3.6·10⁻⁹ and
2.7·10⁻¹⁴ respectively. This requires a
known interaction duration and sensitive
readout. The velocity rule tolerates
the specified variation in both free
delays without measuring them.

### Proof of the finite response

Set T=2h. The true detector at release
has ‖(v_s,w)‖₂≤√(2H)<1.32, by positivity
of the joint potential. The certificate
gives r<4·10⁻⁸, including at interior
q,x. The trigonometric approximation
at that instant therefore has gradient
and velocity each bounded pointwise by
6(1.32+r)<8. Its position error is at
most r pointwise. For the velocity error
we have only an L² bound r.

Fix any observation site s*. For the
moment assume |v|≤1 and |C|≤2. The
absolute values of the wave sources
for v and C are then bounded by 25
and 14, including the free stages.
In the backward cone of (s*,T), each
point at time t≥0 has its two initial
characteristic endpoints within T of
s*. The one-dimensional wave formula
averages the two initial positions,
adds half the integral of velocity
between those endpoints, and adds half
the source integral over the intervening
cone. Thus at every such point

    |v(s,t)−v(s*,0)| ≤ 8T+2r + 8T+√(T/2)r + 13T² < .00049.

Here the first 8T comes from the
candidate gradient. The second comes
from its velocity. Integrating the
velocity error uses Cauchy–Schwarz on
an interval of length ≤2T. Likewise
|C−1|≤7T². These bounds for every s*
together with |v(s*,0)|<.2 close
the assumed inequalities by first exit.

Put I*=|v(s*,0)|². The intensity change
in this cone is at most
.00049·.40049<.000197. During coupling
the C source differs from −2I* by at
most 8|C−1|+2·.000197. After coupling
its difference from zero is at most
6|C−1|. The ideal constant source over
the coupling window gives velocity
−2h I* and displacement −(h²+2hd₀) I*
from the vacuum at the final time.

For velocity, differentiating the wave
integral averages the source at the
two characteristic endpoints at each
past time, then integrates these averages.
For position the source is integrated
with total weight h²/2+hd₀ on the
active window and d₀²/2 afterward.
Since d₀≤h, each normalized readout
has error relative to I* bounded by

    (2·.000197 + 14·7T²)/2 < .00020.

If |s*−s₀|≤T then |I*−I₀| is below
.4(8T+2r)<.00010 by the same candidate
gradient estimate. This proves both
claims. For τ=0 the initial acceleration
also satisfies C_tt(s₀,0⁺)=−2I₀.

The times here are very short. This
estimate gives no guarantee for the
much longer protocol in
[576](../576-receiver/). It establishes
neither a passive measuring device
nor resistance to arbitrary disturbances.

    python run.py 575
    python -B experiments/575-enclosure/check.py --details
