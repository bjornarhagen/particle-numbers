# 620 · Can a blank wave hold a permanent answer?

**A finite conservative relay cannot
settle to a new, permanent reading
for a full open ball of launches.**
The statement holds even if each
launch gets its own settling time.
It leaves room for long transients
and exceptional exact preparations.

Here the answer must remain visible
in the output intensity itself.
The finite read windows in
[614](../614-relay/) and
[617](../617-distance/) do not
require permanence.

## What the volume argument proves

Use n spatially uniform real fields
y with velocities p and constant
symmetric positive definite G.

    y′=p,     p′=y ∘ G(1−y²),
    E=|p|²/2 + (1−y²)ᵀ G (1−y²)/4.

Each bounded sublevel of E is
compact. Indeed E bounds both |p|
and |1−y²|. The smooth vector field
conserves E by differentiation and
therefore has a global flow. Its
divergence vanishes since the first
component depends only on p and the
second only on y. Along the flow
the Jacobian determinant has derivative
equal to itself times this divergence.
It starts at one, so ordinary phase
volume μ in (y,p) is preserved.

Fix any label, e.g. the product st
of the two input signs. Let A be a
bounded measurable preparation set
of positive volume with output in
the blank band |y_d²−1|<η, η>0.
Let R be the region where

    st(y_d²−1) ≥ η,

inside an invariant bounded sublevel
containing A. The argument only needs
A and R disjoint and R of finite
volume. An invariant component of
the sublevel also suffices.

Choose any delay L>0 and let T be
flow for time L. Let Aⱼ consist of
launches in A with all j samples
at L,2L,…,jL in R.

**The sets Tʲ Aⱼ for j≥1 are
pairwise disjoint.** If Tʲ x=Tᵏ y
for x∈Aⱼ, y∈Aₖ and j>k, then
Tʲ⁻ᵏ x=y lies in R and A, impossible.
All these images lie in R. Hence

    Σ[j≥1] μ(Aⱼ) ≤ μ(R),
    μ(A_N)/μ(A) ≤ μ(R)/(N μ(A)).

The second follows by nesting.
The first also bounds the mean
number of consecutive correct samples
before the first failure by μ(R)/μ(A)
under uniform launch volume. This is
a direct [recurrence argument](https://courses.physics.ucsd.edu/2021/Fall/physics210b/LECTURES/CH02.pdf#page=19).
It requires neither random dynamics
nor mixing.

For fixed L the infinite-success
set has zero volume. If the signal
ever settles permanently, it passes
every test for some positive **integer**
L larger than its settling time. The
countable union is still null. This
also excludes permanent success with
positive probability for any launch
law supported in A with a density
in phase space.
Allowing each preparation its own
positive eventual margin, when
starting on the blank or wrong
side, can likewise be handled with
countably many rational margins.

### Exact signs, rest and the scope of the result

* If η=0 and a strict sign is enough,
  restrict A to a wrong-side open
  subset. Any full ball about a
  nominal blank y_d=1 has one for
  either prescribed sign. Universal
  eventual correctness on the ball
  is impossible. This argument says
  nothing about preparations already
  on the correct side.
* Resting launches satisfy y(T)=y(−T)
  by uniqueness. A permanent future
  reading would also hold in the
  remote past. The slice p=0 has
  zero phase volume. Neither this
  symmetry nor the volume argument
  rules out settling at the exact
  614 or 617 launches. The example
  below shows why the distinction
  matters.
* A label already readable at launch
  from a conserved quantity can stay
  readable forever. The argument
  needs disjoint preparation and
  answer regions. It does not cover
  infinite fields, external resets,
  lossy dynamics or a record stored
  in a separate sampling device.

## How strong is the finite bound?

Use G with unit diagonal, no edge
between inputs, and λ_min≥1/4.
This includes the main 614 design
and the 617 chains with c≤.62.
For each sign pair the nominal
launch has y_A²=1+2as, y_B²=1+2at,
the other fields at one and all
velocities zero. Work in the positive
well. Define

    z = G^(1/2)(y²−1)/2,   w = p/√2,
    E = |z|²+|w|².

The nominal point has norm √2a in
(z,w) since its energy is 2a².
Take a ball of radius r≤a/4 about
this point in those coordinates.
Every point has norm below
H=1.415a+r. For our choices H<1/4.
Throughout the sublevel E≤H² we have

    |yᵢ²−1| ≤ 4H < 1

because ‖G^(−1/2)‖≤2. Thus all
positive signs of y persist and
the positive well maps bijectively
to the 2n-ball of radius H. The
input intensities differ from their
nominal values by ≤4r≤a at launch,
so their labels are fixed.

Let e be the unit vector in the
direction G^(−1/2) e_d and take

    η=a²/4,   b=η/4,    |e·z|<b.

Impose this last slab restriction
on the launch ball to form A. The
nominal point is on the center plane.
Since y_d²−1=2‖G^(−1/2)e_d‖ e·z,
all these launches are inside the
blank band and R lies inside the
cap st e·z≥b of the larger ball.

The Jacobian for converting (z,w)
volume to μ is

    2^(n/2) det(G)^(−1/2) ∏ᵢ 1/yᵢ.

Its maximum-to-minimum ratio is
bounded above by

    J = [(1+4H)/(1−4H)]^ceil(n/2).

Slicing a ball at a fraction u of
its radius gives cross-sectional
factor (1−u²)^(n−1/2). Bound this
above in the cap by exponent n−1
and below in the slab by exponent n.
The common unit section cancels.
With F_j(x)=∫[0,x] (1−u²)^j du,
a valid integer bound is

    B = ceil( J (H/r)^(2n)
              [F_{n−1}(1)−F_{n−1}(b/H)]
              / [2 F_n(min(1,b/r))] ).

So the fraction still passing is
at most min(1,B/N). For the
[48 bounds](tests.csv), a=10^(−p)
and r=a/2^q. The slab clipped 44
launch balls. Here are some values
for a=.01 and r=a/4.

| Fields | B |
|---:|---:|
| 4 | 461,732,232 |
| 5 | 20,800,616,147 |
| 8 | 1,624,160,321,354,474 |
| 10 | 3,255,285,188,680,020,096 |

Even the most favorable row gives
a weak finite guarantee. For four
fields at the same a but r=a/16,
B already exceeds 2.8 trillion.
These are upper bounds on successful
sample counts averaged over the
specified launches. They give no
minimum storage lifetime or evidence
that a useful answer appears.

## An exceptional launch that really does settle

Take two fields with diagonal one
and coupling G₁₂=G₂₁=−1/2.
Start y₁=1, y₂=0 and both velocities
zero. Uniqueness keeps y₂=0.
Then

    y₁″=y₁(1/2−y₁²),  y₁=sech(t/√2).

This follows by two differentiations.
Intensity starts blank and settles
below every fixed threshold strictly
between zero and one. The same limit
holds in the past. Energy is 1/4.
The orbit lies on a separatrix, a
boundary between two types of motion.
It stores no choice between two
labels. Its role here is to test
the scope of the impossibility proof.

### Nearby launches show an arbitrarily late failure

Instead take y₁(0)=√(1+δ), at rest,
0<|δ|<1/2. Write y=y₁ and A₀²=1+δ.
The energy identity gives

    2 y′² = (A₀²−y²)(y²+δ).

Motion starts downward. For δ<0
it turns at √(−δ). For δ>0 it
crosses zero and reaches −A₀.
The first return of intensity to
A₀² takes twice the time to reach
its minimum in either case.

Set e₀=|δ| and h=1+δ for δ<0,
h=1+2δ for δ>0. Substitute
y²=A₀²−(h−e₀) sin²θ for δ<0 and
y=A₀ cosθ for δ>0. This gives

    period = 2√2 ∫[0,π/2] dθ / √(h cos²θ + e₀ sin²θ)
           = 2√2 ∫[0,∞] dx / √(h + e₀ sinh² x),

using tanθ=sinh x on the second
line. As e₀ tends to zero,

    period = √2 log(16/e₀) + o(1).

To see the constant, put
x=log(2√(h/e₀))+u and factor out
1/√h. The new integrand tends to
1/√(1+exp(2u)). Subtract the
indicator of u<0 on the integration
domain. The difference is bounded
by exp(2u)/2 for u<0 and by
2 exp(−u) for u≥0 for small e₀.
Its integral tends to log 2 by
dominated convergence, using the
primitive −asinh(exp(−u)) for the
limiting integrand before subtraction.
Finally h=1+O(e₀).

Thus the threshold can stay passed
for an arbitrarily long but finite
interval. For any fixed threshold
between zero and one, continuity
from δ=0 bounds the time to first
drop below it. Monotonicity and
symmetry of intensity about the
minimum then keep it below until
that bounded time before the return.

## Reproduction

Run `python3 latch.py` then
`python3 check.py --details` using
standard Python. The [plan](PLAN.md)
fixes every case. For the volume
bounds the driver expands binomials
and the checker integrates by parts
in unscaled units. Both use exact
rational arithmetic.

For the [16 controls](controls.csv)
δ=s·2^(−q). Period and its ratio
to √2 log(16/|δ|) are stored in
units of 10⁻¹⁰. For q=4 the two
periods were 8.0927 and 7.6204.
At q=52 both were 54.8945 to four
decimals. These are first intensity
returns in the two-field example.

The driver uses the arithmetic-
geometric mean. To derive the rule
put x=√e₀ tanθ in the angular
integral. It becomes

    J(a,b)=∫[0,∞] dx / √[(x²+a²)(x²+b²)]
    a=√h,    b=√e₀.

Changing variables to x−ab/x
gives J(a,b)=2J(a+b,2√(ab)),
equal by scaling to J((a+b)/2,√(ab)).
Iterating the two means brings them
to their common limit m since their
gap at least halves each time.
Thus the integral is J(m,m)=π/(2m).

The checker instead integrates the
hyperbolic formula by Simpson's
rule on [0,64] with 32 and 64 steps
per unit. The omitted period tail is
at most 6√2 exp(−64)/√e₀ by
sinh x≥exp(x)/3 there. Refinement
changed results by less than
1.8 × 10⁻¹⁵. Maximum discrepancy
against the stored values was below
4.9 × 10⁻¹¹. These checks concern
the periods. The permanent-reading
obstruction follows from volume
preservation alone.
