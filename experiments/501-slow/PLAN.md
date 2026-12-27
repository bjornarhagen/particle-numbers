# 501 · A one-cycle wave that opposite probes cannot remove

[498](../498-sidebands/) changed just the frequency
of the angle error in the [five-turn example of
497](../497-repair/). With four ripple cycles,
opposite probes and subtraction of the spatial
mean both gave **four**. Is a growing component
with one turn enough to explain this failure?

This is a check **after the numerical search**.
Take its first qualifying four-cycle example,
δ=3/10⁶. Keep R=5/2, θ=x/R and

    u_tt = u_xx − u_t/2 + (1−|u|²)u,
    u(0,x) = exp(i[5θ+δ sin(4θ)]),   u_t(0,x) = −5u(0,x)/4.

This allowed launch has five net turns. Keep
the evolution fixed. Can changing the angular
separation of the probes and shifting their
relative phase recover the missed count?

## What the probes receive

Shifting θ by π/2 multiplies the field by i,
and reflecting θ conjugates it. Both symmetries
hold initially and persist by uniqueness. Write

    u = exp(iθ) Σᵣ aᵣ exp(4irθ),     aᵣ real.

Then index r has frequency ωᵣ=2(1+4r)/5 per
unit distance. Index zero is the **one-cycle
term**. It starts near −δ/2. The true spatial
mean vanishes, since no integer r gives 1+4r=0.
Shifting θ by π negates all modes. In particular
at θ=0, where f=Σ aᵣ, the opposite difference
divided by two, the mean-subtracted field and
f agree exactly.

Take the readings p=0,3,4 of 498 at θ=0.

| p | Field before squaring | Modes retained |
| ---: | --- | --- |
| 0 | f | All |
| 3 | f−a₀ | All but r=0 |
| 4 | (f−exp(−iπ/4)u(t,πR/4))/2 | Odd r |

Only r=0 has |1+4r|≤2, so p=3 removes precisely
the slow term. In p=4 the shifted and rephased
second probe multiplies each term by (−1)ʳ.
This uses synchronized measurements of the
complex field on the same scale. It also uses
the known symmetry of the selected launch.
Here it gives the same answer as [498's
six-site measurement](../498-sidebands/PLAN.md#five-readings-on-the-same-wave).
Observe the squared signed fields continuously.
Use [497's reading rules](../497-repair/PLAN.md#same-launch-three-measurements).

## Shifted equations and error bound

In the equation for the envelope exp(−iθ)u,
the phase factor cancels in |u|². The cubic
is still B(a)=a*ā*a, with convolution over r
and āᵣ=a₋ᵣ. Thus

    aᵣ″=−ωᵣ²aᵣ−aᵣ′/2+aᵣ−B(a)ᵣ.

Use the [493 full residual proof](../493-witness/PLAN.md#a-bound-that-includes-every-mode)
with just this change of frequencies. The
initial envelope exp(i[z+δ sin z]), z=4θ,
has exactly the coefficients initialized in 493.
The weighted norm uses wᵣ=(1+|r|/K)² on the
**envelope index**. Replace λᵣ there by
max(1,|ωᵣ|). For |ωᵣ|≥1, the scaled linear
part has a skew part, nonpositive damping and
a term of size 1/λᵣ. At r=0 the linear matrix
is [[0,1],[21/25,−1/2]]. Its symmetric part has
off-diagonal entries 23/25 and top eigenvalue
below one. Hence the exp(t) bound on linear
propagation holds throughout. The cubic and
its Lipschitz estimate in this weighted norm
remain unchanged.

Replace 4r² by ωᵣ² in the full residual for
acceleration. On each step bound the polynomials
P,V,W by summing weighted norms of coefficients.
Use the full defects of P′−V, of
V′+V/2+(ωᵣ²−1)P+P*W, and of W−P*P̄. Multiply
the last defect bound by the sum A for P and
add to the acceleration defect to obtain r₁.
Use [493's step bounds](../493-witness/PLAN.md)
including all errors from modes outside the
retained range. For K=12,16 and all r,

    λᵣ/wᵣ ≤ 1+1.6K/4 < 8,     ωᵣ²/wᵣ ≤ 4K².

Consequently errors in position, speed and
acceleration for any subset of the measured
sum are bounded by E, 8E and 1100E+r₁ as in
497, whenever A≤2 and E≤10⁻⁶. Evaluate each
measurement on a copy, keeping the full wave
in the dynamics and the error analysis.

Use the direct second-order solver with step
1/16, degree 25, K=12, 19 retained modes,
endpoint tests, monotonicity and bisection.
Verify independently with first-order evolution
of position, velocity and squared field, step
1/20, degree 24, K=16, 21 retained modes and
partial sums with Newton brackets. Use the 493
support code for the two methods, respectively
`witness.py` and `check.py`, or the staged copies
`source493.py` and `replay493.py`. Neither reads
previous result tables. Keep 493's independent
threshold enclosures and root checks.

## Checks before calculation

Follow every signed-field stationary point through
16 for p=0 and 18 for p=3,4. Check strict derivative
signs at step ends and either a constant strict
sign of the derivative or a constant strict sign
of the second derivative over each step. Certify
nonzero field at every event. Any other stationary
points of brightness are zeros and give minima.

Save tests.csv in p=0,3,4 and time order.

    p,j,time,field,side,carrier,other,peak,high

Number j from one. Give time in units of 10⁻⁵.
Give signed total field and its contributions
from r=0,1 and all other indices in 10⁻⁷,
with removed terms exactly zero. Give brightness
in 10⁻⁸. Round down throughout. Report high=1,0
for maxima above or below M=exp(−πR), −1 for
any other stationary point. Use unrounded
enclosures for decisions.

* Predict nine maxima for p=0, ten for each
  other field and no other events. Expect signs
  alternating from negative, with each last
  peak below M and all previous ones above.
  L should give four for p=0, five for p=3,4.
* At raw peak nine predict time in (15.764,15.766)
  and brightness in (.000271,.000272). Expect
  a₀ in (.005,.007), a₁ in (−.024,−.021),
  magnitude of the remainder below .0001 and
  (f−a₀)²>M at that time.
* For p=3,4 expect peak nine in (.00046,.00055)
  and peak ten in (.00020,.00021). Expect E to
  give five for all three fields. Check the
  first five peaks above .01 and their respective
  thresholds, then peak six above .007 but
  below .01 and its threshold. Sign alternation
  gives zero valleys to complete each return.

Save controls.csv at integer times 1,4,8,12,16,18.

    time,raw,side,removed,odd,extra

Give time in whole units and f,a₀,f−a₀, the
p=4 field and the difference p=3 minus p=4
in 10⁻⁷ rounded down. Expect a₀ at 16 in
(.00697,.00698). Bound the signed difference
between p=3 and p=4 at **all** times through
18 by the sum over even nonzero indices, using
direct coefficient bounds and the partial-sum
hull as in 497 plus E. Predict absolute error
below .0001.

Record any misses. Refine only numerical
parameters if necessary. Leave unresolved claims
open. Check all saved rows by default and provide
additional reporting with `--details`.
