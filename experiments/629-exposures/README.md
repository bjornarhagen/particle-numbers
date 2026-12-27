# 629 · A comparison that adjusts to unfamiliar inputs

**A second exposure removes a real
ambiguity.** On one synchronized
array, a weak train of pulses can
give exactly the same readings as
a stronger train with a different
sign pattern. An earlier look at
the same receiver lets us compare
the signs even when each pulse has
its own unknown height.

The guarantee uses a fixed subtraction
rule. A near-launch reference reading
also removes sensor offsets. The
measurements come from a single run
of the original wave equations.
The arithmetic and storage are
supplied by the reader.

## Model and measurements

Use the [624 ring, blank receiver
and pulse shapes](../624-aperture/).
There are n cells of width ℓ=96/n.
In local coordinates the initial
carrier is

    f(x)=qⱼ uⱼ φⱼ(x/ℓ−j−sⱼ)/n

at rest. Each qⱼ independently lies
in [1/2,1]. Each uⱼ is a unit arrow
within ζ of its signed axis σⱼeⱼ,
with alternating perpendicular axes.
Allow separate shifts |sⱼ|≤1/16
and shapes with mass 1/2 and
νⱼ=∫φⱼ² between 15/32 and 1/2.
The actual shapes are as in 624,
with the same support and gradient
bounds. The total field energy is
at most 64/96+96(1/(2n²)+4/n⁴).
The launch still requires n chosen
directions and narrow pulses. With
variable heights even the launch
energy can vary.

Take n even, at least 2048 for the
main guarantee. Place an aperture
at each cell center. Use nonnegative
averages of total weight one within
spatial radius ℓ/32. The times in
units τ=t/ℓ are

| Exposure | Time |
| --- | --- |
| Reference | 0 to 1/128 |
| Early | 5/8 ± ρ |
| Late | 3/2 ± ρ |

Use ρ=1/512, ζ=.001. The proof
of the estimates also covers the
tested ρ≤1/256 and n≥1024. The
windows include timing and position
uncertainty. Sensing is passive.

Put Q=(ℓ/n)², and normalize the
true intensity deficit as (1−U)/Q.
Write H(τ)=.72 τ⁴ ℓ². In the early
window the backward interval contains
exactly one full pulse and nothing
else. Indeed the spatial aperture,
center tolerance and pulse radius
sum to (2+4+17)/64=23/64 of a cell.
This plus 5/8+ρ is below one.
At the late reading the same
argument gives exactly three full
pulses. By [624's short-time
estimate](../624-aperture/README.md#from-a-wave-to-a-finite-reading)
the pointwise normalized deficits
in these windows are

    early j = qⱼ²(τνⱼ/2+1/16),
    late j  = Σ qᵢ² τνᵢ/2 + |Σ qᵢuᵢ|²/16,

each with absolute error ≤H(τ).
The sums use i=j−1,j,j+1. The
bound uses the coupled equations,
including receiver backreaction.
At reference time use |f|≤1/n
directly on the interval of length
2t. Both terms cost at most τ²
each. Thus the absolute normalized
deficit there is at most

    B=2/128²+H(1/128).

## Why one synchronized array fails

Take n a multiple of four and the
same late aperture in every cell,
translated by ℓ per step. Give
each sensor the exact intensity.
Use exact directions, equal shapes,
no shifts and constant q per launch.
Take the two sign lists

    ++++ repeated,     ++−− repeated.

Translation by one cell swaps the
two axes for the first word and
rotates them by a quarter turn for
the second. These are symmetries of
the equations. Thus the entire U
movie is periodic by one cell for
each word and the late array gives
just one repeated number.

At equal q=1, writing A=3τν/2
and Hₗ=H(3/2+ρ), the two deficits
are A+5/16 and A+1/16 to within Hₗ.
The first exceeds the second by
at least 1/4−2Hₗ. At q=1/2 in
the first word alone, its prediction
and error bound divide by four
since 624 uses the squared maximum
height for the remainder. The second
now exceeds the first by at least

    (3/4) min A − 1/64 − (5/4)Hₗ,
    min A = (3/2)(3/2−ρ)(15/32).

Both gaps are strictly positive,
including after averaging. The
solution is continuous in q over
this time range by the wave integral
on the bounded field tube of 624.
For example, differences are bounded
by their free evolution plus the
same integral of a constant times
the field differences, since the
polynomial forces are Lipschitz
there. Iteration gives a finite
cosh multiplier. Thus an intermediate
q gives an **exact tie** on the
whole array. This is a failure for
the specified translated single
exposure. Different window designs,
extra samples or prior information
could avoid this symmetry.

## The two-exposure rule

First suppose the sensor has no
gain or offset error. For a late
deficit at j subtract K times the
sum of the three early deficits.
The desired term is

    σⱼ₋₁ σⱼ₊₁ qⱼ₋₁ qⱼ₊₁ / 8.

Its magnitude is at least 1/32.
The reader takes the sign of the
comparison. Combining products
along the two parity paths recovers
all n−2 encoded bits as in 624.

### Choosing the weight

At the two nominal times the unwanted
coefficient of each qᵢ² is

    F(ν)=3ν/4+1/16−K(5ν/16+1/16).

Set F to zero at ν=31/64, the
midpoint of the allowed interval.
This gives K=436/219. The largest
absolute value on this interval
is as small as possible because
the two endpoint errors are equal
and opposite, and both decrease
strictly as K increases. This
minimizes the worst diagonal error
on that interval alone. Performance
with noise also depends on the
weight through other costs.

Put e=5/8+ρ, l=3/2+ρ. Bound the
remaining errors as follows.

| Cause | Absolute cost in normalized deficit |
| --- | ---: |
| Unknown shapes | 3(3/4−5K/16)/64 |
| Time variation | 3(1+K)ρ/4 |
| Imperfect directions | 3ζ/4 |
| Wave remainder | H(l)+3K H(e) |

The timing cost uses νᵢ≤1/2.
Each of the three cross dot products
changes by at most 2ζ since the
directions are unit vectors. Each
term has coefficient at most 1/8.
All bounds hold for arbitrary
weights in each aperture, even when
the early and late windows differ.

### A reference for real-valued sensors

Suppose at each site j and exposure
t the raw measurement is

    Mⱼ(t)=bⱼ+g(1+eⱼ) average(U)+noise,
    g≥1,    |eⱼ|≤γ=.0005,    |noise|≤Q/2000.

The offsets bⱼ and gains are unknown
and stable over the three readings.
The lower bound on common gain
sets the noise units. This assumes
the sensors operate without clipping.

Use the difference Mⱼ(reference)−Mⱼ(t)
as the measured deficit. This
cancels bⱼ exactly. Only the sign
of the final comparison is needed,
so gQ>0 never has to be known.
For the proof divide by gQ. Bounds
on the normalized absolute deficits
before gains are

    E=e/4+1/16+H(e),
    L=3l/4+9/16+H(l).

Use the triangle inequality on
the sum of the three vectors for
the second bound. The additional
costs in these units are at most

    gain mismatch   γ(L+3K E),
    reference bias  (1+3K)(1+γ)B,
    additive noise  (1+3K)/1000.

The last term allows a full error
both at the reference and at the
other reading. A common unknown
positive gain cannot by itself
change a sign. Independent offsets
could swamp the comparison without
the reference. Supplying the raw
blank levels bⱼ+g(1+eⱼ) in advance
removes the need for that reading.

## What passed?

The primary margin is the minimum
signal 1/32 less all seven costs.
The [216 budgets](tests.csv) report
this sufficient margin rounded down
to 10⁻¹². It improves with n since
the wave error shrinks. The primary
columns below use ρ=1/512, γ=.0005,
ζ=.001. The last column counts all
nonpositive margins among the 36
budgets per size.

| Cells | Primary margin | Inconclusive |
| ---: | ---: | ---: |
| 1024 | −.027259554303 | 36 |
| 1536 | −.006114065511 | 35 |
| 2048 | .001286855566 | 18 |
| 3072 | .006573227764 | 5 |
| 4096 | .008423458033 | 2 |
| 8192 | .010207608650 | 1 |

All [planned](PLAN.md) primary
predictions for n≥2048 passed.
An inconclusive bound leaves the
actual outcome open. The [24
single-exposure controls](controls.csv)
all gave strict reversals with
minimum lower bounds .185257703305
and .732866753042 in the two
directions. The [driver](exposures.py)
evaluates the cost formulas. The
[checker](check.py) solves for K
from the endpoint errors and builds
the costs per reading in raw units,
including the two orderings at
extreme shape and time values.
Both use rational arithmetic. The
exact tie and the continuum guarantee
depend on the analytical argument.

For n=2048 the additive error
budget per raw reading is about
2.62·10⁻¹³. Even with unit gain
and no offset, a uniform digitizer
on [0,2) would need 42 bits if
rounding alone spends the budget.
Unknown offsets require headroom
or analog subtraction. The method
uses n stored early deficits and
n stored reference levels before
the late readings. Their precision,
the arithmetic on them, the windows
and the known pulse family all
cost resources. No amplifier or
memory hardware is modeled. The
rule uses the observed early sizes
of unfamiliar inputs. It never
estimates a full wave or updates
its own coefficients.

    python run.py 629
    python -B experiments/629-exposures/check.py --details
