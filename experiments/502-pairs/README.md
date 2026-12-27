# 502 · Moving the second probe cannot always recover a turn

**Every pair of positions can be fooled.** For
[499's derivative](../499-array/), the probes can
both read exactly the same value for five turns
as for six. This holds for every pair of consecutive
positive counts. The matching ripples depend on
the positions. Three equally spaced readings
suffice for every positive count under the same
launch assumptions.

The pair can even choose its second position
after seeing the first reading, given access
to the same snapshot. We assume a deterministic
rule. The [plan](PLAN.md) allowed measurement
error for the derivative. The exact version is
a [deduction after the checks](#exact-derivative-readings).

## What hides the extra turn

An extra turn raises the phase slope everywhere
by .4, in physical distance units. A ripple can
raise the slope by .2 at both probes on one
ring and lower it by .2 at both on the other.
Elsewhere the ripple has to give back what it
added. Two probes can miss that compensation.

For example, positions one third of a lap apart
seem promising. A ripple of the form A cos θ
or A cos(2θ) in the slope, centered between them,
has only half its amplitude at each. We need .2
there but |A|≤.25. Combine the first and third
harmonics instead. Then .245 cos θ−.095 cos(3θ)
gives .2175 at θ=±π/3 and can be scaled down
to .2. The resulting launch meets **all four**
derivative limits around the whole ring.

## Three profiles cover every separation

Center the angle between the two sites and let
a be half their angular separation along the
shorter arc. For 499 use the positions translated
by .1 in physical distance. Put z=cos a and
use the following coefficients for the added
slope b₁ cos θ + b₂ cos(2θ) + b₃ cos(3θ).

| z | b₁ | b₂ | b₃ | Lower bound at both probes |
| --- | ---: | ---: | ---: | ---: |
| 0 to .48 | .080 | −.210 | −.060 | .210 |
| .48 to .86 | .245 | 0 | −.095 | .21237504 |
| .86 to 1 | .245 | 0 | 0 | .2107 |

The search was exploratory. We tried multiples
of .005 with 0≤b₁≤.245, −.245≤b₂≤0 and
−.145≤b₃≤0. We dropped endpoint slopes above
.248 in magnitude, then screened 51,010 triples
at integer degrees from 0 through 180. We kept
33,740 with sampled lengths of the derivative
coefficients at most .247. On a grid in z with
step .01 we greedily extended the covered
interval as far as possible, trying several
minimum slopes. We simplified the resulting
choices before the exact checks. We make no
claim of optimal coefficients or list size.

The [first calculation](tests.csv) uses Bernstein
polynomial bounds with 32 subintervals in z for
the squared norms. The [second](controls.csv)
differentiates the Fourier series and uses
interpolation on 2,048 equal subintervals of
each domain. For Tⱼ(cos θ)=cos(jθ), Tⱼ′ is j
times a sum of j cosines with orders below j
by the finite geometric sum for sin(jθ)/sin θ.
Thus |Tⱼ′|≤j² and |Tⱼ″|≤j⁴ by differentiating
that same cosine sum as a polynomial in cos θ.
For a mesh gap h the interpolation error is
at most h²/8 times the second derivative bound.

Both programs bounded all 30 coefficients,
including all intermediate scalings as in
[the plan](PLAN.md#search-and-independent-checks).
Their worst squared norm bounds were .060050521
and .060031987, below .25². The worst lower
bounds on the slope were .210 and .209999943.
There are no gaps. The tests use integer units
of 10⁻⁹ for both of these bounds.

## Consequences for brightness

[The planned comparisons](PLAN.md#six-brightness-measurements)
give exact ambiguity at any two fixed sites for
each of the following readings separately.

* The early picture of [471](../471-early/)
  or [472](../472-ceiling/).
* The first half-brightness time of
  [473](../473-trigger/).
* The weighted exposure of [480](../480-shutter/).
* The two timestamps on an unknown clock in
  [481](../481-ratio/).
* The first peak height in [482](../482-height/).

The initial profiles are mirror images under
conjugation about the midpoint, up to a fixed
phase. Thus the two sites have identical
brightness at every time **within** each
launch. A continuous adjustment matches the
chosen reading **between** launches. This does
not show that the whole movies match.

### Deductions after the checks

Even a deterministic choice of the second
location using the first report can be fooled,
if it can see the same event or replay the
same launch. The argument uses a target at
the midpoint slope p⋆=k+.2. Fix the counts
first. The target is independent of the pair
of positions, so it determines the second
location. Tune the ripple separately on each
launch after both locations are specified.

For 471, 472, 480 and 482 target the model
brightness, exposure or height at p⋆. At
both ends of the amplitude interval the
local slopes differ from p⋆ by at least
.002, on opposite sides. The plan's margin
inequalities still hold on halving both the
slope gap and the total error, with one change
for 472. In that study p⋆=.6 and the sum of
an endpoint slope and p⋆ is at least one,
so .002×2.25>64/N suffices for a single ring.
Thus each individual reading reaches the target.
For 473 and 481 target the **inverted slope**
p⋆ instead. Their perfect-reading errors are
at most .00002 and .00032 respectively. In
473 the target fixes the actual timestamp.
In 481 it fixes the ratio of the two times.
Choose a common displayed second timestamp
of one and scale both times accordingly.
This uses 481's arbitrary positive constant
rate, which can differ between the launches.
It makes no claim for a restricted rate range.

## Exact derivative readings

This is a further deduction **after the two
certificate checks**. It extends the noisy
pair failure to perfect readings for any n≥1
against n+1. The extra ingredient is a bound
on how fast the small error in 499 can vary
between nearby points.

### How fast the error can vary

Keep [499's notation and its bounds](../499-array/PLAN.md).
For the characteristic ending at x=X−T write
q=k+d(X) using the actual launch slopes. Put

    U(s,r)=y(s,X+r)/P(X),
    Z(s)=exp(−iqs)h(s,q),    D(q)=−1+iq+J(q),
    W(X)=∫₀ᵀ [F(s,U(s,−s))−F(s,Z(s))] ds.

Then the reported length without detector
error is |D(q)+W(X)|. In 499 we proved
|U(s,−s)−Z(s)|≤.492s² and |W|≤.000345.
Here ∂X means differentiation at fixed s,r,
including the dependence of P(X) and q on X.

On the triangle 0≤s≤T, −2T+s≤r≤−s, put
V=∂X U. At time zero its data are

    V(0,r)=i[d(X+r)−d(X)]U(0,r),    V_t(0,r)=−V(0,r).

Thus |V(0,r)|≤|r|/4≤.05. The normalized
field U satisfies the same wave equation as
y by phase symmetry. The differentiated
equation for V has source DF(s,U)V where
DF is the real derivative in the two field
components. The endpoint and integral formula
of 499 on this triangle gives

    sup |V| ≤ .05(1+T)+2.1 T² sup |V|/2,    so sup |V|<.056.

At time zero replace U(0,r) by exp(iqr).
Its derivative in X differs from the derivative
of this approximation by at most

    (17/128)r² + |r|³/32 ≤ .14r².

Indeed |d″|≤17/64 by the third derivative
of exp(iψ), giving the first Taylor error
in d(X+r)−d(X). Multiplying the .125r²
phase replacement bound by |d′(X)r| gives
the second term. Using endpoints 0,−2s
and the intervening integral as in 499,

    |V(s,−s)−∂X Z(s)| ≤ .28s² + (4/3).14s³ + 2.1×.056s²/2
                       ≤ .358s².

On |y|≤1.01 the second real derivative of
F has operator norm at most 6.06. In fact
differentiating |y|²y twice gives three
terms each bounded by 2|y| on unit vectors.
Therefore

    |W′| ≤ [2.1×.358 + 6.06×.492×.056] T³/3 < .000307.

Use DF(s,Z) on the difference V−∂X Z and
bound the difference of the two derivatives
of F acting on V. Finally both D and D+W
have length above .954. As in 499, their unit
directions differ by at most .000345/.954.
Since |D′(q)|≤1.0133 and |d′|≤.25, the
remaining scalar error E=|D+W|−|D| satisfies

    |E|≤.000345,    |E′|≤.000307+(.000345/.954)×1.0133×.25 < .00042.

### Two small adjustments

Use the translated pair X at angles ±a.
Write g for its profile in the table above.
Set k=n/R for the lower count. On the lower
ring use σ=1 and on the upper ring σ=−1.
Adjust the added phase slope on each ring
independently by choosing parameters b,c in

    d(θ) = [(σ .2+b)/g(a)] g(θ) + c sin θ,
    |b|≤.005,    |c|≤.004.

Both terms have zero mean. The coefficient
of g has magnitude at most .205/.210<1.
For this part of the slope the [first table](tests.csv)
bounds the squared length of the first phase
factor derivative by .060050521 and those at
orders two through four by .056741806. Thus
the first length is below .2451 and each of
the other three is below .24. The extra
phase is −Rc cos θ, with derivatives bounded
by .004, .0016, .00064 and .000256. For its
unit phase factor use the chain rule to bound
the four derivatives by

    v₁=.004,    v₂=.001616,    v₃=.00066,    v₄=.000275.

Indeed the second bound uses .0016+v₁²,
the third .00064+3v₁×.0016+v₁³, and the
fourth .000256+4v₁×.00064+3×.0016²+6v₁²×.0016+v₁⁴.
By the product rule, at order j the additional
cost is at most

    vⱼ + .2451 Σ_{i=1}^{j−1} binom(j,i) vᵢ.

This is .004 at order one and below .0073
at orders two through four. Thus every
derivative length remains below .25.

At ±a the total slopes are p⋆+b±c sin a on
both rings, where p⋆=k+.2. On the whole
interval of these slopes q≥.6−.005−.004=.591.
By 499, m′≥.591/√(1+.591²)−.0594>.44.
Target the same number m(p⋆) at
both probes. For either ring the mean error
relative to this target has the sign of b
on the two faces b=±.005, since

    .44(.005−.004)>.000345.

For a>0 take half the reading at +a minus
half the reading at −a. On c=±.004 the
model contribution has the sign of c and
magnitude at least .44×.004 sin a. The
error in this difference is bounded by

    .00042 Ra ≤ .00042 R(π/2) sin a < .44×.004 sin a.

This is why a bound on E′ matters when
the probes nearly coincide. The two
quantities are continuous in the parameters
by the wave formula and continuous dependence
on the data. The [rectangle argument of 468](../468-grid/PLAN.md#why-both-differences-vanish-somewhere)
gives a simultaneous zero. Indeed if there
were none, sufficiently small cells would
each have image inside an open half-plane
through zero by uniform continuity. Their
boundary changes of angle would sum to zero,
whereas the four signs force one turn on
the outer boundary. If a=0 it suffices to
vary b with c=0.

Thus both exact readings can equal m(p⋆) on
both launches. This single target is independent
of separation, so the same argument about a
deterministic second choice applies. The
adjustments above are specific to this scalar
at one instant. They need not hide the turn
from a different sensor or a later reading.

## Replay

    python run.py 502
    python -B experiments/502-pairs/check.py --details

The replay checks the profiles, interval
coverage and planned margins. The deductions
after those checks are mathematical arguments,
outside the replay.
