# 579 · Certifying a single extra bit after release

**One bit can identify the sign product
for every release in this interval.**
The [new reader](#a-different-bit-from-a-change-of-origin)
combines three measurements **before**
applying its threshold. This computer-assisted
conclusion uses the arithmetic assumptions
of [569](../569-certificate/) and the
specific launch and calibration below.

Order matters. If we first compare K
to one common threshold, then send only
that bit with rounded A,B, each coordinate
needs 12 fractional bits at equal precision.
The one-bit reader instead uses full
values inside the comparator. It changes
the question asked of the wave.

[569](../569-certificate/) established
that opposite inputs can leave a detector
with exactly the same energy, momentum
and charge. [573](../573-centroid/) found
a way to separate them if the measured
waves were sufficiently accurate. A
second reading asks **where** the energy
is. Here we bound its error on the
continuous equations.

## Which measurement?

Use the launch of 569 with pulse heights
.68,.71, shift −5/8 and b=1/30. The
product of the two signs is the target.
With the first sign fixed at +1 the
second sign equals the product. Reversing
both conjugates the signal and leaves
the detector unchanged. Either product
can use any unknown release time
q in [12.875,15.5]. Read the released
wave v at **t=16**, with a known origin
of position and time.

On −48≤s≤48 let w=v_t and write

    e = (|v|²+|v_s|²+|w|²)/2 + 4|v|⁴,
    E = ∫e ds,    P = −∫Re(conj(w)v_s) ds,
    Q = ∫Im(conj(v)w) ds,
    A = E/|Q|,    B = P/|Q|,
    K = (∫s e ds − t P)/|Q|.

Charge is fixed with |Q|>.0055. Energy
and momentum stay constant after release.
The detector initially has support in
[1,17]. Its source vanishes when v=0,
even under the coupling. Finite speed
keeps the support in |s−9|≤8+t and
away from the periodic cut until t=31.
This follows by uniqueness on each
backward wave cone with zero detector
data at its base. After release
e_t=∂ₛ Re(conj(w)v_s), so the moment
has derivative P by integration by
parts. K then stays constant too. We
can compute all three at the instant
of release on the coupled trajectory.

Use the [fixed rule](PLAN.md).

1. Retain the sign products compatible
   with the observed A,B under the
   panel bounds below. If only one
   remains, use it.
2. For an ambiguity, report +1 if
   K>20.74517 and −1 otherwise.

This adds one decision bit to A,B.
Forming it requires the weighted energy
integral, clock, normalization and P.
The sensor errors in K below refer
to that **whole** calculation. If P
is itself quantized before forming K,
include its contribution too.

## The error of a spatial moment

The moment weight s jumps at the
periodic cut. The exact detector has
no support there but its trigonometric
approximation can. Directly applying
a polynomial quadrature argument to
s times that approximation would miss
this issue.

### A smooth periodic replacement

Let θ=2π(s−9)/96 and
μ=(96 choose 48)/2⁹⁶≥1/97. Set

    W(9)=9,    W′(s)=1−sin⁹⁶(θ/2)/μ.

Expanding the sine power into Fourier
modes shows that its mean is μ. Thus
W is periodic. Its derivative is even
around 9 and decreases from 1 to a
negative value on the next half period.
There W first increases and then returns
to 9, never exceeding 9+48. By symmetry
|W|≤57 globally. On the true detector
support through t=16 we have |θ|≤π/2,
so

    |W(s)−s| ≤ 24·97·2⁻⁴⁸ < 10⁻¹¹.

Integrating the same expansion gives

    W = 9 + (96/π) Σₖ₌₁⁴⁸ (−1)ᵏ⁺¹
              [(96 choose 48−k)/(96 choose 48)] sin(kθ)/k.

The [driver](moment.py) evaluates this
on s=−2+96j/3073 modulo 96 in 85-digit
decimal arithmetic. The first sine
and cosine use [569's series](../569-certificate/README.md#interpolating-the-launch)
at |θ|<6. Generate the others by 48
or fewer unit complex multiplications.
Each has exact multiplier norm one
before decimal rounding. Even charging
10⁻⁵⁵ absolute error per multiplication
including input errors, with coefficients
bounded by 31, the summed error before
binary conversion is below 10⁻⁴⁸.
Allow 10⁻¹³ per final weight. A separate
sine evaluation in the checker tests
this construction numerically.

### Error of the approximation and quadrature

Use the [split time polynomials and
residual bound of 569](../569-certificate/README.md).
Its trajectory, arithmetic assumptions,
spatial grid and step size carry over.
Extend the negative trajectory through
15.5 and sample both at 2048 nodes per
time unit. Keep the energy norm error
r for each wave and its velocity from
the residual test on every time step.
This also bounds the combined L² error
of (v,v_s,w).

At each node the computed triple uses
Horner evaluation of the time polynomial
and the [first derivative rule of 569](../569-certificate/README.md#from-the-tube-to-energy-and-momentum).
Their additional combined L² error
is below 10⁻⁹. Each component array
denotes the exact trigonometric
interpolant of its stored samples.
The full computed triple has norm
below .169. Use .17 for the Lipschitz
calculations. With |v| bounded by .16
on the segments under consideration,
the constants for E and P are

    L = .17 (1+16·.16²),    M = .17.

Indeed the gradient of the quartic
term is 16|v|²v. In the W-weighted
energy use 57L instead. The change
in the normalized moment including
the momentum correction therefore
costs at most

    (57L+16M)(r+10⁻⁹)/.0055 < 3200(r+10⁻⁹).

The replacement of s by W on the true
field adds at most A·10⁻¹¹.

To integrate the computed W-weighted
triple, split off frequencies above
N/5 in absolute count, N=3073. The
remaining weighted energy density
has degree at most 48+4⌊N/5⌋<N.
Thus its average on the N sites equals
its integral divided by 96. No nonzero
multiple of N occurs in the product.

For the removed norm use the normalized
centered difference D of 569. At these
frequencies the symbol is at least
sin²(π/5)=(5−√5)/8>1/3. For the
computed triple z the tail norm is
bounded by

    min over j=1,…,11 of 3ʲ (‖Dʲz‖ + 10⁻¹⁴),

where Dʲz is computed by repeated pairs
of half differences. The additive term
covers at most 22 contraction roundings
on norm below .17. Norms use a 10⁻⁷
relative guard, ample even for the
6N-square reductions here under 569's
binary64 assumptions. The driver checks
this tail bound below 3·10⁻⁸. Its
continuous and grid norms agree by
orthogonality. Since a band-limited
array has supremum below 6 times its
L² norm, the removal changes v by at
most 18·10⁻⁸. With the .15 bound in
569 and the small evaluation error,
this justifies .16 above.

Restoring the tail in both the sampled
and continuous moment costs at most

    2·57 L · 3·10⁻⁸/.0055.

No tail correction is needed for
momentum since that integrand is
quadratic without W. The numerical
integration and final rounding cost
below 10⁻⁶ in K. Indeed the weighted
absolute sums including spatial scale
and the momentum term are below 2
by the triple norm, with fewer than
20,000 ordinary roundings along a
term. The weight error costs below
10⁻¹³ times the computed A. Division
by the fixed |Q| and display rounding
to 10⁻¹⁰ are included. Combining the
terms independent of r gives less
than .0002. The driver checks

    60r + 10⁻⁶ < .000003 for A,B,
    3200r + .0002 < .0004 for K.

The first line uses 569's unweighted
quadrature estimate with the same
arithmetic allowance.

## Between sampled release times

Each panel spans 1/2048. The [566
energy argument](../566-invariants/README.md#how-much-can-the-curves-bend)
gives |A′|≤9A, |A″|≤93A, |B″|≤36A.
The observed nodes are below 2.48
in A. With the nodal allowance, even
exp(9/4096) times the nearer endpoint
value stays below 2.5.

As in [573](../573-centroid/README.md#interpolation-and-the-error-budget),
put F=2(1−|u|²)v. While coupled

    |Q| K′ = ∫ s Re(conj(w) F) ds − t P′.

Differentiate and integrate v_ss by
parts. The term from differentiating
the weight s is −∫Re(conj(v_s)F) ds=P′.
It cancels −P′. The remaining integral
terms are those for E″ with the factor
s. Their absolute estimates permit
|s|≤48 inside each bound. Consequently

    |K″| ≤ (48·93+16·36) A ≤ 12600.

For the deviation from the chord,
divide second derivative bounds by
8·2048². Add .000008 to each A,B
nodal allowance and .000376 to K.
Around each straight interpolation of
the displayed endpoint coordinates
the resulting allowances are .000011
and .000776 respectively.

### Decision bounds

For each panel take endpoint minima
and maxima widened by these amounts.
Under arbitrary errors expand each
A,B interval by another 2⁻ᵖ⁻¹. For
rounding instead apply the monotone
quantizer

    code_p(z) = floor(2ᵖ z + 1/2)

to the two ends. Keep a panel if its
A,B box intersects any opposite box,
including touching. All true ambiguities
are then among the retained panels.
This procedure can keep spurious
ambiguities because separate ranges
forget the common position within a
panel.

For the positive product use the
smallest lower K endpoint among the
survivors. For the negative product
use the largest upper endpoint. The
smaller signed distance from these
two bounds to the frozen threshold
is the available margin. A positive
margin permits additional absolute
K reading error strictly below it.
A negative margin alone settles nothing.

## What passed

The [measurements](tests.csv) use
5,377 release times on each trajectory.
Both passed the residual and tail
checks. Rounded-up worst bounds were

| Product | r | N/5 tail | A,B error | K error |
| ---: | ---: | ---: | ---: | ---: |
| +1 | 1.076·10⁻⁸ | 7.52·10⁻¹² | .000001646 | .000235 |
| −1 | 1.252·10⁻⁸ | 7.47·10⁻¹² | .000001751 | .000241 |

**K alone fails.** Even with the
nodal error allowance, K for matching
signs starts above 20.8 at 14.5 and
ends below at 15.5. For opposite signs
the same holds from 12.875 to 13.75.
By continuity both can give exactly 20.8.

The [decision table](controls.csv)
contains all precision settings. Some
useful rows follow. Margins refer to
K on the original scale.

| A,B measurement | Matching panels | Opposite panels | Margin |
| --- | ---: | ---: | ---: |
| Exact | 16 | 18 | .0112392880 |
| Arbitrary error p=12 | 115 | 131 | −.0055559860 |
| Arbitrary error p=13 | 67 | 76 | .0028755040 |
| Arbitrary error p=16 | 24 | 27 | .0101746551 |
| Rounded p=11 | 110 | 127 | −.0153599267 |
| Rounded p=12 | 68 | 68 | −.0013434180 |
| Rounded p=13 | 41 | 47 | .0048099184 |
| Rounded p=16 | 18 | 21 | .0109733906 |

The exact A,B test leaves matching
K≥20.7568548059 and opposite K≤20.7339307120.
The earlier collision shows that at
least one ambiguity is real. Both
precision models pass at p=16 with
more than the planned .001 K reading
allowance. At p=6 through 11 the
checker finds explicit opposite-product
nodes guaranteed to produce the same
rounded A,B and same threshold answer,
even allowing that .001 error.

The [checker](check.py) replays the
shared numerical certificate. It also
recomputes every panel decision with
integers by sweeping A interval starts
and ends and counting B overlaps.
The driver uses batched box intersections.
Both check witnesses including ties.
All coordinates differed from the
573 table and the independent finite
difference computation by at most
9·10⁻¹⁰. That solver uses integration
by parts for the gradient term in the
moment. These comparisons test the
implementation outside the proof.

## Follow-up after seeing the table

How many fractional bits do we need
on each of A,B with just **one common
threshold** on K? Keep exactly the
[launch, clock and readout above](#which-measurement),
with p the same on A and B. Allow
arbitrary decoding of their two codes
and the one comparison bit. No part
of this argument covers a threshold
that itself varies with the observed
codes or a general nonlinear encoding
of K.

**Twelve bits suffice with a calibrated
threshold.** The p=12 rounded boxes
already give matching K≥20.7438265820
and opposite K≤20.7409003496. The
post hoc threshold 20.74236 has margin
above .00145. The [tighter check](#reproduce-the-follow-up)
even certifies the *original* 20.74517
threshold. It leaves 12 potentially
common code pairs. Matching K is at
least 20.7469901844 and opposite K at
most 20.7409003496. The resulting
margin .0018201844 covers the .001
K reading allowance. The first panel
test lost the fact that the two
coordinates came from one time.

**Eleven bits cannot suffice.** At
p=11 the following pairs of ticks
(2048q) each share both rounded
codes under the nodal error bound.

| Matching | Opposite | A,B codes | K for both |
| ---: | ---: | --- | --- |
| 30507 | 27180 | 4824, −4294 | above 20.749 |
| 30624 | 27320 | 4818, −4288 | below 20.740 |

For the first pair to give opposite
bits, the threshold must lie between
two values above 20.749. For the
second it must lie between two below
20.740. No one threshold can do both,
even with exact K before comparison.
The same reasoning with changed witnesses
covers every integer p from 0 to 10.
We check them separately since rounding
boundaries need not nest.

**Arbitrary errors are different.**
Take matching tick 30608 and opposite
tick 27301. Even with nodal allowance
each coordinate difference is below
1/4096. Both true A,B vectors can thus
give the same reading under errors
of at most 1/8192 per coordinate. Both
K are strictly below 20.74517. This
defeats the fixed threshold even with
perfect K. Hence the p=13 arbitrary
error guarantee with this threshold
cannot be extended to p=12.

### Reproduce the follow-up

Run the following standard-library
calculation in this study's directory
after verifying the two tables. To
test the fixed threshold at p=12,
retain the common interpolation
parameter on each panel. For each
nearby code pair, intersect [0,1]
with the fractions of the chord that
can enter **both** rounding cells,
widening each by the .000011 allowance.
Including the open upper edge is
conservative. Keep the whole K range
of any panel passing this test.

```python
import csv
from fractions import Fraction as Q
from itertools import product

U = 10**10
with open("tests.csv", newline="") as stream:
    data = csv.reader(stream)
    next(data)
    rows = {int(t): tuple(map(int, values)) for t, *values in data}
pos = {t: r[:3] for t, r in rows.items()}
neg = {t: r[3:] for t, r in rows.items()}

def code(v, p):
    return (v*2**p + U//2)//U

def sure(triple, p):
    a, b, k = triple
    lo = (code(a-30000, p), code(b-30000, p))
    assert lo == (code(a+30000, p), code(b+30000, p))
    return lo

for p in range(12):
    high = (pos[30507], neg[27180 if p >= 9 else 27194])
    low = ((pos[30624], neg[27320]) if p >= 10
           else (pos[30618], neg[27310]))
    for pair in (high, low):
        assert sure(pair[0], p) == sure(pair[1], p)
    lower = min(x[2] for x in high)-4000000
    upper = max(x[2] for x in low)+4000000
    assert lower > upper
    print(p, sure(high[0], p), sure(low[0], p), lower/U, upper/U)

cut = 207451700000
a, b = pos[30608], neg[27301]
assert max(a[2], b[2])+4000000 < cut
assert all((abs(a[i]-b[i])+60000)*4096 < U for i in (0, 1))

def cells(values):
    out = {}
    error = 110000
    for t in range(26368, 31744):
        a, b = values[t], values[t+1]
        options = [range(code(min(x,y)-error, 12),
                         code(max(x,y)+error, 12)+1)
                   for x, y in zip(a[:2], b[:2])]
        for label in product(*options):
            lo, hi = Q(0), Q(1)
            for x, y, c in zip(a, b, label):
                left = Q((2*c-1)*U, 8192)-error-x
                right = Q((2*c+1)*U, 8192)+error-x
                if y == x:
                    if not left <= 0 <= right:
                        lo, hi = 1, 0
                    continue
                u, v = sorted((left/(y-x), right/(y-x)))
                lo, hi = max(lo, u), min(hi, v)
            if lo <= hi:
                out.setdefault(label, []).extend([a[2], b[2]])
    return out

plus, minus = cells(pos), cells(neg)
keys = plus.keys() & minus.keys()
lower = min(min(plus[k]) for k in keys)-7760000
upper = max(max(minus[k]) for k in keys)+7760000
print("p=12 common codes, bounds, margin", len(keys),
      lower/U, upper/U, min(lower-cut, cut-upper)/U)
```

These are fractional bits per coordinate,
in addition to sign, integer range,
the threshold bit and a calibrated
decoder. Smaller encodings of these
particular trajectories may exist.
There is no reduction here in the
cost of acquiring the field data.

## A different bit from a change of origin

The minimum of 12 above applies to a
particular architecture. What if the
comparator itself has access to the
full analog values of E,P? Changing
the origins in the moment effectively
forms a new linear combination

    F = K − 3A + 9.68B
      = [∫(s−3)e ds − (t−9.68)P]/|Q|.

This is A times the position relative
to 3 obtained by extrapolating the
free center of energy back to time
9.68. That time precedes all releases.
It is an extrapolation only. At t=16
the numerator is one spatial integral
of (s−3)e + 6.32 Re(conj(w)v_s).

**Exploratory choice.** After the initial
tests we inspected the saved trajectories,
including a coarse view at every 256th
tick. At both ends of the interval the
matching values of K rose with A and
fell with B. Compare the endpoint pairs
in the order of increasing release time.

| Product | A | B | K |
| --- | ---: | ---: | ---: |
| +1 | 2.40821 | −2.16182 | 21.55182 |
| +1 | 2.32911 | −2.06632 | 20.38973 |
| −1 | 2.37689 | −2.11738 | 21.02000 |
| −1 | 2.36869 | −2.12461 | 21.06604 |

We tried to balance the two positive
endpoint scores while putting both
negative endpoints lower. With the
coefficient of A set to −3, offsetting
the positive endpoint difference gives
(1.16209−3·.07910)/.09550≈9.68 for
the coefficient of B. The threshold
was placed between the estimated scores.
Sparse interior readings looked consistent.
These settings use the same data as the
test and make no held-out prediction.

Before evaluating the full range we
predicted that **F>−6.6026** alone
reports matching signs throughout,
with signed margin at least .001 after
including the panel allowances. Continue
the previous reproduction with

```python
def shifted(row):
    a, b, k = row
    return 100*k-300*a+968*b+6602600000000

allow = 100*7760000+(300+968)*110000
first = min((shifted(r), t) for t, r in pos.items())
second = max((shifted(r), t) for t, r in neg.items())
margin = min(first[0], -second[0])-allow
print("shifted scores and ticks", first, second)
print("allowance, margin", allow/10**12, margin/10**12)
```

Each score is F+6.6026 in units of
10⁻¹². A linear combination of chords
is another chord. The same release time
applies to all coordinates, so endpoint
extrema plus .00091548 bound the whole
range. This reader combines values
**before quantizing**. It cannot be
implemented from the old comparison bit
and arbitrarily coarse A,B codes alone.

**The test passed.** The smallest matching
score was .003068969200 and the largest
opposite score was −.003658987044. Both
occurred at the final node 31744. After
the allowances the signed margin is at
least **.0021534892** on the continuous
release interval. No lookup or separate
A,B codes need leave this comparator.

Precision has a cost inside the reader.
At t=16 let M=∫s e ds/|Q|. Using
F=M−3A−6.32B, the error is at most

    |δM| + 3|δA| + 6.32|δB|.

For instance .001 error in M and
1/8192 error in A and B each cost
less than .002138 together. This assumes
accurate coefficients, threshold, clock
and normalization. A change of origins
by δs,δt alone costs up to
2.5(|δs|+|δt|) since |B|≤A<2.5.
The guarantee concerns a known launch
family and a calibrated measurement of
the whole detector. It makes no claim
for different pulse settings.

    python run.py 579
    python -B experiments/579-moment/check.py --details
