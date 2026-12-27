# 566 · A record that can outlast the pulse shape

**The detector's energy and momentum
can each carry the sign product after
release.** At release time 16 either
quantity gave 10/10 correct answers
on new trials using the planned rule.
At release time 14 both gave 0/12.
In that case the association reversed
systematically. A conserved reading
can keep its value while its meaning
depends on the preparation.

## What is conserved?

Use the [two-field equations](../551-packets/)
of [565](../565-release/). Write w=v_t
and F=g(1−|u|²)v. The detector obeys

    v_tt = v_xx − v − 16|v|²v + F.

Integrate over the periodic line. Define
detector energy E, signed momentum P and
phase charge Q by

    E = ∫ [(|w|² + |v_x|² + |v|²)/2 + 4|v|⁴] dx,
    P = −∫ Re(conj(w) v_x) dx,
    Q = ∫ Im(conj(v) w) dx.

Differentiate E and integrate the gradient
term by parts. All terms cancel except
the work of F. Differentiating P leaves
only the forcing term because the other
contributions are spatial derivatives
and integrate to zero. Thus

    E′ = ∫ Re(conj(w) F) dx,
    P′ = −∫ Re(conj(F) v_x) dx.

For Q, the integral of conj(v) v_xx is
real by parts. All remaining terms in
the derivative are also real before
the imaginary part is taken. So Q′=0
**even while coupled**. At launch
Q=−√5 ∫ |v|² dx depends only on the
probe amplitude b. It can never acquire
the input signs in this model.

At release g drops from 2 to 0. Positions
and velocities stay continuous, as do
these three integrals. Total system
energy also contains the cross term

    (g/2) ∫ (|u|²−1)|v|² dx.

Removing it changes the total by its
negative. Subsequently F=0. All three
detector integrals then remain constant
for as long as the smooth, undamped
evolution with these boundaries holds.
This is a balance law. The numerical
test covers four units of free flight.

## Reading the record

We used [12 new launches](PLAN.md)
with two probe strengths and three
choices of pulse placement and amplitude.
We fixed the first sign to +1. Reversing
both signs leaves the detector identical
by symmetry. The target is still their
product. Each launch branches at five
different release times q. We also tried
turning off the coupling from launch.
That [control](controls.csv) gave the
same readings for both products.

Read A=E/|Q| and B=P/|Q| four units
after release. At q=16 use one calibration
pair, n=30, a=−5, amplitudes .68 and .71.

| Signs | A | B | A change since launch | B change since launch |
| --- | ---: | ---: | ---: | ---: |
| Same | 2.313010 | −2.050316 | −.052612 | +.077034 |
| Opposite | 2.378595 | −2.136945 | +.012973 | −.009595 |

The launch quantities serve as diagnostics.
The reader uses only its final measurement
and these two reference values for each
coordinate. It selects the nearer one.
When using both coordinates it takes the
nearer point in Euclidean distance.

| Release q | A alone | B alone | Joint rule |
| ---: | ---: | ---: | ---: |
| 12 | 6/12 | 6/12 | 6/12 |
| 14 | 0/12 | 0/12 | 0/12 |
| 16, excluding calibration | 10/10 | 10/10 | 10/10 |
| 18 | 12/12 | 12/12 | 12/12 |
| 20 | 11/12 | 8/12 | 10/12 |

At q=16 each pair differed by at least
.08662 in one coordinate. At q=12 every
rule answered “opposite.” At q=14 every
matching A was above 2.374 and every
opposite A below 2.345. All matching B
were below −2.122, all opposite B above
−2.091. Both orderings reversed relative
to the calibration. The result was a
systematically wrong decoder. The record
itself could be read by reversing each
answer in that group.

## If release time is unknown

Both coordinate ranges overlap between
products in the pooled [table](tests.csv).
A stronger check became clear afterward.
Keep n=30, a=−5 and the calibration pulse
amplitudes fixed. Consider these four
measurements.

| Signs | q | A | B |
| --- | ---: | ---: | ---: |
| Same | 14 | 2.394027 | −2.147886 |
| Same | 16 | 2.313010 | −2.050316 |
| Same | 18 | 2.325436 | −2.071684 |
| Opposite | 14 | 2.336508 | −2.082304 |

The fourth point lies inside the triangle
formed by the first three. At its A value
the edges from 18 to 14 and 16 to 14 give
B about −2.0840 and −2.0786 by linear
interpolation. They bracket −2.082304.
Equivalently, call the fourth point X
and take consecutive oriented edges U,V
around the triangle in table order. The
three determinants det(V−U,X−U) in the
stored integer units are

    298913044035245
    104635973920179
    115277532978586

All are positive. A linear combination
plus a constant that assigns one sign
to all three corners must assign that
sign throughout their triangle. Thus
no straight decision line can separate
even these four points. Comparing
distances to two reference points
always gives such a line for distinct
references.

On this finite grid the closest pair
with opposite products was about .00099347
apart. A table of all 60 points would
therefore permit nearest-point lookup
if the Euclidean error is below .000496
and the inputs belong to the table.
This is a retrospective bound. Other
launches or intermediate release times
could defeat it.

For a choice between 14 and 16 one bit
of release information suffices here to
reverse the decision when needed. Naming
one of five release times exactly costs
three bits in a fixed-length code. The
latter cost describes a possible timing
record. It is no lower bound on the
information needed to read a sign.

## Costs of the measurement

An isolated detector needs no clock
after release for these whole-line
integrals. It does need fields, spatial
gradients and velocities everywhere,
with a common observation time or a
way to integrate the conserved quantities.
This is much more access than the
three intensity samples in 565. On N
grid sites a fixed difference stencil
costs O(N) arithmetic per reading. A
Fourier derivative costs O(N log N).

A common amplitude factor cancels from
P/|Q|. The quartic part of E/|Q| still
depends on absolute calibration. Also
|Q| scales as b², so maintaining fixed
precision in A,B as b decreases requires
absolute errors of order b² in the
integrals. The rule accepts no supplied
b. The wave dynamics still depend on b.

## Checks

The [driver](invariants.py) uses [565's
Fourier propagation](../565-release/) on
768 and 1536 sites. It computes spatial
derivatives spectrally and integrates the
two exchange rates by Simpson's rule
with spacing 1/32. The [checker](check.py)
uses scaled detector fields on 1536 and
2304 sites. It computes the gradient
energy from a discrete Laplacian and
uses a centered derivative for momentum.
It checks energy exchange against the
other field and the cross term, and
momentum exchange against the other field.

Both methods agreed on every decision.
The largest refinement change was below
1.24·10⁻⁸. Agreement with the stored
values was within 1.13·10⁻⁹. On the
finer grids, errors in exchange divided
by |Q| were below 7.89·10⁻⁹. Relative
total energy drift was below 9.32·10⁻¹⁰
and edge error below 1.69·10⁻¹².
Relative Q drift during coupling was
below 8.17·10⁻¹¹. After release, absolute
drifts of A,B and relative drift of Q
were all below 7.93·10⁻¹¹, which rounds
to zero at the saved precision.

    python run.py 566
    python -B experiments/566-invariants/check.py --details

### Does the obstruction apply to all six settings?

Yes, on this grid. For each of the six
fixed triples of detector strength, shift
and amplitude pair, connect the matching
points at releases 12 and 20 by a line
segment. Connect two opposite points
using the times in the table.

| n | a | Releases for opposite signs | Minimum absolute determinant, rounded down |
| ---: | ---: | --- | ---: |
| 30 | −5 | 12 and 14 | .000192 |
| 30 | 0 | 14 and 16 | .000155 |
| 30 | 3 | 14 and 16 | .000138 |
| 54 | −5 | 12 and 14 | .000205 |
| 54 | 0 | 12 and 14 | .000157 |
| 54 | 3 | 14 and 16 | .000112 |

For endpoints X,Y of one segment, compute
det(Y−X,Z−X) for each endpoint Z of
the other. The two signs differ. Exchange
the segments and the same holds. This
checks a strict interior crossing in each
case. To reproduce, use the A,B integer
columns of [tests.csv](tests.csv) directly.
Divide the four determinants by 10¹⁸
to recover the units in this table.

Every coordinate difference is below .13
in magnitude. Moving each coordinate
by at most 10⁻⁵ changes a determinant by
at most 8(.13)10⁻⁵ + 8·10⁻¹⁰, too small
to change any of the signs. This is a
stability calculation on measured points.
It is not a rigorous bound on integration
error.

This check came after the planned tests.
Even fitting a separate linear threshold
for each setting cannot handle the five
release times. The segments here are
geometric tests of linear separability.
They are not the paths the wave takes
between the sampled release times.

## Could even a nonlinear reader fail?

**Yes, if the computed readings are
within .002 of the true vectors at the
sample times.** At one fixed launch
setting the two products would give
exactly the same pair (A,B) at different
release times. Even an exact reader of
that pair could then fail. We can bound
what happens between samples analytically.
We have no certified bound on the
continuum solver error at the samples.

Keep n=30, a=−5 and amplitudes .68,.71.
Let R₊(s) and R₋(t) be (A,B) for matching
and opposite signs released at times s
and t respectively. Read both at the
same time 16, after either release.
The reader receives no release time.
By conservation we can evaluate both
quantities at release itself.
Thus each curve is just the history of
those quantities under continued coupling.
Seek a zero of

    G(s,t) = R₊(s) − R₋(t)

on [14.5,15.5] × [12.875,13.75].
This is a follow-up to the planned grid.
It does not ask for equality at one
common release time.

### How much can the curves bend?

Use the smooth periodic equations and
let H be the conserved total energy
before release. For the [launch bump](../551-packets/PLAN.md#launch)
f define

    Jₚ = ∫₋₈⁸ cos²ᵖ(πx/16) dx = 16 (2p choose p)/4ᵖ,
    I = ∫ |f′|² dx = π²(J₁₅−J₁₆) = π² J₁₆/31.

The cosine power integral follows by
keeping the constant Fourier term.
Thus J₁₆<2.24, I<.714 and J₃₂≤J₁₆.
At launch |u|=1. The signal cross terms
cancel between |u_t|² and |u_x|² because
the pulses move in opposite directions.
For amplitudes α,β and b=1/n this gives

    H = (α²+β²)I + b²(.9I+5J₁₆) + 4b⁴J₃₂ < .71.

Here α²+β²≤.9685 and b≤1/30 for all
six settings. We use only H≤1 below.

Write z=1−|u|². In addition to the
kinetic, gradient and |v|²/2 terms,
the energy density contains

    z²/4 − z|v|² + 4|v|⁴ = 3z²/16 + 4(|v|²−z/8)².

Use spatial L² norms. For any periodic
field y,

    sup |y|² ≤ ‖y‖²/96 + ‖y‖ ‖y_x‖.

Indeed the total variation of |y|² is
at least twice its range and at most
2‖y‖ ‖y_x‖. With D=√(1+2/96) this gives
sup |v|≤D√E. For y=|u|−1 use |y|≤|z|,
|y_x|≤|u_x| almost everywhere and
3‖y‖²/16+‖y_x‖²/2≤H. The arithmetic
and geometric mean inequality gives
‖y‖ ‖y_x‖≤√(8/3)H. Hence

    sup |u| ≤ 1+√[(16/(3·96)+√(8/3))H] < 2.3,
    sup |z| < 4.3,    ‖z‖² ≤ 16H/3.

Put M=2.3, Z=4.3 and F=2zv as above.
Then |E′|≤2ZE<9E. Differentiate the
two exchange laws again and integrate
by parts, using real inner products.

    E″ = ⟨F−v−16|v|²v,F⟩ − ⟨v_x,F_x⟩ + ⟨w,F_t⟩,
    P″ = ⟨w,F_x⟩ − ⟨v_x,F_t⟩.

The product rule gives

    ‖(F_x,F_t)‖ ≤ 2Z√(2E) + 4MD√(2HE).

Since ‖(v_x,w)‖≤√(2E), the terms with
derivatives of F in each line together
cost at most (4Z+8MD√H)E<36E. The
remaining term costs at most

    ‖F‖² + 2Z(‖v‖²+16∫|v|⁴ dx)
      ≤ [(64/3)D²H + 8Z] E < 57E.

Thus |E″|≤93E and |P″|≤36E. Since Q
is constant, either vector curve has
Euclidean second derivative norm at
most 100A.

### Why a turn around zero implies a collision

Go counterclockwise around the rectangle
in (s,t). Evaluate G every h=1/512 along
the boundary, round each coordinate of
each difference to the nearest 10⁻¹⁰
and join consecutive vertices. The
computed polygon winds once clockwise
around zero, giving winding number **−1**.
Its distance from zero stays above
**.00446**, including along its edges.

Suppose each computed R₊ or R₋ at a node
has Euclidean error ≤.002. Every computed
A is below 2.38, so the true nodal values
are below 2.5. Between nodes, integrate
|A′|≤9A from the nearer endpoint to get
A≤2.5 exp(9h/2). Linear interpolation
of the true vectors therefore costs at
most

    100 · 2.5 exp(9h/2) h²/8 < .000121

in Euclidean distance. The scalar
interpolation bound applies to the
projection in any unit direction,
including the direction of the error.
Only one release time changes along
each side. So we need just one such
interpolation allowance for G. The
two nodal errors add at each vertex
and linear interpolation preserves
their bound. With rounding, the total
distance from the polygon is below

    .002 + .002 + .000121 + 10⁻¹⁰ < .00446.

The straight deformation from the polygon
to the true boundary curve therefore
avoids zero. The winding number is the
net change of a continuous angle along
a loop divided by 2π. It is an integer
and stays constant in such a deformation.
Indeed sufficiently close loops avoiding
zero have a continuous angle difference
in (−π,π) that returns to its starting
value. If G never vanished anywhere
inside, shrinking the rectangle to its
center would continuously shrink this
loop to a point while still avoiding
zero. A point has winding zero. Thus
the nonzero winding forces a collision
in the interior under the stated error
assumption.

### Reproducing the boundary check

This is a follow-up to the five release
times. The two original tables do not
contain the dense traces. We first
looked for intersections of successive
straight segments with steps 1/8, 1/16
and 1/32 from time 12 through 20. Both
solvers suggested a crossing near
(14.9233,13.3054). We then fixed the
rectangle and predicted a winding of
magnitude one, clearance above .0002,
sampled A below 2.5 and differences
between solvers below .00001. The
rectangle was selected using the first
look. This refinement checks the same
case at higher resolution.

Run the following code from this study's
folder, with Python and NumPy as for
the main tests. It uses only the coupled
wave up to each release. At that instant
the values A,B are already the values
that will persist after release. The
interval endpoints in the code are in
eighths of a time unit.

For the winding we count directed
crossings of the positive horizontal
ray with a half-open convention on
heights. The shortest distance to a
segment comes from an endpoint or an
interior perpendicular projection. On
the rounded polygon the determinants,
winding and squared distances are exact
until the final conversion for display.

```python
from fractions import Fraction
import numpy as np
from invariants import Invariants, BASE, wave
from check import Flux

def trace(m, sign, first, last):
    key = (*BASE, 1, sign)
    spectral = isinstance(m, Invariants)
    if spectral:
        y = m.launch(key)
        m.advance(y, 2, first)
        a, c = m.a/2, (m.a+m.b)/2
    else:
        y, p = m.begin(key)
        m.advance(y, p, 2, first)
    out = []
    for k in range(1 + (last-first)*m.rate//8):
        if k and spectral:
            for h, op in ((a, m.long), (c, m.reverse), (c, m.long)):
                wave.kick(y, h, 2)
                wave.drift(y, op)
            wave.kick(y, a, 2)
        elif k:
            m.advance(y, p, 2, Fraction(8, m.rate))
        z = (m.quantities(y) if spectral else m.values(y, p))[0]
        out.append(z[:2] / abs(z[2]))
    return np.array(out)

def polygon(x, y):
    return np.vstack((x[:-1]-y[0], x[-1]-y[:-1],
                      x[:0:-1]-y[-1], x[0]-y[:0:-1]))

def stats(curve):
    scale = 10**10
    v = [tuple(map(int, p)) for p in np.rint(scale*curve)]
    turn = 0
    least = scale**2
    for (a,b),(c,d) in zip(v, v[1:]+v[:1]):
        det = a*d-b*c
        turn += int(b <= 0 < d and det > 0)
        turn -= int(d <= 0 < b and det < 0)
        size = (c-a)**2+(d-b)**2
        hit = a*(a-c)+b*(b-d)
        least = min(least, a*a+b*b)
        if 0 < hit < size:
            least = min(least, Fraction(det**2, size))
    return turn, float(least)**.5 / scale

def run(m):
    x = trace(m, 1, 116, 124)
    y = trace(m, -1, 103, 110)
    print(stats(polygon(x, y)), max(x[:,0].max(), y[:,0].max()))
    return np.vstack((x, y))

data = run(Invariants(8))
other = run(Flux(24,512))
print(np.linalg.norm(data-other, axis=1).max())
```

The first run uses 6,144 Fourier sites.
The second uses 2,304 sites with spatial
finite differences. Both gave winding
−1 and minimum distance .00446890668.
The largest energy ratio was 2.376891
to six decimals. The maximum Euclidean
difference between corresponding sampled
vectors was below 2.59×10⁻¹¹.

For the finer test, continue in the same
session. Intersect straight segments
near the earlier estimate to illustrate
the location. The winding computation
uses the entire boundary.

```python
fine = run(Invariants(16))
fd = run(Flux(32, 1024))
x, y = fine[:1025], fine[1025:]
pairs = ((x[::2], data[:513]), (y[::2], data[513:]), (fine, fd))
for a, b in pairs:
    print(np.linalg.norm(a-b, axis=1).max())

for i in range(410, 460):
    for j in range(405, 480):
        d = x[i+1]-x[i]
        e = y[j+1]-y[j]
        a, b = np.linalg.solve(np.column_stack((d, -e)), y[j]-x[i])
        if 0 <= a < 1 and 0 <= b < 1:
            print(14.5+(i+a)/1024, 12.875+(j+b)/1024, x[i]+a*d)
```

At step 1/1024 both windings stayed
at −1 and the distance was .004468909
to nine decimals. The change at common
Fourier nodes was below 2.65×10⁻¹².
The two finer methods differed by less
than 9.07×10⁻¹³. The estimated intersection
has release times **14.92334 and 13.30535**
with A≈2.35404 and B≈−2.09534.
These are numerical estimates. Agreement
of the methods does not certify the
.002 error hypothesis, uniqueness of a
root or those decimal places for the PDE.

### What if release is possible only on clock ticks?

Now restrict the two release times to
the grid nodes of the **same rectangle**.
This changes the question. The two curves
could cross between ticks while their
sampled points are all distinct.

On each grid round A and B separately
to p fractional bits with ties toward
positive infinity. Count distinct codes
that both sign products can produce. We
expected common codes at p=12 and none
at p=19. In the table f is the number
of ticks per unit of model time.

| f | Matching times | Opposite times | Shared codes at p=12 | p=13 | p=14 | p=15 | p=16 | p=17 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 513 | 449 | 6 | 5 | 0 | 0 | 0 | 0 |
| 1,024 | 1,025 | 897 | 7 | 6 | 4 | 1 | 1 | 0 |

All p from zero through 20 gave identical
codes node by node on both solvers.
The first disjoint sets were at p=14
and p=17, respectively.

At 1,024 ticks the matching release
14.5+433/1024 and the opposite release
12.875+440/1024 both gave the integer
pair **(154276,−137322)** at p=16.
This ambiguity needs no interpolation.
At p=17 the rounding step is below the
smallest cross-class distance in the
maximum norm, about 9.98×10⁻⁶. At 512
ticks the smallest such distance is
about 4.05×10⁻⁵. The p=14 result on
that grid depends on where the rounding
bins fall.

The sets tell us when a lookup is
possible on the specified grid. They
assume a known preparation, known
possible clock ticks, exact integral
readout before rounding and enough
storage or computation to form the
sets. They do not price the integer
parts, signs, sensor errors or register
for the clock. These are numerical
results from both solvers. We have no
certified distance to every rounding
boundary for the continuum wave.

Continue from the previous two code
blocks to reproduce the test.

```python
for f, a, b in ((512, data, other), (1024, fine, fd)):
    for p in range(21):
        def codes(z):
            return np.floor(z*2**p+.5).astype(int)
        q = codes(a)
        assert np.array_equal(q, codes(b))
        common = set(map(tuple, q[:f+1])) & set(map(tuple, q[f+1:]))
        print(f, p, len(common))
        if f == 1024 and p == 16:
            assert common == {(154276, -137322)}
            assert tuple(q[433]) == tuple(q[1025+440]) == next(iter(common))
```
