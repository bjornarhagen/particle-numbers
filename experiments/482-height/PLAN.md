# 482 · Count from the height of the first return

Can we discard the clock entirely?
Damping makes the wave dimmer
while we wait. If it comes back
quickly, its first return should
still be bright.

## What to measure

Keep [457's equation and launch](../457-nodes/PLAN.md).
On the ring of radius R=5/2 use
physical distance x, θ=x/R, k=n/R,
integer **n≥10⁶** with no upper
bound. Start at P(x)=exp(i[kx+ψ(x)])
with velocity −5P/4. For smooth
real periodic ψ keep the first four
x derivatives of exp(iψ) bounded
in magnitude by 1/4. Observe raw
brightness B=|u|² continuously
from launch. Allow any continuous
strictly increasing change of time
covering the events below, even
a different one per camera.

Use three fixed sites at θ=0,2π/3,4π/3,
each with position error at most
.005 in physical distance. At each
site allow a continuous report with
either absolute error bound

    .05/n²    or    .002(1−B)².

The second option needs accuracy
relative to the brightness loss,
including an exact launch reading.
Neither the count nor any time
interval goes into the rule.

1. From launch wait for .25, then
   .75, then .25, each the first
   such reading after the previous
   event. Keep the **maximum report**
   h between the last two events.
2. Form the estimate at each site

       p̂=A/(1−h)−L/A,     A=π/2,   L=π²/8+25/16.

3. Multiply the mean of the three
   estimates by R and round to the
   nearest integer. Use exact arithmetic.

Predict correct recovery. Predict
also that two opposite sites can
give identical exact heights for
different counts. The observation
here is a continuous trace up to
the third event, reduced to one
scalar per site. We do not assume
a finite list of frames suffices.

## Local shape from the wave equation

Put d=ψ′, p=k+d(x), δ=1/p, q=pt.
Through q=5 we have p≥399999,
t<.000013. In this section use

    G(q)=5q sin q/32−cos q sin²q/8,
    D(q,δ)=exp(−qδ/2)(cos q−δ sin q+δ²G(q))².

The force integral of [472](../472-ceiling/PLAN.md#keep-the-force-in-the-first-picture)
gives

    |B−D|≤8t³≤1000δ³.                                      (1)

Here we need slightly larger t
and q than in 472. The following
bounds justify that extension.
With y=exp(t/4)u, the force is
(17/16−exp(−t/2)|y|²)y. On the
disk of radius 5/4 its magnitude
is below four and Lipschitz constant
below six. The characteristic
formula bounds |y| by 1+t+2t²<1.01,
so it stays in that disk. We have
|d|,|d′|≤1/4 and |d″|≤17/64 by
the first three phase derivatives.

Replace P(x+r) on the characteristic
triangle by U(r)=P(x)exp(ipr).
The error is ≤r²/8 and after
keeping i d′(x)r² U(r)/2 it is
at most (17/64)|r|³/6+r⁴/128
≤.05|r|³. Keep that term on the
two endpoints only. The initial
velocity integral costs ≤t³/24
in error. Inside the triangle
|y(s,x+r)−U(r)cos(ps)|≤t²/8+t+2t²
<1.01t by the same formula for t>0.
Thus freezing the force at time
zero on this cosine costs ≤7t
in its integrand, ≤3.5t³ overall.
After division by P(x) the force
integrates to δ²G by integrating

    sin(p(t−s))/p · [(5/16)cos(ps)−cos(3ps)/4]

from zero to t. Thus y/P differs
from the real expression inside
the square in D plus the imaginary
term i d′(x)t²cos(q)/2 by ≤3.6t³.
Squaring two lengths below 1.02
and allowing t⁴/64 for the imaginary
square proves (1). No small-q
expansion was used.

## Which maximum the events give

Write B₀ for D with G omitted.
Since |G|≤(25/32+1/8)|sin q|,
we obtain

    |B−B₀|≤1000δ³+3δ²|sin q|,
    |B−cos² q|≤6δ.

Indeed the damping costs at most
2.5δ(1+δ)² in B₀ and the sine term
at most 2δ+δ². Thus 0≤B≤1.001 and
either report differs from cos² q
by less than .003.

The three events lie successively
in the intervals

    [π/2−.6,π/2],  [π−.6,π−.4],  [π+.9,π+1.2].

This follows by continuity and
monotonicity of the comparison
cos² on each side of its extrema.
At .4, .6, .9, 1.2 the cosine squares
lie in (.84,.85), (.67,.69),
(.38,.40), (.12,.14), respectively.
So the observed maximum equals
the maximum of the report on

    I=[π−1.2,π+1.2].

Indeed [π−.4,π+.9] is always
observed between the last two
events. On the rest of I the report
is below .86 while at π it exceeds
.99. The same argument applies
to the true peak H=max over I of B.
No local extrema need be counted.

## Height through the second correction

Put α=atan δ, β=atan(δ/4).
We have

    B₀=exp(−qδ/2)(1+δ²)cos²(q+α).

The maximum on I occurs at
q*=π−α−β. In fact the derivative is

    −2 exp(−qδ/2)(1+δ²)√(1+δ²/16) cos(q+α) sin(q+α+β).

It points toward q* with magnitude
at least .4|q−q*|, since the
exponential exceeds .99,
−cos(q+α)>.30 and |sin(q−q*)|
≥.7|q−q*| for |q−q*|≤1.201.
Consequently

    H₀=B₀(q*)=(1+δ²)/(1+δ²/16) exp[−Aδ+δ(α+β)/2],
    H₀−B₀(q)≥.2|q−q*|².

The force correction vanishes
at q=π. More precisely, its
brightness cost is bounded by

    3δ²|q−π|≤3δ²|q−q*|+3.75δ³.

Subtract the quadratic loss. The
linear term can gain at most
11.25δ⁴. For the lower estimate
just evaluate B at q*. This gives

    |H−H₀|≤1005δ³,
    |H−(1−Aδ+Lδ²)|<1100δ³.                                 (2)

For the second bound, δ(α+β)/2
differs from 5δ²/8 by ≤.18δ⁴
using v−v³/3≤atan v≤v for v≥0.
For the negative exponent z above,
the exponential through z²/2 has
error ≤A³δ³/6. Replacing z²/2 by
A²δ²/2 costs at most 5Aδ³/8.
The prefactor equals 1+15δ²/16
up to δ⁴ and |exp(z)−1|≤Aδ.
Together these errors cost <4δ³.

## Turn the estimate into a count

Under the second detector bound,
both maps B↦B±.002(1−B)² increase
on [0,1.001]. Thus |h−H| is at
most .002(1−H)²≤.002(1.58/p)²
<.05/n². In either case write

    h=1−A/p+w/p²,
    |w−L|≤1100/p+.008(p/k)²<.011,

since p/k and k/p are within
.000001 of one. Hence |w|<2.82
and 1−h>0. The slope error is

    |w/(A−w/p)−L/A|
       ≤.011/A+2.82²/[p A(A−2.82/p)] < .0072.

The average of d on the ideal
grid has magnitude below .185
by [471's Fourier bound](../471-early/PLAN.md#why-averaging-three-works).
A position shift costs ≤.00125
by the d′ bound. The total error
in turns is below

    2.5(.185+.00125+.0072)<.484.

## Two limits

**Two opposite heights.** Take
n,n+1 with ψ respectively
+a sin(2θ), −a sin(2θ), .24≤a≤.26.
By [471's derivative and symmetry
checks](../471-early/PLAN.md#two-sites-at-opposite-ends)
these are allowed and each wave
gives equal readings at 0 and π.
The local slopes k+.8a, k+.4−.8a
differ by −.016 and +.016 at
the two endpoints. The derivative
of 1−A/p+L/p² on [k,k+.4]
is between 1.55/k² and 1.58/k².
Since .016·1.55>2200/k, (2)
forces the actual heights to
exchange order. H depends
continuously on a by the bounded
force comparison of [456](../456-ripple/)
and the maximum on the fixed
compact interval I in q. For an
interior a both heights therefore
match exactly. This covers one
site as a subset. It concerns the
heights, leaving arbitrary pairs
and other observables open.

**Even the whole early trace.**
Take pure n and n+1 with no ripples.
At equal q∈[0,5] the two raw
histories may use different clocks,
t=q/k and t=q/(k+.4). Every site
is equivalent. Since

    |∂D/∂δ|≤2(1+δ+δ²)(1+2δ)+2.5(1+δ+δ²)²<4.51,

(1) puts the difference below
(4.51·.4+2000/k)/k²<1.81/k².
Their midpoint gives identical
reports at all sites with errors
≤6/n² and ≤6/(n+1)² respectively.
Thus the order of the absolute
accuracy is necessary in this
early window with unknown clocks.
This says nothing about waiting
for later returns.

## Checks before scoring

Use n=10⁶, 1346269, 102334155,
10¹², 10¹⁸ in order. For each use
a=0,…,4 with the following phases
at nominal positions.

| a | phase ψ | Rd at the three sites |
| ---: | ---: | --- |
| 0 | 0 | 0, 0, 0 |
| 1 | .26 sin(2θ) | .52, −.26, −.26 |
| 2 | −.26 sin(2θ) | −.52, .26, .26 |
| 3 | .1 sin(3θ) | .30, .30, .30 |
| 4 | −.1 sin(3θ) | −.30, −.30, −.30 |

For b=−1,0,1 in order take
synthetic heights H₀+.004b/k²
at each local p. They are feasible
by (2) since 1005/p³+.004/k²
<.008/k². Adding a constant
detector bias equal to the needed
height shift realizes each one
by the event argument. These
check the inverse and margins.
They require no simulated trace.

In `tests.csv` give 75 rows

    n,a,b,shift,first,call,alone,naive

Shift is the count estimate minus n,
first the same for the first camera
alone. Round both down in units of
10⁻⁹. Give the rounded counts from
unrounded estimates using all three,
the first alone and all three with
the subtraction L/A omitted.
Predict all calls correct with
|shift|<.308 turns. Predict alone=n
except n+1 at a=1 and n−1 at a=2.
Predict naive=n+4 except n+5 at a=3.

In `controls.csv` give five rows

    n,left,right,pure,bits

Give n² times the differences of
H₀ for n minus n+1 at the opposite
cameras with ripple amplitudes
.24, .26 and zero respectively.
Round down in units of 10⁻⁹.
Include 2010n²/k³ on either side
when judging true differences.
Predict (−.20,−.12), (.12,.20),
(−3.97,−3.88) respectively.
Give the least integer bits with
2^(−bits)≤.05/n². Predict 45 at
10⁶ and more than 120 at 10¹⁸.

Use two independent standard
Python routes with outward rational
bounds. The driver uses Machin's
formula, separate arctangents
and the direct H₀ exponential.
The checker uses π from arctangents
of 1/2 and 1/3, the tangent sum,
small sine and cosine at the
peak and reciprocal exponential.
Check scalar guards, rounding and
all decisions. Retain any misses,
leaving disagreement or inadequate
precision open. Compare all rows
by default with additional detail
under `--details`.
