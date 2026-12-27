# 524 · Save two or three bits from the middle peak

**Two bits suffice to recover the starting
count. Three bits recover the count and tell
which part of the wait had the missed or
extra increment.** These are the smallest
fixed whole-bit budgets for the [measurement
in the plan](PLAN.md). The camera can discard
the middle height before seeing the last one.

Keep [519's camera](../519-split/), exact
marker and error model. The count is n≥10⁷
and the brightness error can be as large as
n^(−3/2). Retain the second low peak height
b₀ and set the nominal waits from it.

    m=floor(20√[π/(1−b₀/F)]),    q=floor(m/3).

The camera measures b₁ after q+e₁ returns
and b₂ after a further m−q+e₂. At most
one increment is missed or duplicated, so
|e₁|+|e₂|≤1. The reader receives b₀,b₂
unchanged, plus one label chosen at b₁.
There is no extra count or timing channel.

The bit budget covers **only the label**.
The endpoints still need high precision.
The camera still observes continuously,
counts locally and uses exact calculations
on the stored values. No bound on working
memory follows from the label size.

## Which information survives?

For xᵢ=−2 log(bᵢ/F), the reading at one
third of the wait tells us the relative
lengths of the two parts. A missed increment
in the first part shifts this fraction twice
as far as a duplicate in the second part.
For just the count we need only the total
number of returns waited. Two pairs of cases
can then share the same answer.

| e₁ | e₂ | Full code 2e₁−e₂ | Short code | Actual wait |
| ---: | ---: | ---: | ---: | ---: |
| −1 | 0 | −2 | 1 | m−1 |
| 0 | 1 | −1 | −1 | m+1 |
| 0 | 0 | 0 | 0 | m |
| 0 | −1 | 1 | 1 | m−1 |
| 1 | 0 | 2 | −1 | m+1 |

## A label before the last height

The camera does not yet know the full or
short code at b₁. Instead, choose c=18/5
and M=6 for full recovery, or c=4 and M=4
for count only. At the middle peak compute

    A=cq log((x₁−x₀)/x₀),    r=floor(A) mod M.

Keep only the remainder r. At the end, from
the two retained heights calculate

    B=cq log(q(x₂−x₀)/(m x₀)).

Among the corresponding codes z in the table
choose the one minimizing the distance of
r+.5−B−cz/3 to the nearest multiple of M.
This gives the actual wait w. Then apply
[519's count rule](../519-split/README.md#read-the-ratio)
using w and the two endpoints.

### Why rounding works

[519](../519-split/README.md#locate-the-increment)
proves that for the full code Z=2e₁−e₂,

    L=m(x₁−x₀)/(x₂−x₀)−q,    |L−Z/3| < .0013.

We have q≥13200 and |L|<.67. Subtracting
the two logarithms turns the ratio into
a difference. The log series gives

    A−B=cq log(1+L/q),
    |A−B−cZ/3| ≤ c(.0013+.67²/[2(q−.67)]) < .006.

Replacing A by the midpoint of its integer
bin costs at most .5, even on a boundary.
Reduction modulo M leaves the distance
unchanged. The true code therefore has
distance below .506. For the full code
the five predicted values are spaced 1.2
apart around a circle of length 6. For the
short code, values differing by 3 give the
same position since c=M=4. The remaining
three positions are 4/3 apart. Thus exactly
one code wins in each rule.

## Why fewer whole bits fail

Here are [three counts](controls.csv) with
exactly the same possible endpoints, even
at zero sensor error. All three use the
same nominal wait m=56,871.

| Count | Actual wait | Possible (e₁,e₂) |
| ---: | ---: | --- |
| 10,122,860 | 56,870 | (−1,0) or (0,−1) |
| 10,123,038 | 56,871 | (0,0) |
| 10,123,216 | 56,872 | (1,0) or (0,1) |

The reader must distinguish three counts
or five complete answers with these two
endpoints fixed. A one-bit label has two
values and a two-bit label has four. This
proves both whole-bit lower bounds.

### Exact agreement on three launches

Take the [family in the plan](PLAN.md#why-the-endpoint-heights-alone-cannot-decide).
For even p≥178 put m=639p/2, Nₛ=p(m+s)
with s=−1,0,1 and Kₛ=Nₛ/R. All counts are
even and at least 10⁷. Set

    v=400π/(m+.5)²,    b₀=F(1−v),    u=−2 log(1−v),
    d=πR/p,            b₂=b₀ exp(−d/2).

The first endpoint sets m exactly. The
nominal phase rate over d for m+s returns
is exactly Kₛ. The remaining task is to
shift both peaks slightly in time. Since
v≤−log(1−v)≤v/(1−v),

    H ≤ Kₛu/π ≤ H/(1−v),
    H=(640/639)(1+s/m)/(1+1/(2m))².

Here m≥56871, v<10⁻⁶ and the last ratio
in H lies between 1−3/m and 1. Hence

    .0045 < Kₛu−π < .0051.

Also u+d<.045 and Kₛd>120000.

Use [520's two sine harmonics](../520-slip/README.md#a-box-of-admissible-ripples)
with the same shift π−Kₛu at T+u and T+u+d
and independent perturbations of magnitude
at most 8/Kₛ. The shift including perturbation
has magnitude below .0052 and Kₛu<4.72.
These are the inputs to that interpolation
bound with slope target zero. The resulting
launch is admissible. The phase at T differs
from π−Kₛu by at most 9.18/Kₛ, so the peak
at Nₛ/2 is strictly low, earlier peaks high,
and Nₛ/2+1 is the second low. The swings end
before time four and the same gates apply.

By [520's fixed point argument](../520-slip/README.md#from-centers-to-maxima)
each launch admits a ripple giving both
target **maxima** exactly at the selected
indices. At s=±1 either part of the wait
can carry the error without changing either
endpoint. The middle peak can differ.

## Verification

Both rules gave all 100 predicted answers
in the [tests](tests.csv). All six and all
four label values occurred. All twelve
[examples](controls.csv) of shared endpoints
passed. The programs check the analytic
conditions for the fixed point. They do
not estimate the ripple at that point.

The tests use pure launches. The true peak
at floor(n/2) is high and the next one low
by [520](../520-slip/README.md#if-there-is-no-ripple-and-no-sensor-error).
The [reports in the plan](PLAN.md#checks-before-calculation)
differ from the center damping by .9 of
the sensor budget. The true peak correction
costs less than the remaining .1 in every
case. Offsets held through each measurement
and joined at low brightness realize these
reports continuously.

[The driver](label.py) uses units of 10⁻¹³⁰,
reduces log arguments by powers of two and
uses the series for twice the inverse
hyperbolic tangent. [The checker](check.py)
uses units of 2⁻³⁹⁰, reduces by powers of
3/2 and uses the alternating log series.
Both evaluate the ratio and logs separately.
Series tails cost less than one unit. Fewer
than 500 terms with bounded arguments and
at most 52 range reductions leave elementary
errors below 10⁻¹⁰⁶. The relevant differences
and deficits exceed 10⁻¹⁰. Even allowing
10⁴⁵ amplification for the ratios, floor
comparisons and display units, these fit
the guards of 10⁻⁵⁵ and 10⁻⁵³. The table
heights are rounded down to 30 places.

Run from this directory using standard Python.

    python3 -B label.py
    python3 -B check.py --details

## A deduction after the tests about alphabet size

For a **deterministic label computed only
from b₀,b₁ and fixed settings**, allowing the
full sensor error, the exact minimum alphabet
sizes are **six for both errors and four for
count only**. This strengthens the bit result
in a narrower model. In particular the label
encoder cannot use other observations. The
argument needs no continuity of the encoder.

Keep the even p family above and let p grow.
Keep the same m,q,b₀,u and put k=pm/R. For
integers 0≤j≤p/2, s=−1,0,1 and real
|λ|≤.24 use

    N=p(m+s)+2j,    K=N/R,    r=k+2j/R+λ,
    d=mπ/r,         D=r(1+s/m)−K.

For each j,λ we will have the same endpoints
x₀=u, x₂=u+d at all three counts. The five
possible full answers are the same error
patterns as before, with e₁+e₂=s. Moreover
**every** middle report in each interval

    x₁=u+(q+e₁)π/[r(1+s/m)] + η/k^(3/2),    |η|≤6

is feasible at its indicated count and
pattern. All estimates below are uniform
in j,s,λ,η and the five patterns.

### Realizing the intervals

Take y₀=u+η/(2k^(3/2)) and α=π−K y₀. Use

    ψ(θ)=α sin θ−(5/4)D sin(2θ).

Here K/k and r/k tend uniformly to one.
We have α→−π/639 since ku→640π/639.
Also D=λ(1+s/m)+2js/(Rm). Thus eventually
|α|<.006 and |D|<.242. The four physical
derivatives of ψ have respective bounds

    P=.2444,    Q=.19456,    U=.155264,    V=.1240576.

For exp(iψ) the first three lengths are
at most P, √(P⁴+Q²) and
√[(3PQ)²+(U+P³)²], all below .25. For the
fourth remove the unit factor. The real
part is (ψ′)⁴−4ψ′ψ‴−3(ψ″)². For its lower
bound use |ψ‴+.64ψ′|≤.192·.006. Thus its
magnitude is at most

    max(P⁴+4PU,3Q²+.192·.006)<.155354.

The imaginary part ψ⁗−6(ψ′)²ψ″ has magnitude
at most V+6P²Q<.193786. Combining them gives
√(.155354²+.193786²)<.2484.

At offsets h=0,q+e₁,m+s from return N/2+1,
write y=y₀+hπ/(K+D). Then y=O(k^(−1/2)).
At T+y the phase minus the intended multiple
of π is

    Ky+α+Dy−(1+h)π+O(y²)=D y₀+O(y²)=O(1/k).

The remainder follows from |Δ″|≤.25.
The center therefore differs from T+y by
O(k⁻²), using phase speed at least K−.25.
By 510 the corresponding log height
−2 log(H/F) also differs from y by O(k⁻²).
The second low is indeed N/2+1 because
α stays strictly negative and near −.005,
as in the preceding construction. All
required swings finish before time four.

The proposed three x values differ from
these true log heights by at most
3/k^(3/2)+O(k⁻²). Multiplying the raw
brightness error by N^(3/2) therefore costs
at most

    (3/2) F R^(3/2)+o(1) < .84

for large p. Hold the offsets constant
through the three peak measurements and join
them continuously at low brightness. Earlier
peaks are unchanged. These adjustments give
exactly the prescribed b₀ at every j,λ,s,η.
In particular the detector uses the same m
and q throughout. At fixed j,λ the prescribed
b₂ depends on neither s nor η.

### Why the smallest possible lists of labels fail

Suppose three labels suffice for count only,
or five for the complete answer. At each
fixed j,λ the two endpoints are shared by
exactly the three counts or five answers
in this construction. Their possible labels
must be disjoint. They exhaust the alphabet,
so each answer gets **one label** across
all its possible middle reports.

In particular the no-error case must have
one label throughout its x₁ interval. As λ
varies the last height can change. The
encoder has no access to that height. Its
first input b₀ is fixed, so wherever the
x₁ intervals overlap the labels agree.
For fixed j the centers vary continuously in
λ and all radii equal 6/k^(3/2). A finite
chain of overlapping intervals therefore
forces one label throughout the sweep.

Consecutive sweeps overlap too. At λ=.24
for j and λ=−.24 for j+1 the rates differ
by .8−.48=.32. The no-error interval centers
therefore differ by

    .32πq/[r(r+.32)].

Multiplying this by k^(3/2) gives a quantity
tending uniformly to .32π√(319.5 R)/3<9.48,
less than the sum 12 of the scaled radii.
Thus the no-error label is the same from
j=0 to j=p/2.

Finally take λ=η=0. At j=p/2 with no error,
the middle height equals the one at j=0
with (e₁,e₂)=(0,1). Both have x₁=u+qπ/(k+p/R).
So the latter must use the no-error label.
But at j=0 it shares both endpoints with
the no-error case **at j=0**, whose count
differs. This contradicts recovery for
either goal. The six- and four-symbol rules
are therefore optimal in this model.
