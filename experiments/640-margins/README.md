# 640 · Which gain survives timing error?

**1/32 maximizes one particular
margin.** It protects the final
score if the clocks are perfect,
the gain is exact and the reference
must be proportional to the second
signal. Clock error favors a gain
closer to 1/104. A fixed reference
can match even that timing limit.
The bounds below are exact in the
short-contact limit. The earliest
finite tests already broke a naïve
application of them.

## Limiting decision

Use [639](../639-copy/)'s first and
second signals X=Y−s,Y with 4≤Y≤12,
s=−1,0,1. Keep the third level Z
between 0 and .5. A level of one
means intensity δ=.01. Let the
two start intervals be π/√2+u,
π/√2+v. Write T=√2u, V=√2v.
Shrinking all contacts together
gives the limiting score

    R=|Z−exp(iV)(Y−X exp(iT))|.

As in [636](../636-reference/)
smooth dependence of these flows
on the parameters makes convergence
uniform on compact ranges. The rule
is unchanged below .5, increase
between .5 and 1, decrease above
1. Every tie is a miss. Keep these
thresholds fixed throughout.

## Perfect timing

At u=v=0 the three scores are
1+Z, Z and 1−Z. If Z=gY with
uncertain gain in [l,b], where
l=(1−η)g and b=(1+η)g, the smallest
distance to a threshold is

    min(4l, .5−12b).

The endpoints are attainable.
Balance them to maximize the
smaller one. This gives
g=1/(32+16η), hence 1/32 when
η=0, with margin .125. Allowing
a constant Z instead gives a
better margin. At Z=.25 it is
.25 without error, or .25(1−η)
with the same relative error.
In both families the largest
admissible relative error at a
given nominal gain, with a strict
score margin ρ required, follows
by imposing ρ<Z<.5−ρ at both
extremes.

An absolute energy error budget
is different. To cover a score
error radius ρ around a reading R,
the corresponding energy interval
is 2(δh)² times

    [max(0,R−ρ)²,(R+ρ)²].

For the ideal 1/32 copy a symmetric
energy error **strictly below**
2(δh)²(.25−.375²) fits all three
cases uniformly in the limit. The
unchanged reading at Y=12 limits
this bound. At h=1/512 that scale
is about 8.34×10⁻¹¹. Model error
also consumes the margin.

## Sharp clock bounds for this rule

Take |u|≤ε and either v=0 or
independently |v|≤ε. It suffices
to analyze 0≤ε≤.035 since all
optima are smaller. Let A=√2ε
and B=0 or A respectively. Write
g for the true gain for now, with
0<g<1/24. Consider both Z=gY and
the fixed Z=12g.

For s=1, |Y−X exp(iT)|≥1, so
R≥1−Z>.5. For s=−1 we have
R≥Y+1−|Y−Z exp(−iV)|>1 since
Z<2Y cos V. The only failures
left are *too large* an R for
s=0 or 1. Expand its square as

    s²+Z²−2sZ cos V
    +2X[(Y−Z cos V)(1−cos T)−Z sin T sin V].

For these two labels the maximum
occurs at T=A,V=−B. Choose the
opposite signs to maximize the
last term, then each contribution
is nondecreasing with |T| and |V|
on the allowed interval.

The worst sign of the threshold
test occurs at Y=12. For fixed Z
the last line increases with Y.
For Z=gY and s=0 the whole square
scales as Y². For s=1 divide the
excess R²−1 by Y to get

    g²Y−2g cos B
    +2(Y−1)[(1−g cos B)(1−cos A)+g sin A sin B].

This is increasing. Thus both
designs give the same two tests
at Y=12. Put x=2(1−cos A) and
r=1/576. Substitution gives
**success exactly when x is
strictly below both limits**.

| Clocks | Unchanged f₀(g) | Increase f₊(g) |
|---|---|---|
| First only | (r−g²)/(1−g) | (2g−12g²)/(11(1−g)) |
| Both | (r−g²)/(1+g) | (2g−12g²)/(11+12g) |

Each strict inequality persists
at small enough positive h. Above
the critical ε, an endpoint trial
strictly crosses a threshold and
this failure likewise persists.
This argument gives no critical h
and makes no positive-h claim at
equality.

## Best gain for timing alone

With uncertain gain take the
smaller of f₀(b) and f₊(l) for
the tested designs. Indeed f₊
increases throughout (0,1/24)
and f₀ decreases above .003 by
differentiation. Every tested
gain interval lies above .003.
All gains with b≥1/24 fail even
with perfect clocks.

The unique optimum is at
f₀(b)=f₊(l). For η=0,.1,.25
the left side is larger at nominal
1/256 and smaller at 1/64. It
decreases between and beyond these
values. Smaller gains cannot win
since f₊(l) already limits them,
even if f₀ ceases to decrease.
With exact gain this equality
reduces to g²−2g+11r=0 for one
clock and −g²+(12r−2)g+11r=0 for
two. Convert x to ε with
√2 asin(√x/2).

| Clocks | Gain uncertainty | ε at 1/32 | Best timing gain | Its ε | Its clean score margin |
|---|---:|---:|---:|---:|---:|
| First | 0 | .019800 | .009595 | .028812 | .03838 |
| First | ±10% | .016945 | .010414 | .028493 | .03749 |
| First | ±25% | .010459 | .011825 | .027754 | .03548 |
| Both | 0 | .019191 | .009603 | .028535 | .03841 |
| Both | ±10% | .016372 | .010383 | .028176 | .03738 |
| Both | ±25% | .010058 | .011720 | .027383 | .03516 |

Margins here are for the copy.
Numbers are rounded for display.
The [bounds table](tests.csv)
includes 1/64, 1/100 and the best
clean-margin gain. Exact gain
1/100 already reaches .028462
on both clocks. None of these
optimizations covers alternative
thresholds or signals. In
particular 636 used a much larger
fixed reference with different
thresholds and higher first-clock
tolerance at v=0.

## A failed finite-duration prediction

The [planned](PLAN.md) nonlinear
tests used the same ε for the
copy and each corresponding
fixed reference. Set u=±.99ε or
±1.01ε and v=0 or −u. Even at
h=1/512 we saw as many misses
*inside* as outside with the copy.
Every missed label in this short
copy test had Y=12 and u negative.
Here are misses per 30 cases
inside and outside, in that order.

| Clocks | Gain | Z | h=1/512 | 1/64 | 1/8 |
|---|---|---|---:|---:|---:|
| Either | 1/32 | gY or 12g | 1,1 | 1,1 | 3,3 |
| Either | 1/32 | 8g or √72 g | 0,0 | 0,0 | 4,4 |
| Either | Best timing | gY or 12g | 2,2 | 2,2 | 6,6 |
| First | Best timing | 8g | 3,5 | 4,4 | 6,6 |
| Both | Best timing | 8g | 3,4 | 4,4 | 6,6 |
| Either | Best timing | √72 g | 2,3 | 4,4 | 6,6 |

For example u=−.99ε,v=0 gave
R=.503089 instead of below .5
for 1/32 with s=0, Y=12, h=1/512.
At the timing optimum, s=1 also
crossed 1 at the same fraction.
See [646](../646-phase/) for the
direction of this shift.

All [comparisons](controls.csv)
use identical first two launches
and contact durations. A fixed
12g uses the largest copy level
in every case. Fixed 8g matches
the mean intensity. Fixed √72 g
matches mean launch energy since
mean(Y²)=72 and the launch costs
1/64+12(δZ)². Each also incurs
its own switch work in the table.
Only the copy calls for a launch
that depends on Y.

## Checks

Run `python3 margins.py` then
`python3 check.py --details`
with standard Python and 632 and
639 alongside. The driver encloses
the optima by rational bisection,
bounds square roots with integer
square roots and sums seven terms
of asin(t). Its remaining positive
tail is at most t¹⁵/(1−t²).
Both endpoints must round down
to the same stored integer.

The checker substitutes the
worst-phase scores at Y=12 and
checks both ends of each rounded
bin with alternating cosine
bounds. Its initial polynomial
identity check failed. At integer
arguments Python's x/2 produced
a float inside the exact check.
Passing rational arguments fixed
this without changing a stored
value or tolerance. All 30 bounds
passed.

All 2,880 nonlinear trials used
639's two independent solvers
at both resolutions. All decisions
agreed. Maximum absolute refinement
and cross-method differences were
below 4.2×10⁻¹¹ and 3.1×10⁻¹¹,
energy errors below 6.5×10⁻¹⁶ and
angular invariant error below
7×10⁻¹⁸. The closest observed
threshold distance exceeded
.000084. The finite results are
numerical evidence only.
