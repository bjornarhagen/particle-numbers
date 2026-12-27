# 538 · Can the camera choose any later visible peak?

Keep [535's endpoint question](../535-limits/)
but remove the wait bound. Allow any later
peak completed **through physical time 16**.
A camera may inspect every candidate before
choosing one, and even know the answer.
It receives a first peak anywhere permitted
by [531](../531-pilot/). It sends that
measured height and the later one unchanged.
The reader knows the rules and receives
no other information. The continuous raw
brightness error is ≤n^(−3/2). Keep the
same smooth launches, order-preserving clock
and .04, .10, .04 gates. Only complete
measured maxima count.

Predict no such protocol always works, even
for even counts in

    10¹² ≤ n < 2²⁸⁰·10¹²

when the first peak is at n/2 with height
F=exp(−5π/8). Seek the same impossibility
above any specified count floor. This is a
fixed horizon result. Claims for arbitrarily
late waves are a separate question.

## Construct a larger list of candidates

Use R=5/2, k=n/R, T=πR/2, c=T,
ψ(θ)=−(ξ/2) sin(2θ) at angular position θ
from the camera, |ξ|≤D=.60. At the true
phase center T+s for offset q≥1 after
the initial peak,

    k s+(ξ/2)sin(2s/R)=πq.

Use [490's estimates through 16](../490-ripples/PLAN.md)
to show the measured trace must remain
below .10 after 4.7. Include every possible
reported height among the separately measured
whole swings at offsets

    1≤q≤floor(n/10).

Account for the final gate near .10, even
if some swings never trigger. For the
negative argument use the open interval

    Iₙ,q(ξ) = F exp(−s/2) ± .5 n^(−3/2)

at every candidate. Show **arbitrary**
simultaneous choices from these intervals
are possible for the full swings with
the first peak fixed at F. Give the
selector even those heights whose swings
fail to trigger. Make sure every actual
report remains among the enlarged choices.

## Why the choices might not fit

Fix a reader and let Sₙ contain all last
heights decoding to n when the first is F.
These sets are disjoint. Show that for
every n,ξ some Iₙ,q(ξ) must be contained
in Sₙ. Otherwise the sensor can avoid Sₙ
at every candidate. Use this to cover
the ξ interval by open sets mapped to
the interior of Sₙ by some center damping.

For b=.002, call n exceptional if this
containment ever holds at q<b√n. In each
doubling block X≤n<2X starting at X≥10¹²,
predict fewer than .0032 X exceptional
counts, by the argument after [535](../535-limits/).
Use that the centers of the short-wait
intervals all lie close to F.

For the other counts use the coordinate

    w=log tan(s/R).

Check the exact derivative identity

    ∂w/∂ξ=−1/[n+ξ cos(2s/R)].

Use this to lower bound the total length
of the images in w from each count. At the
same n, different q cannot have the same
center time even at different ξ. Different
n have disjoint images when assigned by
interior membership. Use finite interval
covers so this works for arbitrary readers.

Take N≥10¹², M=2ᴶ N with J a positive
integer and use blocks from N through M
with upper endpoints excluded. Use even
N. Seek a lower bound L on the required
length and upper bound U on the available
length,

    L = J [ D log(2)/(1+D/N)−2D·.0032 ],
    U = .5 log(M)+log[.333(1+D/N)/(π b)].

Try using tan(s/R)≤.333 and q≥b√n for U.
Predict L>U at N=10¹² and J=280. Also
give the asymptotic implication for larger
floors. State any remaining limits.

## Checks before scoring

Use two independent standard Python routes
with rational or integer arithmetic. Check
the analytic bounds, margins and rounding.
Keep any missed forecasts. Label unresolved
comparisons open. Replay all rows by default
and give additional reporting under `--details`.

In tests.csv use N=10¹²,10¹⁴,10¹⁶. For each
use J=250,270,280,300,320,350 in order.
Give 18 rows

    N,J,required,available,gap,forced

with L rounded down, U rounded up, L−U
rounded down in billionths and forced 1
for a positive gap, 0 otherwise. Use units
of 10⁻⁹ for all three lengths. Predict
positive from J=280,320,350 respectively.

In controls.csv take n=10¹⁰,10¹¹,10¹²,
10¹⁴,10¹⁶ in order. Give

    n,cost,dark,passes

with both bounds rounded up in billionths,

    cost=.5+220000 F R²/√n,
    dark=exp(−4.7/2)(1+92/k)²+n^(−3/2).

Predict dark<.10 throughout. Predict cost
below one starting at 10¹². Set passes to
1 when both bounds hold and 0 otherwise.
Use unrounded decisions. Zero flags indicate
that the bounds used leave the case open.
