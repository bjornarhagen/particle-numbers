# 511 · 57.9° suffices at the original noise level

**Two cameras separated by at least 57.9° can
recover the starting count** using two peak
heights each. Keep [500's golden marker](../500-placement/)
and the [joint test of 507](../507-spacing/).
The count n is at least ten million and each
continuous brightness error has magnitude
at most .1/n².

[505](../505-overlap/) showed that any two
fixed cameras at most 56.7° apart can receive
the same four heights from neighboring counts.
The remaining interval has width 1.2°. We
do not know a sharp threshold for this marker.
Changing the marker can change the answer,
as [510](../510-quarter/) shows.

## How to use the result

From 57.9° to 60° use [507's reader](../507-spacing/README.md#a-reader-using-four-heights)
with the following rows. For a separation in
degrees multiply by π/144 to obtain the physical
half-separation h, then interpolate λ linearly.

| Left h | Right h | Left λ | Right λ |
| ---: | ---: | ---: | ---: |
| 1.26316 | 1.273 | 1.970603612 | 1.974818851 |
| 1.273 | 1.309 | 1.974818851 | 2.140414392 |

At 60° and above use 507 as before. The
weights are chosen for the **actual separation**.
The same weights need not work at every angle.

## The additional constraint

[507](../507-spacing/) used separate limits on
how fast the ripple and its derivatives can
change. Here we bound a combination of two
derivatives. Write d=ψ′, c=.135. We claim

    |d‴−c d′| ≤ .27.                                         (1)

Let x=|d|, v=|d′|. The real and imaginary
parts of the fourth derivative of exp(iψ),
after removing that unit phase, are

    d⁴−4d d″−3(d′)²,        d‴−6d²d′.

They share the same budget of .25 for the
length of the vector. In particular, with
r=max(0,3v²−17x/16−x⁴) we have

    |d‴−c d′| ≤ √(.25²−r²) + |6x²−c|v.

The two scripts verify this is below .27
for x from 0 to .15 and v from 0 to .25.
On each rectangle use the smallest possible
r and the largest product bound.

For .15≤x≤.25 we can use v²≤.5(.25−x).
Choose the overall sign and direction so
d starts at x and increases. While it
is increasing toward its next stationary point
the imaginary part of the third derivative
gives d″≥d³−.25≥−.25. Integrate against
2d′ until d′=0, which must occur by
periodicity. This yields −v²≥−.5(.25−x).
If v already vanishes the claim is immediate.
The programs bound (6x²−c)²v² from above
by .02² on this range. The checker can even
use the weaker [planned bound](PLAN.md#tighten-the-spatial-bound).
Both terms on the left of (1) are odd-order
derivatives. Reflecting the input reverses
both signs. Thus (1) passes to the even part
q of d.

## How to integrate the new error

Write g=q‴−c q′. With q′(0)=0 put

    J(x)=Σᵢ c^(i−1) x^(2i)/(2i)!,       i=1,…,8.

Direct integration by parts twice in each
term gives

    q(x)=q(0)+q″(0)J(x)+∫₀ˣ J(x−t)g(t) dt+R(x),
    R(x)=c⁸ ∫₀ˣ (x−t)¹⁶ q′(t) dt/16!.

For powers 2i≥4 the integral against q‴ gives
the next lower power against q′ and the
boundary term in q″(0). The lower powers
cancel against the terms from −c q′.
The first power gives q(x)−q(0)−q″(0)x²/2.

Use the same difference functional L as in
[507](../507-spacing/PLAN.md#search-for-rigorous-bounds-on-the-joint-quantity).
The stored weights use only values of q,
its integral and q′ at the right endpoint.
Thus the bound for |L(q)| is the sum of

* |L(1)|/4 and (17/64)|L(J)|,
* .27 times the integral of |L(J((x−t)₊))|
  in t, where L acts on x,
* the costs of R on each term of L.

On 0≤x≤8, direct integration with |q′|≤1/4
bounds R, its integral and its derivative.

    |R(x)|        ≤ c⁸ 8¹⁷/(4·17!)
    |∫₀ˣ R(s) ds| ≤ c⁸ 8¹⁸/(4·18!)
    |R′(x)|       ≤ c⁸ 8¹⁶/(4·16!)

Multiply each cost by the absolute weight
on that term. The replacement, point and
interpolation costs remain as in 507. In
particular |S−7.853982|<.0000005 by the
π bounds in the checker, so |q″|≤17/64
allows .00000025 for |q′(7.853982)|.
The [new spacing estimate](PLAN.md#tighten-the-spacing-bound)
gives E<.0922 so d₀=.1078 works in (3) of
507. This uses [507's analytic estimate](../507-spacing/README.md#a-sharper-estimate-after-the-tests)
for the evolving field. The checker verifies
the numerical constants in the new estimate.

## Search and checks

The exploratory search with |q‴|≤.29 alone
suggested a guarantee at 58.5°. It left 58°
open. We then used (1) in a numerical linear
program like [507's](../507-spacing/README.md#how-we-found-the-weights).
For the search we used the infinite sum
J(x)=[cosh(√c x)−1]/c and bounded values
of g at equally spaced midpoints. Eliminate
q(0), q″(0) using zero integral and zero
endpoint derivative. Maximize A with D≥.1078
and bounds on q and its first two derivatives
at grid points. The three retained solutions,
ordered by h, used 145, 130 and 145 midpoints,
with grid steps .1, .125 and .125. We rounded
the multipliers to billionths. Only the finite
polynomial and exact checks enter the proof.

[The driver](margin.py) bounds the integral of
the absolute kernel by expanding each piece in
the Bernstein basis of degree 17. The basis
functions are nonnegative with equal integrals.
Subdivide pieces with mixed coefficient signs
up to ten times. [The checker](check.py)
independently expands each piece in powers
from its left endpoint and integrates using
chords of step length s≤1/80. For kernel K,
the cost per chord above the trapezoid of
absolute endpoint values is at most
s³ max|K″|/12, by integrating the linear
interpolation error. Both use rational
arithmetic and split at each knot.

In [tests.csv](tests.csv) and [controls.csv](controls.csv)
the endpoints give h in units of .00001.
The λ values, upper bound on (3) and slack
below .59998 are in billionths, with the
bound rounded up and the slack down. Both
checks cover both intervals. The smallest
slack is **.000293475**.

The control columns retain the same kernel
and use the original |q‴|≤11/32. Together
with |q′|≤.25 this gives |g|≤11/32+c/4=.3775.
Both intervals then fail to certify, including
the first as predicted. This shows the effect
of the new constraint on these weights. Other
weights may do better. The 59° and 58°
forecasts both passed.

Run in this directory with standard Python.

    python3 -B margin.py
    python3 -B check.py --details

The first command regenerates both tables.
The second checks them without writing.
Omit `--details` for a short report.
