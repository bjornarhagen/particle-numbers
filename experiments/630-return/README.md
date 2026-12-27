# 630 · An exact repeat in a nonlinear clock

**A small adjustment of coupling
can bring back the entire state.**
When this happens, even a perfect
reader of all fields and velocities
cannot distinguish two occurrences
by looking at the present state.
There is no leftover coordinate
for another wave to read.

This answers a question from the
calibration tests in [622](../622-calibration/)
and [626](../626-distortion/).
The approach to the linear ratio
721/456 deserves special attention.
At that ratio the 457th peak would
repeat the first in a linear system.
Does a true repeat survive the
nonlinear terms?

## The return mechanism

Use the uniform real triangle of
[600](../600-beats/), with fields
y=1+A u and

    u=(X+Y,X+Y,X−2Y),
    X=Y=1,     X′=Y′=0 at launch.

Here primes are physical time
derivatives and the constant matrix
G has diagonal one and off-diagonal
−k. Use componentwise products in

    u″=F_k(u)=−(1+A u) G(2u+A u²).

The smooth equation has a linear
limit at A=0. For −1<k<1/2 the
two linear frequencies are

    α=√(2−4k),    β=√(2+2k),    ρ=β/α.

**Theorem.** For any fixed positive
rational p/q in lowest terms there
is a smooth coupling k(A) near
k(0)=(p²−q²)/(2p²+q²) giving a
full return at the qth maximum of
X, counting launch as zero, for all
sufficiently small positive A.

At A=0 the functions X,Y are
cosines. At T=πq/α both velocities
vanish. First continue the zero of
X′ near T as a function of A,k.
Its time derivative is nonzero at
the linear solution. Evaluate Y′
at this continued time. At A=0
it equals

    −β sin(πqρ).

The derivative with respect to k
at the desired ratio is
−β πq cos(πp) ρ′(k), nonzero since
ρ′(k)>0. The implicit function
theorem gives k(A). The scaled
equations are polynomial, so the
flow depends smoothly on parameters
on a neighborhood of this finite
linear trajectory. All zeros of
X′ in question are simple at A=0.
They persist, with no extra zeros,
by continuity on the compact time
interval away from neighborhoods
of the zeros and strict monotonicity
of X′ inside each neighborhood.

Both velocities vanish at the
continued half time. The equations
are reversible under time reflection
with all velocities negated.
Uniqueness therefore gives a full
return at twice the half time.
The half event is a maximum for
even q, a minimum for odd q. In
either case the return is at label q.

For p=721, q=456 we also have
k′(0)=0. The first variations of
X and Y are forced harmonic
oscillators. Their source frequencies
are respectively

    0, 2α, 2β,    and    0, β−α, β+α, 2β

from the quadratic forces described
in 626. None resonates with the
corresponding oscillator here.
With zero initial variations each
term is a multiple of a difference
of cosines. All their velocities
vanish at πq/α. Thus neither the
event time nor Y′ there changes
to first order at fixed k. Implicit
differentiation gives the claim.

## From small amplitudes to a specified one

The preceding argument supplies no
numerical range of A. The remaining
calculation uses **exact A=1/10000**
and rational couplings with

    k* = 1/4 + 1/2495236,
    k*−4·10⁻⁹ ≤ k ≤ k*.

It applies the integer-polynomial
method of [605](../605-counter/).
Its new requirement is control of
the peak number for **every** k
between the tested endpoints.

### Computing an approximate path, checking an exact residual

Write k=p/q here for the coupling,
independently of the ratio notation
above. Put S=10⁴⁸, D=10000 S.
On step i use z=4t−i on [0,1]
and polynomials x,w of degree 28
with integer coefficients. Let
ũ=(x,x,w)/S. Form

    B=−2D x−x²,     C=−2D w−w²,
    L=(D+x)[(q−p)B−p C],
    N=(D+w)[q C−2p B].

Then F_k(ũ)=(L,L,N)/(q D² S).
The [driver](return.py) starts
with x=2S,w=−S and zero slopes at
z=0. It sets coefficient j+2 of
x by rounding

    Lⱼ / [16 q D² (j+1)(j+2)]

to the nearest integer, ties upward.
Use Nⱼ for w. At each step boundary
use sums of the two polynomials'
coefficients and of their derivatives'
coefficients as the next constants
and slopes. Thus the candidate is
continuously differentiable with no
rounding at the join.

For each step check |x|₁, |w|₁≤4S
where |·|₁ sums absolute coefficients.
The candidate residual in Euclidean
norm is at most

    [2 |L−16 q D² x_zz|₁ + |N−16 q D² w_zz|₁] / (q D² S).

Use all terms through degree 84.
This covers both Taylor truncation
and integer rounding. Require the
bound to be less than 10⁻¹⁹.

### A uniform parameter interval

Use any one of these candidates at
coupling k₀ to compare against the
exact solution at k. For e=u−ũ set

    R² = |e′|² + 2 eᵀ G(k) e ≥ |e′|² + .998² |e|².

Indeed .2499<k<.2501. The norm
of G is at most 1.251 and its
absolute row sums at most 1.501.
Work up to any first exit R=.5,
so intermediate components have
magnitude below 5. As in 605,

    ‖DF_k + 2G(k)‖ ≤ 4.01(10A+25A²) = L₀.

Differentiating the leading factor
costs at most 1.501(10A+25A²).
For the other term compare
−2 diag(1+A u) G diag(1+A u)
with −2G, costing at most
2·1.251(10A+25A²).

At the candidate path changing k
costs at most 30 |k−k₀| in force
norm. The derivative of G has norm
two and

    2(1+4A)√3(8+16A)<30.

In differentiating R² the term
−2G(k)e cancels. Use
2·.998 |e′| |e|≤R² to get

    R′ ≤ .00202 R + ε,     ε=10⁻¹⁹+30|k−k₀|.

At zero the same upper derivative
bound holds. The candidate matches
launch exactly and has continuous
position and velocity across steps.
On 0≤t≤1432.75 the exponent is
below three, so R≤27·1433 ε.
This proves both bounds below by
excluding the first exit.

* At each candidate's own k the
  velocity error is below 10⁻¹².
* Over the entire parameter interval
  the velocity error is below .005.
  The acceleration error is below
  .016 since ‖DF_k‖<3 and
  3·.005/.998+ε<.016.

These bounds also apply to X and Y
since taking the mean or taking
(u₁−u₃)/3 has norm below one.

### Following the same peak

Put V=(2x+w)_z. Then the candidate
clock velocity is 4V/(3S) and its
acceleration is 16V_z/(3S). On
each entire step the scripts check
one of two properties by subtracting
the sum of the absolute nonconstant
coefficients from the absolute
constant term.

1. The candidate clock speed has
   magnitude greater than .05.
2. The candidate clock acceleration
   has magnitude greater than .25.

In the first case there is no
stationary point for any k in the
interval. In the second case every
zero of X′ is simple for every k.
The final candidate velocity is
less than −.1. Launch is always
a simple maximum. Hence no root
can appear, disappear or leave
through an endpoint as k varies.
Formally the ordered roots continue
locally by the implicit function
theorem and compactness, so their
count is constant on the connected
interval. This argument allows a
peak to move across a step boundary.

For each candidate's own k we
verify signs at every step boundary,
with candidate speed magnitude over
10⁻¹⁰ except the exact initial zero.
In a curvature step monotonicity of
the exact X′ makes the signs enough
to count its zeros. Through the
final time we get 229 maxima with
launch and 228 minima. In particular
the time of maximum 228 and Y′
evaluated there vary continuously
throughout the interval.

### Opposite signs at peak 228

For this peak use [the four
enclosures](controls.csv) in units
of 10⁻⁹ for time and 10⁻⁸ for Y′.
Both time endpoints lie in the
same curvature step. Exact evaluation
of V at the endpoints gives opposite
velocity signs with the same 10⁻¹⁰
margin, bracketing the true peak.
Evaluate the candidate Y′ at one
time tick after the lower endpoint.
The actual peak lies within two
ticks. From the force equation

    |Y″| ≤ (2/3)(1+5A)1.501(10+25A)<11.

Allowing 4·10⁻⁸ on either side of
that sample therefore covers its
10⁻¹² numerical error and the
time uncertainty. Round outwards.

| Coupling | Enclosed time at peak 228 | Enclosed Y′ in 10⁻⁶ units |
|---|---|---|
| k*−4·10⁻⁹ | 1432.567469200 to 1432.567469203 | −7.57 to −7.48 |
| k*−2·10⁻⁹ | 1432.567474928 to 1432.567474931 | 9.62 to 9.71 |
| .2500004 | 1432.567478469 to 1432.567478472 | 20.24 to 20.33 |
| k* | 1432.567480656 to 1432.567480659 | 26.81 to 26.90 |

The first two signs and continuity
give a k strictly between those
couplings with **both velocities
exactly zero**. Reversibility then
gives the full return at peak 456.
The coupling offset above .25 lies
between 3.9676·10⁻⁷ and 3.9877·10⁻⁷.
It is close to the earlier dk7=4
setting, within the detuning range
of 600. The table rules out this
exact full return at all four
individual settings. Indeed a full
return at peak 456 for a resting
launch would imply time symmetry
about its halfway point. Reflecting
the ordered maxima would fix peak
228 and force zero velocity there.

The proof establishes existence.
It gives neither a unique coupling
nor an exactly representable setting
for a finite instrument. We do not
identify the finite root with a
particular continuation branch
from A=0. Near an exact ambiguity
the two finite-time readings also
approach each other continuously.
This is a tuning hazard for **any**
instantaneous decoder. A memory of
the path or an external clock can
supply different information.

## Reproduction

Run `python3 return.py` and
`python3 check.py --details` with
standard Python. The [plan](PLAN.md)
preceded this calculation. The
[block table](tests.csv) reports
the maximum step residual rounded
up in 10⁻³⁰ units and the larger
position coefficient norm divided
by S and rounded up. Each run
gave maxima of one and four for
these columns. Of 5731 steps, 4617
used the velocity condition and
1114 the acceleration condition.

The [checker](check.py) regenerates
the candidate in physical fields
a=D+x and b=D+w. For example its
first numerator is

    a[(q−2p)D²−(q−p)a²+p b²].

To check the residual it evaluates
whole polynomials at 2⁶⁴⁰ and
extracts centered digits, through
degree 84. A bound for the absolute
sum of residual coefficients before
division in either component is

    16 q D² ·28·27·4S
      + (D+4S) q [D²+2(D+4S)²] < 2⁶³⁹.

Hence no digit can carry into
another. The checker tests the
inequality for each denominator
and evaluates event polynomials
by direct powers instead of nested
multiplication. Both calculations
use integers and exact fractions.
This is a computer-assisted proof
assuming the programs and arithmetic
implement their stated operations.
There is no floating-point fit in
the certificate.
