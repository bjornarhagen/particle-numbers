# 246 · A single zero splits into three

**The transition seen numerically in [241](../241-branch/) occurs in the
continuous wave.** With no cosine, the central crossing changes direction.
Two earlier crossings appear beside it. The [bounds](bounds.csv) put
the transition and its time in the open intervals

    1.17229920116 < b★ < 1.17229920118,
    4.39213548169 < T★ < 4.39213548174.

Use a ring of length 8π, θ=x/4 and

    u_tt + ½ u_t = u_xx + (1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin θ + b sin(2θ) + c cos θ].

This result counts all zeros **near the critical point** for sufficiently
small changes in b and c. It gives no explicit radius for that neighborhood.
The numerical box for finding the critical point only isolates a change
of the axial slope at c=0. Other positions and times require a separate
test.

## Why two extra positions appear

Write u=R+iI. At the center x=0, reflection keeps I zero when c=0.
The real part passes through zero with speed between −.38406 and −.38405.
Each nearby position reaches the imaginary axis at its own time τ.
Record its height q=I at that time. A crossing requires q=0.

At c=0 this height is odd in x. Its central slope decreases through
zero with increasing b. With μ=b−b★ the leading terms are

    q = −A μ x + B x³ + D c + higher terms.

The [derivative tests](PLAN.md#follow-the-event-through-the-box) give
the following bounds, rounded outward.

| Quantity | Meaning | Interval |
|---|---|---:|
| A | Rate of decrease of the central slope | (.5527,.5601) |
| B | Cubic coefficient in position | (.015160,.015163) |
| D | Response of height to the cosine | (−.05405,−.05375) |
| H | Quadratic coefficient of τ in position | (−.61109,−.61107) |

For c=0 and μ<0 the only local event is a negative crossing. At μ=0
the central zero has cubic contact in position. For μ>0 two new
positions appear at ±X√μ+O(μ³ᐟ²), with 6.037<X<6.079. They cross
together, earlier than the center by G μ+O(μ²), with 22.27<G<22.58.
Both have negative sign. The center now has positive sign. The sign
is that of R_t I_x−R_x I_t.

**The time correction matters twice.** Using a fixed time to differentiate
the slope in b overstates its rate of decrease by 4.45% to 4.52%.
The time correction contributes 42.53% to 42.55% of B. Freezing time
in both calculations would overstate X by 33.9% to 35.8%.

## When the cosine removes the pair

Since D is negative, solve q=0 for the cosine amplitude as a function
of position and b. Its graph is odd in position. Its positive cubic
derivative makes the slope strictly increasing on the positive side.
For μ>0 this gives a minimum and its reflected maximum. At either
extremum two roots merge. The corresponding **fold** occurs at

    |c| = C μ³ᐟ² + O(μ⁵ᐟ²),     23.76 < C < 24.38.

Below the true fold magnitude there are three local crossings. For
positive c they occur in order from the right, left and middle positions.
For negative c the positions reverse. The event time along the graph
is even and decreases strictly with distance from the center. This
[ordering argument](PLAN.md#from-derivative-signs-to-the-local-fold)
also applies arbitrarily close to the merger. At equality there is one
simple and one double zero. Above the fold there is just one negative
crossing.

The sensitivity of the time gap between the outer events grows as
the threshold approaches. Multiply the absolute difference of their
time derivatives in c at zero by √μ. Its limit is between .708 and .727.

[244](../244-cusp/) numerically estimates the next term in the fold
location and tests it at two finite μ values. The proof here establishes
the leading law. It leaves that correction and those finite-distance
counts open.

## How the signs were checked

The forecasts used the earlier measurements of 241. There was no fresh
numerical pilot here. The new test used an integer Fourier approximation
and two linear responses over 71 time steps. To cover a whole interval
of b, the reference wave itself changes linearly with b. This cancels
the leading change in the equation error. The [energy and derivative
estimates](PLAN.md#enclose-the-continuous-wave-and-two-tangents) include
all the higher frequencies and time powers left by the cubic term.
They bound three spatial derivatives and both parameter responses of
the true solution. Every planned interval and control passed.

The first generation run completed the calculations while the checker
was still being written. The input consistency check rejected that run.
The recorded results come from a repeat with fixed inputs.

Run `python run.py 246` to regenerate. Use
`python -B experiments/246-critical/check.py --replay --details` to
reconstruct the candidates and check all residuals, joins, intervals
and tests independently. Without `--replay` the check accepts the
polynomial summaries.

In [steps](steps.csv) divide upper and lower by 2¹⁶⁰, the three residual
integrals by 256·2²⁴⁰·lcm(1,…,49), and the Y and d columns by 2¹²⁸.
The first four error columns use b=b₀. The next seven cover the full
interval. The derivative sums are exact fractions. In [bounds](bounds.csv)
divide both integer endpoints by 2⁸⁰. A blank pass flag denotes an
intermediate quantity.
