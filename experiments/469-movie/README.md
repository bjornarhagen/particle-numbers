# 469 · Three frames reveal the starting count

**Watch how fast the brightness changes.** Four cameras
a quarter lap apart can read the whole count with three
frames each. A [different middle time](#two-cameras-at-a-different-time)
brings that down to two cameras. Each reads brightness
alone. All three frames need precise timing.

We assume the starting count lies between N/2 and N,
with N known and at least two million. Keep the ring
of radius 2½ and [the inward push and smoothness bounds
from 457](../457-nodes/). The starting angles can include
many ripple frequencies with unknown directions. The
four-camera result uses the original observation time
T=π(3−√5)·5/4, just under three, for its middle frame.

## Try 1,346,269 versus 1,346,358 turns

The first is Fibonacci. Add 89 turns and a small ripple
that cycles four times around the ring. The ripple
compensates for nearly all the timing difference at
our four cameras in the middle frame.

Now take a frame a short time before and another the
same time after. Use N=2,692,538. Compare the brightness
after removing damping, multiplying each raw squared
length by exp(t/2) at its own observation time t.
These [bounds](controls.csv) apply at each camera.

| Frame | Absolute brightness difference times N |
| --- | ---: |
| Earlier | Between 13.37 and 13.38 |
| Middle | Below .001 |
| Later | Between 13.37 and 13.38 |

The angles almost agree at one time. An extra 89 turns
changes the rate of oscillation, so they start to
separate before and after that time.

## How to read the count

At each camera, double each normalized brightness and
subtract one. This produces an almost sinusoidal signal.
We want the angle it advances between consecutive frames.

* If the middle value has magnitude at least .5, use
  the **sum** of the outer values. Dividing their average
  by the middle value gives the cosine of that advance
  up to a small error.
* Near zero that division can magnify tiny errors. Use
  the **difference** instead. Take half its magnitude
  and divide by the square root of one minus the middle
  value squared. This estimates the sine of the advance.

Take the closest angle between .39 and .79 radians.
Multiply by 4N/π, average the four estimates, then
round to the nearest integer. The [proof](PLAN.md#why-these-ratios)
bounds each local estimation error by .114 turns
before accounting for a small shift from the ripple.

Why average over sites? Each camera sees two incoming
parts of the wave. The ripple shifts the measured rate
by its average slope at their two starting points.
Our eight starting points are almost evenly spaced.
The slope averages to zero around the whole ring, so
the eight values [nearly cancel](PLAN.md#why-only-four-cameras).
The combined error is below .46 turns.

## What precision does that take?

Space the frames by h=πR/(8N) with R=2½. At our
example N this is about 3.65 × 10⁻⁷ in the equation's
time units. With exact positions and times, each
normalized brightness can have error .004/N, about
1.49 × 10⁻⁹ here. With imperfect cameras, the following
[simultaneous bounds](PLAN.md#a-raw-camera-budget)
also suffice. The last column rounds down.

| Absolute error | Budget | Example |
| --- | ---: | ---: |
| Raw squared length | .0005/N | 1.8 × 10⁻¹⁰ |
| Position in distance along the ring | .001/N | 3.7 × 10⁻¹⁰ |
| Frame time | .001/N² | 1.37 × 10⁻¹⁶ |

We assume exact arithmetic. The time and position
budgets are sufficient bounds. For the original four
sites and three times the example above also gives
a limit on brightness precision. Errors up to 18/N
would let both counts report the same midpoint picture.

## Two cameras at a different time

**This deduction came after the planned tests.** Change
the middle time to πR/4, keep h and use two opposite
sites. The three-frame calculation at each camera and
the raw error budgets still hold because the estimates
apply throughout the relevant part of [0,3].

Now the four incoming starting points are **exactly**
a quarter lap apart. The following sharper estimate
of the average slope makes four starting points enough.
Write ψ for the extra angle, d=ψ′ for its slope in
physical distance, and p=exp(iψ). We have

    Im(p⁽⁴⁾/p) = ψ⁽⁴⁾−6(ψ′)²ψ″,
    |d‴| ≤ 1/4+6(1/4)³ = 11/32.

In the average of d over four equally spaced points,
only Fourier frequencies divisible by four remain.
The zero term vanishes by periodicity. At frequency
4j, taking three derivatives multiplies the coefficient
in magnitude by (4|j|/R)³. By Cauchy–Schwarz the
absolute average is at most

    (R/4)³ √[2(1+1/5)] · 11/32.

Indeed the sum of the squared Fourier coefficients of
d‴ is at most (11/32)² by orthogonality. The sum of
j⁻⁶ over positive j is at most one plus the integral
from one to infinity. Three derivatives also ensure
absolute convergence of the series for d.

Multiply the bound by R and add .114 for estimation.
The total is below .45 turns, enough for exact rounding.
The 89-turn example and the tables use the original
time and four cameras.

## Checks

All [108 sets of synthetic reports](tests.csv) gave
the right count. They include known errors within the
allowed distance from the true motion. The largest
displayed error before rounding was under .068 turns.
Using just the sum caused twelve misses. At 1,346,271
turns it could give either adjacent count. The column
`t` is the sign of the imposed error, with zero for
the unperturbed model. It is separate from frame time.

Both programs agreed on those reports and the six
controls. Every forecast passed. The [driver](movie.py)
inverts ratios for an angle. The [checker](check.py)
compares products directly in count units.

    python run.py 469
    python -B experiments/469-movie/check.py --details
