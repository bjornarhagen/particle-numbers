# 533 · A camera driven by the oscillator

**All 12 trials at 121,393 and 121,394
recovered the count, the index of the
first saved peak and the selection error.**
The first count is Fibonacci. On the
second, reversing the sensor error moved
the first low peak from 60,698 to 60,697.
Both histories worked. All 12 smaller
controls ran out of visible returns before
the camera could save its final height.

These are [numerical trials](tests.csv)
of [527's rule](../527-anchor/) below
its proven count floor. They use pure
waves and two specified noise traces.
They give no universal extension to
smaller counts.

## Why the small counts fail

For intuition, the brightness envelope
exp(−t/2) falls through .10 at t=2 log 10.
The marker is near T=5π/4 and there are
roughly k/π returns per unit time with
k=n/2.5. So the number still visible
after the marker is about

    (2 log 10−T) k/π ≈ .08635 n.

This grows faster than the required wait
of order √n. At the two larger counts
the camera has over 10,470 returns left
after saving b and needs at most 9,373.
In the [controls](controls.csv) even the
shortest wait, 1,345, exceeds all available
counts after b.

| Count | Last return reaching .10 | Wait range | Correct trials |
| ---: | ---: | ---: | ---: |
| 121,393 | 71,178 | 4,993–7,646 | 6/6 |
| 121,394 | 71,179 | 4,677–9,373 | 6/6 |
| 10,000 | 5,863 | 1,345–2,708 | 0/6 |
| 10,001 | 5,864 | 1,431–2,204 | 0/6 |

## What enters the detector

For a pure launch, the ring field at
distance x is f(t) exp(ikx). Its squared
length is the same at every site. We solve

    f″+f′/2+(k²−1+f²)f=0,    f(0)=1,   f′(0)=−5/4,

where k=n/R, R=5/2. We used the ordinary
clock. At each sign σ=±1 the measured
brightness is

    f²+σ n^(−3/2) clip(f/.15,−1,1).

This error is continuous and changes sign
between successive bright peaks. It takes
the full allowed magnitude where |f|≥.15,
including the entire part of a swing above
the .04 gate. Thus any shift of a bright
maximum caused by varying error is outside
this test.

We simulate from launch to the last complete
swing before about t=4.7. The detector sees
the launch, a dark sample, the next refined
bright maximum, another dark sample, and so
on. It waits for .04, then .10, then .04,
and records the largest value between the
last two crossings. It resumes at the .10
gate. We check all dark samples are below
.04. We also check the decreasing sequence
of measured maxima, including the ones
that fail to reach .10. The independent
checker counts the returns that reach .10
directly from these same conditions.

The simulation uses the known phase scale
to sample and refine swings. It checks
the gate decisions without solving for
the times of threshold crossings. It does
not address the frame rate or bandwidth
a physical detector would require.

## From the gates to the answer

Use [527's wait and bit](../527-anchor/README.md#the-rule)
at F=exp(−5π/8). For each sign we locate
the first measured maximum h below F. We
save b after 2+s more returns with s=−1,0,1.
The next saved maximum c is m returns after
b, where

    m=floor(30√[π/(1−b/F)]).

Supply only b,c and the bit indicating
(h/F)⁶>b/F to the reader. The bit is for
diagnosing s. Use [515's two cuts](../515-stride/PLAN.md#prediction)
with the lower count limit removed, keeping
positive integers. Then recover the index
of b and diagnose the selection as in 527.
Every calculation uses full floating-point
values. Display heights rounded to nearest
in units of 10⁻⁷. When the final peak is
unavailable use the [plan's codes](PLAN.md).

## Two integrations

Use [489's variables](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)

    q=1/√(k²−17/16),    u=t/q,    w=exp(−qu/2),
    Y=exp(t/4) f.

With primes now denoting u derivatives,

    Y″+Y = −q² w Y³,     Y(0)=1,     Y′(0)=−q.

Evolve the two coefficients in the
rotating frame

    Y  =  a cos u+b sin u,
    Y′ = −a sin u+b cos u,
    (a′,b′) = q² w Y³ (sin u,−cos u).

Here b is a temporary coefficient.
This frame removes the rapid linear
oscillation from the differential
equation for the two unknowns. The
right side repeats its trigonometric
factors every π, so the solvers can
reuse the same local grid each swing.

At u=(j+1/2)π the amplitude is
(−1)ʲ√w b. For each bright maximum
we refine from u=jπ.

* The [driver](swings.py) uses classical
  fourth-order Runge–Kutta. In the third
  stage, projecting the second stage onto
  the evaluation direction gives zero
  because both use the midpoint and the
  directions are perpendicular. At jπ use
  the quadratic vertex of the signed
  amplitude (−1)ʲ f, with slope and
  curvature from the local equation.
* The [checker](check.py) uses two Gauss
  nodes per step. It approximates the
  implicit stages by successive substitution.
  Self-projections vanish and the strength
  of each cross correction is of order
  q² times step size. For the maximum use
  the local damped linear displacement
  δ=atan[(b−qa/4)/(a+qb/4)]. Evaluate the
  rotated amplitude there and include the
  leading local correction −q²w a³δ²/2 in
  the signed Y.

Each method checks its displacement is
below 4q in magnitude. Both use 8 and 16
steps per π and compare **all** refined peak
heights between resolutions. The largest
absolute change divided by the sensor
budget was below 0.00000857 for Runge–Kutta
and 0.00001034 for the Gauss method. All
four calculations agreed on every decision
and displayed height. These convergence
checks cannot exclude a shared modeling
error or replace a rigorous error estimate.

    python run.py 533
    python -B experiments/533-swings/check.py --details
