# 455 · Is the golden time forced?

**Yes, with the push in [452](../452-native/).**
Try taking one picture at any fixed
positive time and comparing its
brightness with any fixed threshold.
To recognize Fibonacci counts even
just for all sufficiently large
numbers, the only possible time is

    T = 5π(3−√5)/4 ≈ 2.99995404.

The threshold must be exp(−T/2).
The same setup cannot recognize
primes at **any** time with a fixed
bright-above-threshold test, even
if we let it get finitely many
counts wrong.

The ring has radius 2½, with unit
arrows turning evenly at launch.
The initial speed is 1¼ inward
along every arrow. We keep the
same damped nonlinear equation
as in 452.

## Why does that time come back?

The brightness is the same everywhere
on this wave. The length oscillates.
Near a maximum, the main oscillation
has made almost a whole number of
half swings. If the starting count
is n, this means

    n × (observation time)/(π × radius)

is almost an integer. At high
counts it has to be within a
constant divided by n.

Now require this to happen on
every large Fibonacci count.
Those counts obey the addition
rule. Their nearest whole numbers
of half swings must eventually
obey it too. Otherwise the error
in one addition would reach a
whole unit, even as the three
rounding errors shrink towards
zero.

That leaves an integer plus an
integer multiple of the golden
fraction for the time ratio.
Requiring **other counts to stay
dim** excludes most of these choices.
In particular, testing twice a
Fibonacci count limits the drift
in the oscillation. This rules out
later repeats. Of the two remaining
times only T works with this push.
See the [full argument](PLAN.md#why-only-two-times-survive).

## What if we change the push?

Now ask for a positive margin on
large counts. A margin of one
means that for any fixed number
below one, say .99, the brightness
will eventually be on the right
side of the threshold by at least
.99/n². We use the limiting worst
margin after multiplying by n².

Two times work. At either time t
use threshold exp(−t/2). The times
add up to π times the radius.

| Time | Inward speeds giving positive margin | Best speed | Best margin | Margin at 1¼ |
| --- | --- | ---: | ---: | ---: |
| T ≈ 2.999954 | .959366 to 1.842263 | 1.643883 | 1.803281 | 1.275176 |
| U ≈ 4.854028 | 1.420476 to 2.287049 | 2.144927 | .649879 | −.462299 |

These [bounds](tests.csv) are
rounded. Both speed intervals
are open. The [exact endpoints](PLAN.md#the-speed-intervals)
give zero scaled margin, leaving
the noiseless question there open.
The two-time limit for variable
pushes also requires a positive
scaled margin.

Increasing the original inward
speed to about 1.644 improves the
large-count margin by **41%**.
That is an asymptotic optimum.
Only the original push at T has
the [small-count checks](../452-native/tests.csv)
needed for a guarantee on every
positive count.

After scoring we noticed the gain
factor looks close to √2. The
saved rounding intervals put it
between 1.414142671 and 1.414142674.
Squaring the upper bound gives
less than two. This rules out
equality and supplies no evidence
of a special relation.

## Try four large counts

Take 102,334,155 and 165,580,141.
They are consecutive Fibonacci
terms. Double each one for two
outsiders. At T with inward speed
1⅝ just the two original counts
light up. At speed 1⅞ the double
of the second term lights up too.
At U that same faster push gets
all four right.

On the [50 combinations](controls.csv)
of time and speed we tested, these
four counts exposed every failure
of the positive-margin test.
At all 200 readings the actual
scaled signed gap was within
.000011057 of its own limiting
value. These are **finite bounds**
from the wave equation. They use
the speed and energy estimates
of 452. We did not simulate
hundreds of millions of swings.

## Why the prime test fails

With the original push, a threshold
below exp(−t/2) admits infinitely
many even numbers. A higher one
eventually rejects everything.
Exactly at that threshold, a bright
prime must give an unusually close
fractional approximation to the
time ratio, with that prime as
denominator. In each doubling
range only a bounded number of
such fractions fit, however large
the range gets. Integer time ratios
give eventual darkness instead.

The [spacing proof](PLAN.md#could-a-different-time-pick-out-primes)
shows this misses infinitely many
primes at the exact threshold. The
exclusion is specific to this
one-frame rule. The prepared
[four-square measurement](../406-shells/)
uses a different operation.

## Check the numbers

The [driver](onlytime.py) uses
the two speed formulas. The
[checker](check.py) compares four
straight lines, one for each of
the limiting readings above.
Both verified the optima, speed
intervals and finite brightness
calls. All forecasts passed.

    python run.py 455
    python -B experiments/455-onlytime/check.py --details
