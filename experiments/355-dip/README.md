# 355 · Will the last turn survive?

**Two waves each make one turn and have energy 1.1.
One keeps its turn forever. The other has to lose it.**
The difference we need to see is how close the shortest
arrow comes to zero.

| Winding now | Energy now | Shortest arrow now | Final winding |
| ---: | ---: | ---: | ---: |
| +1 | 1.1 | .4 | +1 |
| +1 | 1.1 | .02 | 0 |

This works on the continuous ring of length 8π, with
the [wave equation](PLAN.md#predictions) and any fixed
positive damping. Energy includes motion, changes
from point to point and the cost of arrows whose
length differs from one.

## How to read a snapshot

There are two constants, [bracketed here](bounds.csv).

| Constant | Lower bound | Upper bound |
| --- | ---: | ---: |
| Energy threshold E* | 1.162075376 | 1.162099455 |
| Critical length a | .199626137 | .199627097 |

Use this rule whenever the energy is **strictly below E***.

1. Find the shortest arrow. If its length is at most
   a, the final winding is zero. This includes a
   snapshot in which an arrow is exactly zero.
2. Otherwise count the turns now. That is the final
   winding. The possibilities are 0, +1 and −1.
   Any nonzero count in this case lasts forever
   from this snapshot on.

An upper energy bound below the first number in the
table suffices. If an estimate of length lies inside
the narrow uncertainty interval for a, the table
alone need not settle the test. The [period and
phase equations](PLAN.md#only-one-dip-has-the-required-period-and-phase)
define the exact constants.

At energy **equal** to E* there is one exception.
If the minimum is a and winding is nonzero then
the wave is already at rest. It makes one positive
or negative turn and has a single dip in length.
It stays there. This stationary dip supplies both
numbers in the table. It is unique up to shifting
along the ring, turning all arrows by a common
angle and reversing the sense of winding.

## Two concrete waves at energy 1.1

Here is a way to make the opening examples, chosen
after the checks. For −4π≤x≤4π give the arrow at
x length

    r(x)=tanh(|x|/√2+atanh t),

and choose t=.02 or t=.4. Start at angle zero on
the left and increase the angle at rate

    2π/(I r(x)²),     I=∫ dx/r(x)².

The total angle is 2π. The [path table](path.csv)
bounds the energy V with zero initial velocity.
In rows numbered 20 and 409 in the first column,
the respective upper bounds are below 1.039 and
1.081. To reach exactly 1.1 give every arrow an
outward speed √((1.1−V)/(4π)). The static profiles
can have a corner where one side joins the other.
They are admissible here because their spatial
derivatives are square integrable.

A very short arrow makes a fast change in angle
inexpensive. With the same formula at t=.0001
one can fit seven turns at energy below E*.
Both signs passed the checks. All seven turns
must eventually go.

## Why the rule works

The [main inequality](PLAN.md#why-a-neck-of-exactly-this-radius-matters)
says that **every wave** with minimum length a
and any nonzero winding costs at least E*. The
proof allows a wave to put most of its angle
change near the dip. It minimizes the cost of
going from the shortest arrow to the longest
and back under this angular constraint. Equality
fixes both the length profile and the rate of
turning, and uses up the whole budget before
adding any motion.

Once below E*, a winding of +1 with minimum
above a cannot escape that region. It would
first have to reach minimum a, still making
one turn. The same reasoning prevents a wave
from entering the region from outside. This
also works with the opposite sign.

Why does that determine the final count?
Damping removes energy whenever the wave moves.
[Compactness](PLAN.md#what-compactness-gives-without-the-lower-barrier)
forces every limiting shape to be stationary.
[Listing all such shapes](PLAN.md#which-stationary-waves-can-cost-at-most-125)
below E* leaves a unit constant and two uniform
twists with radius √(15/16). They all have
minimum greater than a. [Study 170](../170-settle/)
then gives convergence to one fixed wave, including
the overall angle.

If the energy ever falls below 1.25 the wave
still converges to one fixed shape. The stationary
dip is the only additional possibility. The
[convergence proof](PLAN.md#convergence-when-the-limiting-energy-equals-e)
uses the fact that the only small motions with
zero restoring force to first order at the dip
are translation and common rotation. The snapshot
rule makes no decision between the possible
outcomes above E*.

## Why this threshold is sharp

Imagine moving continuously from a constant wave
at rest to the uniform one-turn wave at rest.
On any such path the energy must reach E* or
higher. Conversely **for any budget above E***
there is a path that fits.

The [explicit path](PLAN.md#a-path-between-different-turns)
uses the lengths in the example. Shrink the
shortest arrow to zero, then grow it back while
making one turn. The highest energy along this
first path lies between 1.212 and 1.214. To
lower the peak, start a damped wave at each
point of the path and wait the same time for
all of them. The endpoints stay fixed. Given
any budget above E*, after a sufficiently long
wait every energy falls below it. This works
because the first path stays below 1.25 and
every possible limiting energy is at most E*.
Continuous dependence and compactness of the
path give a common waiting time.

This is an infimum over continuous paths of
states. A damped trajectory at rest at either
endpoint stays there.

## Three earlier questions

* [173](../173-arch/) measures the least energy
  required to hit zero, about .943 on this ring.
  Smooth waves just above that cost can change
  between any two adjacent integers. If the
  energy at the crossing is below E*, the final
  count must be zero even after such a change.
* [163](../163-lowgain/) starts with every arrow
  equal to one and damping 1/2. Through energy
  1.12 it excludes **even a temporary zero**.
  Our rule extends the final zero-turn conclusion
  to energies strictly below E*. It does not
  extend that no-crossing guarantee.
* [351](../351-pulses/) certifies different
  permanent counts for one pulse and two in
  each marked block. The [split argument](PLAN.md#what-this-would-force-between-the-block-examples)
  gives at least two division points with limiting
  energy at least E*. At a boundary of the
  permanent negative outcome, any drop below
  1.25 would force convergence to the negative
  dip. This leaves the parameter values open.

## Reproduce the bounds

Run `python run.py 355` or
`python -B experiments/355-dip/check.py --details`.
The [driver](dip.py) brackets a phase equation
with arctangents. The [checker](check.py) tests
the signs with sine and cosine and rechecks the
energy bounds. Both use standard Python. The
minimum and energy columns are in billionths.
The k brackets are in units of 2⁻³⁰. The path
interval numbered i runs from i/1024 through
(i+1)/1024. All predictions for the two brackets
and 1,024 path intervals passed. The calculations
check the estimates. The classification relies
on the [analytic proof](PLAN.md).
