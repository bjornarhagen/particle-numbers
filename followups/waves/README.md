# How many integers can one indistinguishable class produce?

[Follow-up guide](../../FOLLOWUPS.md) · [Sources](../../SOURCES.md#follow-up-methods)

*Particle Numbers · AI-assisted project follow-up. A [separate Lean proof](../shared/) verifies the qualitative interval theorem. The specific construction, estimates and numerical examples here are outside that proof.*

**Three answers are possible in the band −3 to +3.
Four are possible in the band −5 to +5. No class can
give all 2K+1 answers for K>0.**

There is a stronger result if we can increase K. Pick a
wait first. At a multiple of π the only answer is zero.
At **every other wait**, one class can include **every
integer from −N to +N** for any N, given enough modes.
The launch data can depend on the chosen wait and N.
The [proof for all waits](CLOCKS.md) gives no practical
bandwidth or precision guarantee.

For the seven-mode example the wait is π/4. All four
launches have winding zero, exactly the same brightness
at every marked position, and exactly the same power at
every signed frequency. One clock tick later they read
0, 0, −1 and +1. The different signs of frequency labels
are kept separate. Nobody changes the clock, rotates the
camera or adds a reference after launch.

## What was tested

On the marked ring write a wave as a list of complex
numbers aⱼ for −K≤j≤K. Add aⱼ exp(ijx) over those
frequencies to obtain the field f(x). Winding is the
number of signed turns made by f(x) around zero in one
trip around the ring. Touching zero at a read invalidates
that read. The free equation of study 201 acts as follows.

    for each signed frequency j:
        a[j] *= exp(-i * j*j * wait)

It changes the relative angles of the coefficients and
preserves all their powers. If we keep only the starting
winding, the entire brightness profile and the list of
powers, must the next winding be determined? No. The
missing information is in these relative angles.

[675's pair](#the-starting-pair) supplies the two-answer
baseline. Study 677 allowed a different brightness and
power list for each target. The extra requirement here is
one shared pair of lists, including every brightness
coefficient. The observer and clock also stay fixed.

## Certified examples

Each row below refers to **one class**. Different rows
use different classes. Within a row even the comparison
between waits uses the same launch list.

| Band | Launches up to a common phase | At launch | At π/4 | At π/2 | At π |
| ---: | ---: | --- | --- | --- | --- |
| K=2, study 675 | 2 | 0 | Both touch zero | −1, +1 | 0 |
| K=3 | 4 | 0 | −1, 0, +1 | 0 | 0 |
| K=5 | 4 | 0 | 0 | −2, −1, +1, +2 | 0 |

These are the **complete answer sets for those data**.
The count of launches was certified by exhausting all
root choices compatible with zero initial winding. It
does not assume that the displayed formulas give every
solution. We checked that separately.

### The starting pair

Take the actual sums of 675 including the constant,

    fₛ(x) = 1 + i s (2 sin x + sin 2x),       s = ±1.

The quarter-period rule sends even frequencies to
themselves and odd ones to −i times themselves. The
output is 1+2s sin x+i s sin 2x and has winding s.
At π/4 the plus launch vanishes at x=−π/4 and the
minus launch at x=π/4. Those are invalid reads. They
are excluded from the table of integer certificates.

### The smallest symmetric band for three answers

Choose two signs s,h independently. The whole initial
wave is the following product.

    f = (5/4 + 2 cos x + i s)
        (25/16 − (5/2) cos x + 2 cos 2x + i h sin x)

Each factor's magnitude ignores its sign. The first
factor traces a horizontal line away from zero. The
second can be real only at 0 and π, where it is
positive. Both wind zero and neither vanishes.

For direct reproduction, here is the coefficient list
in order −3,…,+3, multiplied by 64.

    64
    −32h + 64i s
    64 − 40h − i s (80 + 32h)
    −35 + 100i s
    64 + 40h + i s (−80 + 32h)
    32h + 64i s
    64

Squaring magnitudes gives this single list in units
of 1/4096 for all four inputs.

    4096, 5120, 13120, 11225, 13120, 5120, 4096

The nonnegative autocorrelation lags, in the same units,
are also shared. Here they are real.

    55897, −28160, 28864, −17280, 11264, 0, 4096

Negative lags are their complex conjugates. These values
fix the whole brightness curve, including the marked origin.
At π/4 multiply modes ±2 by −1, the odd modes by
(1−i)/√2 and leave the center alone. The winding counts
below come from two separate certificates.

### Four answers at π/2

Set cos φ=4/5 and sin φ=3/5. Use

    f = [1 + i s (3 cos x + 8 cos(2x+φ))]
        [1 + i h 6 cos(3x+φ)].

Again each factor has sign-independent brightness and
winds zero. The frequencies overlap in the product.
The shared angle φ aligns the overlapping terms in
quadrature. For example the coefficient at −1 times 50
is −600sh+75i s, so its squared magnitude is independent
of both signs. At −2 it is (120+160i)s+(−180+135i)sh.
The two vectors have dot product zero. The full power list
times 2500 is

    360000, 50625, 22500, 90625, 365625, 2500,
    365625, 90625, 22500, 50625, 360000.

[The checks](check.py) give the full complex lag list.

| s | h | Seven modes, wait π/4 | Eleven modes, wait π/2 |
| ---: | ---: | ---: | ---: |
| +1 | +1 | 0 | −1 |
| +1 | −1 | 0 | +2 |
| −1 | +1 | −1 | −2 |
| −1 | −1 | +1 | +1 |

No program given only the common observations and the wait
can always choose the correct future integer. Two additional
bits can specify the four sign pairs and suffice for these
examples. Three possible answers also require two bits
in a fixed-width exact code. There is no added randomness.
The signs are set before launch.

## What limits the count?

1. **One shared class can never do what 677 did across
   different classes.** Multiply the wave by exp(iKx) to
   get an ordinary polynomial. To reach +K all its roots
   must be inside the unit circle. To reach −K all must
   be outside. The product of their distances from zero
   is fixed by the two endpoint powers. It cannot be
   both below and above one. Missing endpoint modes also
   rule out the corresponding extreme.
2. **K=0 and K=1 allow just one defined outcome per class.
   K=2 allows at most two.** The example in 675 attains
   two, so K=3 is the first possible symmetric band for three
   answers when the wait can be chosen once. The
   [small-band proof](PROOFS.md#3-at-most-two-answers-through-k2)
   includes missing modes and repeated roots.
3. **Many answers can coexist at one clock setting.**
   For every positive n a single sign family gives at least
   2ⁿ distinct windings at π/2. A fixed envelope turns the
   relative signs into a weighted sum. The signs do not
   affect starting brightness. Separating the frequency
   bands prevents them from changing any mode power.
   The [construction](PROOFS.md#5-arbitrarily-many-answers-at-one-fixed-time)
   gives the odd numbers from −7 to +7 for three signs,
   using K=1,918. Its rapid bandwidth growth and sensitivity
   to timing make it expensive. No efficiency claim follows.
4. **The clock matters.** Every multiple of π gives a
   spatial translation, so every initial winding stays zero.
   At π/2 modulo π even and odd modes separate, giving
   the construction above. Dilation extends that result to
   irrational multiples of π and some rational waits
   [by a second argument](PROOFS.md#6-other-waits).
   The more general proof below also covers all the
   remaining rational waits.

The exact maximum over **all** classes at each larger K
remains open here. The K=3 result does not establish
three outcomes at π/2. K=5 suffices for four answers
there. We have no general optimal rate of growth with
bandwidth.

## A whole interval at any wait except multiples of π

Imagine calculating the answer by counting roots inside
a circle. Design a template with several roots exactly
on the boundary at the final time. This template would
be an invalid read. Each actual launch has small extra
ripples which move all the boundary roots off the circle.
One sign pushes a group of roots in or out. Group sizes
1, 2, 4 and so on make the count act like a binary number.
The launch brightness hides each sign because the ripple
is an imaginary addition to a real 1 in its own factor.
Separate frequency bands hide it from every power reading.

The [proof](CLOCKS.md) shows how to set up all those
responses at the same time, including a common adjustment
to make every launch wind zero. We designed the groups
and the clock-dependent template. The free equation
then supplies the changes in winding.

A [separate check at π/3](CLOCKS.md#6-a-finite-check-at-π3-and-a-failure-at-larger-amplitude)
uses the same idea with two signs. In the band −58 to
+58 their four choices give −1, 0, 0 and +1. Increasing
the ripple amplitude fourfold changes the last answer to
0. These two amplitudes give two different classes.
We did not exhaust the possible launches of these classes.

## How we tried to break it

* Early searches among real signed coefficient lists with
  mirrored magnitudes missed a three-outcome class. Allowing
  complex factors and solving for equal powers supplied one.
  Search failures were never used as upper bounds.
* Flipping one endpoint coefficient leaves the powers
  unchanged and breaks a lag. Flipping only the second sine
  in 675 fools four evenly spaced brightness samples.
  The exact lag tests reject both. No observed equality
  here relies on a finite brightness grid.
* The K=3 and K=5 classes lose their split at one another's
  chosen waits. For the successful waits, the certified
  minimum field magnitude exceeds .5 and .4 respectively
  in the stated amplitude units. The eleven-mode answers
  tolerate time error of 1/20,000 together with a total
  absolute Fourier coefficient error of .1. Perturbing the
  inputs arbitrarily would generally break their exact
  observed equality.
* The scalable family has a continuum proof. Its additional
  Fourier-transform checks through three signs are numerical
  diagnostics. They do not certify a fixed precision budget
  for arbitrarily many signs.

## Reproduce

Use Python 3.12 with NumPy, working in this directory.
Keep assertions enabled. All three programs write only to
standard output.

    python3 -B verify.py
    python3 -B check.py
    python3 -B third.py

[verify.py](verify.py) reproduces [results.csv](results.csv)
using Gaussian integer products, all autocorrelations and
a contour certificate that covers the arcs between points.
[check.py](check.py) reads the saved CSV. It independently
expands the formulas, certifies each polynomial root in
a disjoint disk and checks the complete class sizes.
NumPy provides initial guesses only for those certificates.
The integer inequalities must pass regardless of the guesses.
Replaying the first program also checks the reported clearance bounds.
See the [derivations](PROOFS.md).
[third.py](third.py) prints results for
the π/3 cases using exact integer contours and a numerical
root cross-check. The [initial plan](PLAN.md) describes the early tests. Amplitudes and small examples
were chosen during exploration. The proofs and exact checks
carry the conclusions.

## Context

Study 201 supplies the ring equation. Studies 675 and 677
supply the pair and the separate-launch range comparison.
The distinction between exact endpoints, intermediate
zeros and clock precision follows the earlier proof audit.
The earlier comparison with phase retrieval and fractional
revivals informed the choice of checks.

Distinct waves with equal position and momentum distributions
are a known phenomenon. See [Shkarin on Pauli pairs](https://arxiv.org/abs/1209.1225).
For the factorization behind our exhaustive check, see
[Beinert and Plonka, Theorem 2.2](https://arxiv.org/pdf/1604.04493#page=5).
[Robinett's review](https://arxiv.org/abs/quant-ph/0401031)
covers fractional revivals. The half- and quarter-period
rules here also follow immediately by squaring integers
modulo two and four. We make no novelty claim. The question
tested is how many *different future winding integers* one
fixed observation class permits.

**TLDR.** Zero initial turns plus perfect brightness and
power data can hide several different future integers.
A band from −3 to +3 suffices for three answers. Except
at multiples of π, a single class can cover arbitrarily
long intervals as bandwidth grows. The two extreme
integers of a fixed nonzero band can never occur together.
