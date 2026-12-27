# 450 · The returning pulse supplies the squares

**One pulse can produce the four-square
pattern as it evolves.** It does so in
the quadratic model from [27](../27-revivals/).
Our test gave all 100 prime labels
correctly there. At radius one with
the original linear frequencies, it
missed **all 25 primes**.

## Which wave is doing the work?

Launch a known pulse on a ring. On
21 equally spaced sites it starts
at 21 on one site and zero on all
others. Use the spatial modes from
−10 through 10 with equal weights.
This specifies the shape between the
sites too. Choose the clockwise branch
for their motion.

Watch the pulse at the launch site.
Mode 2 turns four times in one cycle.
Mode 3 turns nine times. The square
comes from the **law of motion**. If
we raise this complex reading to the
fourth power, each term now turns as
many times as the sum of four squares.
We chose that fourth power.

The number we want to identify is on
a **separate frozen ring**. Scan once
around it during the pulse cycle. At
each of 400 ticks multiply the unknown
arrow by the fourth power just described.
Average the products to get A. For a
second average B, use the time derivative
of that fourth power, multiplied by
i/(2π). This needs phase and derivative
readings with a shared clock.

Only terms keeping pace with the scan
survive. At 19 there are 160 of them,
so |A|=160. The derivative weights each
by its turning rate, giving B=19A.
In general **B=nA**, so these readings
already give the whole count by division.
Here are three examples.

| Turns | First length | Second length | Distance from the prime rule |
| ---: | ---: | ---: | ---: |
| 15 | 192 | 2,880 | 64 |
| 19 | 160 | 3,040 | 0 |
| 23 | 192 | 4,416 | 0 |

Take the absolute difference between
|A| and 8|A+B|/|A|. Call prime for a
difference at most four and a first
length at least four. The first length
alone gives exactly the same result
at 15 and 23. The [proof](PLAN.md#why-this-could-work)
uses the divisor identity from [406](../406-shells/)
and shows why even numbers need no
separate test through 100.

## What if the unknown wave moves too?

Instead of scanning, put a camera at
the origin of each ring. Let the hidden
wave evolve by the very same law and
use its conjugate. Its temporal frequency
is n². At three turns the comparison
now finds the shell for nine. At five
turns it finds the shell for 25.
All ten inputs through ten gave a
nonprime answer, exactly as predicted.
At radius one this moving test missed
every prime through 100 and called
85, 86 and 87 prime.

## How close must the frequencies be?

At finite radius R the speed of mode
k is 2R(√(R²+k²)−R) in cycles of
the scaled clock. The square law is
its limit as R grows. Here is what
happened with the frozen unknown.

| Radius | Missed primes | False positives |
| ---: | --- | --- |
| 1, 64 | All 25 | None |
| 256 | All 25 | 49 |
| 1,024 | 2 through 17 | None |
| 2,048 | 2, 3, 5, 7 | None |
| 4,096 | 2 | None |
| 8,192 and every larger radius tested | None | None |

The [uniform bound](PLAN.md#does-a-large-finite-radius-suffice)
covers all R≥2,097,152. The smaller
successful radii are individual tests.
One scaled cycle takes 4πR² in the
original time units. This method can
require a long wait.

## Why was two the last miss?

At R=4,096 and zero starting phase,
the [saved readings](tests.csv) give
these approximate values.

| Turns | A | B | Distance from rule |
| ---: | --- | --- | ---: |
| 2 | 23.98 − .22i | 53.33 − 41.30i | 5.30 |
| 3 | 31.97 − .22i | 100.21 − 41.30i | 2.70 |

The unwanted vertical part in B
is nearly the same. It has a bigger
effect at two, where the correct first
length 24 is the smallest among the
primes. Just replacing the vertical
part of B by that of 2A would lower
the distance to 1.82 there. This
diagnostic uses the known test input.

We looked into the shared error **after**
scoring. For a tuple of four modes set
d=Σk² and q=Σk⁴/4. Its true frequency
is d−q/R²+O(R⁻⁴). For d≠n its mean
in A starts at zero. Differentiating
the finite geometric sum with respect
to the small positive frequency loss
gives imaginary part −π/400 at zero.
Indeed for z=exp(2πi(n−d)/400) the
derivative is −2πi/[400(1−z)] and
the real part of 1/(1−z) is 1/2.
For d=n the first change in B−nA is
purely real. Thus

    Im(B−nA) = −π Σ(d−n)q / (400 R²) + O(R⁻⁴).

The sum now runs over **all** tuples.
The weighted average Σdq/Σq is

    Σ k⁶ / Σ k⁴ + 3 Σ k² / 21 > 110

using the 21 signed modes in each
one-dimensional sum. The last term
alone is 110. So the leading vertical
error is negative throughout the menu
and changes little from two to three.
Doubling R nearly quarters it. The
planned ratio test on |B−2A| passed.

## Replay

The [driver](evolution.py) rotated the
modes tick by tick. The [checker](check.py)
summed 1,001 groups of geometric
progressions per reading. All 1,310
calls were resolved. Every forecast
in the [plan](PLAN.md) passed, including
the predicted failures in the
[controls](controls.csv).

    python run.py 450
    python -B experiments/450-evolution/check.py --details
