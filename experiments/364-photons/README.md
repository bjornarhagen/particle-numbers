# 364 · What if the camera keeps every photon?

**Even a perfect camera can need arbitrarily many
photons to tell three turns from four.** We give
it every photon position, even the height, and
both possible brightness profiles. As the clouds
grow wider, the number of photons needed for a
fixed accuracy grows like the square of the width.

The two examples rotate steadily and have the
same total brightness. We draw the true cloud
by a fair coin. Each photon lands independently
with probability proportional to the brightness
there. We measure positions only. The camera
cannot see the phase or the background field.

## Where is the useful light?

Take b as the size of the central region and
L as the width of the cloud. At distance r
from the axis put

    u = r²/(b²+r²).

The brightness with m turns is proportional to

    u^m / [(1+r²/L²)² (1+z²)²]

at height z. Four turns suppress the light near
the axis more than three. Farther out u approaches
one and the two shapes become hard to tell apart.
The fraction of photons reaching the central
region shrinks on the scale (b/L)².

After [normalizing both pictures](PLAN.md#two-smooth-waves-under-the-same-bounds),
their ratio at a photon is a constant times u.
The height and azimuth cancel. Multiply those
ratios for all photons and choose the more
likely cloud. No other decision from these
positions has lower average error.

These exact profiles obey the same global bound
K=3 as the examples in [361](../361-disks/).
Each solves the rotating field's equation for
a prescribed background. We make no claim that
the backgrounds solve their own equation.

## How many photons for 99% accuracy?

The middle column is a lower bound even for
the best rule. The last column guarantees the
target using the likelihood comparison above.
The exact minimum lies between them.

| Width L/b | At least this many needed | This many suffice |
| ---: | ---: | ---: |
| 2 | 561 | 1,360 |
| 4 | 1,430 | 3,464 |
| 8 | 4,207 | 10,194 |
| 16 | 13,966 | 33,840 |
| 32 | 50,566 | 122,527 |
| 64 | 192,994 | 467,644 |

The [bounds](PLAN.md#bounds-that-hold-at-any-width)
use the overlap of the two square roots of the
photon densities. This quantity, called affinity,
multiplies across independent draws. At width
ratio 64 the affinity for one photon is above
0.99999. Many photons are needed before the
product drops far enough to distinguish the
two cases reliably.

For any fixed target between 50% and 100% the
minimum count divided by (L/b)² approaches a
positive constant. A [separate argument](PLAN.md#an-exact-constant-at-each-fixed-accuracy)
gives an integral determining it. The table
uses the finite bounds directly.

## Can two counters compete?

Keep the total number of photons and count
how many fell in two centered disks with radii
R/2 and R. There are two ways to decide.

* Compare the two possible clouds using the
  probabilities of landing in the smaller disk,
  the surrounding ring and the rest of the image.
* Use the ratio rule in 361. Choose four turns
  if the outer total exceeds 512 times the
  inner total and three if it falls short.
  Break ties by a fair coin.

We compared how quickly the average error drops
when the width ratio and the number of photons
per squared width ratio both grow large. The
rate below is the limiting value of

    −log(error) × (L/b)² / number of photons.

Higher is better. Twice the rate means about
half the exposure at very high accuracy.

| Outer radius R/b | Best use of the two counts, roughly | Ratio rule, roughly |
| ---: | ---: | ---: |
| 1/32 | 1.33 × 10⁻¹³ | 6.64 × 10⁻²⁰ |
| 1/2 | 0.000104 | 1.88 × 10⁻⁹ |
| 1 | 0.00288 | 0 |
| 2 | 0.0148 | 0 |
| 4 | 0.0247 | 0 |
| 8 | 0.0228 | 0 |

With **all positions** the rate lies between
0.0353 and 0.0358. At b=8 the first row uses
the small disks of 361. Even the best use of
these two counts loses more than a billionfold
in rate. At R=4b the two counts retain between
**69% and 70%** of the full rate. That pair
was best among the eight tested.

The ratio rule relies on staying close to the
axis. In the larger disks, the outer total grows
too slowly relative to the inner one. At R=4b
the four-turn ratio approaches about 11, well
below the cutoff of 512. More photons then
reinforce the wrong answer. These radii exceed
the range guaranteed in 361.

## Reproduce

Run from the project root.

```sh
python run.py 364
python -B experiments/364-photons/check.py --details
```

The first command rebuilds the tables separately.
The second checks the saved originals. The
[driver](photons.py) uses logarithms and repeated
square roots. The [checker](check.py) uses
positive series for the integrals, checks powers
at the photon cutoffs and steps through equally
spaced log ratios. Both methods agreed on every
field and all [forecasts](PLAN.md#exact-challenges-before-scoring)
passed. No random sampling was needed.

In [exposures.csv](exposures.csv) the five columns
between the width ratio and the two photon counts
are rounded down in trillionths. In [apertures.csv](apertures.csv)
the radius ratio is exact. Other columns use
units of 10⁻²⁴. The upper rate bound rounds up
and the others round down.
