# 382 · Why does the fastest pattern change?

**One number R from a single dip tells when
alternation loses.** On an even ring with m
identical cells a faster motion exists exactly
when

    R > 4 sin²(π/m).

At equality one or more other motions tie
alternation. Below the threshold alternation
wins alone. The number R depends on the
shape of the dip. The threshold depends on
how many times we copy that shape.

For example, at R=1 the alternating motion
wins on four cells and ties on six. On
eight cells it loses. Such a shape exists
on the [one-turn family](PLAN.md#a-continuous-family-of-one-turn-cells)
joining the near-uniform waves of [376](../376-periods/)
to the 8π dip of [379](../379-fastest/).

The comparison concerns the growth rates
of small changes in the linear damped wave.
It assumes the relevant motion is excited.
The test leaves the later nonlinear motion
and loss of turns open.

## What changes along the family?

At the near-uniform end R tends to about
2.651111. At the 8π dip it is negative.
Every even ring size from four up therefore
crosses its threshold at least once.

| Cells | Threshold for a faster motion | Pairs beating alternation near the uniform end |
| ---: | ---: | ---: |
| 4 | 2 | 1 |
| 6 | 1 | 1 |
| 8 | about .585786 | 2 |
| 10 | about .381966 | 3 |
| 12 | about .267949 | 3 |
| 76 | about .006831 | 23 |

Each pair stands for two opposite phase
angles that together give two independent
real changes. Among the [63 sizes checked](critical.csv),
the closest call was at **76 cells**. The
limiting R clears the threshold for the
23rd pair by only .00171194 to .00171195.

These are counts of motions beating
alternation. Their relative order needs
more information. The existence proof also
leaves open which wave shapes cross each
threshold and how many times.

## The one-cell test

Use the [perpendicular part](../379-fastest/PLAN.md#a-test-in-the-frame-of-p)
of the change in the frame of the alternating
motion. It gives a scalar equation b″=Vb.
Solve it over one cell with starting pairs
(b,b′)=(1,0) and (0,1). Form a two-by-two
matrix S with the final pairs as columns.
Then

    R=2−trace(S).

Let ν be the angular distance of a possible
phase from alternation, and put z=2−2 cos ν.
Every phase with **0<z<R** beats alternation.
For z=R>0 it ties, and for z>R it loses.
This works even on odd rings if the
alternating reference rate comes from the
doubled ring.

The reason is that the determinant for the
full motion at the alternating eigenvalue
is exactly z(z−R). A [dimension bound](PLAN.md#exclude-hidden-faster-branches)
excludes any second motion at or below that
value in a given phase. Thus the [sign of
the determinant](PLAN.md#compute-just-one-number)
settles the comparison. Even if we allow
all angles continuously, only one absolute
angle can win. Among a finite list of
absolute angles only neighbors can tie
for first place.

## Why the rates can get so close

Near alternation the spatial eigenvalue
difference is z(z−R) times a smooth,
strictly positive factor. Since z is
approximately ν², the first term is
quadratic in ν when R≠0. At R=0 that term
vanishes and the first term is quartic.

On large even rings the gap to the nearest
other motions therefore scales as **1/m⁴**
at this critical shape, compared with
1/m² at fixed R<0. Both statements also
hold for growth rates at fixed damping.
As R first becomes positive the fastest
continuous angle moves away from alternation
with distance asymptotic to √(R/2).

We can make two motions even closer by
changing the shape with m. Set R=(2π/m)².
This is just above 4 sin²(π/m). The first
other pair wins by a margin of order 1/m⁶
as the chosen cells approach a critical
one. The [40 tuned examples](patterns.csv)
also test R=(2πk/m)² for k through eight.
They check the angle factor in the
[sixth-order estimate](PLAN.md#tune-the-shape-to-the-ring).
They do not compute the wave shapes or
the full growth rates.

## Reproduce

Run `python run.py 382` or
`python -B experiments/382-transition/check.py --details`.
The [driver](transition.py) scans the phase
thresholds with sine bounds. The [checker](check.py)
uses the Fourier cutoff inequality and cosine
bounds. The tables give lower and upper
endpoints in trillionths. All forecasts
passed.
