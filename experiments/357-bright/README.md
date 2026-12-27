# 357 · When does brightness give the number of turns?

**Two amplitude readings near the axis give the
absolute number of turns.** The wave must rotate
at one frequency, have finite mass and gradient
energy, and stay bright off the axis with the same
brightness all around each circle. We use the
undamped second equation of [04](../04-core/).
The [proof](PLAN.md) gives the precise assumptions.
Both directions of winding give identical pictures.

The camera takes the **square root of brightness at
each point before averaging**. This requires data
resolved in height. An image recording only the sum
of intensities through the whole cloud does not
supply these readings.

## Why doubling the radius counts turns

In [298](../298-carrier/), the phase can change
outward as well as around the axis. For the steady
rotations here the [current equation](PLAN.md#why-the-extra-phase-must-vanish)
rules out that extra freedom. With m turns the phase
is mφ plus the temporal rotation and a constant.
Here φ measures azimuth. For smooth fields the
amplitude then vanishes like radius to the power
|m| at each height, or stays positive for m=0.

Let A be the amplitude of the rotating field v and
take the height average

    W(ρ) = (1/π) ∫ A(ρ,z)/(1+z²) dz.

1. Choose R with K R²≤1/2. The number K must
   bound 2+|ω²+g(1−|u|²)−1−16A²| in this cylinder.
2. Compare W at radius r and twice that radius,
   with 0<r≤R/2. One can also average over a band
   of inner radii and use the same weights at
   their doubles.
3. Divide the outer reading by the inner. Round
   the base-two logarithm to the nearest integer.

The ratio is close enough to 2^|m| for this rule
to tolerate **5% relative error on each reading**.
Even without K, the limiting ratio as r tends to
zero gives the count in exact data.

## The cost in absolute precision

We tested 31 exact profiles, from −15 to +15 turns,
in prescribed first-field backgrounds. All passed
the relative test. With absolute errors up to 10⁻⁸
on each reading the guarantee held only through
two turns. The inner band was [1/16,1/8] in radius
and the outer band [1/8,1/4].

| Absolute turns | Inner average below | Outer average below | Effect of the absolute error |
| ---: | ---: | ---: | --- |
| 2 | 2.3 × 10⁻⁶ | 9 × 10⁻⁶ | Correct count throughout |
| 3 | 1.4 × 10⁻⁸ | 1.2 × 10⁻⁷ | Opposite errors can change the count |
| 4 | 9.1 × 10⁻¹¹ | 1.5 × 10⁻⁹ | Both readings can be zero |
| 15 | 2 × 10⁻³⁴ | 6.4 × 10⁻³⁰ | Both readings can be zero |

## Read the brighter part instead

With the first field's brightness |u|² as well, use
[two separated radial bands](PLAN.md#use-two-bands-away-from-the-axis).
The integrated equation gives h=m²s−ω²q in each,
where q,s,h are weighted measurements. Moving the
spatial derivatives onto the known weights keeps
derivatives of noisy data out of the calculation.
The two equations determine both squares because
the inner band has a strictly larger ratio s/q.

The bands [24,28] and [36,40] recovered every count
with pointwise errors up to 10⁻⁸ on A and |u|².
Both bands had weighted average amplitude above
0.01. Even the 64 corners of the independent error
box for the six readings kept the error in m²
below 1/2 for each profile. Enlarging that box
a hundredfold allowed errors above 1/2. Those
larger shifts concern independent readings and
may not come from any one set of pixel errors.

The profiles solve the rotating field's equation
exactly for the chosen backgrounds. We did not
require these backgrounds to solve their own field
equation. The results give no stability claim for
the disturbed clouds of [09](../09-turns/).

## Reproduce

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 357
python -B experiments/357-bright/check.py --details
```

The driver writes [apertures.csv](apertures.csv)
and [bands.csv](bands.csv). The checker can run
alone on the saved tables. It uses interpolation
to integrate the polynomials independently. Both
methods use exact fractions, with decimal summaries
for display only. All 31 rows in each table agreed
and no forecasts failed. The signs ±m have identical
measurements in every pair.
