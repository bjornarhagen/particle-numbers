# 326 · The clock covers every late time

**One starting cycle suffices for all later observation times.**
This includes times chosen to make two pulses meet at the
same crossing. These meetings occur four times per late
cycle and leave the range of possible windings unchanged.

We have no numerical starting cycle for the whole clock.
For two useful offsets we can give a number. At every
integer k≥3 the following answers hold.

| Observation time | All possible defined windings |
| --- | --- |
| 8πk+π | −1, 0, +1 |
| 8πk+5π | Every negative integer |

## Read one late cycle

Use the damped ring of length 8π from [293](../293-forecast/).
All arrows start pointing right. Their initial vertical speed is

    2 sin(x/4) + sin(x/2) + P_x(x).

Keep the launch coefficients through any fixed finite
index d≥2 unchanged. Choose a late time T, then allow any
sufficiently small positive ceiling on the cube root of
the mean of |P|³, at most 2⁻⁴². P is smooth, real and
periodic, with no peak limit. The ceiling can depend on T.
Each answer can use a different launch. Each launch
eventually keeps −1.

At the two ticks per cycle, T in 4πℤ, only −1 occurs.
At every other late time a launch can also put an arrow
tip at zero, leaving winding undefined.

To read the other times put θ=(2π+T)/4 modulo 2π. The
roots a≈1.365125 and b≈2.496645 are the angles in
[320](../320-moving/). In each cycle θ starts at π/2,
increases to 2π and continues from zero. Read this table
from top to bottom, with the tick rule taking priority.

| At the change near | Possible exactly then | Possible from just after it to the next change |
| --- | --- | --- |
| b, first | ≥−1 | ≥−1 |
| b, second | Every integer | Every integer |
| a+π | Every integer | ≤−1 |
| b+π | Every integer | Every integer |
| a, first | Every integer | ≥−1 |
| a, second | ≥−1 | −1, 0, +1 |

The last range continues into the next cycle. Both changes
near b and both near a happen just before their respective
angles. The changes near a+π and b+π happen just after.
Use the [actual thresholds of 323](../323-transition/)
to distinguish extremely close times. Rounding the angles
can lose a whole interval.

## What if two pulses meet?

In the original wave the arrow tips cross the vertical axis
at positions p and −p. A narrow pulse aimed at p also sends
a copy in the other direction. This copy can land exactly
at −p. The [proof](PLAN.md) finds one such time on each
side of each midpoint, 2π and 6π into the cycle.

Write D=p−2π. By [316](../316-boundary/) D stays positive
as it approaches zero. If one path gives an exact hit,
the other misses by 4D. Use that free path to send a weak
pulse first. Moving its center shifts the two crossing
positions at different rates. This breaks the coincidence
and lets us use the two paths to make extra loops as in
[299](../299-transient/). The width needed can be extremely
small. Nothing here promises one pulse width for all times.

## Which times have explicit bounds?

For T=8πk+jπ/4, j=0,…,31, the [cutoff table](cutoffs.csv)
gives a separate test at each offset. A positive result
also covers every larger k at that offset.

| Starting k | Offsets certified, including ticks | Indices still open by this test |
| ---: | ---: | --- |
| 2 | 2 | All except 0 and 16 |
| 3 | 25 | 1, 2, 3, 8, 15, 24, 31 |
| 4 | 28 | 8, 15, 24, 31 |

Away from ticks, the test needs time at least 78, clear
separation from the reflected copies and room to determine
the signs of both incoming integrals using [312](../312-regions/).
The three failure codes are `early`, `image` and `arc`
in that order. The successful codes `tick`, `three`,
`negative` and `all` mean −1 alone, −1 through +1,
every negative integer and every integer respectively.

Run `python run.py 326` and
`python -B experiments/326-uniform/check.py --details`.
Both calculations agreed on the bounds and all 96 rows.
All [16 artificial collision cases](collisions.csv) passed.
For positive D one trial level gave zero change in the
limiting derivative, the other gave 1/65 or −1/63. At D=0
both paths hit, leaving no free path. These cases test
the geometry and formulas. The nonlinear wave argument
and the uniform conclusion still require the proof.
