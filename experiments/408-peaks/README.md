# 408 · What initial peaks can hide extra crossings?

**One lost turn can hide any odd number of crossings.**
Two small parts of the launch suffice to
rule that out. They are where disturbances
traveling in opposite directions can start
and reach the expected crossing together.

For example, if both incoming peaks stay
below .176 after the scaling below, then
eventually there is just one crossing.
If the two peaks approach a common value
near .1767, the winding can instead go

    2 → 1 → 2 → 1 → 2 → 1

in a window too short to separate the
events with a fixed set of readings.
All five crossings can occur at the very
same spot. The final winding is still +1.

## What to measure

Use the [launches of 405](../405-slip/PLAN.md#which-small-launches)
with a continuously differentiable field
and continuous velocity. The ring has
length 16π and damping is 1/2. The
alternating growth b dominates near
departure. Put

    T=log(1/(16 |b|))/Λ,     Λ about .4664543023,
    x₀=0 if b<0,             x₀=8π if b>0.

All crossings lie within a vanishing error
of time T+t₀ and position x₀, where
2.343500624715<t₀<2.343500624721. At
launch use the velocity v and spatial
derivative w.

1. Near x₀+(T+t₀) take the largest
   magnitude of v+w.
2. Near x₀−(T+t₀) take the largest
   magnitude of v−w.
3. Multiply both by exp(−T/4). Call
   the results p₊ and p₋ respectively.

Wrap the positions around the ring.
Any fixed small positive radius works.
If the two intervals overlap use the
respective combination on each, including
the overlap. Add any fixed uncertainty
in the center locations to each radius.

The scaling accounts for the damping
on the trip back to x₀. The [transport
calculation](PLAN.md#what-reaches-the-crossing)
shows that even very high peaks elsewhere
cannot spoil this test under the stated
energy norm bounds.

## Where is the boundary?

Use upper limits a₊,a₋ on p₊,p₋ as
the launch shrinks. Set M=(a₊+a₋)/2.
When M>0 put r=(a₊−a₋)/(2M).
The sharp boundary for M is

    M(r) = C / √(1+r²(A/B)²),       C = exp(t₀/4) A.

Here A is the magnitude of the limiting
velocity at the crossing and B is the
magnitude of the spatial derivative.
The [bounds from 405's data](threshold.csv)
give .09831<A<.09836 and .69949<B<.69954.

| Relative peak budgets | Boundary for their average |
| --- | --- |
| Equal | [.176631463, .176702138] |
| Three to one | [.176196891, .176267097] |
| One side alone | [.174912174, .174981004] |

If M is strictly below its boundary,
including M=0, all sufficiently small
launches in the sequence have one
transverse crossing. With the other
side tending to zero, the single allowed
peak can thus go almost twice as high.
Its boundary lies in [.349824349, .349962007].

For a whole-ring test, take the maximum
of |v|+|w|, or add the separate maxima,
and apply the same scaling. Both have
the same sharp boundary C. To attain
both at once we use equal pulses with
their launch positions half a ring apart.

At equality the upper limits alone
permit any odd count. This includes
sequences with counts growing without
bound. Individual measured values may
approach the boundary from above. These
are asymptotic results. We have no fixed
launch size at which the test takes effect.

## How the extra crossings fit

The [construction](PLAN.md#make-a-prescribed-number-of-crossings)
places short pulses at the limiting
event, then solves the equation backward
to find launch data. Their shapes can
change the derivatives by a fixed amount
while costing arbitrarily little in energy.
After magnifying the small window, one
real function g determines the zeros.
Each of its simple roots gives exactly
one crossing. A separate bound excludes
extra zeros outside the magnified window.

For example, the last [profile](profiles.csv)
has 257 roots with 129 losses and 128
gains. Its peak derivative change is
4097/4096 in the profile units, just
above one. The proof takes the pulse
width sufficiently small after choosing
the profile. The table gives no finite
width guarantee.

With equal pulses the field at the
central event agrees exactly with the
single-crossing example. Every other
reading in any fixed finite list of
winding readings can also agree. Even
a movie of the whole field from launch
through the final energy check can agree
within any prescribed positive tolerance.
The initial velocity and slope readings
carry different information.

## Reproduce

1. Use the [full 405 audit](../405-slip/README.md#reproduce)
   to verify the input [crossing data](../405-slip/errors.csv).
2. Run `python run.py 408` to generate
   the [thresholds](threshold.csv) and
   [profiles](profiles.csv).
3. Run `python -B experiments/408-peaks/check.py --details`
   to recheck every row and print margins.

The [driver](peaks.py) and [checker](check.py)
verified the input digest, all nine
thresholds and all 40 profiles. All
forecasts passed. The checker repeats
the full table audit with or without
`--details`. The [proof](PLAN.md)
handles the limiting waves and the
claims for arbitrarily many crossings.
