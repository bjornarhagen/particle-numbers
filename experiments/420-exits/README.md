# 420 · Two ways out of a standing wave

**A second change is possible only
where the two directions grow to
comparable size.** Near a standing
wave their initial sizes can differ
enormously. For one shape, halving
both launch amplitudes once more
than doubles their effective ratio.
For the other, the first doubling
takes **4,898,346 halvings**.

This concerns the four possible
standing waves in [410](../410-boundaries/).
We have yet to show whether the
particular launches there ever
settle to any of them.

## What the ratio means

Use the ring of length 16π, damping
1/2 and reflection with conjugation.
Each standing wave has two zeros
and two growing directions. Write α
and β for the slower and faster rates,
and p and q for the corresponding
signed amplitudes.

Start with only those two motions,
including their velocities. If we
leave the linear growth running for
time t, the two sizes become

    |p| exp(αt),      |q| exp(βt).

Put r=β/α. Then R=|q|/|p|^r stays
constant on this clock. For example
R=1 means the two sizes would reach
one at the same time. Halving both
initial sizes multiplies R by 2^(r−1).

| Standing wave | r, approximately | Halvings to more than double R |
| --- | ---: | ---: |
| Real and even | 7,109,271,197,371.408 | 1 |
| Imaginary and odd | 1.0000002041505681 | 4,898,346 |

For an example, take the slow amplitude
to be 2⁻⁸ in magnitude. On the real
standing wave the fast amplitude
2^(−56,874,169,578,971) gives R within
a factor two of one. These [exponent
comparisons](balance.csv) illustrate
the precision of the adjustment. They
give no numerical threshold for a change.

## Where the nonlinear motion goes

Choose either sign for each motion.
Start them with magnitudes
(1−a) exp(−αT) and a exp(−βT)
for 0≤a≤1. Observe the wave near
time T. As T grows, each choice of a
gives a unique limiting motion.
Varying a covers all the ratios from
zero to infinity. The endpoints lead
to uniform outcomes.

| Standing wave | Slow motion alone | Fast motion alone |
| --- | --- | --- |
| Real and even | No turns | One turn |
| Imaginary and odd | One turn | No turns |

These counts ignore direction. The
possible symmetries explain the
[endpoint results](PLAN.md#a-pure-direction-always-leads-to-a-uniform-wave).
For instance, a sign change after
half a lap forces odd winding. Along
the entire limiting curve the final
profile changes at only finitely many
settings. An odd number of switches
between zero and one turn must occur.
We do not know the number or exclude
other changes.

If the initial state also contains
decaying motions, the ordinary
projections on the growing fields
can give misleading sizes. We
[correct both amplitudes](PLAN.md#build-the-two-amplitudes)
using the local surface of states
that approach the standing wave.
The same limiting motions then
apply uniformly, even as the decaying
part varies in a small ball.

For sufficiently small corrected
amplitudes, with at least one nonzero,
a nonuniform final profile requires
R bounded away from zero and infinity.
As the amplitudes vanish, such ratios
must approach the finite set giving
changes in the limiting family. This
[restriction](PLAN.md#return-to-the-corrected-amplitudes)
leaves open how often a varying launch
can approach any one of those ratios.

## Reproduce

1. Run `python -B experiments/414-delays/check.py`
   to verify the [input rates](../414-delays/rates.csv).
2. Run `python run.py 420` to generate
   [ratios.csv](ratios.csv) and
   [balance.csv](balance.csv).
3. Run `python -B experiments/420-exits/check.py --details`
   to check every row and display the
   bounds.

The [driver](exits.py) and independent
[checker](check.py) passed both rate
cases and all 50 comparisons of powers.
They confirm the arithmetic behind the
scales. The [proof](PLAN.md) establishes
the nonlinear limits. Its expansion
for the real standing wave goes through
order 7,109,271,197,371. We did not
compute those coefficients.
