# 465 · Almost identical pictures around the whole ring

**One picture is brighter at every point. The difference
is tiny enough to hide in the error of even a very
precise camera.** We can do this with one Fibonacci
count and one count outside the sequence.

For example, consider 63,245,986 turns and 64,078,026
turns. Keep the [same wave, inward push and observation
time](../457-nodes/). Each launch can have a different
small ripple in its starting angles. Brightness J is
measured after removing the common damping.

| Starting angles | Brightness difference at every position |
| --- | ---: |
| Evenly wound | About 2.77×10⁻¹² |
| With the constructed ripples | Between 4×10⁻¹⁷ and 6×10⁻¹⁷ |

The first count is F₃₉. The second adds F₃₀=832,040
turns and is still below F₄₀. Even with **every point**
available, both can report the same picture halfway
between the true ones if errors of 3×10⁻¹⁷ are allowed.
This fits the error budget 1/(8N²) used in
[461](../461-sixsites/) with N=64,078,026.

## Why the brightness can agree so closely

Think about two waves arriving a little out of step.
To leading order, brightness sees how far apart the
two phases are. It loses which wave is ahead.

We set up the arrivals to have the same phase difference
over one semicircle. Over the other we reverse the sign.
The difference goes gently to zero where we switch.
This changes its average around the ring while keeping
its size unchanged. Two different starting counts need
two different averages. The starting ripple can now
supply the remaining changes around the ring.

The [construction](PLAN.md#change-the-mean-without-changing-the-magnitude)
uses ordinary sine and cosine terms to approximate these
targets. It also accounts for the slopes of the incoming
waves. A small dependence on the count remains in the
height of the return. This explains the residual gap.

## What precision costs

For every n=Fⱼ starting with j=32, keep the same offset
d=832,040. Our two pictures satisfy

    5d/n³ < Jₙ−Jₙ₊ᵈ < 19d/n³

everywhere. The [lower bound in 464](../464-heights/)
also requires a difference of order d/n³ somewhere for
this spacing, even if someone designs other ripples.
This gives the order of the closest possible match
for these pairs.

The ripples **change with the counts**. Their height
and first four derivatives in physical distance all
stay below .007. The number of available harmonics grows
roughly like n to the power 3/11. In the F₃₉ example
the cutoff is 325. A fixed ripple on each side has a
different limit, as 464 explains. [466](../466-bands/)
tests what a fixed frequency limit buys us.

## What was checked

Two independent calculations agreed on [ten count
pairs](tests.csv) and [40 checks at quarter turns](controls.csv).
Every prediction passed. Among the tested pairs, the
1/(8N²) budget first permits a shared picture at j=39.
The bound for the full circle follows from the proof.
The quarter-turn checks also evaluate the actual finite
ripple formulas and compare centers from the expansion
in 457.

For the example above, the interval in the first table
comes from multiplying [12.215602877,18.232247910] by
d/n³, which is between 3.288×10⁻¹⁸ and 3.29×10⁻¹⁸.
The evenly wound comparison uses the same scale on
the pure center, with the error from 457.

To replay from the project root use

    python run.py 465
    python -B experiments/465-twins/check.py --details
