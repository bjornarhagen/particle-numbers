# What does the hidden product cost?

Experimental · [Signed launch](TRIPLES.md) · [Full error bound](SIXTH.md) · [Cost comparison](comparison.py) · [Perturbation checks](comparison_check.py)

For the original quartic carrier, take the [certified coupling](SIXTH.md) ε=1/(8N) and the complete outgoing negative velocity p₂ on the unit window at time two. **Even an observer given that entire profile faces a noise limit for the third integer.** This comparison assumes adversarial bounded measurement errors. It leaves open other fields, different couplings and access to the launch.

## A pair of close outputs

Compare two empty senders with two copies of t=(0,1,0). The first gives identically zero. The second requires the third answer to be one. By the [full formula](MOMENTS.md) the only nonzero term through fourth order is

    ε⁴ f F² / [512 (105N)²].

Here |f|≤1 and |F|≤8/15. Adding the [uniform omitted terms](MARGIN.md), the sup distance between the two profiles is bounded above by

    [(8/15)²/(512 × 105² × 8⁴) + 4.3 × 10⁻⁶/8⁶] / N⁶
    < 2.871 × 10⁻¹¹ / N⁶.

Any exact decoder returning these two integers has a ratio of output change to input change exceeding 3.48 × 10¹⁰ N⁶ on this pair alone. This is a lower bound on a Lipschitz constant when one exists. For arbitrary decision rules, errors of size 1.436 × 10⁻¹¹/N⁶ allow the two observations to meet halfway. No single answer can be correct on both. This is a necessary precision bound. The proven sufficient tolerance of 1.4 × 10⁻¹⁴/N⁶ for five points is smaller. The powers of N match for this choice of coupling.

## An ordinary reference

Each waveform sent at launch is a known quartic envelope times a quadratic. At local coordinates 1/4, 1/2 and 3/4 the envelope is nonzero. Invert the resulting three-by-three matrix once. For either sender the three rows recovering its coefficients have absolute sums

    (52/9, 128/9, 800/27) × N.

Hence absolute errors ≤1/(60N) in each of six displacement measurements preserve both integer triples after rounding. Six ordinary scalar multiplications and three additions give the three product coefficients. If the integers were already available the observation step costs nothing. Direct multiplication needs neither carrier nor interaction time. Keeping both words costs six integer slots of magnitude at most N. Keeping the product costs three slots of magnitude at most 3N².

The two comparisons have different access and units. The first observes final velocity only. The second observes incoming displacements. The wave system is a way to expose mixed information at a remote port. There is no speed, precision or energy advantage established here. The reciprocal equation carries energy even for the balanced pair, so a small output cannot be interpreted as a small cost of preparing it.
