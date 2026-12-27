# 330 · What does an extra turn cost?

**With up to 10²⁸ extra units of launch energy, the only
winding from time 12 onward is −1.** No arrow reaches
zero either. This holds under the small error allowance of
[293](../293-forecast/). The original launch costs 10π,
about 31 units. These are the mathematical model's own
units. There is no conversion to joules here.

The [earlier clock](../326-uniform/) gives times when
every integer can occur. It permits arbitrarily high
launch energy. With any fixed finite energy budget the
opportunity to see anything else ends after a finite time,
even for a perfect detector. With energy comparable to
the original launch it is already over by time 12.

## When can we stop watching?

Use the continuous damped ring of length 8π. Start all
arrows pointing right, with vertical speed

    2 sin(x/4) + sin(x/2) + P_x(x).

Keep the launch coefficients through any fixed finite
index d≥2 unchanged. The error allowance δ bounds the
cube root of the average of |P|³ for a smooth real
periodic primitive P. The extra energy B equals half
the integral of |P_x|² around the ring.

Each entry gives a time from which winding is guaranteed
to stay −1, including between ticks. Earlier times may
already be safe.

| Maximum extra energy B | δ=2⁻⁴² | δ=2⁻⁵² | δ=2⁻⁶² |
| ---: | ---: | ---: | ---: |
| 10²⁸ | 12 | 12 | 12 |
| 10³⁰ | 16 | 12 | 12 |
| 10⁴⁰ | 34 | 18 | 12 |
| 10⁶⁰ | 71 | 55 | 38 |
| 10¹⁰⁰ | 145 | 128 | 112 |

A pulse reaching the observation point from one side
loses height as it travels. To have an effect later it
must start taller. To fit the same error allowance it
must also get narrower. Both changes cost energy.
The [proof](PLAN.md) gives a necessary energy growing
like exp(5T/4) at time T, and a separate bound growing
without limit near every tick at a multiple of 4π.

## What is the cheapest change?

Choose one sufficiently late observation time T outside
the ticks. Let b be the height of the upper crossing
of the vertical axis by the original arrow tips at T.
As δ tends to zero the least extra energy needed to put
a tip at zero and the least needed to give a different
defined winding both approach the same formula in ratio,

    32 [exp(T/4)b]⁵ / (25 · 8π · δ³).

Two opposite pulses of equal size approach this cost.
In units of their width and peak height, the limiting
shape of each is 1/(1+|x|)². Smooth pulses can approach
it as closely as needed. Halving the error allowance
roughly multiplies the cost by eight.

The cheapest change can have a preferred direction.
Compute the horizontal slope V₀ when both
pulses supply exactly half the displacement needed
to bring the upper tip to zero. If V₀ is positive,
the only changed count close to the minimum cost is 0.
If negative, it is −2. A single reflected copy hitting
the other crossing cannot change this result. It has
only half the necessary height.

At some times in every sufficiently late cycle V₀
vanishes. Then **any fixed number of extra turns in
either direction** has the same leading cost. Small
changes at the pulse tips can reverse the horizontal
motion and make tiny loops around zero. The proof
does not give a common positive allowance for all
turn counts or all times. It also gives no minimum
visible size of these loops.

## Check the bounds

Run `python run.py 330` and
`python -B experiments/330-energy/check.py --details`.
All [30 budget tests](budgets.csv), [50 pulse comparisons](profiles.csv)
and internal controls passed. Among the other powers
tested the closest was 1/(1+|x|)³, costing 225/224 of
the minimum for balanced pulses. The calculations
check bounds and model profiles. The claims about
arbitrary launches require the analytic proof.
