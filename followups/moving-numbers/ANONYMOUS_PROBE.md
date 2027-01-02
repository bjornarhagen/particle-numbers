# One anonymous heavy particle can be enough

Experimental theorem · [Three derivatives](THIRD_READING.md) · [Original contact law](OUTCOME_CLOCK.md) · [Verifier](anonymous_probe.py) · [Control](probe_mixture.py)

**Use just one added particle per specimen.** Give it equal probabilities of B and C, independently on each repetition, and never tell the observer which occurred. In the distinct-product clock model the exact first three survival derivatives and initial weight of that mixture determine every original packet up to exchange. This includes the empty packet. One added particle is minimal among additive interventions, since without any heavy particles all-light packets of equal weight are indistinguishable.

The distinction between a random reference and a hidden but fixed one is essential. Always adding B sends the alternatives B+C and 2C to 2B+C and B+2C. Those two become indistinguishable under exchange. Fresh fair mixing removes this ambiguity. The cost includes controlling the probe distribution, even though each choice is hidden.

## What changes in the inversion?

Let H denote the heavy total **after** the addition. Write b,c for the original counts and z=(b−c)². The two possible heavy products of counts are (b+1)c and b(c+1). Their average is B=bc+(H−1)/2, and their variance is z/4. Thus z=H²−1−4B.

In the [three-derivative calculation](THIRD_READING.md), d, K and g do not depend on the choice. Replace R by its mean H(H−1)/2+B. Then Q=gR as before. The third statistic T becomes

    T = Qg + (g−2)[R+(9H/2−7)B] + 2R² + z/2.

The last term comes from averaging a square. Merely substituting the average rate would miss it. If Q=0 then H=1. In that case i=K−1 and a=W−2−i.

## Why the correction cannot create a tie

For H≥2 use the same real interpolation x between feasible counts. The earlier bounds apply since 0≤B≤x²/4 at feasible endpoints. The previous derivative of T/Q excluding the correction was at most g′(1−4R/g²). On x≥4 this is at most −(1−1/x)(1−x/(3x−2))≤−0.45.

The extra term contributes (x−2B′)/Q. Since R′>0, B′>−x+1/2. Thus the addition is less than 3x/Q. Throughout the interval Q=gR≥(3x−2)x(x−1)/2, so 3x/Q≤0.2. Strict decrease survives.

As before R/x decreases between any feasible endpoints. At H=2 its value is 3/4. At H=3 it is at least 4/3 and at most 5/3. At all H≥4 it is at least (H²−1)/(2H)≥15/8. So the small counts cannot tie a larger one. Once H is known, the earlier formulas give i,a and the new formula gives z. Recover b+c=H−1 and |b−c|=√z.

The program verifies 6,561 packets including zeros. The control averages the literal table process on 625 packets and checks the fixed-probe failure. The result concerns exact mixture laws. It does not make a single specimen an exact measurement.
