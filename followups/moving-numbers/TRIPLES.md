# Reading three integers from a single outgoing wave

Experimental · [Response formula](MOMENTS.md) · [Exact reader](triples.py) · [Launch checks](triple_check.py) · [Finite error budget](MARGIN.md) · [Full simulation](INTEGRAL.md)

**Two senders each choose three signed integers.** A third pulse is always the same. Five position samples of one final wave, followed by three fixed weighted sums and rounding, can give the first three coefficients of the product of the senders' polynomials.

    (a,b,c) and (d,e,h)   →   (ad, ae+bd, ah+be+cd).

For example (2,−1,0) and (3,4,0) give (6,5,−4). The outside entries are two independent products, with a mixed sum in between. All three come from one preparation. When both first entries vanish, only the third answer can be nonzero. When both third entries vanish, the last answer is the product of the two second entries.

This is ordinary multiplication modulo t³. Attach the labels to 1,t,t² and discard all higher powers. This is how [truncated Taylor arithmetic](https://docs.jax.dev/en/latest/jax.experimental.jet.html) works with power coefficients. We built this choice of coordinates into the senders and receivers after finding [three separation moments](MOMENTS.md) in the wave solution. We supply a nonlinear interaction. The system has no demonstrated advantage over ordinary multiplication. The three readings have very different sensitivity to noise.

A [change of carrier](FOUR.md) reduces the number of points to four. For reuse, distinguish the [arithmetic of the labels](FORGET.md) from the [shape of the output](COPY.md).

## Encoding without a joint input

Use capacity N≥1 for each signed integer. On the first multiplier slot z∈[0,1] set u=1/2−z. On the second y∈[2,3] set u=y−5/2. Both senders use their own local coordinate pointing away from the common midpoint. For word (a,b,c) send

    φ(u+1/2) [a + 2bu + (3c/14)(28u²−1)] / (4N),
    φ(s) = 16s²(1−s)² on [0,1], zero outside.

This pulse has magnitude ≤23/28 and derivative magnitude below 5. The three terms in brackets are bounded by N, N, 9N/7. The bracket derivative has magnitude at most 8N and |φ′|≤16/(3√3). The carrier is f(s)=φ(s), with s=t−x.

Put μ=2/(15N). Direct integration gives the launch area, first moment in u and half the second moment in u as

    μ a,       μ b/14,       μ (a/56 + c/196).

The factors follow from ∫φ=8/15 and second and fourth centered moments of φ divided by its area equal to 1/28 and 1/336. They depend on this shape. The signs of the two coordinate directions ensure the separation is 2+u₁+u₂.

## Five velocity readings, no joint decoding of the inputs

In the outgoing profile p₂ at t=2 take samples at x=2−s for s=3/12, 6/12, 9/12, 10/12 and 12/12. The positions were chosen after a small search for moderate amplification. They are one adequate set. Form the five by five matrix whose rows are

    (f, F, J, f F², F³)

at those values, with F,J successive primitives of f. Invert it once before the experiment. The script verifies the inverse in rational arithmetic. Let w₀ through w₄ be its rows applied to the measured vector. For coupling ε set

    X = 16 w₀ / (ε² μ²)
    Y = −1536 w₄ / (ε⁴ μ²)
    Z = 512 w₃ / (ε⁴ μ²).

Return the nearest integers to

    X,        14(Y−2X),        196 Z − 392 Y + 385 X.

The entire pre-rounding operation is a constant three by five matrix for given N and ε. It requires no information about the selected inputs.

To see why this works in the weak limit, replace X,Y,Z by D₀,D₁,D₂ divided by μ² from the [moment formula](MOMENTS.md). Subtracting twice the first reading centers the distance about the slot spacing of two. The centered half second moment is Z−2Y+2X. The carrier-independent variance term from the two input envelopes is X/28. Removing it gives the coefficient 385=196(2−1/28). Expanding in the two independent launch coordinates now gives the three claimed integers.

## What has been checked

The exact program tests 729 pairs through fourth order at ε=1/100 and N=1. It retains the term in the direction f that contaminates the first reading. All three round correctly, with the largest error below 0.000015 in that approximation. The [remainder calculation](MARGIN.md) addresses finite coupling separately. The independent [simulation](INTEGRAL.md) includes the full mutual forces.

At ε=1/100 and N=1 the last row has absolute weight sum above 4 × 10¹⁷. Small individual errors can overwhelm the result. On the ideal launch space, fixed linear moments also recover each sender's entire word before either wave moves. Multiplying those two words on an ordinary computer is the relevant cost comparison. The interaction supplies a measurable mixed term. We have yet to show that this solution can be passed on in the required launch format without rebuilding it.
